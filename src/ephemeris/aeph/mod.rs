//! Reader of `.aeph` files, our compact ephemeris format: bodies' positions
//! as Chebyshev polynomials over equal stretches of time, compressed, in
//! pages that open independently and carry a checksum.

pub(crate) mod coder;
mod guides;
mod long_term;
pub(crate) mod model;
pub(crate) mod physics;
pub(crate) mod wide;

use std::cell::RefCell;
use std::sync::atomic::{AtomicU64, AtomicUsize, Ordering};
use std::sync::{Arc, Mutex, Weak};

use crate::cheb::{clenshaw3, clenshaw3_value};
use crate::ephemeris::spk::Storage;
use crate::ephemeris::state::State;
use crate::{Error, Result};
use coder::{Decoder, IntModel, crc32};
use guides::Guides;
use physics::{Kind, Orbit, Solver};
use wide::BELOW_HALF;

/// File name for an `.aeph` file holding `first_year` to `last_year`, both
/// included, given as **astronomical** years (year 0 = 1 BCE, −1 = 2 BCE).
/// Years are written in the civil calendar, so names read naturally and
/// contain no minus sign:
///
/// * `("de440", 1850, 2149)` → `de440_1850-2149ce.aeph`
/// * `("de441", -1000, -1)` → `de441_1001bce-2bce.aeph`
/// * `("de441", 0, 999)` → `de441_1bce-999ce.aeph`
pub fn file_name(label: &str, first_year: i64, last_year: i64) -> String {
    let bce = |y: i64| 1 - y;
    match (first_year <= 0, last_year <= 0) {
        (true, true) => format!("{label}_{}bce-{}bce.aeph", bce(first_year), bce(last_year)),
        (true, false) => format!("{label}_{}bce-{last_year}ce.aeph", bce(first_year)),
        _ => format!("{label}_{first_year}-{last_year}ce.aeph"),
    }
}

/// First astronomical year of the DE441 `.aeph` set (13201 BCE).
pub const DE441_FIRST_YEAR: i64 = -13_200;
/// Last astronomical year of the DE441 `.aeph` set (AD 17190).
pub const DE441_LAST_YEAR: i64 = 17_190;

/// Name of the file of the DE441 `.aeph` set (one file per 1000
/// astronomical years) that holds the time `t`; `None` outside the set.
pub fn de441_file_for(t: crate::Time) -> Option<String> {
    let y = (t.tdb_seconds() / 31_557_600.0 + 2000.0).floor();
    if !y.is_finite() || y < DE441_FIRST_YEAR as f64 || y > DE441_LAST_YEAR as f64 {
        return None;
    }
    let y = y as i64;
    let c = y.div_euclid(1000) * 1000;
    Some(file_name(
        "de441",
        c.max(DE441_FIRST_YEAR),
        (c + 999).min(DE441_LAST_YEAR),
    ))
}

pub(crate) const MAGIC: &[u8; 8] = b"AEPHEM\r\n";
pub(crate) const VERSION: u16 = 3;
pub(crate) const HEADER_LEN: usize = 64;
pub(crate) const STREAM_LEN: usize = 64;
pub(crate) const PERTURBER_LEN: usize = 16;
/// Limits on what a file may ask for, so that a damaged one cannot make the
/// reader loop or allocate without end: segments per page, seconds from
/// J2000, and seconds per segment.
const MAX_PAGE_SEGMENTS: u32 = 65_536;
const MAX_STREAMS: usize = 4096;
/// NAIF IDs of asteroids are above this, all others below.
const FIRST_ASTEROID: i32 = 1_000_000;
const MAX_SECONDS: f64 = 1e13;
const MAX_SEGMENT_SECONDS: f64 = 1e10;
pub(crate) const PAGE_REF_LEN: usize = 16;
/// The usual bit length of the numbers of one order, from a stream's
/// `lengths`: 4 bits each, the last for all others.
pub(crate) fn expected_len(lengths: u64, order: usize) -> u32 {
    (lengths >> (4 * order.min(15)) & 15) as u32
}

/// Levels of streams predicted from other predicted streams.
const MAX_NESTING: u32 = 8;
/// Highest polynomial degree accepted.
pub(crate) const MAX_DEGREE: usize = 40;
/// Memory for decoded pages, all open files together, bytes. Every page of
/// 1,000 years takes about 55 MB.
pub(crate) const CACHE_BYTES: usize = 64 << 20;
/// Memory decoded pages take now.
static CACHED: AtomicUsize = AtomicUsize::new(0);
/// Counts uses of pages, to tell which were used longest ago.
static TICK: AtomicU64 = AtomicU64::new(0);
/// The caches of all open files.
static CACHES: Mutex<Vec<Weak<Mutex<Cache>>>> = Mutex::new(Vec::new());
/// Pages each thread remembers without touching the shared cache. A chart
/// touches about 15 (one per body chain link), so a whole chart is served
/// with no lock.
const THREAD_PAGES: usize = 32;

/// Identity of each parsed file, so a thread's page memory never mixes up
/// two files.
static NEXT_FILE_ID: AtomicU64 = AtomicU64::new(1);

/// One thread's recently used pages: `(file id, stream, page, data)`,
/// replaced in turn.
struct Recent {
    next: usize,
    entries: Vec<(u64, u32, u32, Page)>,
}

thread_local! {
    static RECENT: RefCell<Recent> = const {
        RefCell::new(Recent {
            next: 0,
            entries: Vec::new(),
        })
    };
}

/// The built-in data file (features `embedded`, `embedded-long`).
#[cfg(feature = "embedded-long")]
pub(crate) static EMBEDDED: &[u8] = include_bytes!("../../../data/de440_1600-2599ce.aeph");
#[cfg(all(feature = "embedded", not(feature = "embedded-long")))]
pub(crate) static EMBEDDED: &[u8] = include_bytes!("../../../data/de440_1850-2149ce.aeph");

/// Stream role: a body the user can query, or a guide used for prediction.
pub(crate) const ROLE_MAIN: u8 = 0;
pub(crate) const ROLE_GUIDE: u8 = 1;
/// What moves the body of a stream (see `physics::Kind`).
pub(crate) const MODEL_PLANET: u8 = 3;
pub(crate) const MODEL_EARTH_MOON: u8 = 4;
pub(crate) const MODEL_MOON: u8 = 5;
pub(crate) const MODEL_SUN: u8 = 6;
/// "No stream" marker in a perturber's `minus` field.
pub(crate) const NO_STREAM: u16 = u16::MAX;

/// A perturbing body: position = (±stream `plus`) − stream `minus`.
#[derive(Debug, Clone, Copy, PartialEq)]
pub(crate) struct PerturberRef {
    pub plus: u16,
    pub minus: u16,
    pub negate: bool,
    pub gm: f64,
}

/// Location and checksum of one page.
#[derive(Debug, Clone, Copy, PartialEq)]
pub(crate) struct PageRef {
    pub offset: u64,
    pub length: u32,
    pub crc: u32,
}

/// One stream's directory entry.
#[derive(Debug, Clone, PartialEq)]
pub(crate) struct StreamInfo {
    pub target: i32,
    pub center: i32,
    pub role: u8,
    pub model: u8,
    pub degree: usize,
    pub page_segs: u32,
    pub n_segments: u32,
    pub start: f64,
    pub len: f64,
    pub step: f64,
    pub mu: f64,
    /// See [`expected_len`].
    pub lengths: u64,
    pub perturbers: Vec<PerturberRef>,
    pub pages: Vec<PageRef>,
}

impl StreamInfo {
    pub fn end(&self) -> f64 {
        self.start + f64::from(self.n_segments) * self.len
    }
    fn covers(&self, et: f64) -> bool {
        self.start <= et && et <= self.end()
    }
    fn coeffs_per_segment(&self) -> usize {
        3 * (self.degree + 1)
    }
}

/// File-level values from the header.
#[derive(Debug, Clone, PartialEq)]
pub(crate) struct Header {
    pub start: f64,
    pub end: f64,
    pub label: [u8; 16],
    /// Earth relative to the Earth–Moon barycenter = `moon_factor` × Moon
    /// relative to Earth (`−1 / (1 + EMRAT)`).
    pub moon_factor: f64,
}

/// Decoded page: dequantized coefficients, segment-major.
pub(crate) type Page = Arc<Vec<f64>>;

/// Every page of a file, with the [`TICK`] of its last use if in memory.
struct Cache {
    pages: Vec<Option<(u64, Page)>>,
}

impl Cache {
    /// Drops the pages last used at `limit` or before.
    fn forget(&mut self, limit: u64) {
        for place in &mut self.pages {
            if place.as_ref().is_some_and(|p| p.0 <= limit) {
                if let Some((_, page)) = place.take() {
                    CACHED.fetch_sub(page_bytes(&page), Ordering::Relaxed);
                }
            }
        }
    }
}

/// When decoded pages take too much memory, drops about a quarter of them,
/// those used longest ago in any file. Call without holding a cache.
fn make_room() {
    if CACHED.load(Ordering::Relaxed) <= CACHE_BYTES {
        return;
    }
    let Ok(mut list) = CACHES.lock() else { return };
    if CACHED.load(Ordering::Relaxed) <= CACHE_BYTES {
        return; // another thread did it
    }
    list.retain(|c| c.strong_count() > 0);
    let caches: Vec<Arc<Mutex<Cache>>> = list.iter().filter_map(Weak::upgrade).collect();
    let mut used: Vec<u64> = Vec::new();
    for c in &caches {
        if let Ok(c) = c.lock() {
            used.extend(c.pages.iter().flatten().map(|p| p.0));
        }
    }
    if used.is_empty() {
        return;
    }
    let quarter = used.len() / 4;
    let limit = *used.select_nth_unstable(quarter).1;
    for c in &caches {
        if let Ok(mut c) = c.lock() {
            c.forget(limit);
        }
    }
}

impl Drop for Cache {
    fn drop(&mut self) {
        let bytes = self.pages.iter().flatten().map(|p| page_bytes(&p.1)).sum();
        CACHED.fetch_sub(bytes, Ordering::Relaxed);
    }
}

fn page_bytes(page: &Page) -> usize {
    size_of_val(page.as_slice())
}

/// A parsed `.aeph` file.
pub(crate) struct Aeph {
    storage: Box<dyn Storage>,
    pub header: Header,
    pub streams: Vec<StreamInfo>,
    /// End of the streams of planets: what follows are asteroids.
    planets_end: usize,
    /// The main streams of asteroids, `(target, place in streams)`, sorted.
    asteroids: Vec<(i32, u16)>,
    /// For the degrees of the file's streams.
    solvers: Vec<Option<Solver>>,
    cache: Arc<Mutex<Cache>>,
    /// For each stream, the place of its first page in the cache.
    first_page: Vec<usize>,
    /// From the first start to the last end of the main streams.
    span: (f64, f64),
    id: u64,
}

fn rd_u16(b: &[u8], o: usize) -> u16 {
    u16::from_le_bytes([b[o], b[o + 1]])
}
fn rd_u32(b: &[u8], o: usize) -> u32 {
    u32::from_le_bytes(core::array::from_fn(|i| b[o + i]))
}
fn rd_i32(b: &[u8], o: usize) -> i32 {
    i32::from_le_bytes(core::array::from_fn(|i| b[o + i]))
}
fn rd_u64(b: &[u8], o: usize) -> u64 {
    u64::from_le_bytes(core::array::from_fn(|i| b[o + i]))
}
fn rd_f64(b: &[u8], o: usize) -> f64 {
    f64::from_le_bytes(core::array::from_fn(|i| b[o + i]))
}

/// True if the bytes start like an `.aeph` file.
pub(crate) fn is_aeph(prefix: &[u8]) -> bool {
    prefix.len() >= 8 && &prefix[..8] == MAGIC
}

/// The forces of models 3 to 5.
pub(crate) fn physics_kind(model: u8, moon_factor: f64) -> Kind {
    match model {
        MODEL_MOON => Kind::Moon { f: moon_factor },
        MODEL_EARTH_MOON => Kind::EarthMoon,
        MODEL_SUN => Kind::Sun,
        _ => Kind::Planet,
    }
}

/// Rounds a prediction to the integer grid, saturating instead of overflowing.
#[inline]
pub(crate) fn round_to_step(p: f64, step: f64) -> i64 {
    let v = p / step;
    if v.is_nan() {
        0
    } else {
        // `as` saturates.
        (v + BELOW_HALF.copysign(v)) as i64
    }
}

impl Aeph {
    pub(crate) fn parse(storage: Box<dyn Storage>) -> Result<Aeph> {
        let len = storage.len();
        if len < HEADER_LEN as u64 {
            return Err(Error::InvalidKernel("file shorter than .aeph header"));
        }
        let mut h = [0u8; HEADER_LEN];
        storage.read_at(0, &mut h)?;
        if !is_aeph(&h) {
            return Err(Error::InvalidKernel("not an .aeph file"));
        }
        if rd_u16(&h, 8) != VERSION {
            return Err(Error::InvalidKernel("unsupported .aeph version"));
        }
        let n_streams = rd_u32(&h, 12) as usize;
        if n_streams == 0 || n_streams > MAX_STREAMS {
            return Err(Error::InvalidKernel("bad stream count"));
        }
        let header = Header {
            start: rd_f64(&h, 16),
            end: rd_f64(&h, 24),
            label: core::array::from_fn(|i| h[32 + i]),
            moon_factor: rd_f64(&h, 48),
        };
        let table_crc = rd_u32(&h, 56);

        // Read stream entries one by one (their length depends on perturbers).
        let mut table: Vec<u8> = h[..56].to_vec();
        let mut pos = HEADER_LEN as u64;
        let read = |n: usize, pos: &mut u64| -> Result<Vec<u8>> {
            let end = pos
                .checked_add(n as u64)
                .ok_or(Error::InvalidKernel("offset overflow"))?;
            if end > len {
                return Err(Error::InvalidKernel("stream table past end of file"));
            }
            let mut b = vec![0u8; n];
            storage.read_at(*pos, &mut b)?;
            *pos = end;
            Ok(b)
        };
        let mut streams = Vec::with_capacity(n_streams);
        // Pages of each stream. The lists are made only as they are read: a
        // file can hold no more entries than it has room for.
        let mut page_counts = Vec::with_capacity(n_streams);
        for _ in 0..n_streams {
            let e = read(STREAM_LEN, &mut pos)?;
            let n_pert = usize::from(e[11]);
            if n_pert > model::MAX_PERTURBERS {
                return Err(Error::InvalidKernel("too many perturbers"));
            }
            let mut s = StreamInfo {
                target: rd_i32(&e, 0),
                center: rd_i32(&e, 4),
                role: e[8],
                model: e[9],
                degree: usize::from(e[10]),
                page_segs: rd_u32(&e, 12),
                n_segments: rd_u32(&e, 16),
                start: rd_f64(&e, 24),
                len: rd_f64(&e, 32),
                step: rd_f64(&e, 40),
                mu: rd_f64(&e, 48),
                lengths: rd_u64(&e, 56),
                perturbers: Vec::new(),
                pages: Vec::new(),
            };
            let n_pages = rd_u32(&e, 20) as usize;
            table.extend_from_slice(&e);
            let pb = read(n_pert * PERTURBER_LEN, &mut pos)?;
            for i in 0..n_pert {
                let o = i * PERTURBER_LEN;
                s.perturbers.push(PerturberRef {
                    plus: rd_u16(&pb, o),
                    minus: rd_u16(&pb, o + 2),
                    negate: pb[o + 4] & 1 == 1,
                    gm: rd_f64(&pb, o + 8),
                });
            }
            table.extend_from_slice(&pb);
            let valid = s.degree >= 1
                && s.degree <= MAX_DEGREE
                && s.page_segs >= 1
                && s.n_segments >= 1
                && s.page_segs <= MAX_PAGE_SEGMENTS
                && s.start.abs() <= MAX_SECONDS
                && (1.0..=MAX_SEGMENT_SECONDS).contains(&s.len)
                && s.step.is_finite()
                && s.step > 0.0
                && s.mu.is_finite()
                && [ROLE_MAIN, ROLE_GUIDE].contains(&s.role)
                && (MODEL_PLANET..=MODEL_SUN).contains(&s.model)
                && (s.mu > 0.0 || s.model == MODEL_SUN)
                && (s.model != MODEL_MOON || n_pert > 0)
                && n_pages == s.n_segments.div_ceil(s.page_segs) as usize
                && n_pages as u64 <= len / PAGE_REF_LEN as u64;
            if !valid {
                return Err(Error::InvalidKernel("bad .aeph stream entry"));
            }
            page_counts.push(n_pages);
            streams.push(s);
        }
        for (s, n_pages) in streams.iter_mut().zip(page_counts) {
            let pt = read(n_pages * PAGE_REF_LEN, &mut pos)?;
            s.pages.reserve_exact(n_pages);
            for e in pt.chunks_exact(PAGE_REF_LEN) {
                let p = PageRef {
                    offset: rd_u64(e, 0),
                    length: rd_u32(e, 8),
                    crc: rd_u32(e, 12),
                };
                let end = p.offset.checked_add(u64::from(p.length));
                if end.is_none_or(|e| e > len) || p.length > (1 << 28) {
                    return Err(Error::InvalidKernel("page outside file"));
                }
                s.pages.push(p);
            }
            table.extend_from_slice(&pt);
        }
        if crc32(&table) != table_crc {
            return Err(Error::InvalidKernel(".aeph header checksum mismatch"));
        }
        // Perturber references must exist and may nest only a few levels, so
        // that decoding cannot loop. `level`: 0 without perturbers, else one
        // more than the highest level referred to.
        let mut level: Vec<Option<u32>> = vec![None; streams.len()];
        for round in 0..=MAX_NESTING {
            for (i, s) in streams.iter().enumerate() {
                let settled = |r: u16| {
                    let known = level.get(usize::from(r)).copied().flatten();
                    known.is_some_and(|l| l < round)
                };
                let ready = s
                    .perturbers
                    .iter()
                    .all(|p| settled(p.plus) && (p.minus == NO_STREAM || settled(p.minus)));
                if level[i].is_none() && ready {
                    level[i] = Some(round);
                }
            }
        }
        if level.contains(&None) {
            return Err(Error::InvalidKernel("bad perturber reference"));
        }
        let max_deg = streams.iter().map(|s| s.degree).max().unwrap_or(1);
        let solvers = (0..=max_deg)
            .map(|d| {
                streams
                    .iter()
                    .any(|s| s.degree == d)
                    .then(|| Solver::new(d))
            })
            .collect();
        let mut n_pages = 0;
        let first_page = streams
            .iter()
            .map(|s| {
                n_pages += s.pages.len();
                n_pages - s.pages.len()
            })
            .collect();
        let cache = Arc::new(Mutex::new(Cache {
            pages: vec![None; n_pages],
        }));
        if let Ok(mut list) = CACHES.lock() {
            list.retain(|c| c.strong_count() > 0);
            list.push(Arc::downgrade(&cache));
        }
        let is_main = |s: &StreamInfo| s.role == ROLE_MAIN;
        let planets_end = streams
            .iter()
            .rposition(|s| is_main(s) && s.target < FIRST_ASTEROID)
            .map_or(0, |i| i + 1);
        let mut asteroids: Vec<(i32, u16)> = (0u16..)
            .zip(&streams)
            .filter(|(_, s)| is_main(s) && s.target >= FIRST_ASTEROID)
            .map(|(i, s)| (s.target, i))
            .collect();
        asteroids.sort_unstable();
        let span = streams
            .iter()
            .filter(|s| is_main(s))
            .fold((f64::INFINITY, f64::NEG_INFINITY), |(a, b), s| {
                (a.min(s.start), b.max(s.end()))
            });
        Ok(Aeph {
            span,
            planets_end,
            asteroids,
            solvers,
            storage,
            header,
            streams,
            cache,
            first_page,
            id: NEXT_FILE_ID.fetch_add(1, Ordering::Relaxed),
        })
    }

    /// How many pages are in memory.
    #[cfg(test)]
    pub(crate) fn unpacked(&self) -> usize {
        self.cache.lock().unwrap().pages.iter().flatten().count()
    }

    /// Whether `et` is before or after everything in the file.
    #[inline]
    pub(crate) fn outside(&self, et: f64) -> bool {
        et < self.span.0 || et > self.span.1
    }

    /// The pages of the planets, the Moon and the Sun between `start` and
    /// `end` for which `wanted(body, time)` is true: `(stream, page)`, and
    /// the memory they and the guides take when decoded, bytes.
    pub(crate) fn planet_pages(
        &self,
        start: f64,
        end: f64,
        wanted: impl Fn(i32, f64) -> bool,
    ) -> (Vec<(usize, u32)>, usize) {
        let mut out = Vec::new();
        let mut bytes = 0;
        for (i, s) in self.streams.iter().enumerate() {
            let asteroid = s.role == ROLE_MAIN && i >= self.planets_end;
            if asteroid || s.start > end || s.end() < start {
                continue;
            }
            for page in self.locate(i, start).1..=self.locate(i, end).1 {
                let first = page * s.page_segs;
                let count = (s.n_segments - first).min(s.page_segs);
                let from = s.start + f64::from(first) * s.len;
                let to = from + f64::from(count) * s.len;
                let middle = (from.max(start) + to.min(end)) / 2.0;
                let guide = s.role == ROLE_GUIDE;
                if guide || wanted(s.target, middle) {
                    if !guide {
                        out.push((i, page)); // decoding it decodes its guides
                    }
                    bytes += count as usize * s.coeffs_per_segment() * size_of::<f64>();
                }
            }
        }
        (out, bytes)
    }

    /// Apart from [`Aeph::lookup`] to keep that small: planets are asked for
    /// far more often.
    #[inline(never)]
    fn lookup_asteroid(&self, id: i32, et: f64) -> Option<(usize, i32)> {
        let from = self.asteroids.partition_point(|&(t, _)| t < id);
        self.asteroids[from..]
            .iter()
            .take_while(|&&(t, _)| t == id)
            .map(|&(_, i)| usize::from(i))
            .find(|&i| self.streams[i].covers(et))
            .map(|i| (i, self.streams[i].center))
    }

    /// Main stream for body `id` covering `et`: `(stream index, center)`.
    /// Earth (399) is synthesized from the Moon stream.
    pub(crate) fn lookup(&self, id: i32, et: f64) -> Option<(usize, i32)> {
        let want = if id == 399 { 301 } else { id };
        if want >= FIRST_ASTEROID {
            return self.lookup_asteroid(want, et);
        }
        let i = self.streams[..self.planets_end]
            .iter()
            .position(|s| s.role == ROLE_MAIN && s.target == want && s.covers(et))?;
        if id == 399 {
            (self.streams[i].center == 399).then_some((i, 3))
        } else {
            Some((i, self.streams[i].center))
        }
    }

    /// [`Aeph::lookup`] and [`Aeph::eval`] in one: the state of `id` and the
    /// centre it is relative to, or `None` if this file does not cover it.
    pub(crate) fn eval_with_center(
        &self,
        id: i32,
        et: f64,
        velocity: bool,
    ) -> Option<Result<(State, i32)>> {
        let (i, center) = self.lookup(id, et)?;
        Some(self.eval_stream(i, et, velocity).map(|s| {
            if id == 399 {
                let f = self.header.moon_factor;
                (
                    State {
                        position: s.position.map(|v| v * f),
                        velocity: s.velocity.map(|v| v * f),
                    },
                    center,
                )
            } else {
                (s, center)
            }
        }))
    }

    /// State of `id` relative to the centre reported by [`Aeph::lookup`].
    pub(crate) fn eval(&self, id: i32, et: f64, velocity: bool) -> Result<State> {
        let (i, _) = self.lookup(id, et).ok_or(Error::NoCoverage {
            naif_id: id,
            tdb_seconds: et,
        })?;
        let s = self.eval_stream(i, et, velocity)?;
        if id == 399 {
            let f = self.header.moon_factor;
            return Ok(State {
                position: s.position.map(|v| v * f),
                velocity: s.velocity.map(|v| v * f),
            });
        }
        Ok(s)
    }

    /// Segment and page holding time `et` in stream `i` (clamped to range).
    fn locate(&self, i: usize, et: f64) -> (u32, u32) {
        let s = &self.streams[i];
        let k = ((et - s.start) / s.len).floor();
        let seg = if k.is_nan() || k < 0.0 {
            0
        } else {
            (k as u64).min(u64::from(s.n_segments) - 1) as u32
        };
        (seg, seg / s.page_segs)
    }

    fn eval_stream(&self, i: usize, et: f64, velocity: bool) -> Result<State> {
        let (seg, page_no) = self.locate(i, et);
        let page = self.page(i, page_no)?;
        self.eval_in_page(i, &page, page_no, seg, et, velocity)
    }

    fn eval_in_page(
        &self,
        i: usize,
        page: &[f64],
        page_no: u32,
        seg: u32,
        et: f64,
        velocity: bool,
    ) -> Result<State> {
        let s = &self.streams[i];
        let per = s.coeffs_per_segment();
        let off = (seg - page_no * s.page_segs) as usize * per;
        let c = page
            .get(off..off + per)
            .ok_or(Error::InvalidKernel("page shorter than expected"))?;
        let mid = s.start + (f64::from(seg) + 0.5) * s.len;
        let x = (et - mid) / (s.len / 2.0);
        let m = s.degree + 1;
        if !velocity {
            return Ok(State {
                position: clenshaw3_value(&c[..3 * m], x),
                velocity: [0.0; 3],
            });
        }
        let (position, dp) = clenshaw3(&c[..3 * m], x);
        Ok(State {
            position,
            velocity: dp.map(|v| v * 2.0 / s.len),
        })
    }

    pub(crate) fn page(&self, stream: usize, page_no: u32) -> Result<Page> {
        let key = (self.id, stream as u32, page_no);
        let hit = RECENT.with(|r| {
            r.borrow()
                .entries
                .iter()
                .find(|e| (e.0, e.1, e.2) == key)
                .map(|e| e.3.clone())
        });
        if let Some(p) = hit {
            return Ok(p);
        }
        let page = self.shared_page(stream, page_no)?;
        RECENT.with(|r| {
            let mut r = r.borrow_mut();
            if r.entries.len() < THREAD_PAGES {
                r.entries.push((key.0, key.1, key.2, page.clone()));
            } else {
                let k = r.next;
                r.entries[k] = (key.0, key.1, key.2, page.clone());
                r.next = (k + 1) % THREAD_PAGES;
            }
        });
        Ok(page)
    }

    /// A page through the cache shared by all threads (decoding it on a miss).
    fn shared_page(&self, stream: usize, page_no: u32) -> Result<Page> {
        let lock = || {
            self.cache
                .lock()
                .map_err(|_| Error::Io("cache poisoned".into()))
        };
        let at = self.first_page[stream] + page_no as usize;
        let tick = TICK.fetch_add(1, Ordering::Relaxed);
        if let Some(Some((used, page))) = lock()?.pages.get_mut(at) {
            *used = tick;
            return Ok(page.clone());
        }
        // Decode without holding the lock (decoding may read other pages).
        let page = Arc::new(self.decode_page(stream, page_no)?);
        if let Some(place) = lock()?.pages.get_mut(at) {
            if place.replace((tick, page.clone())).is_none() {
                CACHED.fetch_add(page_bytes(&page), Ordering::Relaxed);
            }
        }
        make_room();
        Ok(page)
    }

    fn decode_page(&self, stream: usize, page_no: u32) -> Result<Vec<f64>> {
        let s = &self.streams[stream];
        let pr = s.pages[page_no as usize];
        let mut bytes = vec![0u8; pr.length as usize];
        self.storage.read_at(pr.offset, &mut bytes)?;
        if crc32(&bytes) != pr.crc {
            return Err(Error::InvalidKernel("page checksum mismatch"));
        }
        let first = page_no * s.page_segs;
        let count = (s.n_segments - first).min(s.page_segs) as usize;
        let n = s.degree;
        let m = n + 1;
        let Some(solver) = &self.solvers[n] else {
            return Err(Error::InvalidKernel("bad .aeph stream entry"));
        };
        let mut dec = Decoder::new(&bytes);
        let mut models: Vec<IntModel> = (0..m)
            .map(|k| IntModel::expecting(expected_len(s.lengths, k)))
            .collect();
        let mut out = vec![0.0f64; count * 3 * m];
        let guides = Guides::new(self, &s.perturbers);
        let kind = physics_kind(s.model, self.header.moon_factor);
        let mut orbit = Orbit::new(kind, s.mu, &guides, s.len, s.step);
        for i in 0..count {
            let seg_start = s.start + f64::from(first + i as u32) * s.len;
            let predicted = if i == 0 {
                let mut scale = IntModel::new();
                let state = core::array::from_fn(|_| dec.int(&mut scale));
                solver.predict_first(&mut orbit, state, seg_start)
            } else {
                let p = &out[(i - 1) * 3 * m..i * 3 * m];
                solver.predict(&mut orbit, [&p[..m], &p[m..2 * m], &p[2 * m..]], seg_start)
            };
            if let Some(e) = guides.failed.take() {
                return Err(e);
            }
            for (a, p) in predicted.iter().enumerate() {
                let c = &mut out[(i * 3 + a) * m..][..m];
                for k in (2..=n).chain([1, 0]) {
                    let v = dec
                        .int(&mut models[k])
                        .wrapping_add(round_to_step(p[k], s.step));
                    c[k] = v as f64 * s.step;
                }
            }
            if dec.overrun() {
                return Err(Error::InvalidKernel("page data truncated"));
            }
        }
        Ok(out)
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn forgets_the_pages_used_longest_ago() {
        let page = || Arc::new(vec![0.0; 1]);
        let mut c = Cache {
            pages: (0..8u64)
                .map(|i| (i != 3).then(|| (10 - i, page())))
                .collect(),
        };
        CACHED.fetch_add(7 * 8, Ordering::Relaxed);
        c.forget(4);
        let left: Vec<bool> = c.pages.iter().map(Option::is_some).collect();
        assert_eq!(left, [true, true, true, false, true, true, false, false]);
    }

    /// Two copies of a file together stay within the memory allowed, and
    /// pages read again after being forgotten are the same.
    #[test]
    fn memory_stays_bounded() {
        let bytes: Arc<[u8]> = std::fs::read(concat!(
            env!("CARGO_MANIFEST_DIR"),
            "/data/de440_1600-2599ce.aeph"
        ))
        .unwrap()
        .into();
        let files = [(); 2].map(|()| Aeph::parse(Box::new(bytes.clone())).unwrap());
        let moon = files[0].lookup(301, 0.0).unwrap().0;
        let first = files[0].page(moon, 5).unwrap();
        for f in &files {
            for (i, s) in f.streams.iter().enumerate() {
                for p in 0..s.pages.len() {
                    f.page(i, p as u32).unwrap();
                }
            }
            // Other tests run at the same time and add a little.
            assert!(CACHED.load(Ordering::Relaxed) < CACHE_BYTES + (4 << 20));
        }
        assert!(
            files[0]
                .cache
                .lock()
                .unwrap()
                .pages
                .iter()
                .any(Option::is_none)
        );
        assert_eq!(files[0].page(moon, 5).unwrap(), first);
    }

    /// The built-in file with `bytes` written into its first stream entry,
    /// checksums corrected.
    fn altered(offset: usize, bytes: &[u8]) -> Result<Aeph> {
        let path = concat!(env!("CARGO_MANIFEST_DIR"), "/data/de440_1850-2149ce.aeph");
        let mut f = std::fs::read(path).unwrap();
        let at = HEADER_LEN + offset;
        f[at..at + bytes.len()].copy_from_slice(bytes);
        let (mut pos, mut pages) = (HEADER_LEN, 0);
        for _ in 0..rd_u32(&f, 12) {
            pages += rd_u32(&f, pos + 20) as usize;
            pos += STREAM_LEN + usize::from(f[pos + 11]) * PERTURBER_LEN;
        }
        pos += pages * PAGE_REF_LEN;
        if let Some(entries) = f.get(HEADER_LEN..pos) {
            let crc = crc32(&[&f[..56], entries].concat());
            f[56..60].copy_from_slice(&crc.to_le_bytes());
        }
        Aeph::parse(Box::new(Arc::<[u8]>::from(f)))
    }

    #[test]
    fn a_damaged_guide_page_is_an_error_for_every_body_using_it() {
        let path = concat!(env!("CARGO_MANIFEST_DIR"), "/data/de440_1850-2149ce.aeph");
        let mut f = std::fs::read(path).unwrap();
        let good = Aeph::parse(Box::new(Arc::<[u8]>::from(f.clone()))).unwrap();
        for s in good.streams.iter().filter(|s| s.role == ROLE_GUIDE) {
            for p in &s.pages {
                f[p.offset as usize + 20] ^= 0x55;
            }
        }
        let bad = Aeph::parse(Box::new(Arc::<[u8]>::from(f))).unwrap();
        let mut checked = 0;
        for (i, s) in good.streams.iter().enumerate() {
            let et = s.start + 1.5 * s.len;
            let expected = good.eval_stream(i, et, true).unwrap();
            match bad.eval_stream(i, et, true) {
                Ok(v) => assert_eq!(v, expected, "stream {i}"),
                Err(e) => {
                    assert_eq!(e, Error::InvalidKernel("page checksum mismatch"));
                    checked += usize::from(s.role == ROLE_MAIN);
                }
            }
            assert!(s.perturbers.is_empty() || bad.eval_stream(i, et, true).is_err());
        }
        assert!(checked >= 8, "{checked}");
    }

    #[test]
    fn hostile_sizes_are_errors() {
        assert!(altered(0, &[]).is_ok());
        let bad = |offset, bytes: &[u8]| {
            let e = altered(offset, bytes).err();
            assert_eq!(e, Some(Error::InvalidKernel("bad .aeph stream entry")));
        };
        // Segment lengths and start times that would make a query loop.
        for len in [1e-323f64, 0.5, 1e11, f64::INFINITY, f64::NAN] {
            bad(32, &len.to_le_bytes());
        }
        bad(24, &1e300f64.to_le_bytes());
        // Pages too large to hold in memory.
        bad(12, &4_000_000_000u32.to_le_bytes());
    }

    #[test]
    fn civil_file_names() {
        assert_eq!(file_name("de440", 1850, 2149), "de440_1850-2149ce.aeph");
        assert_eq!(file_name("de441", -1000, -1), "de441_1001bce-2bce.aeph");
        assert_eq!(file_name("de441", 0, 999), "de441_1bce-999ce.aeph");
        let at = |y: f64| crate::Time::from_tdb_seconds((y - 2000.0) * 31_557_600.0).unwrap();
        assert_eq!(
            de441_file_for(at(2026.5)).unwrap(),
            "de441_2000-2999ce.aeph"
        );
        assert_eq!(
            de441_file_for(at(-13_199.0)).unwrap(),
            "de441_13201bce-13002bce.aeph"
        );
        assert_eq!(de441_file_for(at(-0.5)).unwrap(), "de441_1001bce-2bce.aeph");
        assert_eq!(
            de441_file_for(at(17_190.5)).unwrap(),
            "de441_17000-17190ce.aeph"
        );
        assert!(de441_file_for(at(17_191.5)).is_none());
        assert!(de441_file_for(at(-13_201.0)).is_none());
    }
}
