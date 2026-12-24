use crate::aeph::Aeph;
use crate::deltat::{DeltaT, DeltaTModel};
use crate::ephemeris::body::Body;
use crate::ephemeris::centers;
use crate::ephemeris::spk::{Spk, Storage, Unsupported};
use crate::ephemeris::state::State;
use crate::reference::place::EarthOrientation;
use crate::time::{Time, TimeSpan};
use crate::{Error, Result};
use std::collections::BTreeMap;
use std::sync::Arc;

/// Longest chain of segments followed from a body towards the barycenter.
/// DE kernels need at most 3 (Moon → EMB → SSB); the limit also stops cyclic
/// chains in damaged files.
const MAX_CHAIN: usize = 16;

/// Description of one segment in a loaded kernel.
#[derive(Debug, Clone, PartialEq)]
pub struct SegmentInfo {
    /// NAIF ID of the body.
    pub target: i32,
    /// NAIF ID of the body it is given relative to.
    pub center: i32,
    /// NAIF frame ID (1 = J2000/ICRF).
    pub frame: i32,
    /// SPK segment type.
    pub data_type: i32,
    /// Start of coverage, TDB seconds past J2000.
    pub start_tdb_seconds: f64,
    /// End of coverage, TDB seconds past J2000.
    pub end_tdb_seconds: f64,
    /// Whether this crate can read the segment.
    pub supported: bool,
}

/// The ephemeris engine: one or more loaded SPK kernels.
///
/// Queries never change an `Engine`, and it is `Send + Sync`: wrap it in an
/// `Arc` and query it from any number of threads at once.
///
/// The first query in a part of an `.aeph` file unpacks that part, and the
/// first in a week works out the nutation of the Earth's axis for it (some
/// milliseconds for a whole chart). Locks are held only to look for such
/// results and to store them. Later queries near the same time take no
/// locks and do not allocate on the heap. [`Engine::prepare`] unpacks ahead
/// of time. SPK kernels are read as they are, without locks.
///
/// When several kernels (or segments) cover the same body and time, the
/// kernel loaded **last** wins, and within a kernel the segment stored last
/// wins, following the NAIF precedence rule.
pub struct Engine {
    kernels: Vec<Kernel>,
    /// Identifies this set of kernels in the per-thread [`MEMO`]; renewed
    /// whenever a kernel is added, never reused.
    pub(super) uid: u64,
    /// Used wherever the Earth's rotation matters.
    pub(crate) delta_t: DeltaTModel,
}

/// A fresh, never reused engine identity (0 means "empty slot").
fn next_uid() -> u64 {
    use std::sync::atomic::{AtomicU64, Ordering};
    static NEXT: AtomicU64 = AtomicU64::new(1);
    NEXT.fetch_add(1, Ordering::Relaxed)
}

/// Recently computed geometric states, per thread: one moment's Earth, Sun,
/// Jupiter and Saturn are needed by every body observed at that moment, so
/// a chart computes each once. A hit returns the very value that was
/// computed, so results are identical with or without it.
const MEMO_SIZE: usize = 16;

type MemoKey = (u64, i32, i32, u64, bool);

struct Memo {
    next: usize,
    entries: [(MemoKey, State); MEMO_SIZE],
}

std::thread_local! {
    static MEMO: core::cell::RefCell<Memo> = const {
        core::cell::RefCell::new(Memo {
            next: 0,
            entries: [((0, 0, 0, 0, false), State { position: [0.0; 3], velocity: [0.0; 3] }); MEMO_SIZE],
        })
    };
}

/// A loaded data file: a JPL SPK kernel or a compact `.aeph` file.
enum Kernel {
    Spk(Spk),
    /// Shared, so that all engines with the built-in data unpack it once.
    Aeph(Arc<Aeph>),
    /// The centres of some planets from their barycentres ([`centers`]): in
    /// every engine, after all its files.
    Centers,
}

static CENTERS: Kernel = Kernel::Centers;

impl Kernel {
    /// Whether this is an `.aeph` file of other years: of a set of files,
    /// all but one, passed over with one look at each.
    #[inline]
    fn outside(&self, et: f64) -> bool {
        matches!(self, Kernel::Aeph(n) if n.outside(et))
    }

    /// Center of the data for `id` at `et`, if this file covers it.
    fn center_of(&self, id: i32, et: f64) -> Option<i32> {
        if self.outside(et) {
            return None;
        }
        match self {
            Kernel::Spk(k) => k
                .segments
                .iter()
                .rev()
                .find(|s| s.target == id && s.start <= et && et <= s.end)
                .map(|s| s.center),
            Kernel::Aeph(n) => n.lookup(id, et).map(|(_, c)| c),
            Kernel::Centers => centers::barycenter(id),
        }
    }

    /// State of `id` and the centre it is given relative to, if this file
    /// covers `id` at `et` (one lookup instead of two).
    fn eval_with_center(&self, id: i32, et: f64, velocity: bool) -> Option<Result<(State, i32)>> {
        if self.outside(et) {
            return None;
        }
        match self {
            Kernel::Spk(k) => {
                let seg = k
                    .segments
                    .iter()
                    .rev()
                    .find(|s| s.target == id && s.start <= et && et <= s.end)?;
                Some(k.evaluate_with(seg, et, velocity).map(|s| (s, seg.center)))
            }
            Kernel::Aeph(n) => n.eval_with_center(id, et, velocity),
            Kernel::Centers => {
                centers::barycenter(id).map(|c| Ok((centers::offset(id, et, velocity), c)))
            }
        }
    }

    fn eval(&self, id: i32, et: f64, velocity: bool) -> Result<State> {
        match self {
            Kernel::Spk(k) => {
                let seg = k
                    .segments
                    .iter()
                    .rev()
                    .find(|s| s.target == id && s.start <= et && et <= s.end)
                    .ok_or(Error::NoCoverage {
                        naif_id: id,
                        tdb_seconds: et,
                    })?;
                k.evaluate_with(seg, et, velocity)
            }
            Kernel::Aeph(n) => n.eval(id, et, velocity),
            Kernel::Centers => Ok(centers::offset(id, et, velocity)),
        }
    }
}

/// The chain of segments from a body down to the barycentre: `ids[k]` is
/// served relative to `ids[k + 1]` by `kern[k]`. Nothing is evaluated until
/// [`Engine::chain_state`] asks for the links it needs.
struct Path<'a> {
    ids: [i32; MAX_CHAIN + 1],
    kern: [Option<&'a Kernel>; MAX_CHAIN],
    len: usize,
}

/// First and last moment, TDB seconds from J2000.
type Span = (f64, f64);

/// The span from the start of the earlier to the end of the later one.
fn join(a: Span, b: Span) -> Span {
    (a.0.min(b.0), a.1.max(b.1))
}

/// Which bodies are given relative to which, and when: for
/// [`Engine::coverage`].
struct Links {
    /// `(body, relative to, from, to)` of every readable segment, by body.
    all: Vec<(i32, i32, f64, f64)>,
    /// The spans already found; `None` also while one is being looked for,
    /// which ends circles in damaged files.
    known: BTreeMap<i32, Option<Span>>,
}

impl Links {
    fn new(kernels: &[Kernel]) -> Links {
        let mut all = Vec::new();
        for k in kernels {
            match k {
                Kernel::Spk(k) => all.extend(
                    k.segments
                        .iter()
                        .map(|s| (s.target, s.center, s.start, s.end)),
                ),
                Kernel::Aeph(n) => {
                    let main = |s: &&crate::aeph::StreamInfo| s.role == crate::aeph::ROLE_MAIN;
                    for s in n.streams.iter().filter(main) {
                        all.push((s.target, s.center, s.start, s.end()));
                        if (s.target, s.center) == (301, 399) {
                            // The Earth is stored inside the Moon's data.
                            all.push((399, 3, s.start, s.end()));
                        }
                    }
                }
                Kernel::Centers => {}
            }
        }
        all.sort_by_key(|l| l.0);
        Links {
            all,
            known: BTreeMap::new(),
        }
    }

    /// When `id` can be computed relative to the Solar System barycentre, by
    /// at most `depth` links.
    fn span(&mut self, id: i32, depth: usize) -> Option<Span> {
        if id == 0 {
            return Some((f64::NEG_INFINITY, f64::INFINITY));
        }
        if let Some(&s) = self.known.get(&id) {
            return s;
        }
        if depth == 0 {
            return None;
        }
        self.known.insert(id, None);
        let mut out = centers::barycenter(id).and_then(|c| self.span(c, depth - 1));
        let mut k = self.all.partition_point(|l| l.0 < id);
        while let Some(&(target, center, start, end)) = self.all.get(k) {
            if target != id {
                break;
            }
            k += 1;
            let Some((a, b)) = self.span(center, depth - 1) else {
                continue;
            };
            let (a, b) = (a.max(start), b.min(end));
            if a <= b {
                out = Some(out.map_or((a, b), |o| join(o, (a, b))));
            }
        }
        self.known.insert(id, out);
        out
    }
}

impl Engine {
    fn empty() -> Engine {
        Engine {
            kernels: Vec::new(),
            uid: next_uid(),
            delta_t: DeltaTModel::BUILT_IN,
        }
    }

    /// Sets how this engine finds ΔT, for everything that depends on the
    /// Earth's rotation: places, houses, rising and setting, eclipses.
    /// Other engines are not affected.
    ///
    /// [`Time`] itself always converts with the built-in model; use
    /// [`Time::from_ut1_jd_with`] and [`Time::ut1_jd_with`] for another.
    pub fn set_delta_t_model(&mut self, model: DeltaTModel) {
        self.delta_t = model;
    }

    /// How this engine finds ΔT.
    pub fn delta_t_model(&self) -> DeltaTModel {
        self.delta_t
    }

    /// ΔT = TT − UT1 at `t` as this engine uses it.
    pub fn delta_t(&self, t: Time) -> DeltaT {
        self.delta_t.at(t)
    }

    /// The Earth's orientation at `t`, with this engine's ΔT.
    pub(crate) fn earth_orientation(&self, t: Time) -> EarthOrientation {
        EarthOrientation::at(t, &self.delta_t)
    }

    /// Loads a data file: a compact `.aeph` file or a JPL SPK kernel
    /// (`.bsp`); which one is detected from its first bytes. Data is read
    /// from disk on demand, so even multi-gigabyte kernels such as DE441
    /// open instantly and use little memory.
    #[cfg(feature = "std")]
    pub fn load_file(path: impl AsRef<std::path::Path>) -> Result<Engine> {
        let mut e = Engine::empty();
        e.add_file(path)?;
        Ok(e)
    }

    /// Loads several data files at once (e.g. a set of per-millennium
    /// `.aeph` files, or the two parts of DE441). Where files overlap, the
    /// later one in the list wins.
    #[cfg(feature = "std")]
    pub fn load_files<P: AsRef<std::path::Path>>(
        paths: impl IntoIterator<Item = P>,
    ) -> Result<Engine> {
        let mut e = Engine::empty();
        for p in paths {
            e.add_file(p)?;
        }
        if e.kernels.is_empty() {
            return Err(Error::Io("no files given".into()));
        }
        Ok(e)
    }

    /// The built-in ephemeris (feature `embedded`): DE440 from 1850 to 2149
    /// (TDB) as a 0.4 MB `.aeph` file compiled into the library, within
    /// 0.05 mas of DE440 seen from the Earth. No file or network access is
    /// needed. Later calls are almost free: all engines share the data and
    /// what has been unpacked of it.
    ///
    /// With feature `embedded-long` instead, the built-in data span
    /// 1600–2599 (1.5 MB, as exact).
    #[cfg(any(feature = "embedded", feature = "embedded-long"))]
    pub fn load_built_in() -> Result<Engine> {
        static SHARED: std::sync::OnceLock<Arc<Aeph>> = std::sync::OnceLock::new();
        let aeph = match SHARED.get() {
            Some(a) => a.clone(),
            None => {
                let bytes: Arc<[u8]> = crate::aeph::EMBEDDED.into();
                let a = Arc::new(Aeph::parse(Box::new(bytes))?);
                // Another thread may have been faster: use its copy.
                SHARED.get_or_init(|| a).clone()
            }
        };
        let mut e = Engine::empty();
        e.kernels.push(Kernel::Aeph(aeph));
        e.uid = next_uid();
        Ok(e)
    }

    /// Loads a data file of either kind from bytes in memory (for example,
    /// fetched over the network in a browser).
    pub fn load_bytes(bytes: impl Into<Arc<[u8]>>) -> Result<Engine> {
        let mut e = Engine::empty();
        e.add_bytes(bytes)?;
        Ok(e)
    }

    /// Adds a data file of either kind; it takes precedence over those
    /// already loaded. On an error the engine stays as it was.
    #[cfg(feature = "std")]
    pub fn add_file(&mut self, path: impl AsRef<std::path::Path>) -> Result<()> {
        let storage = crate::ephemeris::spk::FileStorage::open(path.as_ref())?;
        let mut magic = [0u8; 8];
        if storage.len() >= 8 {
            storage.read_at(0, &mut magic)?;
        }
        self.kernels.push(if crate::aeph::is_aeph(&magic) {
            Kernel::Aeph(Arc::new(Aeph::parse(Box::new(storage))?))
        } else {
            Kernel::Spk(Spk::parse(Box::new(storage))?)
        });
        self.uid = next_uid();
        Ok(())
    }

    /// Adds a data file of either kind from bytes; it takes precedence over
    /// those already loaded. On an error the engine stays as it was.
    pub fn add_bytes(&mut self, bytes: impl Into<Arc<[u8]>>) -> Result<()> {
        let storage: Arc<[u8]> = bytes.into();
        let aeph = crate::aeph::is_aeph(&storage);
        let b: Box<dyn Storage> = Box::new(storage);
        self.kernels.push(if aeph {
            Kernel::Aeph(Arc::new(Aeph::parse(b)?))
        } else {
            Kernel::Spk(Spk::parse(b)?)
        });
        self.uid = next_uid();
        Ok(())
    }

    /// Lists every segment of every loaded kernel.
    pub fn segments(&self) -> Vec<SegmentInfo> {
        let mut out = Vec::new();
        for k in &self.kernels {
            match k {
                Kernel::Spk(k) => {
                    for s in &k.segments {
                        out.push(SegmentInfo {
                            target: s.target,
                            center: s.center,
                            frame: s.frame,
                            data_type: s.data_type,
                            start_tdb_seconds: s.start,
                            end_tdb_seconds: s.end,
                            supported: true,
                        });
                    }
                    for s in &k.unsupported {
                        out.push(SegmentInfo {
                            target: s.target,
                            center: s.center,
                            frame: s.frame,
                            data_type: s.data_type,
                            start_tdb_seconds: s.start,
                            end_tdb_seconds: s.end,
                            supported: false,
                        });
                    }
                }
                Kernel::Aeph(n) => {
                    for s in n
                        .streams
                        .iter()
                        .filter(|s| s.role == crate::aeph::ROLE_MAIN)
                    {
                        out.push(SegmentInfo {
                            target: s.target,
                            center: s.center,
                            frame: 1,
                            data_type: -1,
                            start_tdb_seconds: s.start,
                            end_tdb_seconds: s.end(),
                            supported: true,
                        });
                    }
                }
                Kernel::Centers => {}
            }
        }
        out
    }

    /// The span over which `body` can be computed relative to the Solar
    /// System barycenter: where the files have the body itself or, for a
    /// planet, the barycentre of its system, and also everything it is given
    /// relative to (an asteroid needs the Sun). Returns `None` if there is no
    /// such time. (For bodies stored in pieces, such as DE441, this is the
    /// overall span.) Light takes time: seen from the Earth, a body needs
    /// data from minutes (Sun) to hours (Pluto) earlier.
    pub fn coverage(&self, body: Body) -> Option<TimeSpan> {
        let mut links = Links::new(&self.kernels);
        let (cands, n) = body.naif_candidates();
        let span = cands[..n]
            .iter()
            .filter_map(|&id| links.span(id, MAX_CHAIN))
            .reduce(join)?;
        Some(TimeSpan {
            start: Time::from_tdb_seconds(span.0).ok()?,
            end: Time::from_tdb_seconds(span.1).ok()?,
        })
    }

    /// Unpacks the data for the Sun, the Moon and the planets from `start`
    /// to `end` ahead of time, so that the first query there is as fast as
    /// all others. Without it the first query unpacks what it needs, which
    /// takes some milliseconds. It takes about half a second for a century,
    /// and can run in a thread of its own while others use the engine:
    ///
    /// ```
    /// # #[cfg(feature = "embedded")] {
    /// use astroeph::{Engine, Time};
    /// use std::sync::Arc;
    ///
    /// let eph = Arc::new(Engine::load_built_in()?);
    /// let (start, end) = (
    ///     Time::from_utc(2020, 1, 1, 0, 0, 0.0)?,
    ///     Time::from_utc(2030, 1, 1, 0, 0, 0.0)?,
    /// );
    /// let background = eph.clone();
    /// let work = std::thread::spawn(move || background.prepare(start, end));
    /// // ... use `eph` ...
    /// # work.join().unwrap()?;
    /// # }
    /// # Ok::<(), astroeph::Error>(())
    /// ```
    ///
    /// What is unpacked stays in memory, up to about 1,000 years for all
    /// engines together; queries at many other times can push it out again.
    /// All engines with the built-in data share it; one with a data file
    /// keeps its own. A span over 500 years is an error, and so is a time
    /// without data. Asteroids are not included. SPK kernels need no
    /// unpacking; for them only the nutation of the Earth's axis is
    /// prepared.
    pub fn prepare(&self, start: Time, end: Time) -> Result<()> {
        const MOST_SECONDS: f64 = 500.0 * 366.0 * 86_400.0;
        let (a, b) = (start.tdb_seconds(), end.tdb_seconds());
        if !(a <= b && b - a <= MOST_SECONDS) {
            return Err(Error::OutOfRange(
                "prepare: need start <= end, at most 500 years apart",
            ));
        }
        for body in [Body::Sun, Body::Earth] {
            self.resolve(body, a)?;
            self.resolve(body, b)?;
        }
        // Light from Pluto is up to 7 hours old, and speeds look an hour
        // ahead.
        let (from, to) = (a - 43_200.0, b + 3_600.0);
        let mut work = Vec::new();
        let mut total = 0;
        for (n, k) in self.kernels.iter().enumerate() {
            let Kernel::Aeph(file) = k else { continue };
            // Only what queries will take from this file, not a later one.
            let later = &self.kernels[n + 1..];
            let wanted = |id, et| later.iter().all(|k| k.center_of(id, et).is_none());
            let (pages, bytes) = file.planet_pages(from, to, wanted);
            total += bytes;
            work.extend(pages.into_iter().map(|p| (file, p)));
        }
        if total > crate::aeph::CACHE_BYTES / 2 {
            return Err(Error::OutOfRange("prepare: too much data in this span"));
        }
        for (file, (stream, page)) in work {
            file.page(stream, page)?;
        }
        crate::reference::nutation_cache::prepare(start.tt_centuries(), end.tt_centuries());
        Ok(())
    }

    fn find(&self, id: i32, et: f64) -> Option<(&Kernel, i32)> {
        self.kernels
            .iter()
            .rev()
            .find_map(|k| k.center_of(id, et).map(|c| (k, c)))
            .or_else(|| {
                let c = CENTERS.center_of(id, et)?;
                self.find(c, et).map(|_| (&CENTERS, c))
            })
    }

    pub(crate) fn resolve(&self, body: Body, et: f64) -> Result<i32> {
        let (cands, n) = body.naif_candidates();
        if n == 0 {
            return Err(Error::OutOfRange(
                "nodes, Lilith and hypothetical planets are points, not objects: use position",
            ));
        }
        // The two IDs of an asteroid mean the same thing: the file loaded
        // last decides, whichever of them it uses.
        if n == 2 && cands[0] > 2_000_000 {
            let last = self.kernels.iter().rev().find_map(|k| {
                let has = |id: &&i32| k.center_of(**id, et).is_some();
                cands.iter().find(has).copied()
            });
            return last.ok_or_else(|| self.no_data(&cands, et));
        }
        for &id in &cands[..n] {
            if id == 0 || self.find(id, et).is_some() {
                return Ok(id);
            }
        }
        Err(self.no_data(&cands[..n], et))
    }

    /// The error for a body with these IDs that no file covers at `et`: that
    /// its data cannot be read, if that is all there is.
    #[cold]
    fn no_data(&self, ids: &[i32], et: f64) -> Error {
        let mut unread: Option<&Unsupported> = None;
        for k in &self.kernels {
            let Kernel::Spk(k) = k else { continue };
            if k.segments.iter().any(|s| ids.contains(&s.target)) {
                unread = None;
                break;
            }
            let covers = |s: &&Unsupported| ids.contains(&s.target) && s.start <= et && et <= s.end;
            unread = unread.or(k.unsupported.iter().find(covers));
        }
        match unread {
            Some(s) if s.frame != 1 => {
                Error::InvalidKernel("the body's data are not on J2000/ICRF axes")
            }
            Some(s) => Error::UnsupportedSegmentType(s.data_type),
            None => Error::NoCoverage {
                naif_id: ids[0],
                tdb_seconds: et,
            },
        }
    }

    /// As [`Engine::resolve`], but for Mars to Pluto the barycentre of the
    /// planet and its moons, if the files have it: what moves smoothly
    /// around the Sun and attracts other bodies as a whole.
    pub(crate) fn resolve_system(&self, body: Body, et: f64) -> Result<i32> {
        match body.naif_candidates() {
            ([_, id @ 4..=9], 2) if self.find(id, et).is_some() => Ok(id),
            _ => self.resolve(body, et),
        }
    }

    fn path(&self, id: i32, et: f64) -> Result<Path<'_>> {
        let mut p = Path {
            ids: [0; MAX_CHAIN + 1],
            kern: [None; MAX_CHAIN],
            len: 1,
        };
        p.ids[0] = id;
        let mut cur = id;
        while cur != 0 {
            let Some((k, center)) = self.find(cur, et) else {
                break;
            };
            if p.len > MAX_CHAIN {
                return Err(Error::InvalidKernel("segment chain too long or cyclic"));
            }
            p.kern[p.len - 1] = Some(k);
            cur = center;
            p.ids[p.len] = cur;
            p.len += 1;
        }
        Ok(p)
    }

    /// Sum of the first `n` links of `p`: the state of `p.ids[0]` relative
    /// to `p.ids[n]`. Links are added in order, as a full walk would.
    fn chain_state(p: &Path, n: usize, et: f64, velocity: bool) -> Result<State> {
        let mut acc = State::default();
        for k in 0..n {
            let kern = p.kern[k].ok_or(Error::InvalidKernel("broken segment chain"))?;
            acc = acc.add(&kern.eval(p.ids[k], et, velocity)?);
        }
        Ok(acc)
    }

    /// Geometric state of NAIF body `target` relative to NAIF body `center`
    /// at `et` (TDB seconds past J2000). km, km/s, ICRF axes.
    pub fn state_by_id(&self, target: i32, center: i32, et: f64) -> Result<State> {
        self.state_naif_with(target, center, et, true)
    }

    fn state_naif_with(&self, target: i32, center: i32, et: f64, velocity: bool) -> Result<State> {
        if !et.is_finite() {
            return Err(Error::NotFinite);
        }
        self.state_naif_computed(target, center, et, velocity)
    }

    /// [`Engine::state_naif_with`] through the per-thread [`MEMO`], for
    /// states that many queries at one moment share (the observer, the
    /// light deflectors). Same values as without it.
    pub(super) fn shared_state(
        &self,
        target: i32,
        center: i32,
        et: f64,
        velocity: bool,
    ) -> Result<State> {
        if !et.is_finite() {
            return Err(Error::NotFinite);
        }
        let key = (self.uid, target, center, et.to_bits(), velocity);
        let hit = MEMO.with(|m| m.borrow().entries.iter().find(|e| e.0 == key).map(|e| e.1));
        if let Some(s) = hit {
            return Ok(s);
        }
        let s = self.state_naif_computed(target, center, et, velocity)?;
        MEMO.with(|m| {
            let mut m = m.borrow_mut();
            let k = m.next;
            m.entries[k] = (key, s);
            m.next = (k + 1) % MEMO_SIZE;
        });
        Ok(s)
    }

    fn state_naif_computed(
        &self,
        target: i32,
        center: i32,
        et: f64,
        velocity: bool,
    ) -> Result<State> {
        let s = self.state_unchecked(target, center, et, velocity)?;
        // One value that is not finite makes the sum so.
        let sum: f64 = s.position.iter().chain(&s.velocity).sum();
        if !sum.is_finite() {
            return Err(Error::InvalidKernel("coefficients that are not numbers"));
        }
        Ok(s)
    }

    fn state_unchecked(&self, target: i32, center: i32, et: f64, velocity: bool) -> Result<State> {
        if center == 0 {
            return self.barycentric(target, et, velocity);
        }
        let a = self.path(target, et)?;
        let b = self.path(center, et)?;
        // Lowest common ancestor: the first node of a's path that is in b's.
        for i in 0..a.len {
            if let Some(j) = b.ids[..b.len].iter().position(|&x| x == a.ids[i]) {
                // Only the links above the common node are evaluated.
                let sa = Self::chain_state(&a, i, et, velocity)?;
                let sb = Self::chain_state(&b, j, et, velocity)?;
                return Ok(sa.sub(&sb));
            }
        }
        // No common node: whichever path stopped short is missing data.
        let missing = if a.ids[a.len - 1] != 0 {
            a.ids[a.len - 1]
        } else {
            b.ids[b.len - 1]
        };
        Err(self.no_data(&[missing], et))
    }

    /// State of NAIF body `id` relative to the solar-system barycentre: the
    /// links of its chain added in the same order as [`Engine::chain_state`]
    /// (so the same value), each looked up once.
    fn barycentric(&self, id: i32, et: f64, velocity: bool) -> Result<State> {
        let mut acc = State::default();
        let mut cur = id;
        let mut links = 0;
        while cur != 0 {
            let found = self
                .kernels
                .iter()
                .rev()
                .find_map(|k| k.eval_with_center(cur, et, velocity))
                .or_else(|| CENTERS.eval_with_center(cur, et, velocity));
            let Some(found) = found else {
                return Err(self.no_data(&[cur], et));
            };
            let (s, c) = found?;
            links += 1;
            if links > MAX_CHAIN {
                return Err(Error::InvalidKernel("segment chain too long or cyclic"));
            }
            acc = acc.add(&s);
            cur = c;
        }
        Ok(acc.sub(&State::default()))
    }

    /// Geometric state of `target` relative to `center` at time `t`:
    /// both bodies at the same instant, no light-time. km, km/s, ICRF axes.
    pub fn state(&self, target: Body, center: Body, t: Time) -> Result<State> {
        let et = t.tdb_seconds();
        if !et.is_finite() {
            return Err(Error::NotFinite);
        }
        let ti = self.resolve(target, et)?;
        let ci = self.resolve(center, et)?;
        self.state_by_id(ti, ci, et)
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::Correction;

    use crate::ephemeris::spk::writer;

    fn assert_send_sync<T: Send + Sync>() {}

    #[test]
    fn engine_is_send_sync() {
        assert_send_sync::<Engine>();
    }

    /// A synthetic kernel: EMB (3) moves linearly wrt SSB (0); Earth (399)
    /// and Moon (301) are constant offsets from EMB; Sun (10) fixed.
    fn kernel() -> Vec<u8> {
        let rec = |mid: f64, r: f64, x: [f64; 2], y: [f64; 2], z: [f64; 2]| {
            vec![mid, r, x[0], x[1], y[0], y[1], z[0], z[1]]
        };
        writer::build(&[
            (
                3,
                0,
                -100.0,
                100.0,
                200.0,
                vec![rec(0.0, 100.0, [1.0e8, 3000.0], [0.0, 0.0], [0.0, 0.0])],
            ),
            (
                399,
                3,
                -100.0,
                100.0,
                200.0,
                vec![rec(0.0, 100.0, [-4000.0, 0.0], [0.0, 0.0], [0.0, 0.0])],
            ),
            (
                301,
                3,
                -100.0,
                100.0,
                200.0,
                vec![rec(0.0, 100.0, [380_000.0, 0.0], [1000.0, 0.0], [0.0, 0.0])],
            ),
            (
                10,
                0,
                -100.0,
                100.0,
                100.0,
                vec![
                    rec(-50.0, 50.0, [0.0, 0.0], [0.0, 0.0], [0.0, 0.0]),
                    rec(50.0, 50.0, [0.0, 0.0], [0.0, 0.0], [5.0, 0.0]),
                ],
            ),
        ])
    }

    /// Far from J2000 the time grid is coarse (61 µs at 12,000 years), so
    /// the light-time iteration can flip between two values a few 10⁻⁸ s
    /// apart for a fast-moving body; that must still be accepted.
    #[test]
    fn light_time_converges_far_from_j2000() {
        let et0 = 3.716e11;
        let rec = |mid: f64, r: f64, x: [f64; 2]| vec![mid, r, x[0], x[1], 0.0, 0.0, 0.0, 0.0];
        // A body 1e8 km away receding at 80 km/s; the Earth at the origin.
        let k = writer::build(&[
            (
                199,
                0,
                et0 - 1e6,
                et0 + 1e6,
                2e6,
                vec![rec(et0, 1e6, [1.0e8, 8.0e7])],
            ),
            (
                3,
                0,
                et0 - 1e6,
                et0 + 1e6,
                2e6,
                vec![rec(et0, 1e6, [0.0, 0.0])],
            ),
            (
                399,
                3,
                et0 - 1e6,
                et0 + 1e6,
                2e6,
                vec![rec(et0, 1e6, [0.0, 0.0])],
            ),
        ]);
        let e = Engine::load_bytes(k).unwrap();
        for i in 0..200_000 {
            let et = et0 + f64::from(i) * 1.37;
            let t = Time::from_tdb_seconds(et).unwrap();
            let s = e
                .observe(Body::Mercury, Body::Earth, t, Correction::LightTime)
                .unwrap_or_else(|err| panic!("et {et}: {err:?}"));
            let expect = 1.0e8 + 80.0 * (et - et0);
            assert!((s.position[0] - expect).abs() / expect < 1e-3);
        }
    }

    #[test]
    fn chains_and_common_ancestor() {
        let e = Engine::load_bytes(kernel()).unwrap();
        // Moon wrt Earth uses only the EMB-relative offsets.
        let s = e.state_by_id(301, 399, 10.0).unwrap();
        assert_eq!(s.position, [384_000.0, 1000.0, 0.0]);
        // Earth wrt SSB: EMB(t) + offset; EMB x = 1e8 + 3000·(t/100); v = 30 km/s.
        let s = e.state_by_id(399, 0, 50.0).unwrap();
        assert_eq!(s.position, [1.0e8 + 1500.0 - 4000.0, 0.0, 0.0]);
        assert_eq!(s.velocity, [30.0, 0.0, 0.0]);
        // Reverse direction is the exact negative.
        let a = e.state_by_id(10, 301, 10.0).unwrap();
        let b = e.state_by_id(301, 10, 10.0).unwrap();
        for k in 0..3 {
            assert_eq!(a.position[k], -b.position[k]);
        }
        // Multi-record segment picks the right record (and the end time).
        assert_eq!(e.state_by_id(10, 0, -10.0).unwrap().position[2], 0.0);
        assert_eq!(e.state_by_id(10, 0, 10.0).unwrap().position[2], 5.0);
        assert_eq!(e.state_by_id(10, 0, 100.0).unwrap().position[2], 5.0);
        // Out of range and unknown bodies are errors, not panics.
        assert!(matches!(
            e.state_by_id(10, 0, 1000.0),
            Err(Error::NoCoverage { .. })
        ));
        assert!(matches!(
            e.state_by_id(499, 0, 0.0),
            Err(Error::NoCoverage { naif_id: 499, .. })
        ));
        assert_eq!(e.state_by_id(10, 0, f64::NAN), Err(Error::NotFinite));
        // Body fallback: Mercury has no data at all here.
        assert!(e.state(Body::Mercury, Body::Sun, Time::J2000).is_err());
    }

    /// One segment with one record: `target` at rest at `x` km from `center`,
    /// from `a` to `b`.
    fn at_rest(target: i32, center: i32, a: f64, b: f64, x: f64) -> writer::Seg {
        let (mid, half) = ((a + b) / 2.0, (b - a) / 2.0);
        let record = vec![mid, half, x, 0.0, 0.0, 0.0, 0.0, 0.0];
        (target, center, a, b, b - a, vec![record])
    }

    fn seconds(e: &Engine, body: Body) -> Option<(f64, f64)> {
        let s = e.coverage(body)?;
        let round = |t: Time| (t.tdb_seconds() * 1e3).round() / 1e3;
        Some((round(s.start), round(s.end)))
    }

    #[test]
    fn coverage_is_where_a_body_can_be_computed() {
        let file = |segs: &[writer::Seg]| writer::build(segs);
        // The asteroid needs the Sun, whose data end earlier.
        let mut e = Engine::load_bytes(file(&[
            at_rest(10, 0, -1e6, 1e6, 0.0),
            at_rest(2_000_001, 10, -2e6, 3e6, 4e8),
            at_rest(5, 0, -1e6, 1e6, 7e8),
            at_rest(2_000_004, 77, -1e6, 1e6, 4e8),
        ]))
        .unwrap();
        assert_eq!(seconds(&e, Body::Ceres), Some((-1e6, 1e6)));
        // Without the body it is given relative to: never.
        assert_eq!(seconds(&e, Body::Vesta), None);
        // The centre of Jupiter is computed from the barycentre.
        assert_eq!(seconds(&e, Body::Naif(599)), Some((-1e6, 1e6)));
        // A file with the centre for a few days takes nothing away.
        e.add_bytes(file(&[at_rest(599, 5, -1e5, 1e5, 100.0)]))
            .unwrap();
        for body in [Body::Jupiter, Body::Naif(599), Body::Naif(5)] {
            assert_eq!(seconds(&e, body), Some((-1e6, 1e6)), "{body:?}");
        }
        // Bodies given relative to each other are nowhere.
        let circle = file(&[
            at_rest(4, 499, -1e6, 1e6, 1.0),
            at_rest(499, 4, -1e6, 1e6, 1.0),
        ]);
        let e = Engine::load_bytes(circle).unwrap();
        assert_eq!(seconds(&e, Body::Mars), None);
        // The files of this library: at both ends there is a position.
        let path = concat!(env!("CARGO_MANIFEST_DIR"), "/data/de440_1850-2149ce.aeph");
        let e = Engine::load_bytes(std::fs::read(path).unwrap()).unwrap();
        for body in [
            Body::Earth,
            Body::Moon,
            Body::Jupiter,
            Body::Pluto,
            Body::Ceres,
        ] {
            let s = e.coverage(body).unwrap();
            for t in [s.start, s.end] {
                assert!(
                    e.state(body, Body::SolarSystemBarycenter, t).is_ok(),
                    "{body:?}"
                );
            }
        }
    }

    #[test]
    fn the_last_file_wins_whichever_id_an_asteroid_has() {
        let file = |id, x| {
            writer::build(&[
                at_rest(10, 0, -1e6, 1e6, 0.0),
                at_rest(id, 10, -1e6, 1e6, x),
            ])
        };
        for (first, second) in [(20_000_001, 2_000_001), (2_000_001, 20_000_001)] {
            let mut e = Engine::load_bytes(file(first, 1e8)).unwrap();
            e.add_bytes(file(second, 2e8)).unwrap();
            for body in [Body::Ceres, Body::Naif(first), Body::Naif(second)] {
                let s = e.state(body, Body::Sun, Time::J2000).unwrap();
                assert_eq!(s.position[0], 2e8, "{body:?} {first} {second}");
            }
        }
    }

    /// Writes `value` into the summary of the first segment: word 0 to 5 is
    /// target, centre, frame, type, first and last address.
    fn with_summary(mut file: Vec<u8>, word: usize, value: i32) -> Vec<u8> {
        let at = 1024 + 24 + 16 + 4 * word;
        file[at..at + 4].copy_from_slice(&value.to_le_bytes());
        file
    }

    #[test]
    fn unreadable_segments_say_so() {
        let segs = [
            at_rest(4, 0, -1e6, 1e6, 2e8),
            at_rest(10, 0, -1e6, 1e6, 0.0),
        ];
        let query = |e: &Engine, et: f64| {
            let t = Time::from_tdb_seconds(et).unwrap();
            e.state(Body::Mars, Body::Sun, t).unwrap_err()
        };
        let e = Engine::load_bytes(with_summary(writer::build(&segs), 3, 13)).unwrap();
        assert_eq!(query(&e, 0.0), Error::UnsupportedSegmentType(13));
        assert_eq!(e.state_by_id(4, 0, 0.0), Err(query(&e, 0.0)));
        // Outside the segment, and for other bodies, there is just no data.
        assert!(matches!(
            query(&e, 2e6),
            Error::NoCoverage { naif_id: 499, .. }
        ));
        assert!(matches!(
            e.state_by_id(5, 0, 0.0),
            Err(Error::NoCoverage { .. })
        ));
        let info = &e.segments()[1];
        assert_eq!((info.frame, info.data_type, info.supported), (1, 13, false));
        // On other axes.
        let e = Engine::load_bytes(with_summary(writer::build(&segs), 2, 17)).unwrap();
        assert!(matches!(query(&e, 0.0), Error::InvalidKernel(_)));
        let info = &e.segments()[1];
        assert_eq!((info.frame, info.data_type, info.supported), (17, 2, false));
    }

    #[test]
    fn coefficients_that_are_not_numbers_are_errors() {
        for bad in [f64::NAN, f64::INFINITY] {
            let e = Engine::load_bytes(writer::build(&[at_rest(10, 0, -1e6, 1e6, bad)])).unwrap();
            assert!(matches!(
                e.state_by_id(10, 0, 5.0),
                Err(Error::InvalidKernel(_))
            ));
        }
    }

    /// The Sun's place when its gravity bent the light: missing data there
    /// means no deflection, damaged data an error.
    #[test]
    fn damaged_data_of_a_deflecting_body_are_an_error() {
        let engine = |sun: writer::Seg| {
            Engine::load_bytes(writer::build(&[
                at_rest(399, 0, -2e4, 2e4, 1.5e8),
                at_rest(4, 0, -2e4, 2e4, 1.51e8),
                sun,
            ]))
            .unwrap()
        };
        let look = |e: &Engine| {
            // Light passed the Sun 500 s before.
            let t = Time::from_tdb_seconds(100.0).unwrap();
            e.observe(Body::Mars, Body::Earth, t, Correction::Apparent)
        };
        assert!(look(&engine(at_rest(10, 0, 0.0, 2e4, 0.0))).is_ok());
        let record = |mid: f64, x: f64| vec![mid, 1e4, x, 0.0, 0.0, 0.0, 0.0, 0.0];
        let records = vec![record(-1e4, f64::NAN), record(1e4, 0.0)];
        let e = engine((10, 0, -2e4, 2e4, 2e4, records));
        assert!(e.state_by_id(10, 0, 100.0).is_ok());
        assert!(matches!(look(&e), Err(Error::InvalidKernel(_))));
    }

    /// Several files give the same as the one that has the time, also at the
    /// very ends of their spans.
    #[test]
    fn files_of_other_years_change_nothing() {
        let dir = concat!(env!("CARGO_MANIFEST_DIR"), "/data/");
        let long = std::fs::read(format!("{dir}de440_1600-2599ce.aeph")).unwrap();
        let short = std::fs::read(format!("{dir}de440_1850-2149ce.aeph")).unwrap();
        let one = Engine::load_bytes(short.clone()).unwrap();
        let other = Engine::load_bytes(long.clone()).unwrap();
        let mut both = Engine::load_bytes(long).unwrap();
        both.add_bytes(short).unwrap();
        for body in [Body::Sun, Body::Moon, Body::Earth, Body::Jupiter] {
            let s = one.coverage(body).unwrap();
            let (a, b) = (s.start.tdb_seconds(), s.end.tdb_seconds());
            let id = one.resolve(body, 0.0).unwrap();
            let id = if id == 599 { 5 } else { id };
            for et in [a + 1.0, 0.0, b - 1.0] {
                assert_eq!(both.state_by_id(id, 0, et), one.state_by_id(id, 0, et));
            }
            for et in [a - 1e8, b + 1e8] {
                assert_eq!(both.state_by_id(id, 0, et), other.state_by_id(id, 0, et));
                assert!(one.state_by_id(id, 0, et).is_err());
            }
        }
        // The first and the last moment of a file belong to it.
        let Kernel::Aeph(file) = &one.kernels[0] else {
            unreachable!()
        };
        let main = |s: &&crate::aeph::StreamInfo| s.role == crate::aeph::ROLE_MAIN;
        for s in file.streams.iter().filter(main) {
            for et in [s.start, s.end()] {
                assert!(one.kernels[0].center_of(s.target, et).is_some());
                assert!(
                    one.kernels[0]
                        .eval_with_center(s.target, et, false)
                        .is_some()
                );
            }
        }
    }

    #[test]
    fn prepared_data_are_not_unpacked_again() {
        let path = concat!(env!("CARGO_MANIFEST_DIR"), "/data/de440_1850-2149ce.aeph");
        let bytes: Arc<[u8]> = std::fs::read(path).unwrap().into();
        let e = Engine::load_bytes(bytes.clone()).unwrap();
        let plain = Engine::load_bytes(bytes).unwrap();
        let unpacked = |e: &Engine| match &e.kernels[0] {
            Kernel::Aeph(f) => f.unpacked(),
            _ => unreachable!(),
        };
        let day = |d: f64| Time::from_tdb_seconds(d * 86_400.0).unwrap();
        assert_eq!(unpacked(&e), 0);
        std::thread::scope(|s| {
            s.spawn(|| e.prepare(day(0.0), day(1_000.0)).unwrap());
            e.state(Body::Moon, Body::Earth, day(500.0)).unwrap();
        });
        let before = unpacked(&e);
        assert!(before > 0);
        for d in 0..=100 {
            let t = day(f64::from(d) * 10.0);
            for b in [
                Body::Sun,
                Body::Moon,
                Body::Mercury,
                Body::Jupiter,
                Body::Pluto,
            ] {
                assert_eq!(
                    e.observe(b, Body::Earth, t, Correction::Apparent),
                    plain.observe(b, Body::Earth, t, Correction::Apparent),
                );
            }
        }
        assert_eq!(unpacked(&e), before);
        // Refused: the wrong way round, too long, and without data.
        let wrong = [(1.0, 0.0), (-1e5, 1e5), (1e5, 1e5), (54_000.0, 55_000.0)];
        for (a, b) in wrong {
            assert!(e.prepare(day(a), day(b)).is_err(), "{a} {b}");
        }
    }

    #[test]
    fn rejects_damaged_files() {
        let good = kernel();
        // Truncations, bad magic and random corruption must never panic.
        for cut in [0, 10, 1023, 1024, 2047, 2048, good.len() - 8] {
            let _ = Engine::load_bytes(good[..cut].to_vec());
        }
        let mut bad = good.clone();
        bad[0] = b'X';
        assert!(Engine::load_bytes(bad).is_err());
        let mut seed = 0x1234_5678_u64;
        for _ in 0..2000 {
            let mut f = good.clone();
            for _ in 0..8 {
                seed ^= seed << 13;
                seed ^= seed >> 7;
                seed ^= seed << 17;
                let i = (seed as usize) % f.len();
                f[i] = (seed >> 32) as u8;
            }
            if let Ok(e) = Engine::load_bytes(f) {
                for et in [-100.0, 0.0, 33.3, 100.0] {
                    for (a, b) in [(301, 399), (10, 0), (399, 10)] {
                        let _ = e.state_by_id(a, b, et);
                    }
                }
            }
        }
    }
}
