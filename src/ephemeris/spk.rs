//! Pure-Rust reader for NASA/NAIF SPK kernels (the `.bsp` files of the JPL
//! Development Ephemerides).
//!
//! Implemented from the public NAIF documentation only:
//! * *DAF Required Reading* (Double precision Array File layout: file record,
//!   summary records, word addressing), NAIF/JPL.
//! * *SPK Required Reading*, segment types 2 (Chebyshev, position only) and 3
//!   (Chebyshev, position and velocity), and types 1 and 21 (modified
//!   difference arrays, the format of JPL small-body files from Horizons
//!   and the SBDB), NAIF/JPL.
//!
//! Layout summary:
//! * The file is a sequence of 1024-byte records, numbered from 1.
//! * Record 1 (file record): `LOCIDW` (8 chars, `"DAF/SPK "`), `ND` and `NI`
//!   (i32; SPK uses ND = 2, NI = 6), internal name (60 chars), `FWARD`,
//!   `BWARD`, `FREE` (i32), `LOCFMT` (8 chars: `"LTL-IEEE"` or `"BIG-IEEE"`).
//! * Summary records form a linked list starting at record `FWARD`. Each
//!   begins with three doubles: next record, previous record, number of
//!   summaries. Each SPK summary is 5 doubles: start and end time (TDB
//!   seconds past J2000), then six i32: target, center, frame, type, first and
//!   last address (in 8-byte words, counted from 1).
//! * Types 2/3 data: `N` records of `RSIZE` doubles each (`MID`, `RADIUS`,
//!   then coefficients), followed by four doubles `INIT`, `INTLEN`, `RSIZE`,
//!   `N`.
//! * Types 1/21 data: `N` records of `4·D + 11` doubles (`D` = 15 for type
//!   1, given in the segment for type 21), then the `N` record end epochs,
//!   then `⌊(N−1)/100⌋` directory epochs, then (type 21 only) `D`, then `N`.
//!   A record is the variable-order Adams difference line of the JPL
//!   integrator ("modified difference array", F. T. Krogh, *JPL Technical
//!   Memorandum* 33-479 (1971) and DE118 documentation): `TL` (end epoch),
//!   step-size vector `G(D)`, reference position and velocity interleaved
//!   per axis, difference table `DT(D, 3)` (column-major), `KQMAX1`,
//!   `KQ(3)`. It is evaluated by integrating the difference line from `TL`
//!   to the requested time (two integrations: position, one: velocity).
//!
//! Every length and offset read from the file is bounds-checked; damaged or
//! hostile files produce [`Error::InvalidKernel`], never a panic.

use std::sync::Arc;

use crate::cheb::{clenshaw3, clenshaw3_value};
use crate::ephemeris::state::State;
use crate::{Error, Result};

const RECORD_BYTES: u64 = 1024;
/// Maximum doubles in one type 2/3 record that we accept (JPL DE files use
/// at most ~80). Keeps the evaluation buffer on the stack.
pub(crate) const MAX_RECORD_DOUBLES: usize = 512;

/// Random-access byte source behind a kernel.
pub(crate) trait Storage: Send + Sync {
    fn len(&self) -> u64;
    /// Fills `buf` from `offset`; the caller has already bounds-checked.
    fn read_at(&self, offset: u64, buf: &mut [u8]) -> Result<()>;
}

impl Storage for &'static [u8] {
    fn len(&self) -> u64 {
        <[u8]>::len(self) as u64
    }
    fn read_at(&self, offset: u64, buf: &mut [u8]) -> Result<()> {
        read_slice(self, offset, buf)
    }
}

impl Storage for Arc<[u8]> {
    fn len(&self) -> u64 {
        <[u8]>::len(self) as u64
    }
    fn read_at(&self, offset: u64, buf: &mut [u8]) -> Result<()> {
        read_slice(self, offset, buf)
    }
}

fn read_slice(bytes: &[u8], offset: u64, buf: &mut [u8]) -> Result<()> {
    let start = usize::try_from(offset).map_err(|_| Error::InvalidKernel("offset too large"))?;
    let end = start
        .checked_add(buf.len())
        .ok_or(Error::InvalidKernel("offset overflow"))?;
    let src = bytes
        .get(start..end)
        .ok_or(Error::InvalidKernel("read past end of file"))?;
    buf.copy_from_slice(src);
    Ok(())
}

#[cfg(feature = "std")]
pub(crate) struct FileStorage {
    #[cfg(any(unix, windows))]
    file: std::fs::File,
    #[cfg(not(any(unix, windows)))]
    file: std::sync::Mutex<std::fs::File>,
    len: u64,
}

#[cfg(feature = "std")]
impl FileStorage {
    pub(crate) fn open(path: &std::path::Path) -> Result<Self> {
        let file = std::fs::File::open(path).map_err(|e| Error::Io(e.to_string()))?;
        let len = file.metadata().map_err(|e| Error::Io(e.to_string()))?.len();
        #[cfg(not(any(unix, windows)))]
        let file = std::sync::Mutex::new(file);
        Ok(FileStorage { file, len })
    }
}

#[cfg(feature = "std")]
impl Storage for FileStorage {
    fn len(&self) -> u64 {
        self.len
    }
    fn read_at(&self, offset: u64, buf: &mut [u8]) -> Result<()> {
        // Positioned reads: no shared cursor, so no lock is needed.
        #[cfg(unix)]
        {
            use std::os::unix::fs::FileExt;
            self.file
                .read_exact_at(buf, offset)
                .map_err(|e| Error::Io(e.to_string()))
        }
        #[cfg(windows)]
        {
            use std::os::windows::fs::FileExt;
            let mut done = 0;
            while done < buf.len() {
                let n = self
                    .file
                    .seek_read(&mut buf[done..], offset + done as u64)
                    .map_err(|e| Error::Io(e.to_string()))?;
                if n == 0 {
                    return Err(Error::InvalidKernel("read past end of file"));
                }
                done += n;
            }
            Ok(())
        }
        #[cfg(not(any(unix, windows)))]
        {
            use std::io::{Read, Seek, SeekFrom};
            let mut f = self
                .file
                .lock()
                .map_err(|_| Error::Io("file lock poisoned".into()))?;
            f.seek(SeekFrom::Start(offset))
                .map_err(|e| Error::Io(e.to_string()))?;
            f.read_exact(buf).map_err(|e| Error::Io(e.to_string()))
        }
    }
}

/// One segment, with its directory values already validated.
#[derive(Debug, Clone)]
pub(crate) struct Segment {
    pub target: i32,
    pub center: i32,
    pub frame: i32,
    pub data_type: i32,
    pub start: f64,
    pub end: f64,
    /// Byte offset of the first record.
    data_offset: u64,
    init: f64,
    intlen: f64,
    rsize: usize,
    n: u64,
    /// Types 1/21: byte offset of the record end-epoch list, and the
    /// difference-line size `D`.
    epochs_offset: u64,
    maxdim: usize,
}

/// A segment this crate cannot read: of another type, or on other axes
/// than J2000/ICRF.
#[derive(Debug, Clone, Copy)]
pub(crate) struct Unsupported {
    pub target: i32,
    pub center: i32,
    pub frame: i32,
    pub data_type: i32,
    pub start: f64,
    pub end: f64,
}

/// A parsed SPK kernel.
pub(crate) struct Spk {
    storage: Box<dyn Storage>,
    little_endian: bool,
    pub segments: Vec<Segment>,
    pub unsupported: Vec<Unsupported>,
}

fn read_i32(b: &[u8], le: bool) -> i32 {
    let a = [b[0], b[1], b[2], b[3]];
    if le {
        i32::from_le_bytes(a)
    } else {
        i32::from_be_bytes(a)
    }
}

fn read_f64(b: &[u8], le: bool) -> f64 {
    let a = [b[0], b[1], b[2], b[3], b[4], b[5], b[6], b[7]];
    if le {
        f64::from_le_bytes(a)
    } else {
        f64::from_be_bytes(a)
    }
}

/// Converts a DAF double that should hold a small non-negative integer.
fn as_count(x: f64, what: &'static str) -> Result<u64> {
    if !(x.is_finite() && x >= 0.0 && x.fract() == 0.0 && x < 9.0e15) {
        return Err(Error::InvalidKernel(what));
    }
    Ok(x as u64)
}

impl Spk {
    pub(crate) fn parse(storage: Box<dyn Storage>) -> Result<Spk> {
        let file_len = storage.len();
        if file_len < RECORD_BYTES {
            return Err(Error::InvalidKernel("file shorter than one record"));
        }
        let mut rec = [0u8; RECORD_BYTES as usize];
        storage.read_at(0, &mut rec)?;
        if &rec[0..7] != b"DAF/SPK" {
            return Err(Error::InvalidKernel("not a DAF/SPK file"));
        }
        let little_endian = match &rec[88..96] {
            b"LTL-IEEE" => true,
            b"BIG-IEEE" => false,
            // Very old files lack LOCFMT: infer from ND, which must be 2.
            _ => read_i32(&rec[8..12], true) == 2,
        };
        let nd = read_i32(&rec[8..12], little_endian);
        let ni = read_i32(&rec[12..16], little_endian);
        if nd != 2 || ni != 6 {
            return Err(Error::InvalidKernel("SPK requires ND = 2, NI = 6"));
        }
        let fward = read_i32(&rec[76..80], little_endian);
        let n_records = file_len / RECORD_BYTES;

        let mut spk = Spk {
            storage,
            little_endian,
            segments: Vec::new(),
            unsupported: Vec::new(),
        };

        // Walk the summary-record list; bound the walk by the record count
        // so a cyclic list in a damaged file cannot loop forever.
        let mut next = i64::from(fward);
        let mut visited = 0u64;
        while next != 0 {
            visited += 1;
            if next < 1 || next as u64 > n_records || visited > n_records {
                return Err(Error::InvalidKernel("bad summary record pointer"));
            }
            spk.storage
                .read_at((next as u64 - 1) * RECORD_BYTES, &mut rec)?;
            let le = little_endian;
            let nxt = read_f64(&rec[0..8], le);
            let nsum = as_count(read_f64(&rec[16..24], le), "bad summary count")?;
            // 3 control doubles + nsum × 5 doubles must fit in the record.
            if 24 + nsum * 40 > RECORD_BYTES {
                return Err(Error::InvalidKernel("summary count too large"));
            }
            for i in 0..nsum as usize {
                let s = &rec[24 + i * 40..24 + (i + 1) * 40];
                let start = read_f64(&s[0..8], le);
                let end = read_f64(&s[8..16], le);
                let ints: [i32; 6] =
                    core::array::from_fn(|k| read_i32(&s[16 + 4 * k..20 + 4 * k], le));
                let [target, center, frame, data_type, first, last] = ints;
                if !(start.is_finite() && end.is_finite() && start <= end) {
                    return Err(Error::InvalidKernel("bad segment time bounds"));
                }
                // Only known types on J2000/ICRF axes (frame 1) are read.
                match (data_type, frame) {
                    (1 | 21, 1) => {
                        let seg = spk.read_mda_directory(
                            target, center, frame, data_type, start, end, first, last,
                        )?;
                        spk.segments.push(seg);
                    }
                    (2 | 3, 1) => {
                        let seg = spk.read_directory(
                            target, center, frame, data_type, start, end, first, last,
                        )?;
                        spk.segments.push(seg);
                    }
                    _ => spk.unsupported.push(Unsupported {
                        target,
                        center,
                        frame,
                        data_type,
                        start,
                        end,
                    }),
                }
            }
            next = as_count(nxt, "bad next-record pointer")? as i64;
        }
        if spk.segments.is_empty() && spk.unsupported.is_empty() {
            return Err(Error::InvalidKernel("kernel contains no segments"));
        }
        Ok(spk)
    }

    #[allow(clippy::too_many_arguments)]
    fn read_directory(
        &self,
        target: i32,
        center: i32,
        frame: i32,
        data_type: i32,
        start: f64,
        end: f64,
        first: i32,
        last: i32,
    ) -> Result<Segment> {
        let words_in_file = self.storage.len() / 8;
        if first < 1 || last < first || last as u64 > words_in_file || last - first < 3 {
            return Err(Error::InvalidKernel("segment address out of range"));
        }
        let mut dir = [0u8; 32];
        self.storage.read_at((last as u64 - 4) * 8, &mut dir)?;
        let le = self.little_endian;
        let init = read_f64(&dir[0..8], le);
        let intlen = read_f64(&dir[8..16], le);
        let rsize = as_count(read_f64(&dir[16..24], le), "bad record size")?;
        let n = as_count(read_f64(&dir[24..32], le), "bad record count")?;
        let per_axis = if data_type == 2 { 3 } else { 6 };
        if !(init.is_finite() && intlen.is_finite() && intlen > 0.0)
            || rsize < 2 + per_axis
            || (rsize - 2) % per_axis != 0
            || rsize as usize > MAX_RECORD_DOUBLES
            || n == 0
        {
            return Err(Error::InvalidKernel("bad type 2/3 segment directory"));
        }
        // Records plus the 4-word directory must fit inside the segment.
        let needed = n
            .checked_mul(rsize)
            .and_then(|w| w.checked_add(4))
            .ok_or(Error::InvalidKernel("segment size overflow"))?;
        if needed > (last - first + 1) as u64 {
            return Err(Error::InvalidKernel(
                "segment records exceed segment bounds",
            ));
        }
        Ok(Segment {
            target,
            center,
            frame,
            data_type,
            start,
            end,
            data_offset: (first as u64 - 1) * 8,
            init,
            intlen,
            rsize: rsize as usize,
            n,
            epochs_offset: 0,
            maxdim: 0,
        })
    }

    /// Directory of a type 1 or 21 (modified difference array) segment.
    #[allow(clippy::too_many_arguments)]
    fn read_mda_directory(
        &self,
        target: i32,
        center: i32,
        frame: i32,
        data_type: i32,
        start: f64,
        end: f64,
        first: i32,
        last: i32,
    ) -> Result<Segment> {
        let words_in_file = self.storage.len() / 8;
        if first < 1 || last < first || last as u64 > words_in_file || last - first < 2 {
            return Err(Error::InvalidKernel("segment address out of range"));
        }
        let le = self.little_endian;
        let mut w = [0u8; 16];
        self.storage.read_at((last as u64 - 2) * 8, &mut w)?;
        let n = as_count(read_f64(&w[8..16], le), "bad record count")?;
        let (maxdim, trailer) = if data_type == 21 {
            (
                as_count(read_f64(&w[0..8], le), "bad difference line size")?,
                2,
            )
        } else {
            (15, 1)
        };
        // Type 21 allows D up to 25 in NAIF's toolkit; accept up to 64.
        if n == 0 || !(4..=64).contains(&maxdim) {
            return Err(Error::InvalidKernel("bad type 1/21 segment directory"));
        }
        let rsize = 4 * maxdim as usize + 11;
        let ndir = (n - 1) / 100;
        let needed = n
            .checked_mul(rsize as u64 + 1)
            .and_then(|x| x.checked_add(ndir + trailer))
            .ok_or(Error::InvalidKernel("segment size overflow"))?;
        if needed > (last - first + 1) as u64 {
            return Err(Error::InvalidKernel(
                "segment records exceed segment bounds",
            ));
        }
        let data_offset = (first as u64 - 1) * 8;
        Ok(Segment {
            target,
            center,
            frame,
            data_type,
            start,
            end,
            data_offset,
            init: 0.0,
            intlen: 0.0,
            rsize,
            n,
            epochs_offset: data_offset + n * rsize as u64 * 8,
            maxdim: maxdim as usize,
        })
    }

    fn read_word(&self, offset: u64) -> Result<f64> {
        let mut b = [0u8; 8];
        self.storage.read_at(offset, &mut b)?;
        Ok(read_f64(&b, self.little_endian))
    }

    /// Evaluate a type 1/21 segment: find the first record whose end epoch
    /// is ≥ `et`, then integrate its difference line from `TL` to `et`.
    fn evaluate_mda(&self, seg: &Segment, et: f64) -> Result<State> {
        // Binary search over the record end epochs.
        let (mut lo, mut hi) = (0u64, seg.n - 1);
        while lo < hi {
            let mid = lo + (hi - lo) / 2;
            if self.read_word(seg.epochs_offset + mid * 8)? < et {
                lo = mid + 1;
            } else {
                hi = mid;
            }
        }
        let d = seg.maxdim;
        let mut bytes = [0u8; MAX_RECORD_DOUBLES * 8];
        let bytes = &mut bytes[..seg.rsize * 8];
        self.storage
            .read_at(seg.data_offset + lo * seg.rsize as u64 * 8, bytes)?;
        let mut rec = [0.0f64; MAX_RECORD_DOUBLES];
        for (k, chunk) in bytes.chunks_exact(8).enumerate() {
            rec[k] = read_f64(chunk, self.little_endian);
        }
        let tl = rec[0];
        let g = &rec[1..1 + d];
        let refpv = &rec[1 + d..7 + d];
        let dt = &rec[7 + d..7 + 4 * d];
        let kqmax1 = rec[7 + 4 * d];
        let kq = &rec[8 + 4 * d..11 + 4 * d];
        let ok_int = |x: f64, max: usize| x.is_finite() && x >= 1.0 && x <= max as f64;
        if !tl.is_finite()
            || !ok_int(kqmax1, d + 1)
            || kqmax1 < 3.0
            || !kq.iter().all(|&k| ok_int(k, d))
            || !g
                .iter()
                .take(kqmax1 as usize - 2)
                .all(|x| x.is_finite() && *x != 0.0)
        {
            return Err(Error::InvalidKernel("bad difference-array record"));
        }
        let kqmax1 = kqmax1 as usize;
        let delta = et - tl;
        // fc, wc: 1-based in the description; w has room for kqmax1 + 2.
        let mut fc = [0.0f64; 66];
        let mut wc = [0.0f64; 66];
        let mut w = [0.0f64; 68];
        let mq2 = kqmax1 - 2;
        let mut ks = kqmax1 - 1;
        let mut tp = delta;
        fc[1] = 1.0;
        for j in 1..=mq2 {
            fc[j + 1] = tp / g[j - 1];
            wc[j] = delta / g[j - 1];
            tp = delta + g[j - 1];
        }
        for (j, wj) in w.iter_mut().enumerate().take(kqmax1 + 1).skip(1) {
            *wj = 1.0 / j as f64;
        }
        // Integrate the difference line kqmax1 − 2 times (to positions).
        let mut jx = 0usize;
        let mut ks1 = ks - 1;
        while ks >= 2 {
            jx += 1;
            for j in 1..=jx {
                w[j + ks] = fc[j + 1] * w[j + ks - 1] - wc[j] * w[j + ks];
            }
            ks = ks1;
            ks1 = ks1.saturating_sub(1);
        }
        let mut st = State::default();
        for i in 0..3 {
            let kqq = kq[i] as usize;
            let mut sum = 0.0;
            for j in (1..=kqq).rev() {
                sum += dt[i * d + j - 1] * w[j + ks];
            }
            let (p0, v0) = (refpv[2 * i], refpv[2 * i + 1]);
            st.position[i] = p0 + delta * (v0 + delta * sum);
        }
        // One step less for velocities.
        jx += 1;
        for j in 1..=jx {
            w[j + ks] = fc[j + 1] * w[j + ks - 1] - wc[j] * w[j + ks];
        }
        ks -= 1;
        for i in 0..3 {
            let kqq = kq[i] as usize;
            let mut sum = 0.0;
            for j in (1..=kqq).rev() {
                sum += dt[i * d + j - 1] * w[j + ks];
            }
            st.velocity[i] = refpv[2 * i + 1] + delta * sum;
        }
        Ok(st)
    }

    /// State of `seg.target` relative to `seg.center` at `et` (TDB seconds
    /// past J2000), in km and km/s. The caller checks `et` is in range.
    /// With `velocity` false the velocity may be left at zero (Chebyshev
    /// segments skip it); the position is the same either way.
    pub(crate) fn evaluate_with(&self, seg: &Segment, et: f64, velocity: bool) -> Result<State> {
        if seg.data_type == 1 || seg.data_type == 21 {
            return self.evaluate_mda(seg, et);
        }
        let idx = ((et - seg.init) / seg.intlen).floor();
        // Clamp: the last record also covers the segment's end time.
        let idx = if idx.is_nan() || idx < 0.0 {
            0
        } else {
            (idx as u64).min(seg.n - 1)
        };
        let mut bytes = [0u8; MAX_RECORD_DOUBLES * 8];
        let bytes = &mut bytes[..seg.rsize * 8];
        self.storage
            .read_at(seg.data_offset + idx * seg.rsize as u64 * 8, bytes)?;
        let mut rec = [0.0f64; MAX_RECORD_DOUBLES];
        for (k, chunk) in bytes.chunks_exact(8).enumerate() {
            rec[k] = read_f64(chunk, self.little_endian);
        }
        let (mid, radius) = (rec[0], rec[1]);
        if !(radius > 0.0 && radius.is_finite() && mid.is_finite()) {
            return Err(Error::InvalidKernel("bad record midpoint/radius"));
        }
        let s = (et - mid) / radius;
        let coeffs = &rec[2..seg.rsize];
        if !velocity {
            let n = coeffs.len() / if seg.data_type == 2 { 3 } else { 6 };
            return Ok(State {
                position: clenshaw3_value(&coeffs[..3 * n], s),
                velocity: [0.0; 3],
            });
        }
        if seg.data_type == 2 {
            let n = coeffs.len() / 3;
            let (position, dp) = clenshaw3(&coeffs[..3 * n], s);
            Ok(State {
                position,
                velocity: dp.map(|v| v / radius),
            })
        } else {
            let n = coeffs.len() / 6;
            Ok(State {
                position: clenshaw3_value(&coeffs[..3 * n], s),
                velocity: clenshaw3_value(&coeffs[3 * n..6 * n], s),
            })
        }
    }
}

/// Test helper: builds a little-endian SPK file in memory from type 2
/// segments.
#[cfg(test)]
pub(crate) mod writer {
    /// `(target, center, start, end, intlen, records)` where each record is
    /// `[mid, radius, x coeffs.., y coeffs.., z coeffs..]`.
    pub type Seg = (i32, i32, f64, f64, f64, Vec<Vec<f64>>);

    pub fn build(segs: &[Seg]) -> Vec<u8> {
        let mut words: Vec<f64> = Vec::new(); // data words, starting at record 3
        let mut sums = Vec::new();
        for (target, center, start, end, intlen, recs) in segs {
            let first = 2 * 128 + words.len() as i32 + 1;
            let rsize = recs[0].len();
            for r in recs {
                words.extend_from_slice(r);
            }
            words.extend_from_slice(&[*start, *intlen, rsize as f64, recs.len() as f64]);
            let last = 2 * 128 + words.len() as i32;
            sums.push((*start, *end, [*target, *center, 1, 2, first, last]));
        }
        let mut out = vec![0u8; 1024];
        out[0..8].copy_from_slice(b"DAF/SPK ");
        out[8..12].copy_from_slice(&2i32.to_le_bytes());
        out[12..16].copy_from_slice(&6i32.to_le_bytes());
        out[76..80].copy_from_slice(&2i32.to_le_bytes()); // FWARD
        out[80..84].copy_from_slice(&2i32.to_le_bytes()); // BWARD
        out[88..96].copy_from_slice(b"LTL-IEEE");
        let mut rec = vec![0u8; 1024];
        rec[16..24].copy_from_slice(&(sums.len() as f64).to_le_bytes());
        for (i, (s, e, ints)) in sums.iter().enumerate() {
            let o = 24 + i * 40;
            rec[o..o + 8].copy_from_slice(&s.to_le_bytes());
            rec[o + 8..o + 16].copy_from_slice(&e.to_le_bytes());
            for (k, v) in ints.iter().enumerate() {
                rec[o + 16 + 4 * k..o + 20 + 4 * k].copy_from_slice(&v.to_le_bytes());
            }
        }
        out.extend_from_slice(&rec);
        for w in words {
            out.extend_from_slice(&w.to_le_bytes());
        }
        while out.len() % 1024 != 0 {
            out.push(0);
        }
        out
    }
}
