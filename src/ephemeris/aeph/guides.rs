//! The perturbing bodies of the N-body predictor, read from guide streams.

use super::wide::{WIDTH, Wide, Wide3};
use super::{Aeph, NO_STREAM, Page, PerturberRef, model};
use crate::{Error, Result};
use std::cell::RefCell;

/// Perturber positions computed from other streams in the file.
///
/// Keeps the most recent page of each referenced stream locally, so decoding
/// a page does not go through the shared cache for every evaluation.
pub(super) struct Guides<'a> {
    aeph: &'a Aeph,
    list: &'a [PerturberRef],
    held: RefCell<Vec<(usize, u32, Page)>>,
    /// The streams `list` refers to, each once, with its current segment.
    current: RefCell<Vec<Segment>>,
    /// For each entry of `list`, where `plus` and `minus` are in `current`.
    places: Vec<(usize, Option<usize>)>,
    /// The first page that could not be read. Nothing is evaluated after
    /// it, and the page being decoded is rejected.
    pub(super) failed: RefCell<Option<Error>>,
}

/// One segment of a referenced stream, ready to evaluate.
struct Segment {
    stream: usize,
    /// Segment number, and the coefficients `(page, range)` once loaded.
    seg: u32,
    coeffs: Option<(Page, core::ops::Range<usize>)>,
}

impl<'a> Guides<'a> {
    pub(super) fn new(aeph: &'a Aeph, list: &'a [PerturberRef]) -> Self {
        let mut current: Vec<Segment> = Vec::new();
        let mut place = |k: u16| {
            let stream = usize::from(k);
            current
                .iter()
                .position(|c| c.stream == stream)
                .unwrap_or_else(|| {
                    current.push(Segment {
                        stream,
                        seg: 0,
                        coeffs: None,
                    });
                    current.len() - 1
                })
        };
        let places = list
            .iter()
            .map(|p| {
                (
                    place(p.plus),
                    (p.minus != NO_STREAM).then(|| place(p.minus)),
                )
            })
            .collect();
        Guides {
            aeph,
            list,
            held: RefCell::new(Vec::new()),
            current: RefCell::new(current),
            places,
            failed: RefCell::new(None),
        }
    }

    /// Stream `place` of `current` at the times `et`, when one segment holds
    /// them all (`None` otherwise, or if a page cannot be read): the values
    /// [`Guides::eval`] gives, all at once.
    fn eval_all(&self, place: usize, et: &[Wide], out: &mut [Wide3]) -> Option<()> {
        let mut current = self.current.borrow_mut();
        let c = &mut current[place];
        let s = &self.aeph.streams[c.stream];
        // ⌊(et − start) / len⌋ is `seg` exactly when the quotient is in
        // [seg, seg + 1), and it grows with the time.
        let (first, last) = et
            .iter()
            .flat_map(|t| t.0)
            .fold((f64::MAX, f64::MIN), |(a, b), t| (a.min(t), b.max(t)));
        let inside = |seg: u32| {
            let lo = f64::from(seg);
            [first, last].iter().all(|t| {
                let k = (t - s.start) / s.len;
                k >= lo && k < lo + 1.0
            })
        };
        if c.coeffs.is_none() || !inside(c.seg) {
            let (seg, page_no) = self.aeph.locate(c.stream, first);
            if !inside(seg) {
                return None;
            }
            let page = self.aeph.page(c.stream, page_no).ok()?;
            let off = (seg - page_no * s.page_segs) as usize * s.coeffs_per_segment();
            let range = off..off + 3 * (s.degree + 1);
            page.get(range.clone())?;
            c.seg = seg;
            c.coeffs = Some((page, range));
        }
        let (page, range) = c.coeffs.as_ref()?;
        let mid = s.start + (f64::from(c.seg) + 0.5) * s.len;
        for (axis, coeffs) in page[range.clone()].chunks_exact(s.degree + 1).enumerate() {
            for (et, out) in et.chunks(BATCH).zip(out.chunks_mut(BATCH)) {
                let mut x = [Wide::ZERO; BATCH];
                for (x, &et) in x.iter_mut().zip(et) {
                    *x = (et - mid) / (s.len / 2.0);
                }
                for (o, v) in out.iter_mut().zip(values(coeffs, &x)) {
                    o[axis] = v;
                }
            }
        }
        Some(())
    }

    /// Position of stream `stream` at `et`, through the locally held pages.
    fn eval(&self, stream: usize, et: f64) -> Result<[f64; 3]> {
        let (seg, page_no) = self.aeph.locate(stream, et);
        let mut held = self.held.borrow_mut();
        let k = match held.iter().position(|h| h.0 == stream && h.1 == page_no) {
            Some(k) => k,
            None => {
                let p = self.aeph.page(stream, page_no)?;
                held.retain(|h| h.0 != stream);
                held.push((stream, page_no, p));
                held.len() - 1
            }
        };
        Ok(self
            .aeph
            .eval_in_page(stream, &held[k].2, page_no, seg, et, false)?
            .position)
    }
}

impl model::Perturbers for Guides<'_> {
    fn count(&self) -> usize {
        self.list.len()
    }
    fn gm(&self, i: usize) -> f64 {
        self.list[i].gm
    }
    fn positions(&self, et: f64, out: &mut [[f64; 3]; model::MAX_PERTURBERS]) {
        if self.failed.borrow().is_some() {
            return;
        }
        // Each distinct stream is evaluated once.
        let mut seen: [(u16, [f64; 3]); 2 * model::MAX_PERTURBERS] =
            [(NO_STREAM, [0.0; 3]); 2 * model::MAX_PERTURBERS];
        let mut n_seen = 0;
        let mut get = |k: u16| -> [f64; 3] {
            if let Some(v) = seen[..n_seen].iter().find(|e| e.0 == k) {
                return v.1;
            }
            let v = self.eval(usize::from(k), et).unwrap_or_else(|e| {
                self.failed.borrow_mut().get_or_insert(e);
                [0.0; 3]
            });
            seen[n_seen] = (k, v);
            n_seen += 1;
            v
        };
        for (i, p) in self.list.iter().enumerate() {
            let mut v = get(p.plus);
            if p.negate {
                v = v.map(|x| -x);
            }
            if p.minus != NO_STREAM {
                let m = get(p.minus);
                v = [v[0] - m[0], v[1] - m[1], v[2] - m[2]];
            }
            out[i] = v;
        }
    }
    fn positions_at(&self, et: &[Wide], out: &mut [[Wide3; model::MAX_PERTURBERS]]) {
        if self.failed.borrow().is_some() {
            return;
        }
        let n_streams = self.current.borrow().len();
        // Each stream in turn, at all times.
        let mut at = vec![[Wide::ZERO; 3]; n_streams * et.len()];
        for (place, at) in at.chunks_exact_mut(et.len()).enumerate() {
            if self.eval_all(place, et, at).is_some() {
                continue;
            }
            let stream = self.current.borrow()[place].stream;
            for (et, at) in et.chunks(1).zip(at.chunks_mut(1)) {
                if self.eval_all(place, et, at).is_some() {
                    continue;
                }
                let (et, at) = (et[0], &mut at[0]);
                for (i, &t) in et.0.iter().enumerate() {
                    match self.eval(stream, t) {
                        Ok(v) => (0..3).for_each(|c| at[c].0[i] = v[c]),
                        Err(e) => {
                            self.failed.borrow_mut().get_or_insert(e);
                            return;
                        }
                    }
                }
            }
        }
        for (i, (p, &(plus, minus))) in self.list.iter().zip(&self.places).enumerate() {
            for (k, out) in out.iter_mut().enumerate() {
                let mut v = at[plus * et.len() + k];
                if p.negate {
                    v = v.map(|x| -x);
                }
                if let Some(minus) = minus {
                    let m = at[minus * et.len() + k];
                    v = [v[0] - m[0], v[1] - m[1], v[2] - m[2]];
                }
                out[i] = v;
            }
        }
    }
}

/// Groups of times evaluated together: enough for the processor to be busy
/// while each recurrence waits for its last step.
const BATCH: usize = 16 / WIDTH;

/// The value part of [`clenshaw`](crate::cheb::clenshaw) at several arguments.
#[inline]
fn values(coeffs: &[f64], x: &[Wide; BATCH]) -> [Wide; BATCH] {
    let two_x = x.map(|x| 2.0 * x);
    let (mut b1, mut b2) = ([Wide::ZERO; BATCH], [Wide::ZERO; BATCH]);
    for &c in coeffs[1..].iter().rev() {
        for i in 0..BATCH {
            let b = c + two_x[i] * b1[i] - b2[i];
            b2[i] = b1[i];
            b1[i] = b;
        }
    }
    core::array::from_fn(|i| coeffs[0] + x[i] * b1[i] - b2[i])
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::cheb::clenshaw;

    #[test]
    fn values_match_single_calls_exactly() {
        let c: Vec<f64> = (0..11)
            .map(|k| f64::from(k * k + 3).sin() / f64::from(1 + k % 5))
            .collect();
        let x: [Wide; BATCH] = core::array::from_fn(|i| {
            Wide(core::array::from_fn(|k| {
                (i * WIDTH + k) as f64 / 8.5 - 0.97
            }))
        });
        for (v, x) in values(&c, &x).iter().zip(x) {
            assert_eq!(v.0, x.0.map(|x| clenshaw(&c, x).0));
        }
    }
}
