//! Remembers the nutation series as polynomials.
//!
//! Summing the IAU 2000A series takes thousands of operations. Its first use
//! in a [`WINDOW`] sums it at a few points and keeps the polynomials through
//! them; every later use there evaluates those, within 0.01 µas of the
//! series. Results do not depend on what was asked before.

use super::precnut::{equinox_complementary_terms, nutation_series_uas};
use crate::State;
use crate::aeph::model::{fit, nodes};
use crate::cheb::{clenshaw3, clenshaw3_value};
use std::cell::RefCell;
use std::collections::BTreeMap;
use std::sync::{Arc, Mutex};

/// Length of time of one set of polynomials, days.
const WINDOW: f64 = 8.0;
const DEGREE: usize = 15;
/// Windows remembered by all threads together: about 1,000 years, 20 MB.
/// When there are more, remembering starts afresh.
const SHARED: usize = 48_000;
/// Windows each thread remembers without touching the shared ones.
const RECENT: usize = 64;
const DAYS_PER_CENTURY: f64 = 36_525.0;
/// The series is summed directly beyond this many centuries from J2000.
const FARTHEST: f64 = 1000.0;

/// Coefficients of Δψ, Δε and the complementary terms, µas.
type Window = [f64; 3 * (DEGREE + 1)];
type Slot = Option<(i64, Arc<Window>)>;

std::thread_local! {
    static MINE: RefCell<[Slot; RECENT]> = const { RefCell::new([const { None }; RECENT]) };
}

/// Δψ, Δε and the complementary terms of the equation of the equinoxes at
/// `t` (TT centuries since J2000) in µas; with `rate`, also their rates in
/// µas per century. `None` for times far away.
pub(super) fn nutation(t: f64, rate: bool) -> Option<State> {
    if t.is_nan() || t.abs() > FARTHEST {
        return None;
    }
    let days = t * DAYS_PER_CENTURY;
    let key = (days / WINDOW).floor();
    let x = (days - key * WINDOW) / (WINDOW / 2.0) - 1.0;
    let evaluate = |c: &Window| {
        if rate {
            let (position, v) = clenshaw3(c, x);
            State {
                position,
                velocity: v.map(|v| v * (2.0 / WINDOW * DAYS_PER_CENTURY)),
            }
        } else {
            State {
                position: clenshaw3_value(c, x),
                velocity: [0.0; 3],
            }
        }
    };
    let key = key as i64;
    let place = key.rem_euclid(RECENT as i64) as usize;
    MINE.with(|mine| {
        let mut mine = mine.borrow_mut();
        if let Some((k, c)) = &mine[place] {
            if *k == key {
                return Some(evaluate(c));
            }
        }
        let c = shared(key);
        let s = evaluate(&c);
        mine[place] = Some((key, c));
        Some(s)
    })
}

/// Fills the shared windows from `start` to `end` (TT centuries since
/// J2000), at most half of what they hold.
pub(crate) fn prepare(start: f64, end: f64) {
    if start.abs() > FARTHEST || end.abs() > FARTHEST {
        return;
    }
    let window = |t: f64| (t * DAYS_PER_CENTURY / WINDOW).floor() as i64;
    for key in (window(start)..=window(end)).take(SHARED / 2) {
        shared(key);
    }
}

/// The polynomials of a window, from those all threads share.
fn shared(key: i64) -> Arc<Window> {
    static ALL: Mutex<BTreeMap<i64, Arc<Window>>> = Mutex::new(BTreeMap::new());
    if let Some(c) = ALL.lock().ok().and_then(|all| all.get(&key).cloned()) {
        return c;
    }
    let c = Arc::new(polynomials(key));
    if let Ok(mut all) = ALL.lock() {
        if all.len() >= SHARED {
            all.clear();
        }
        all.insert(key, c.clone());
    }
    c
}

fn polynomials(key: i64) -> Window {
    let x = nodes(DEGREE);
    let values: Vec<[f64; 3]> = x
        .iter()
        .map(|x| {
            let t = (key as f64 * WINDOW + (x + 1.0) * (WINDOW / 2.0)) / DAYS_PER_CENTURY;
            let (dpsi, deps) = nutation_series_uas(t);
            [dpsi, deps, equinox_complementary_terms(t)]
        })
        .collect();
    let mut c = [0.0; 3 * (DEGREE + 1)];
    for (a, c) in c.chunks_exact_mut(DEGREE + 1).enumerate() {
        let v: Vec<f64> = values.iter().map(|v| v[a]).collect();
        c.copy_from_slice(&fit(&v, &x, DEGREE));
    }
    c
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn polynomials_follow_the_series() {
        let mut worst = [0.0f64; 3];
        for i in 0..4_000 {
            // Scattered over 30,000 years, with every part of a window.
            let t = (f64::from(i) * 0.618_033_988_75).fract() * 300.0 - 150.0;
            let s = nutation(t, true).unwrap();
            let (dpsi, deps) = nutation_series_uas(t);
            let ct = equinox_complementary_terms(t);
            for (a, v) in [dpsi, deps, ct].into_iter().enumerate() {
                worst[a] = worst[a].max((s.position[a] - v).abs());
            }
        }
        assert!(worst.iter().all(|&w| w < 0.01), "{worst:?} µas");
    }

    #[test]
    fn neighbours_meet_and_repeats_agree() {
        let edge = WINDOW * 100.0 / DAYS_PER_CENTURY;
        let (a, b) = (
            nutation(edge - 1e-12, true).unwrap(),
            nutation(edge + 1e-12, true).unwrap(),
        );
        for k in 0..3 {
            assert!((a.position[k] - b.position[k]).abs() < 0.02);
            // 1 µas a day, per century.
            assert!((a.velocity[k] - b.velocity[k]).abs() < DAYS_PER_CENTURY);
        }
        let early = nutation(0.123, true).unwrap();
        for i in 0..200 {
            nutation(f64::from(i) * 0.01, false);
        }
        assert_eq!(nutation(0.123, true).unwrap(), early);
        assert!(nutation(f64::NAN, false).is_none() && nutation(1e9, false).is_none());
    }
}
