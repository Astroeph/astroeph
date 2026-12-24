//! The centres of Jupiter, Saturn and Pluto, for data files that give only
//! the barycentres of their systems (NASA's DE440 and DE441, `.aeph`).
//!
//! # Method
//!
//! A planet and its moons circle their common barycentre, so the planet's
//! offset from it is the moons' motion, scaled by their small masses: up to
//! 220 km for Jupiter (mostly Callisto and Ganymede), 312 km for Saturn
//! (Titan) and 2,132 km for Pluto (Charon), as seen from the Earth 0.08″,
//! 0.05″ and 0.10″. It is nearly a sum of steady turns, and is computed as
//! `c₀ + Σ C cos ωt + S sin ωt` with vectors C and S in ICRF axes and t in
//! TDB days from J2000.
//!
//! The series are fitted to NASA/JPL's satellite ephemerides (`JUPITER`:
//! jup348, 1799–2199; `SATURN`: sat459, 1749–2150; `PLUTO`: plu060,
//! 1800–2199) and are within 0.17, 0.12 and 0.49 km of them at all times:
//! under 0.06 milliarcseconds. Outside those years the same turns go on:
//! Jupiter is within 0.25 km of JPL Horizons over 1600–2600 and Saturn
//! within 0.27 km over 1750–2250. Over thousands of years the moons' places
//! slowly become uncertain, for this as for any series, but the offset
//! never gets larger than it really is.
//!
//! A satellite ephemeris loaded by the user takes precedence where it has
//! the planet's centre. Mars (under 1 m), Uranus and Neptune (under 80 km,
//! 0.004″) are left at their barycentres.

use crate::ephemeris::state::State;
use crate::generated::planet_center_table::{JUPITER, PLUTO, SATURN, Series};

const DAY_S: f64 = 86_400.0;

/// The system barycentre of a planet whose centre this module knows.
pub(crate) fn barycenter(id: i32) -> Option<i32> {
    match id {
        599 => Some(5),
        699 => Some(6),
        999 => Some(9),
        _ => None,
    }
}

/// Position (km) and, if asked for, velocity (km/s) of the planet's centre
/// relative to its system's barycentre at `et` (TDB seconds from J2000),
/// ICRF axes. Zero for an ID without a [`barycenter`].
pub(crate) fn offset(id: i32, et: f64, velocity: bool) -> State {
    let (constant, terms): Series = match id {
        599 => JUPITER,
        699 => SATURN,
        999 => PLUTO,
        _ => return State::default(),
    };
    let days = et / DAY_S;
    let mut out = State {
        position: constant,
        velocity: [0.0; 3],
    };
    for &[rate, cx, cy, cz, sx, sy, sz] in terms {
        let (sin, cos) = sin_cos(rate * days);
        let (c, s) = ([cx, cy, cz], [sx, sy, sz]);
        for k in 0..3 {
            out.position[k] += c[k] * cos + s[k] * sin;
        }
        if velocity {
            let w = rate.to_radians() / DAY_S;
            for k in 0..3 {
                out.velocity[k] += w * (s[k] * cos - c[k] * sin);
            }
        }
    }
    out
}

/// Sine and cosine of an angle in degrees, from basic arithmetic only: the
/// same bits on every computer, which the standard library's do not promise.
/// Taylor series within 45° of a quarter turn.
fn sin_cos(degrees: f64) -> (f64, f64) {
    /// `1 / n!` with the signs of the two series, highest power first.
    const SIN: [f64; 8] = [
        1.0 / 355_687_428_096_000.0,
        -1.0 / 1_307_674_368_000.0,
        1.0 / 6_227_020_800.0,
        -1.0 / 39_916_800.0,
        1.0 / 362_880.0,
        -1.0 / 5_040.0,
        1.0 / 120.0,
        -1.0 / 6.0,
    ];
    const COS: [f64; 8] = [
        1.0 / 20_922_789_888_000.0,
        -1.0 / 87_178_291_200.0,
        1.0 / 479_001_600.0,
        -1.0 / 3_628_800.0,
        1.0 / 40_320.0,
        -1.0 / 720.0,
        1.0 / 24.0,
        -1.0 / 2.0,
    ];
    let quarters = (degrees / 90.0).round();
    let x = (degrees - 90.0 * quarters) * (core::f64::consts::PI / 180.0);
    let x2 = x * x;
    let series = |terms: &[f64; 8]| terms.iter().fold(0.0, |sum, t| sum * x2 + t) * x2;
    let (s, c) = (x + x * series(&SIN), 1.0 + series(&COS));
    match quarters as i64 & 3 {
        0 => (s, c),
        1 => (c, -s),
        2 => (-s, -c),
        _ => (-c, s),
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn sine_and_cosine() {
        for i in -100_000..100_000 {
            let d = f64::from(i) * 0.037;
            let (s, c) = sin_cos(d);
            let (sin, cos) = (d % 360.0).to_radians().sin_cos();
            assert!((s - sin).abs() < 1e-15, "{d}: {s} {sin}");
            assert!((c - cos).abs() < 1e-15, "{d}: {c} {cos}");
        }
        assert_eq!(sin_cos(90.0), (1.0, 0.0));
        assert_eq!(sin_cos(-180.0).1, -1.0);
    }

    #[test]
    fn velocity_is_the_rate_of_the_position() {
        for id in [599, 699, 999] {
            for i in 0..2_000 {
                let et = (f64::from(i) - 1_000.0) * 6.3e6;
                let v = offset(id, et, true).velocity;
                let (a, b) = (offset(id, et - 60.0, false), offset(id, et + 60.0, false));
                for (k, v) in v.into_iter().enumerate() {
                    let rate = (b.position[k] - a.position[k]) / 120.0;
                    assert!((v - rate).abs() < 1e-8, "{id} {et}: {v} {rate}");
                }
                assert_eq!(a.velocity, [0.0; 3]);
            }
        }
    }

    #[test]
    fn never_larger_than_the_moons_allow() {
        for (id, most) in [(599, 231.0), (699, 327.0), (999, 2_133.0)] {
            for i in -50_000..50_000 {
                let p = offset(id, f64::from(i) * 1.01e7, false).position;
                let d = (p[0] * p[0] + p[1] * p[1] + p[2] * p[2]).sqrt();
                assert!(d < most, "{id}: {d} km");
            }
        }
    }
}
