//! Solar and lunar eclipses: global circumstances, contact times, local
//! solar-eclipse circumstances for an observer.
//!
//! # Method (from the geometry, not from any eclipse table)
//!
//! **Solar.** The Moon casts a penumbral and an umbral cone along the line
//! from the Sun through the Moon (the shadow axis). With apparent geocentric
//! positions on the true equator of date, the coordinate along the Earth's
//! axis is stretched by `a/b` so that the WGS 84 ellipsoid becomes a sphere of
//! radius `a` (the classical device of the fundamental-plane method). Then,
//! with `d` the distance of the Earth's centre from the axis, `z` its distance
//! along the axis beyond the Moon, `D` the Sun–Moon distance and
//! `sin f₁ = (R☉ + R☾)/D`, `sin f₂ = (R☉ − R☾)/D`:
//!
//! * penumbra radius `r₁(z) = z tan f₁ + R☾ / cos f₁`;
//! * umbra radius `r₂(z) = R☾ / cos f₂ − z tan f₂` (negative: antumbra).
//!
//! Greatest eclipse is the closest approach of the axis to the Earth's
//! centre (true distances, unstretched); `γ = ±d/a` there (positive when the
//! axis passes north). Classification and contacts use the stretched
//! (ellipsoid) geometry.
//! The eclipse is central when `d < a`; total if the umbra radius is positive
//! where the axis meets the surface, annular if negative, hybrid if total
//! there but annular at the limb. Magnitude of a central eclipse: the ratio
//! of apparent diameters on the axis at the surface. A non-central eclipse is
//! deepest at the surface point nearest the axis (on the Earth's limb);
//! there its topocentric magnitude is computed directly, and greatest eclipse
//! is the instant that magnitude peaks.
//!
//! **Lunar.** Seen from the Earth's centre, the Earth's shadow at the Moon's
//! distance has angular radii `ρ = k·π☾ + π☉ ∓ s☉` (umbra / penumbra), with
//! `π` horizontal parallaxes, `s☉` the Sun's semidiameter and the Earth
//! radius in `π☾` taken as the mean of the WGS 84 semi-axes. The atmosphere
//! enlarges the shadow; the enlargement rule is selectable
//! ([`ShadowEnlargement`]). Umbral and penumbral magnitudes are
//! `(ρ + s☾ − d)/(2 s☾)` with `d` the Moon's distance from the shadow centre.
//!
//! # Sources
//!
//! * W. Chauvenet, *A Manual of Spherical and Practical Astronomy* (1891)
//!   vol. I, ch. on eclipses (fundamental plane, shadow cones; 1/50 shadow
//!   enlargement).
//! * A. Danjon, *L'Astronomie* 65 (1951) 51 (1/85 enlargement of the Earth's
//!   radius).
//! * *Explanatory Supplement to the Astronomical Almanac*, 3rd ed. (2013)
//!   ch. 11 (eclipse definitions and magnitudes).
//! * Tests: F. Espenak, NASA GSFC eclipse decade tables 2021–2030.

mod candidates;
mod limits;
mod lunar;
mod solar;

pub use limits::{PathLimitPoint, SolarEclipsePathLimits};
pub use lunar::{
    ContactAltitudes, LocalLunarEclipse, LunarEclipse, LunarEclipseDetails, LunarEclipseKind,
    ShadowEnlargement,
};
pub use solar::{
    CentralLinePoint, LocalSolarEclipse, SolarEclipse, SolarEclipseDetails, SolarEclipseKind,
};

use crate::ephemeris::state::cross;
use crate::events::EventTime;

const SUN_R: f64 = 695_700.0;

const MOON_R: f64 = 1_737.4;

const EARTH_A: f64 = 6_378.137;

const EARTH_F: f64 = 1.0 / 298.257_223_563;

const DAY: f64 = 86_400.0;

/// When a phase of an eclipse begins and ends.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct EclipsePhase {
    /// First contact of the phase.
    pub begin: EventTime,
    /// Last contact of the phase.
    pub end: EventTime,
}

/// Saros series number of the eclipse at Julian date `jd`, given one
/// eclipse of the same kind (its date and series) and the middle series
/// number around 2000.
///
/// After one saros (223 lunations) an eclipse recurs in the same series;
/// after one inex (358 lunations) in the next. So the series follows from
/// the number of lunations between the two, modulo 223; about 40 series
/// run at a time, their middle rising by 1 in about 30 years, which picks
/// the right one. G. van den Bergh, *Periodicity and Variation of Solar
/// (and Lunar) Eclipses* (Haarlem 1955).
fn saros_series(jd: f64, (jd0, series0): (f64, i64), middle_2000: f64) -> i32 {
    let lunations = ((jd - jd0) / 29.530_588_853).round() as i64;
    // 358 · 38 ≡ 1 (mod 223): the inverse of one inex.
    let inex = (lunations * 38).rem_euclid(223);
    let middle = middle_2000 + (jd - crate::time::J2000) / 365.25 / SAROS_YEARS_PER_SERIES;
    let k = ((middle - (series0 + inex) as f64) / 223.0).round() as i64;
    (series0 + inex + 223 * k) as i32
}

/// Years in which the middle of the running series rises by one.
const SAROS_YEARS_PER_SERIES: f64 = 29.6;

fn julian_date(tdb_seconds: f64) -> f64 {
    crate::time::J2000 + tdb_seconds / DAY
}

fn sub(a: [f64; 3], b: [f64; 3]) -> [f64; 3] {
    [a[0] - b[0], a[1] - b[1], a[2] - b[2]]
}

fn dot(a: [f64; 3], b: [f64; 3]) -> f64 {
    a[0] * b[0] + a[1] * b[1] + a[2] * b[2]
}

fn norm(a: [f64; 3]) -> f64 {
    dot(a, a).sqrt()
}

fn angle(a: [f64; 3], b: [f64; 3]) -> f64 {
    // Robust for small angles.
    let c = [
        a[1] * b[2] - a[2] * b[1],
        a[2] * b[0] - a[0] * b[2],
        a[0] * b[1] - a[1] * b[0],
    ];
    norm(c).atan2(dot(a, b))
}

/// Lower bound on (closest approach) / (separation at syzygy) for the Moon
/// and a shadow: cos 11.5°, against a real path angle under 6°.
const NO_ECLIPSE_FACTOR: f64 = 0.98;

/// Fraction of disc A (radius `a`) covered by disc B (radius `b`) at centre
/// distance `d` (all in the same angular unit; flat-disc approximation).
pub fn covered_fraction(a: f64, b: f64, d: f64) -> f64 {
    if d >= a + b {
        return 0.0;
    }
    if d <= (a - b).abs() {
        return if b >= a { 1.0 } else { (b * b) / (a * a) };
    }
    let ca = ((d * d + a * a - b * b) / (2.0 * d * a))
        .clamp(-1.0, 1.0)
        .acos();
    let cb = ((d * d + b * b - a * a) / (2.0 * d * b))
        .clamp(-1.0, 1.0)
        .acos();
    let area = a * a * (ca - ca.sin() * ca.cos()) + b * b * (cb - cb.sin() * cb.cos());
    area / (core::f64::consts::PI * a * a)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn overlap() {
        assert_eq!(covered_fraction(1.0, 1.0, 2.5), 0.0);
        assert_eq!(covered_fraction(1.0, 1.1, 0.05), 1.0);
        assert!((covered_fraction(1.0, 0.5, 0.1) - 0.25).abs() < 1e-12);
        // Equal discs offset by one radius: 2(π/3) − √3/2 over π.
        let e = (2.0 * core::f64::consts::PI / 3.0 - 3f64.sqrt() / 2.0) / core::f64::consts::PI;
        assert!((covered_fraction(1.0, 1.0, 1.0) - e).abs() < 1e-12);
    }
}
