//! Naked-eye visibility: sky brightness, atmospheric extinction and the
//! faintest visible magnitude (B. E. Schaefer's model, V band), and
//! heliacal phenomena found physically with it.
//!
//! # Model
//!
//! **Sky brightness** `B` (nanolamberts, nL) at a point of the sky is the
//! sum of
//! * the dark night sky (Krisciunas & Schaefer 1991, eq. 2):
//!   `B₀(Z) = B_zen · 10^(−0.4 k (X − 1)) · X`, `X = (1 − 0.96 sin² Z)^−½`;
//! * moonlight (KS91 eqs. 8, 9, 15, 19, 21): Moon magnitude
//!   `m = −12.73 + 0.026|α| + 4·10⁻⁹ α⁴` (phase angle α in degrees),
//!   `I* = 10^(−0.4 (m + 16.57))`, scattering function
//!   `f(ρ) = 10^5.36 (1.06 + cos² ρ) + 10^(6.15 − ρ/40)` (the second term
//!   replaced by `6.2·10⁷ ρ⁻²` for ρ < 10°),
//!   `B_moon = f(ρ) I* 10^(−0.4 k X(Z_moon)) (1 − 10^(−0.4 k X(Z)))`, with ρ
//!   the Moon–sky separation (degrees) and both air masses from eq. 3;
//! * twilight (Schaefer 1987, eqs. 1–2), for a Sun between −18° and the
//!   horizon: `log b = 4.75 − θ Z*/3 + h₀ (12 + 8.21 Z*) + 2.86 Z*`
//!   (radians; h₀ Sun altitude, θ Sun–point azimuth difference, Z* zenith
//!   distance of the point), for the standard sky (k = 0.20), of which the
//!   part above the standard night sky (118 nL) is scaled by `k/0.20`. The
//!   fit is published for −18° < h₀ < −6° and Z* > 60°; it is extended
//!   here up to the horizon;
//! * daylight, for a Sun above the horizon: sunlight scattered by the same
//!   law as moonlight (KS91 eq. 15 with the Sun as the source, V = −26.74,
//!   Willmer 2018), `B_sun = f(ρ) I*_sun 10^(−0.4 k X(Z_sun))
//!   (1 − 10^(−0.4 k X(Z)))` — about 5·10⁸ nL in a clear blue sky, in which
//!   only Venus and the Moon are bright enough to be seen.
//!
//! **Threshold.** Hecht's law as calibrated by Schaefer (1990, eqs. 2, 18):
//! at night (`log B < 3.17`) the faintest star seen at the zenith is
//! `m = 8.68 − 2.5 log F_s − 5 log(1 + 0.158 √B)` before extinction; in
//! brighter skies the day-vision constants of Hecht's law (log C = −8.35,
//! log K = −5.90 instead of −9.80, −1.90) are used with the same
//! calibration: `m = 5.055 − 2.5 log F_s − 5 log(1 + 0.001 581 √B)`.
//! `F_s` is the observer's acuity factor (1 = average; smaller = keener).
//!
//! **Extinction** of the object: `q k X(Z)` magnitudes with Rozenberg's air
//! mass `X = [cos Z + 0.025 e^(−11 cos Z)]⁻¹` (KS91 eq. 14) and
//! `q = 1.2` at night, 1.0 in bright skies (Schaefer 1990 eq. 3).
//!
//! **Heliacal visibility** (Schaefer 1987): on a given day the object is
//! seen if, at some moment between sunset and its setting (evening) or its
//! rising and sunrise (morning), its extinguished magnitude is brighter
//! than the limiting magnitude for the sky at its place.
//!
//! Typical extinction coefficients `k` (Schaefer 1986, Table 1): 0.10–0.20
//! dry mountain top, 0.20–0.25 dry sea-level site, 0.25–0.30 humid
//! sea level, 0.40 dusty or humid, 0.50 very poor.
//!
//! # Sources
//!
//! * K. Krisciunas, B. E. Schaefer, "A model of the brightness of
//!   moonlight", *PASP* 103 (1991) 1033 (eqs. 1–3, 8, 9, 14, 15, 19, 21;
//!   Table 2 is the unit test).
//! * B. E. Schaefer, "Telescopic limiting magnitudes", *PASP* 102 (1990) 212
//!   (eqs. 2, 3, 18; the 6.05 mag example on p. 215 is the unit test).
//! * B. E. Schaefer, "Heliacal rise phenomena", *Archaeoastronomy* 11
//!   (*JHA* 18) (1987) S19 (eqs. 1–2, the visibility criterion).
//! * B. E. Schaefer, *Archaeoastronomy* 10 (*JHA* 17) (1986) S32, Table 1.
//! * S. Hecht, *J. Opt. Soc. Am.* 32 (1942) 42; H. R. Blackwell (1946).

use crate::events::bounds;
use crate::heliacal::HeliacalKind;
use crate::riseset::{EventKind, Limb, Refraction, RiseSetOptions};
use crate::stars::Star;
use crate::{Body, Engine, Error, Place, Result, Time};

const DAY: f64 = 86_400.0;

/// Sky and observer for the visibility model.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct SkyConditions {
    /// V-band extinction coefficient, magnitudes per air mass (0.05–1.0).
    pub extinction_v_mag: f64,
    /// Dark-sky brightness at the zenith, nanolamberts (79 nL ≈ Mauna Kea,
    /// 21.6 mag/arcsec²; 118 nL Schaefer's standard sky; more where there
    /// is light pollution).
    pub dark_sky_zenith_nl: f64,
    /// Observer acuity factor `F_s` (1 = average, 0.5 = keen).
    pub acuity: f64,
    /// Include moonlight.
    pub include_moon: bool,
}

impl Default for SkyConditions {
    /// A dry sea-level site (k = 0.25), standard dark sky, average observer,
    /// with moonlight.
    fn default() -> Self {
        SkyConditions {
            extinction_v_mag: 0.25,
            dark_sky_zenith_nl: 118.0,
            acuity: 1.0,
            include_moon: true,
        }
    }
}

impl SkyConditions {
    fn check(&self) -> Result<()> {
        let ok = (0.05..=1.0).contains(&self.extinction_v_mag)
            && (1.0..=1.0e6).contains(&self.dark_sky_zenith_nl)
            && (0.05..=20.0).contains(&self.acuity);
        if ok {
            Ok(())
        } else {
            Err(Error::OutOfRange(
                "sky conditions: k 0.05–1, dark sky 1–1e6 nL, acuity 0.05–20",
            ))
        }
    }
}

/// Rozenberg's extinction air mass (KS91 eq. 14) for zenith distance `z`
/// (radians); ≈ 40 at the horizon.
pub fn airmass_extinction(z: f64) -> f64 {
    let c = z.cos();
    1.0 / (c + 0.025 * (-11.0 * c).exp())
}

/// Scattering air mass (KS91 eq. 3) for zenith distance `z` (radians).
pub fn airmass_scattering(z: f64) -> f64 {
    let s = z.sin();
    1.0 / (1.0 - 0.96 * s * s).sqrt()
}

/// Nanolamberts from surface brightness in V mag/arcsec² (KS91 eq. 1).
pub fn nanolamberts(v_mag_arcsec2: f64) -> f64 {
    34.08 * (20.7233 - 0.92104 * v_mag_arcsec2).exp()
}

/// Surface brightness in V mag/arcsec² from nanolamberts (inverse of
/// [`nanolamberts`]).
pub fn mag_arcsec2(nl: f64) -> f64 {
    (20.7233 - (nl / 34.08).ln()) / 0.92104
}

/// Dark-sky brightness (nL) at zenith distance `z` (radians) (KS91 eq. 2).
pub fn dark_sky_nl(zenith_nl: f64, k: f64, z: f64) -> f64 {
    let x = airmass_scattering(z);
    zenith_nl * 10f64.powf(-0.4 * k * (x - 1.0)) * x
}

/// Moonlight (nL) scattered towards a point at zenith distance `z`, `rho_deg`
/// from a Moon at zenith distance `z_moon` (radians), phase angle
/// `alpha_deg` (KS91 eq. 15).
pub fn moonlight_nl(k: f64, alpha_deg: f64, rho_deg: f64, z_moon: f64, z: f64) -> f64 {
    let a = alpha_deg.abs();
    let m = -12.73 + 0.026 * a + 4e-9 * a.powi(4);
    scattered_nl(k, m, rho_deg, z_moon, z)
}

/// V magnitude of the Sun (P. Willmer, *ApJS* 236 (2018) 47: −26.76; the
/// classical −26.74 is used, the difference is negligible here).
pub const SUN_V_MAG: f64 = -26.74;

/// Point-source scattering (KS91 eqs. 8, 15, 19, 21) of a source of V
/// magnitude `m` at zenith distance `z_src`, `rho_deg` from a sky point at
/// zenith distance `z` (radians); nL.
fn scattered_nl(k: f64, m: f64, rho_deg: f64, z_src: f64, z: f64) -> f64 {
    let istar = 10f64.powf(-0.4 * (m + 16.57));
    let rho = rho_deg.max(0.25);
    let mie = if rho < 10.0 {
        6.2e7 / (rho * rho)
    } else {
        10f64.powf(6.15 - rho / 40.0)
    };
    let c = rho.to_radians().cos();
    let f = 10f64.powf(5.36) * (1.06 + c * c) + mie;
    f * istar
        * 10f64.powf(-0.4 * k * airmass_scattering(z_src))
        * (1.0 - 10f64.powf(-0.4 * k * airmass_scattering(z)))
}

/// Daylight sky brightness (nL): sunlight scattered towards a point at
/// zenith distance `z`, `rho_deg` from a Sun at zenith distance `z_sun`.
pub fn daylight_nl(k: f64, rho_deg: f64, z_sun: f64, z: f64) -> f64 {
    scattered_nl(k, SUN_V_MAG, rho_deg, z_sun, z)
}

/// Twilight sky brightness (nL) above the night sky (Schaefer 1987 eqs. 1–2):
/// Sun altitude `sun_alt` (radians, ≤ 0), Sun–point azimuth difference
/// `theta` (radians), point zenith distance `z` (radians).
pub fn twilight_nl(k: f64, sun_alt: f64, theta: f64, z: f64) -> f64 {
    if sun_alt < -18f64.to_radians() {
        return 0.0;
    }
    let h0 = sun_alt.min(0.0);
    let th = theta.abs().min(core::f64::consts::PI);
    let log_b = 4.75 - th * z / 3.0 + h0 * (12.0 + 8.21 * z) + 2.86 * z;
    ((10f64.powf(log_b) - 118.0).max(0.0)) * k / 0.20
}

/// Faintest star (V, above the atmosphere's extinction) the eye sees against
/// a sky of brightness `sky_nl`, for acuity `acuity` (Schaefer 1990 eq. 18
/// without its extinction term; day-vision branch for `log B > 3.17`).
pub fn threshold_magnitude(sky_nl: f64, acuity: f64) -> f64 {
    let b = sky_nl.max(0.0);
    let fs = -2.5 * acuity.log10();
    if b.log10() < 3.17 {
        8.68 + fs - 5.0 * (1.0 + 0.158 * b.sqrt()).log10()
    } else {
        5.055 + fs - 5.0 * (1.0 + 0.001_581 * b.sqrt()).log10()
    }
}

/// Extinction (magnitudes) of an object at zenith distance `z` (radians)
/// against a sky of brightness `sky_nl` (`q = 1.2` at night).
pub fn extinction_mag(k: f64, z: f64, sky_nl: f64) -> f64 {
    let q = if sky_nl.max(1e-30).log10() < 3.17 {
        1.2
    } else {
        1.0
    };
    q * k * airmass_extinction(z)
}

/// What to look for: a solar-system body (magnitude from
/// [`Engine::appearance`]) or a star with its V magnitude.
#[derive(Debug, Clone, Copy, PartialEq)]
pub enum VisualTarget {
    /// A planet.
    Body(Body),
    /// A star and its V magnitude.
    Star {
        /// Catalogue astrometry.
        star: Star,
        /// Visual (V) magnitude.
        magnitude: f64,
    },
}

/// Visibility of an object at one instant.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct NakedEyeCheck {
    /// The object's (airless) altitude, degrees.
    pub altitude_deg: f64,
    /// Sky brightness at its place, nL.
    pub sky_nl: f64,
    /// Its magnitude after extinction.
    pub apparent_magnitude: f64,
    /// The faintest magnitude visible there.
    pub limiting_magnitude: f64,
    /// `limiting − apparent`: positive means visible.
    pub margin: f64,
}

impl Engine {
    /// Sky brightness (nL) at altitude `alt_deg`, azimuth `az_deg` (from
    /// north through east) for `place` at `t`.
    pub fn sky_brightness(
        &self,
        place: &Place,
        t: Time,
        alt_deg: f64,
        az_deg: f64,
        sky: &SkyConditions,
    ) -> Result<f64> {
        sky.check()?;
        if !(alt_deg.is_finite() && az_deg.is_finite()) || !(-1.0..=90.0).contains(&alt_deg) {
            return Err(Error::OutOfRange("altitude must be in −1°–90°"));
        }
        let k = sky.extinction_v_mag;
        let z = (90.0 - alt_deg.max(0.0)).to_radians();
        let mut b = dark_sky_nl(sky.dark_sky_zenith_nl, k, z);
        let sun = self.altitude_azimuth(Body::Sun, place, t)?;
        if sun.altitude_deg > 0.0 {
            let rho = separation(sun.altitude_deg, sun.azimuth_deg, alt_deg, az_deg);
            let zs = (90.0 - sun.altitude_deg).to_radians();
            b += daylight_nl(k, rho, zs, z);
        } else {
            let dazi = (sun.azimuth_deg - az_deg).to_radians();
            let theta = dazi.sin().atan2(dazi.cos());
            b += twilight_nl(k, sun.altitude_deg.to_radians(), theta, z);
        }
        if sky.include_moon {
            let moon = self.altitude_azimuth(Body::Moon, place, t)?;
            if moon.altitude_deg > 0.0 {
                let alpha = self.appearance(Body::Moon, t)?.phase_angle_deg;
                let rho = separation(moon.altitude_deg, moon.azimuth_deg, alt_deg, az_deg);
                let zm = (90.0 - moon.altitude_deg).to_radians();
                b += moonlight_nl(k, alpha, rho, zm, z);
            }
        }
        Ok(b)
    }

    /// The faintest magnitude (as it would be outside the atmosphere) visible
    /// at altitude `alt_deg`, azimuth `az_deg`: threshold for the local sky
    /// minus the extinction there.
    pub fn faintest_visible(
        &self,
        place: &Place,
        t: Time,
        alt_deg: f64,
        az_deg: f64,
        sky: &SkyConditions,
    ) -> Result<f64> {
        let b = self.sky_brightness(place, t, alt_deg, az_deg, sky)?;
        if !b.is_finite() {
            return Ok(f64::NEG_INFINITY);
        }
        let z = (90.0 - alt_deg.max(0.0)).to_radians();
        Ok(threshold_magnitude(b, sky.acuity) - extinction_mag(sky.extinction_v_mag, z, b))
    }

    /// Whether `target` is visible to the naked eye from `place` at `t`.
    pub fn naked_eye_check(
        &self,
        target: &VisualTarget,
        place: &Place,
        t: Time,
        sky: &SkyConditions,
    ) -> Result<NakedEyeCheck> {
        self.visual_check(target, place, t, sky)?
            .ok_or(Error::OutOfRange("the body's brightness is not known then"))
    }

    /// [`Engine::naked_eye_check`], or `None` when the body's magnitude is
    /// not known (Mercury and Venus close to the Sun).
    fn visual_check(
        &self,
        target: &VisualTarget,
        place: &Place,
        t: Time,
        sky: &SkyConditions,
    ) -> Result<Option<NakedEyeCheck>> {
        sky.check()?;
        let (hz, mag) = match target {
            VisualTarget::Body(b) => match self.appearance(*b, t)?.magnitude {
                Some(m) => (self.altitude_azimuth(*b, place, t)?, m),
                None => return Ok(None),
            },
            VisualTarget::Star { star, magnitude } => {
                if !magnitude.is_finite() {
                    return Err(Error::NotFinite);
                }
                (self.star_altitude_azimuth(star, place, t)?, *magnitude)
            }
        };
        if hz.altitude_deg <= 0.0 {
            return Ok(Some(NakedEyeCheck {
                altitude_deg: hz.altitude_deg,
                sky_nl: f64::NAN,
                apparent_magnitude: f64::INFINITY,
                limiting_magnitude: f64::NEG_INFINITY,
                margin: f64::NEG_INFINITY,
            }));
        }
        let b = self.sky_brightness(place, t, hz.altitude_deg, hz.azimuth_deg, sky)?;
        let z = (90.0 - hz.altitude_deg).to_radians();
        let (app, lim) = if b.is_finite() {
            (
                mag + extinction_mag(sky.extinction_v_mag, z, b),
                threshold_magnitude(b, sky.acuity),
            )
        } else {
            (mag, f64::NEG_INFINITY)
        };
        Ok(Some(NakedEyeCheck {
            altitude_deg: hz.altitude_deg,
            sky_nl: b,
            apparent_magnitude: app,
            limiting_magnitude: lim,
            margin: lim - app,
        }))
    }

    /// Heliacal phenomena by Schaefer's physical criterion (see the module
    /// documentation): first/last morning and evening visibility of
    /// `target` between `start` and `end`. The event time is the moment of
    /// best visibility on that day. As for [`Engine::heliacal_events`], those
    /// that the first or last two days of the ephemeris data leave undecided
    /// are left out.
    pub fn heliacal_events_by_brightness(
        &self,
        target: VisualTarget,
        place: &Place,
        start: Time,
        end: Time,
        sky: &SkyConditions,
    ) -> Result<Vec<crate::heliacal::HeliacalEvent>> {
        sky.check()?;
        let target = match target {
            VisualTarget::Body(b) => VisualTarget::Body(b.canonical()),
            star => star,
        };
        if matches!(
            target,
            VisualTarget::Body(Body::Sun | Body::Earth | Body::Moon | Body::Pluto)
        ) {
            return Err(Error::OutOfRange(
                "heliacal phenomena of a planet or star only",
            ));
        }
        let (x0, x1) = bounds(start, end)?;
        let seen = match &target {
            VisualTarget::Body(b) => Some(*b),
            VisualTarget::Star { .. } => None,
        };
        let days = self.days_around(seen, place, start, end)?;
        let (a, b) = (days.start, days.end);
        let opts = RiseSetOptions {
            refraction: Refraction::None,
            limb: Limb::Center,
            horizon_altitude_deg: 0.0,
        };
        let sun_ev = self.rise_set(Body::Sun, place, a, b, &opts)?;
        let obj_ev = match &target {
            VisualTarget::Body(body) => self.rise_set(*body, place, a, b, &opts)?,
            VisualTarget::Star { star, .. } => self.star_rise_set(star, place, a, b, &opts)?,
        };
        let times = |evs: &[crate::riseset::RiseSetEvent], k: EventKind| -> Vec<f64> {
            evs.iter()
                .filter(|e| e.kind == k)
                .map(|e| e.time.tdb_seconds())
                .collect()
        };
        let (sunrises, sunsets) = (
            times(&sun_ev, EventKind::Rise),
            times(&sun_ev, EventKind::Set),
        );
        let (rises, sets) = (
            times(&obj_ev, EventKind::Rise),
            times(&obj_ev, EventKind::Set),
        );
        // Best (time, margin, sun altitude) in a window, or None.
        let best = |x0: f64, x1: f64| -> Result<Option<(f64, f64, f64)>> {
            if x1 <= x0 {
                return Ok(None);
            }
            let n = (((x1 - x0) / 120.0).ceil() as usize).clamp(4, 400);
            let mut out: Option<(f64, f64, f64)> = None;
            for i in 0..=n {
                let x = x0 + (x1 - x0) * i as f64 / n as f64;
                let t = Time::from_tdb_seconds(x)?;
                let Some(c) = self.visual_check(&target, place, t, sky)? else {
                    continue;
                };
                if c.margin.is_finite() && out.is_none_or(|o| c.margin > o.1) {
                    let sa = self.altitude_azimuth(Body::Sun, place, t)?.altitude_deg;
                    out = Some((x, c.margin, sa));
                }
            }
            Ok(out)
        };
        // A morning sighting is of a body that rises during the night (after
        // the previous sunset) and is checked from its rising to sunrise; an
        // evening one of a body that sets during the night (before the next
        // sunrise), checked from sunset to its setting. Without these bounds
        // an evening star, up after sunset, would count as seen "in the
        // morning" of the next day.
        let mut morning = Vec::new();
        for &sr in &sunrises {
            let night = sunsets
                .iter()
                .rev()
                .find(|&&ss| ss < sr)
                .copied()
                .unwrap_or(sr - DAY);
            if !days.holds(night) {
                continue;
            }
            let r = rises.iter().rev().find(|&&r| r < sr && r > night).copied();
            morning.push(match r {
                Some(r) => best(r, sr)?,
                None => None,
            });
        }
        let mut evening = Vec::new();
        for &ss in &sunsets {
            let dawn = sunrises
                .iter()
                .find(|&&sr| sr > ss)
                .copied()
                .unwrap_or(ss + DAY);
            if !days.holds(dawn) {
                continue;
            }
            let s = sets.iter().find(|&&s| s > ss && s < dawn).copied();
            evening.push(match s {
                Some(s) => best(ss, s)?,
                None => None,
            });
        }
        let mut out = Vec::new();
        let mut push = |kind, (x, _m, alt): (f64, f64, f64)| -> Result<()> {
            if x >= x0 && x <= x1 {
                out.push(crate::heliacal::HeliacalEvent {
                    kind,
                    at: self.event_time(x)?,
                    sun_altitude_deg: alt,
                });
            }
            Ok(())
        };
        for (days, first, last) in [
            (
                &morning,
                HeliacalKind::MorningFirst,
                HeliacalKind::MorningLast,
            ),
            (
                &evening,
                HeliacalKind::EveningFirst,
                HeliacalKind::EveningLast,
            ),
        ] {
            let vis = |d: Option<(f64, f64, f64)>| d.filter(|o| o.1 > 0.0);
            for w in days.windows(2) {
                match (vis(w[0]), vis(w[1])) {
                    (None, Some(d)) => push(first, d)?,
                    (Some(d), None) => push(last, d)?,
                    _ => {}
                }
            }
        }
        out.sort_by(|p, q| p.at.time.tdb_seconds().total_cmp(&q.at.time.tdb_seconds()));
        Ok(out)
    }
}

/// Angular separation (degrees) of two horizontal directions.
fn separation(alt1: f64, az1: f64, alt2: f64, az2: f64) -> f64 {
    let (a1, a2) = (alt1.to_radians(), alt2.to_radians());
    let c = a1.sin() * a2.sin() + a1.cos() * a2.cos() * (az1 - az2).to_radians().cos();
    c.clamp(-1.0, 1.0).acos().to_degrees()
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn krisciunas_schaefer_table_2() {
        // KS91 Table 2: k = 0.172, Moon at Z = 60°, B_zen = 79.0 nL, sky
        // point on the Moon–zenith circle at Z = |60° − ρ|.
        let k = 0.172;
        let zm = 60f64.to_radians();
        for (alpha, rho, want_b, want_dv) in [
            (30.0, 60.0, 530.0, -2.22),
            (90.0, 90.0, 82.0, -0.71),
            (120.0, 30.0, 63.0, -0.58),
            (30.0, 5.0, 7216.0, f64::NAN),
        ] {
            let z = ((60.0f64 - rho).abs()).to_radians();
            let b = moonlight_nl(k, alpha, rho, zm, z);
            assert!((b / want_b - 1.0).abs() < 0.01, "α {alpha} ρ {rho}: {b}");
            if want_dv.is_finite() {
                let b0 = dark_sky_nl(79.0, k, z);
                let dv = -2.5 * ((b + b0) / b0).log10();
                assert!((dv - want_dv).abs() < 0.01, "α {alpha} ρ {rho}: ΔV {dv}");
            }
        }
        // KS91 eq. 1: 21.587 mag/arcsec² = 79.0 nL (Mauna Kea zenith).
        assert!((nanolamberts(21.587) - 79.0).abs() < 0.3);
        assert!((mag_arcsec2(nanolamberts(18.3)) - 18.3).abs() < 1e-12);
    }

    #[test]
    fn schaefer_1990_naked_eye_example() {
        // PASP 102, p. 215: F_s = 1, B = 136 nL, k = 0.3 → 6.05 at the zenith.
        let m = threshold_magnitude(136.0, 1.0) - extinction_mag(0.3, 0.0, 136.0);
        assert!((m - 6.05).abs() < 0.01, "{m}");
        // Brighter skies lower the limit monotonically; keener eyes raise it.
        assert!(threshold_magnitude(1e4, 1.0) < threshold_magnitude(100.0, 1.0));
        assert!(threshold_magnitude(100.0, 0.5) > threshold_magnitude(100.0, 1.0));
    }

    #[test]
    fn daylight_only_venus() {
        // Clear sky (k = 0.25), Sun 40° high, sky point 45° away at 50°
        // altitude: a blue sky of order 10⁸–10⁹ nL, in which the limit is
        // about −3 mag: Venus near greatest brilliancy (−4.6) is visible,
        // Jupiter (−2.5) and Sirius (−1.5) are not.
        let k = 0.25;
        let b = daylight_nl(k, 45.0, 50f64.to_radians(), 40f64.to_radians());
        assert!((1e8..2e9).contains(&b), "{b}");
        let z = 40f64.to_radians();
        let lim = threshold_magnitude(b, 1.0) - extinction_mag(k, z, b);
        assert!(lim > -4.4 && lim < -2.6, "{lim}");
        // Bright near the Sun, darker away from it.
        assert!(daylight_nl(k, 5.0, 0.7, 0.7) > 10.0 * daylight_nl(k, 90.0, 0.7, 0.7));
    }

    #[test]
    fn twilight_behaviour() {
        let k = 0.2;
        let z = 80f64.to_radians();
        // Darker as the Sun sinks; brighter towards the Sun; none at −18°.
        let b6 = twilight_nl(k, -6f64.to_radians(), 0.0, z);
        let b12 = twilight_nl(k, -12f64.to_radians(), 0.0, z);
        assert!(b6 > b12 && b12 > 0.0);
        assert!(twilight_nl(k, -12f64.to_radians(), 2.0, z) < b12);
        assert_eq!(twilight_nl(k, -19f64.to_radians(), 0.0, z), 0.0);
        // Air masses: 1 at the zenith; Rozenberg ≈ 40 at the horizon.
        assert!((airmass_extinction(0.0) - 1.0).abs() < 1e-4);
        assert!((airmass_extinction(core::f64::consts::FRAC_PI_2) - 40.0).abs() < 1e-9);
    }
}
