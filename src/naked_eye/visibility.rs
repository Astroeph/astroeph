//! Phase, illuminated fraction, elongation and apparent visual magnitude of
//! the planets.
//!
//! # Definitions
//!
//! With the planet seen at light-time `τ` (its position at `t − τ`) and the
//! Sun at `t − τ`: `r` = Sun–planet and `Δ` = observer–planet distances
//! (AU), phase angle `α` = angle Sun–planet–observer, illuminated fraction
//! `k = (1 + cos α)/2`, elongation `ψ` = angle Sun–observer–planet.
//!
//! # Magnitudes
//!
//! V-band magnitudes follow A. Mallama and J. L. Hilton, "Computing apparent
//! planetary magnitudes for The Astronomical Almanac", *Astronomy and
//! Computing* 25 (2018) 10, equations 2–17, each within its stated range of
//! phase angle (outside it the magnitude is `None`):
//!
//! * Mercury Eq. 2 (2° < α < 170°); Venus Eq. 3 (α ≤ 163.7°) and Eq. 4
//!   (163.7° < α < 179°); Mars Eq. 6 (α ≤ 50°) and Eq. 7 (to 120°) **without**
//!   the rotational and seasonal corrections L(λe), L(Ls) (tabulated in the
//!   Mars paper, ±0.1 mag; not reproduced here); Jupiter Eq. 8 (α ≤ 12°) and
//!   Eq. 9 (12° < α < 130°).
//! * Saturn: with rings, Eq. 10 (α < 6.5°, ring tilt β < 27°), β = √(βE βS)
//!   from the planetocentric latitudes of Earth and Sun on Saturn (0 when of
//!   opposite sign); globe alone, Eq. 11 (α ≤ 6.5°) and Eq. 12 (6° < α <
//!   150°).
//! * Uranus Eq. 14 (Earth-visible α ≤ 3.5°) and Eq. 15 (to 154°), with φ′ the mean of the
//!   absolute planetographic sub-Earth and sub-solar latitudes (Eq. 13,
//!   f = 0.0022927). Neptune Eq. 16 (by calendar year) and, after 2000,
//!   Eq. 17 (1.9° < α < 133°).
//!
//! # New-crescent visibility
//!
//! B. D. Yallop, *A Method for Predicting the First Sighting of the New
//! Crescent Moon*, HM Nautical Almanac Office Technical Note 69 (1997, rev.
//! 1998): at the best time `T_b = T_s + (4/9)·Lag` (sunset plus four ninths of
//! the sunset-to-moonset interval; Eq. 4.1), with geocentric airless
//! quantities ARCL (Sun–Moon elongation), ARCV (Moon − Sun altitude), DAZ
//! (Sun − Moon azimuth), Moon horizontal parallax `π` and altitude `h`:
//! `SD = 0.27245 π`, `SD′ = SD (1 + sin h sin π)`, `W′ = SD′ (1 − cos ARCL)`
//! (arcmin; Eq. 3.8–3.10) and
//! `q = (ARCV − (11.8371 − 6.3226 W′ + 0.7319 W′² − 0.1018 W′³)) / 10`
//! (Eq. 6.1), graded A–F by Table 5. Morning (old Moon) visibility uses
//! sunrise and moonrise symmetrically.
//!
//! M. Sh. Odeh, "New criterion for lunar crescent visibility", *Experimental
//! Astronomy* 18 (2004) 39–64, §5: at the same best time, with the
//! **topocentric** airless arc of vision ARCV and topocentric crescent
//! width W (arcmin),
//! `V = ARCV − (−0.1018 W³ + 0.7319 W² − 6.3226 W + 7.1651)` (Eq. 2);
//! zone A (V ≥ 5.65) visible by naked eye, B (2 ≤ V < 5.65) visible by
//! optical aid and could be seen by naked eye, C (−0.96 ≤ V < 2) optical
//! aid only, D (V < −0.96) not visible even by optical aid. Here
//! `W = SD (1 − cos ARCL)` with the topocentric semi-diameter and
//! topocentric elongation ARCL.
//!
//! # Sun, Moon, Pluto; apparent diameters
//!
//! * Sun: `V = −26.76 + 5 log₁₀ Δ` (Δ in AU), from the Sun's apparent V
//!   magnitude at 1 AU, C. N. A. Willmer, *ApJS* 236:47 (2018), Table 3.
//! * Moon: `V = 0.21 + 5 log₁₀(r Δ) + 0.026 |α| + 4.0×10⁻⁹ α⁴` (α in
//!   degrees), C. W. Allen, *Astrophysical Quantities*, 3rd ed. (1973) §68.
//! * Pluto: no magnitude formula in Mallama & Hilton (`None`).
//! * Angular diameter `2 asin(R / Δ)` with the equatorial radius R of the
//!   IAU WGCCRE 2015 report (Archinal et al. 2018): Sun 695 700 km (IAU 2015
//!   B3), Mercury 2440.53, Venus 6051.8, Moon 1737.4, Mars 3396.19, Jupiter
//!   71 492, Saturn 60 268 (globe), Uranus 25 559, Neptune 24 764, Pluto
//!   1188.3 km.
//! * Minor planets ([`Body::ASTEROIDS`] and
//!   [`Body::named_asteroids`]): the IAU H–G system
//!   ([`SmallBodyMagnitude`]) with H, G and diameters from the JPL
//!   Small-Body Database (retrieved 2026-12-16 and 2026-12-19). Real
//!   asteroids vary by a few tenths as they turn (Eros by over one),
//!   Chiron also by its own activity.
//! * Diameters the database does not list: Eris 2326 km (B. Sicardy et al.,
//!   *Nature* 478 (2011) 493), Sedna 995 km (A. Pál et al., *A&A* 541 (2012)
//!   L6), Haumea 1595 km, of a sphere as large (T. Müller et al.,
//!   *Icarus* 334 (2019) 39), Makemake
//!   1434 km at its equator (M. E. Brown, *ApJL* 767 (2013) L7), Quaoar
//!   1086 km (C. L. Pereira et al., *A&A* 673 (2023) L4), Orcus 917 km
//!   (S. Fornasier et al., *A&A* 555 (2013) A15), Nessus 57 km (R. Duffard et
//!   al., *A&A* 564 (2014) A92).
//!
//! Pole directions (ICRF) for Saturn and Uranus: IAU WGCCRE 2015 report,
//! B. A. Archinal et al., *Celest. Mech. Dyn. Astron.* 130:22 (2018).

use crate::riseset::{EventKind, RiseSetOptions};
use crate::smallbody::SmallBodyMagnitude;
use crate::{
    AU_KM, Body, Correction, Engine, Error, Place, Result, SPEED_OF_LIGHT_KM_S, Time, frames,
    precnut,
};

/// Geometric circumstances and brightness of a body seen from the Earth's
/// centre.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Appearance {
    /// Phase angle Sun–planet–Earth, degrees.
    pub phase_angle_deg: f64,
    /// Illuminated fraction of the disc, 0–1.
    pub illuminated_fraction: f64,
    /// Elongation Sun–Earth–planet, degrees.
    pub elongation_deg: f64,
    /// Sun–planet distance, AU.
    pub sun_distance_au: f64,
    /// Earth–planet distance, AU.
    pub earth_distance_au: f64,
    /// Apparent V magnitude (Saturn: with rings where Eq. 10 applies,
    /// otherwise the globe), `None` outside the published formula's range.
    pub magnitude: Option<f64>,
    /// Saturn only: the globe without rings.
    pub saturn_globe_magnitude: Option<f64>,
    /// Apparent equatorial diameter of the disc (Saturn: globe), arcseconds;
    /// 0 for the few asteroids whose size is not known.
    pub angular_diameter_arcsec: f64,
}

/// Equatorial radius, km (IAU WGCCRE 2015; Sun: IAU 2015 B3). Minor
/// planets: half the diameter in the sources named in this module.
pub fn equatorial_radius_km(body: Body) -> Option<f64> {
    Some(match body.canonical() {
        Body::Sun => 695_700.0,
        Body::Mercury => 2_440.53,
        Body::Venus => 6_051.8,
        Body::Moon => 1_737.4,
        Body::Earth => 6_378.137,
        Body::Mars => 3_396.19,
        Body::Jupiter => 71_492.0,
        Body::Saturn => 60_268.0,
        Body::Uranus => 25_559.0,
        Body::Neptune => 24_764.0,
        Body::Pluto => 1_188.3,
        Body::Chiron => 83.0,
        Body::Ceres => 469.7,
        Body::Pallas => 256.5,
        Body::Juno => 123.3,
        Body::Vesta => 261.4,
        Body::Pholus => 95.0,
        Body::Eris => 1_163.0,
        Body::Sedna => 497.5,
        Body::Haumea => 797.5,
        Body::Makemake => 717.0,
        Body::Quaoar => 543.0,
        Body::Orcus => 458.5,
        Body::Nessus => 28.5,
        Body::Chariklo => 151.0,
        Body::Eros => 8.42,
        Body::Psyche => 111.0,
        Body::Hygiea => 203.56,
        Body::Astraea => 53.3495,
        Body::AsteroidLilith => 10.246,
        b => return b.asteroid().map(|a| a.4 / 2.0).filter(|r| *r > 0.0),
    })
}

/// Brightness parameters (H, G) of the minor planets.
fn absolute_magnitude(body: Body) -> Option<SmallBodyMagnitude> {
    // Where the database lists no G, the IAU default 0.15.
    let (h, g) = match body {
        Body::Chiron => (5.54, 0.15),
        Body::Ceres => (3.34, 0.12),
        Body::Pallas => (4.12, 0.11),
        Body::Juno => (5.19, 0.32),
        Body::Vesta => (3.25, 0.32),
        Body::Pholus => (7.07, 0.15),
        Body::Eris => (-1.26, 0.15),
        Body::Sedna => (1.5, 0.15),
        Body::Haumea => (0.14, 0.15),
        Body::Makemake => (-0.25, 0.15),
        Body::Quaoar => (2.41, 0.15),
        Body::Orcus => (2.13, 0.15),
        Body::Nessus => (9.57, 0.15),
        Body::Chariklo => (6.55, 0.15),
        Body::Eros => (10.4, 0.46),
        Body::Psyche => (6.2, 0.2),
        Body::Hygiea => (5.65, 0.15),
        Body::Astraea => (6.95, 0.15),
        Body::AsteroidLilith => (11.36, 0.15),
        b => b.asteroid().map(|a| (a.2, a.3))?,
    };
    Some(SmallBodyMagnitude::HG { h, g })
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
fn angle_deg(a: [f64; 3], b: [f64; 3]) -> f64 {
    let c = [
        a[1] * b[2] - a[2] * b[1],
        a[2] * b[0] - a[0] * b[2],
        a[0] * b[1] - a[1] * b[0],
    ];
    norm(c).atan2(dot(a, b)).to_degrees()
}

/// North pole (unit vector, ICRF) of Saturn or Uranus at `t_cent` Julian
/// centuries TDB from J2000 (Archinal et al. 2018).
fn pole(body: Body, t_cent: f64) -> [f64; 3] {
    let (ra, dec): (f64, f64) = match body {
        Body::Saturn => (40.589 - 0.036 * t_cent, 83.537 - 0.004 * t_cent),
        _ => (257.311, -15.175),
    };
    let (sa, ca) = ra.to_radians().sin_cos();
    let (sd, cd) = dec.to_radians().sin_cos();
    [cd * ca, cd * sa, sd]
}

/// Latitude (degrees) of direction `v` on a body with pole `p`.
fn latitude(p: [f64; 3], v: [f64; 3]) -> f64 {
    (dot(p, v) / norm(v)).clamp(-1.0, 1.0).asin().to_degrees()
}

fn poly(x: f64, c: &[f64]) -> f64 {
    c.iter().rev().fold(0.0, |acc, &k| acc * x + k)
}

impl Engine {
    /// Phase, illumination, elongation, magnitude and apparent diameter of
    /// the Sun, the Moon, a planet (Mercury to Pluto) or a minor planet
    /// ([`Body::ASTEROIDS`], [`Body::named_asteroids`]) seen from the Earth's
    /// centre at `t`.
    pub fn appearance(&self, body: Body, t: Time) -> Result<Appearance> {
        let body = body.canonical();
        let radius = match equatorial_radius_km(body) {
            Some(r) if body != Body::Earth => r,
            None if absolute_magnitude(body).is_some() => 0.0,
            _ => {
                return Err(Error::OutOfRange(
                    "appearance is defined for the Sun, Moon, Mercury to Pluto and named asteroids",
                ));
            }
        };
        if body == Body::Sun {
            let d = self
                .sight(Body::Sun, Body::Earth, t, Correction::LightTime)?
                .distance_km();
            return Ok(Appearance {
                phase_angle_deg: 0.0,
                illuminated_fraction: 1.0,
                elongation_deg: 0.0,
                sun_distance_au: 0.0,
                earth_distance_au: d / AU_KM,
                magnitude: Some(-26.76 + 5.0 * (d / AU_KM).log10()),
                saturn_globe_magnitude: None,
                angular_diameter_arcsec: diameter_arcsec(radius, d),
            });
        }
        let geo = self
            .sight(body, Body::Earth, t, Correction::LightTime)?
            .position;
        let earth = self
            .state(Body::Earth, Body::SolarSystemBarycenter, t)?
            .position;
        let delta = norm(geo);
        let emit = t.add_seconds(-delta / SPEED_OF_LIGHT_KM_S)?;
        let sun = self
            .state(Body::Sun, Body::SolarSystemBarycenter, emit)?
            .position;
        let planet = [earth[0] + geo[0], earth[1] + geo[1], earth[2] + geo[2]];
        let to_sun = sub(sun, planet);
        let to_earth = [-geo[0], -geo[1], -geo[2]];
        let alpha = angle_deg(to_sun, to_earth);
        // Elongation as seen: both directions apparent (aberration and
        // deflection included).
        let sun_app = self
            .sight(Body::Sun, Body::Earth, t, Correction::Apparent)?
            .position;
        let planet_app = self
            .sight(body, Body::Earth, t, Correction::Apparent)?
            .position;
        let (r, d) = (norm(to_sun) / AU_KM, delta / AU_KM);
        let base = 5.0 * (r * d).log10();
        let a = alpha;
        let tc = t.tt_centuries();
        let mut globe = None;
        let magnitude = match body {
            Body::Mercury => (a > 2.0 && a < 170.0).then(|| {
                base + poly(
                    a,
                    &[
                        -0.613,
                        6.3280e-02,
                        -1.6336e-03,
                        3.3644e-05,
                        -3.4265e-07,
                        1.6893e-09,
                        -3.0334e-12,
                    ],
                )
            }),
            Body::Venus => {
                if a <= 163.7 {
                    Some(base + poly(a, &[-4.384, -1.044e-03, 3.687e-04, -2.814e-06, 8.938e-09]))
                } else if a < 179.0 {
                    Some(base + poly(a, &[236.05828, -2.81914, 8.39034e-03]))
                } else {
                    None
                }
            }
            Body::Mars => {
                if a <= 50.0 {
                    Some(base + poly(a, &[-1.601, 0.02267, -0.0001302]))
                } else if a <= 120.0 {
                    Some(base + poly(a, &[-0.367, -0.02573, 0.0003445]))
                } else {
                    None
                }
            }
            Body::Jupiter => {
                if a <= 12.0 {
                    Some(base + poly(a, &[-9.395, -3.7e-04, 6.16e-04]))
                } else if a < 130.0 {
                    let x = a / 180.0;
                    Some(
                        base - 9.428
                            - 2.5 * poly(x, &[1.0, -1.507, -0.363, -0.062, 2.809, -1.876]).log10(),
                    )
                } else {
                    None
                }
            }
            Body::Saturn => {
                let p = pole(Body::Saturn, tc);
                let be = latitude(p, to_earth);
                let bs = latitude(p, to_sun);
                globe = if a <= 6.5 {
                    Some(base + poly(a, &[-8.95, -3.7e-04, 6.16e-04]))
                } else if a < 150.0 {
                    Some(base + poly(a, &[-8.94, 2.446e-4, 2.672e-4, -1.505e-6, 4.767e-9]))
                } else {
                    None
                };
                let beta = if be * bs > 0.0 { (be * bs).sqrt() } else { 0.0 };
                if a < 6.5 && beta < 27.0 {
                    let sb = beta.to_radians().sin();
                    Some(base - 8.914 - 1.825 * sb + 0.026 * a - 0.378 * sb * (-2.25 * a).exp())
                } else {
                    globe
                }
            }
            Body::Uranus => {
                let p = pole(Body::Uranus, tc);
                let f: f64 = 0.0022927;
                let graphic = |lat: f64| {
                    (lat.to_radians().tan() / ((1.0 - f) * (1.0 - f)))
                        .atan()
                        .to_degrees()
                };
                let phi = (graphic(latitude(p, to_earth)).abs()
                    + graphic(latitude(p, to_sun)).abs())
                    / 2.0;
                // Eq. 14 covers every phase angle seen from the Earth
                // (≤ 3.2°); Eq. 15 is the supplement for larger angles.
                if a <= 3.5 {
                    Some(base - 7.110 - 8.4e-04 * phi)
                } else if a <= 154.0 {
                    Some(base - 7.110 - 8.4e-04 * phi + 6.587e-3 * a + 1.045e-4 * a * a)
                } else {
                    None
                }
            }
            Body::Moon => Some(0.21 + base + 0.026 * a + 4.0e-9 * a.powi(4)),
            Body::Pluto => None,
            b if absolute_magnitude(b).is_some() => {
                absolute_magnitude(b).and_then(|m| m.magnitude(r, d, a).ok())
            }
            _ => {
                // Neptune: Eq. 16 by Common Era year, Eq. 17 for large α.
                let year = 2000.0 + tc * 100.0;
                if a > 1.9 {
                    (year > 2000.0 && a < 133.0)
                        .then_some(base - 7.00 + 7.944e-3 * a + 9.617e-5 * a * a)
                } else if year < 1980.0 {
                    Some(base - 6.89)
                } else if year <= 2000.0 {
                    Some(base - 6.89 - 0.0054 * (year - 1980.0))
                } else {
                    Some(base - 7.00)
                }
            }
        };
        Ok(Appearance {
            phase_angle_deg: alpha,
            illuminated_fraction: (1.0 + alpha.to_radians().cos()) / 2.0,
            elongation_deg: angle_deg(sun_app, planet_app),
            sun_distance_au: r,
            earth_distance_au: d,
            magnitude,
            saturn_globe_magnitude: globe,
            angular_diameter_arcsec: diameter_arcsec(radius, delta),
        })
    }
}

fn diameter_arcsec(radius_km: f64, distance_km: f64) -> f64 {
    2.0 * (radius_km / distance_km)
        .clamp(-1.0, 1.0)
        .asin()
        .to_degrees()
        * 3600.0
}

/// Yallop's visibility categories (Technical Note 69, Table 5).
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
pub enum YallopCategory {
    /// q > +0.216: easily visible (ARCL ≥ 12°).
    A,
    /// Visible under perfect conditions.
    B,
    /// May need optical aid to find the crescent.
    C,
    /// Will need optical aid to find the crescent.
    D,
    /// Not visible with a telescope (ARCL ≤ 8.5°).
    E,
    /// Not visible, below the Danjon limit (ARCL ≤ 8°).
    F,
}

impl YallopCategory {
    /// Category for a q value.
    pub fn from_q(q: f64) -> YallopCategory {
        if q > 0.216 {
            YallopCategory::A
        } else if q > -0.014 {
            YallopCategory::B
        } else if q > -0.160 {
            YallopCategory::C
        } else if q > -0.232 {
            YallopCategory::D
        } else if q > -0.293 {
            YallopCategory::E
        } else {
            YallopCategory::F
        }
    }
}

/// Odeh's visibility zones (Experimental Astronomy 18 (2004), Eq. 2).
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
pub enum OdehZone {
    /// V ≥ 5.65: visible by naked eye.
    A,
    /// 2 ≤ V < 5.65: visible by optical aid, could be seen by naked eye.
    B,
    /// −0.96 ≤ V < 2: visible by optical aid only.
    C,
    /// V < −0.96: not visible even by optical aid.
    D,
}

impl OdehZone {
    /// Zone for a V value.
    pub fn from_v(v: f64) -> OdehZone {
        if v >= 5.65 {
            OdehZone::A
        } else if v >= 2.0 {
            OdehZone::B
        } else if v >= -0.96 {
            OdehZone::C
        } else {
            OdehZone::D
        }
    }
}

/// Odeh's crescent quantities at one instant (all topocentric, airless).
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct OdehCrescent {
    /// The instant.
    pub time: Time,
    /// Moon − Sun altitude, degrees.
    pub arcv_deg: f64,
    /// Sun − Moon azimuth, degrees.
    pub daz_deg: f64,
    /// Sun–Moon elongation, degrees.
    pub arcl_deg: f64,
    /// Crescent width W, arcmin.
    pub width_arcmin: f64,
    /// Odeh's V.
    pub v: f64,
    /// Odeh's zone.
    pub zone: OdehZone,
}

/// Evening (new crescent after sunset) or morning (old crescent before
/// sunrise).
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
pub enum CrescentSession {
    /// After sunset.
    Evening,
    /// Before sunrise.
    Morning,
}

/// Crescent-visibility circumstances for one evening or morning.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct CrescentVisibility {
    /// Sunset (evening) or sunrise (morning).
    pub sun_event: Time,
    /// Moonset (evening) or moonrise (morning).
    pub moon_event: Time,
    /// Interval between them, minutes.
    pub lag_minutes: f64,
    /// Yallop's best time.
    pub best_time: Time,
    /// Geocentric Sun–Moon elongation at best time, degrees.
    pub arcl_deg: f64,
    /// Geocentric Moon − Sun altitude (airless), degrees.
    pub arcv_deg: f64,
    /// Sun − Moon azimuth, degrees.
    pub daz_deg: f64,
    /// Moon horizontal parallax, arcmin.
    pub parallax_arcmin: f64,
    /// Topocentric crescent width W′, arcmin.
    pub width_arcmin: f64,
    /// Yallop's q.
    pub q: f64,
    /// Yallop's category.
    pub category: YallopCategory,
}

impl Engine {
    /// Geocentric (airless, apparent) altitude, azimuth (degrees) and
    /// distance (km) of `body` for the place `obs`.
    fn geocentric_altaz(
        &self,
        body: Body,
        obs: &Place,
        t: Time,
    ) -> Result<(f64, f64, f64, [f64; 3])> {
        let s = self.sight(body, Body::Earth, t, Correction::Apparent)?;
        let tc = t.tt_centuries();
        let (ut1a, ut1b) = t.ut1_jd_with(&self.delta_t);
        let ((dpsi, deps), gast) = precnut::nutation_and_gast(ut1a, ut1b, tc);
        let npb = precnut::bias_precession_nutation_matrix(tc, dpsi, deps);
        let v = frames::apply(&npb, s.position);
        let dist = norm(v);
        let ra = v[1].atan2(v[0]);
        let dec = (v[2] / dist).asin();
        let h = gast + obs.longitude_deg.to_radians() - ra;
        let (sp, cp) = obs.latitude_deg.to_radians().sin_cos();
        let (sd, cd) = dec.sin_cos();
        let (sh, ch) = h.sin_cos();
        let alt = (sp * sd + cp * cd * ch).clamp(-1.0, 1.0).asin();
        let az = (-cd * sh).atan2(sd * cp - cd * sp * ch);
        Ok((alt.to_degrees(), az.to_degrees(), dist, s.position))
    }

    /// Yallop crescent visibility for the first sunset (or sunrise) after
    /// `start` (within 36 hours). `None` if the Moon sets before the Sun (or
    /// rises after it), or if either event does not happen (polar regions).
    pub fn crescent_visibility(
        &self,
        place: &Place,
        start: Time,
        session: CrescentSession,
    ) -> Result<Option<CrescentVisibility>> {
        let opts = RiseSetOptions::default();
        let end = start.add_seconds(36.0 * 3600.0)?;
        let (sun_kind, moon_kind) = match session {
            CrescentSession::Evening => (EventKind::Set, EventKind::Set),
            CrescentSession::Morning => (EventKind::Rise, EventKind::Rise),
        };
        let Some(sun) = self
            .rise_set(Body::Sun, place, start, end, &opts)?
            .into_iter()
            .find(|e| e.kind == sun_kind)
        else {
            return Ok(None);
        };
        let ts = sun.time.tdb_seconds();
        // The Moon event nearest the Sun event on the visible side.
        let moon_events = self.rise_set(
            Body::Moon,
            place,
            sun.time.add_seconds(-12.0 * 3600.0)?,
            sun.time.add_seconds(12.0 * 3600.0)?,
            &opts,
        )?;
        let moon = match session {
            CrescentSession::Evening => moon_events
                .iter()
                .find(|e| e.kind == moon_kind && e.time.tdb_seconds() > ts),
            CrescentSession::Morning => moon_events
                .iter()
                .rev()
                .find(|e| e.kind == moon_kind && e.time.tdb_seconds() < ts),
        };
        let Some(moon) = moon else { return Ok(None) };
        let tm = moon.time.tdb_seconds();
        let lag = (tm - ts).abs();
        if lag > 12.0 * 3600.0 {
            return Ok(None);
        }
        let best = Time::from_tdb_seconds(ts + (tm - ts) * 4.0 / 9.0)?;
        let (hs, azs, _, sv) = self.geocentric_altaz(Body::Sun, place, best)?;
        let (hm, azm, dm, mv) = self.geocentric_altaz(Body::Moon, place, best)?;
        let arcl = angle_deg(sv, mv);
        let arcv = hm - hs;
        let daz = ((azs - azm + 540.0).rem_euclid(360.0)) - 180.0;
        let pi = (6378.14 / dm).asin(); // radians
        let sd = 0.27245 * pi.to_degrees() * 60.0;
        let sdp = sd * (1.0 + hm.to_radians().sin() * pi.sin());
        let w = sdp * (1.0 - arcl.to_radians().cos());
        let q = (arcv - (11.8371 - 6.3226 * w + 0.7319 * w * w - 0.1018 * w * w * w)) / 10.0;
        Ok(Some(CrescentVisibility {
            sun_event: sun.time,
            moon_event: moon.time,
            lag_minutes: lag / 60.0,
            best_time: best,
            arcl_deg: arcl,
            arcv_deg: arcv,
            daz_deg: daz,
            parallax_arcmin: pi.to_degrees() * 60.0,
            width_arcmin: w,
            q,
            category: YallopCategory::from_q(q),
        }))
    }

    /// Odeh's criterion quantities for `place` at the instant `t`
    /// (normally the best time of [`Engine::crescent_visibility`]).
    pub fn odeh_crescent(&self, place: &Place, t: Time) -> Result<OdehCrescent> {
        let sun = self.altitude_azimuth(Body::Sun, place, t)?;
        let moon = self.altitude_azimuth(Body::Moon, place, t)?;
        let (hs, hm) = (
            sun.altitude_deg.to_radians(),
            moon.altitude_deg.to_radians(),
        );
        let dazr = (sun.azimuth_deg - moon.azimuth_deg).to_radians();
        let c = hs.sin() * hm.sin() + hs.cos() * hm.cos() * dazr.cos();
        let arcl = c.clamp(-1.0, 1.0).acos().to_degrees();
        // Topocentric semi-diameter with Yallop's ratio k = 0.27245 of the
        // Earth's equatorial radius 6378.14 km.
        let sd = (0.27245 * 6378.14 / moon.distance_km).asin().to_degrees() * 60.0;
        let w = sd * (1.0 - arcl.to_radians().cos());
        let arcv = moon.altitude_deg - sun.altitude_deg;
        let v = arcv - (-0.1018 * w * w * w + 0.7319 * w * w - 6.3226 * w + 7.1651);
        Ok(OdehCrescent {
            time: t,
            arcv_deg: arcv,
            daz_deg: ((sun.azimuth_deg - moon.azimuth_deg + 540.0).rem_euclid(360.0)) - 180.0,
            arcl_deg: arcl,
            width_arcmin: w,
            v,
            zone: OdehZone::from_v(v),
        })
    }

    /// Odeh's criterion at Yallop's best time for the first sunset (or
    /// sunrise) after `start`; `None` when [`Engine::crescent_visibility`]
    /// is `None`.
    pub fn crescent_visibility_odeh(
        &self,
        place: &Place,
        start: Time,
        session: CrescentSession,
    ) -> Result<Option<OdehCrescent>> {
        match self.crescent_visibility(place, start, session)? {
            Some(c) => Ok(Some(self.odeh_crescent(place, c.best_time)?)),
            None => Ok(None),
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn polynomial_and_poles() {
        assert_eq!(poly(2.0, &[1.0, 2.0, 3.0]), 1.0 + 4.0 + 12.0);
        let p = pole(Body::Saturn, 0.0);
        assert!((norm(p) - 1.0).abs() < 1e-15);
        assert!((latitude(p, p) - 90.0).abs() < 1e-9);
    }
}
