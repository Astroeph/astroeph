//! Transits of Mercury and Venus: the planet crossing the Sun's disc.
//!
//! # Method
//!
//! A transit can happen only at an inferior conjunction, when the planet
//! overtakes the Earth on its way round the Sun. These are found from the
//! two heliocentric longitudes, whose difference only grows. Around each,
//! the apparent separation `s` of the centres of planet and Sun is followed;
//! with the semi-diameters `S` (Sun) and `P` (planet) there is a transit if
//! the least `s` is below `S + P`. The contacts are the roots of `s = S + P`
//! (I and IV) and of `s = S − P` (II and III); a grazing transit has only
//! the first two. From a place on the Earth the same is done with
//! topocentric places: the contacts then move by up to some minutes.
//!
//! # Sources
//!
//! * Definition of the contacts and of greatest transit: F. Espenak, NASA
//!   GSFC, *Key to Catalog of Transits*; *Explanatory Supplement to the
//!   Astronomical Almanac*, 3rd ed. (2013) ch. 11.
//! * Sun's semi-diameter 959.63″ at 1 AU: A. Auwers, *Astron. Nachr.* 128
//!   (1891) 361, the value of the almanacs and of NASA's catalogues. It is
//!   nearer to what transits themselves show (960.12″: M. Emilio et al.,
//!   *ApJ* 750 (2012) 135) than the IAU's nominal radius used elsewhere in
//!   this library (959.22″).
//! * Semi-diameter of Venus 8.41″ at 1 AU, the top of its clouds, not the
//!   solid surface (8.34″): J. Meeus, *Astronomical Algorithms*, 2nd ed.
//!   ch. 55, for transits and occultations. Mercury:
//!   [`equatorial_radius_km`].
//! * Tests: F. Espenak, NASA GSFC, *Seven Century Catalog of Mercury
//!   Transits* and *Six Millennium Catalog of Venus Transits*.

use crate::eclipses::EclipsePhase;
use crate::ephemeris::state::cross;
use crate::events::bounds;
use crate::search::{
    Minimum, brent, minimize_smooth, minimum_held, reach, root_after, root_before,
};
use crate::visibility::equatorial_radius_km;
use crate::{Body, Correction, Engine, Error, EventKind, EventTime, Place, Result, Time};

const DAY: f64 = 86_400.0;

/// 959.63″ at 1 AU, km.
const SUN_RADIUS_KM: f64 = 695_989.2;

/// Venus with its clouds: 8.41″ at 1 AU, km.
const VENUS_RADIUS_KM: f64 = 6_099.5;

/// The most that a place on the Earth can see the planet shifted against the
/// Sun, radians (Venus: 34″ − 9″), with a margin.
const PARALLAX: f64 = 40.0 / 3600.0 * core::f64::consts::PI / 180.0;

/// Mercury or Venus crossing the Sun's disc.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Transit {
    /// Mercury or Venus.
    pub planet: Body,
    /// Greatest transit: the planet closest to the centre of the Sun.
    pub greatest: EventTime,
    /// Distance between the two centres then, arcseconds.
    pub separation_arcsec: f64,
    /// The same in units of the Sun's semi-diameter (0 = across the centre,
    /// 1 = along the edge).
    pub separation_sun_radii: f64,
    /// From the first touch of the discs to the last (contacts I and IV).
    pub exterior: EclipsePhase,
    /// While the whole planet is in front of the Sun (contacts II and III);
    /// `None` if it only grazes the edge.
    pub interior: Option<EclipsePhase>,
}

/// A transit as seen from one place.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct LocalTransit {
    /// Times and separation as seen from the place.
    pub transit: Transit,
    /// Sun's airless altitude at contact I, degrees.
    pub sun_altitude_begin_deg: f64,
    /// Sun's airless altitude at greatest transit, degrees.
    pub sun_altitude_deg: f64,
    /// Sun's airless altitude at contact IV, degrees.
    pub sun_altitude_end_deg: f64,
    /// `true` if the Sun is up during some of the transit.
    pub visible: bool,
}

/// Separation of the centres and the two semi-diameters, radians.
struct Discs {
    separation: f64,
    sun: f64,
    planet: f64,
}

impl Engine {
    fn discs(&self, planet: Body, place: Option<&Place>, x: f64) -> Result<Discs> {
        let t = Time::from_tdb_seconds(x)?;
        let see = |b: Body, radius: f64| -> Result<([f64; 3], f64)> {
            let s = match place {
                None => self.sight(b, Body::Earth, t, Correction::Apparent)?,
                Some(p) => self.sight_at(b, p, t, Correction::Apparent)?,
            };
            Ok((s.position, (radius / s.distance_km()).asin()))
        };
        let radius = match planet {
            Body::Venus => VENUS_RADIUS_KM,
            _ => equatorial_radius_km(planet).unwrap_or(0.0),
        };
        let ((p, planet), (s, sun)) = (see(planet, radius)?, see(Body::Sun, SUN_RADIUS_KM)?);
        let n = cross(p, s);
        Ok(Discs {
            separation: (n[0] * n[0] + n[1] * n[1] + n[2] * n[2])
                .sqrt()
                .atan2(p[0] * s[0] + p[1] * s[1] + p[2] * s[2]),
            sun,
            planet,
        })
    }

    /// Inferior conjunctions of the planet between `x0` and `x1` (TDB
    /// seconds): equal heliocentric longitudes of planet and Earth.
    fn inferior_conjunctions(&self, planet: Body, x0: f64, x1: f64) -> Result<Vec<f64>> {
        // How far the planet is ahead of the Earth, degrees in [−180, 180).
        let ahead = |x: f64| -> Result<f64> {
            let t = Time::from_tdb_seconds(x)?;
            let lon = |b| -> Result<f64> {
                Ok(self.state(b, Body::Sun, t)?.ecliptic_j2000().longitude_deg)
            };
            Ok((lon(planet)? - lon(Body::Earth)? + 180.0).rem_euclid(360.0) - 180.0)
        };
        // It gains at most 5.4° (Mercury) or 0.7° (Venus) a day, and two
        // conjunctions are at least 104 or 576 days apart.
        let (step, gap) = match planet {
            Body::Mercury => (12.0 * DAY, 95.0 * DAY),
            _ => (60.0 * DAY, 550.0 * DAY),
        };
        let mut out = Vec::new();
        let (mut xa, mut a) = (x0, ahead(x0)?);
        while xa < x1 {
            let xb = (xa + step).min(x1);
            if xb <= xa {
                return Err(Error::OutOfRange("search step too small"));
            }
            let b = ahead(xb)?;
            if a < 0.0 && b >= 0.0 {
                let x = brent(ahead, xa, xb, a, b, 60.0)?;
                out.push(x);
                xa = (x + gap).min(x1);
                a = ahead(xa)?;
            } else {
                (xa, a) = (xb, b);
            }
        }
        Ok(out)
    }

    /// The transit at the moment of least separation near `x`, if there is
    /// one and that moment is between `x0` and `x1`.
    fn transit_near(
        &self,
        planet: Body,
        place: Option<&Place>,
        x: f64,
        (x0, x1): (f64, f64),
    ) -> Result<Option<Transit>> {
        let off = |x: f64| Ok(self.discs(planet, place, x)?.separation.powi(2));
        const HALF: f64 = 0.4 * DAY;
        let found = minimize_smooth(off, x - HALF, x + HALF, x);
        let Minimum::At(greatest) = minimum_held(found, off, x, HALF)? else {
            return Ok(None);
        };
        if greatest < x0 || greatest > x1 {
            return Ok(None);
        }
        let d = self.discs(planet, place, greatest)?;
        if d.separation >= d.sun + d.planet {
            return Ok(None);
        }
        let phase = |side: f64| -> Result<EclipsePhase> {
            let f = |x: f64| -> Result<f64> {
                let d = self.discs(planet, place, x)?;
                Ok(d.separation - (d.sun + side * d.planet))
            };
            Ok(EclipsePhase {
                begin: self.event_time(root_before(f, greatest)?)?,
                end: self.event_time(root_after(f, greatest)?)?,
            })
        };
        Ok(Some(Transit {
            planet,
            greatest: self.event_time(greatest)?,
            separation_arcsec: d.separation.to_degrees() * 3600.0,
            separation_sun_radii: d.separation / d.sun,
            exterior: phase(1.0)?,
            interior: if d.separation < d.sun - d.planet {
                Some(phase(-1.0)?)
            } else {
                None
            },
        }))
    }

    /// Transits with greatest transit between `start` and `end`.
    fn transits_from(
        &self,
        planet: Body,
        place: Option<&Place>,
        start: Time,
        end: Time,
    ) -> Result<Vec<Transit>> {
        let planet = planet.canonical();
        if !matches!(planet, Body::Mercury | Body::Venus) {
            return Err(Error::OutOfRange(
                "only Mercury and Venus can pass in front of the Sun",
            ));
        }
        let (x0, x1) = bounds(start, end)?;
        let mut out = Vec::new();
        // A day beyond the span asked for, or as far as the ephemeris goes.
        let probe = |x: f64| self.discs(planet, place, x).map(|_| ());
        let (from, to) = (reach(probe, x0, -DAY)?, reach(probe, x1, DAY)?);
        let mut near = self.inferior_conjunctions(planet, from, to)?;
        // Where the ephemeris ends just short of a conjunction, the greatest
        // transit may still be inside. (A planet beyond the Sun is near a
        // superior conjunction instead.)
        let in_front = |x: f64| -> Result<bool> {
            let t = Time::from_tdb_seconds(x)?;
            let far = |b| -> Result<f64> {
                Ok(self
                    .sight(b, Body::Earth, t, Correction::Apparent)?
                    .distance_km())
            };
            Ok(far(planet)? < far(Body::Sun)?)
        };
        for (edge, beyond) in [(from, x0 - DAY), (to, x1 + DAY)] {
            if edge != beyond && near.iter().all(|x| (x - edge).abs() > DAY) && in_front(edge)? {
                near.push(edge);
            }
        }
        near.sort_by(f64::total_cmp);
        for x in near {
            // The greatest transit is within hours of it.
            if x < x0 - 0.5 * DAY || x > x1 + 0.5 * DAY {
                continue;
            }
            // The path is tilted to the ecliptic by less than 10°, so the
            // least separation is at least 0.98 of the one here.
            let d = self.discs(planet, None, x)?;
            let at_edge = x == from || x == to;
            if !at_edge && 0.98 * d.separation > d.sun + d.planet + PARALLAX {
                continue;
            }
            out.extend(self.transit_near(planet, place, x, (x0, x1))?);
        }
        Ok(out)
    }

    /// Transits of Mercury or Venus across the Sun with greatest transit
    /// between `start` and `end`, as seen from the Earth's centre. (A few
    /// times in a thousand years a planet touches the Sun's edge only for
    /// parts of the Earth: [`Engine::transits_at`] finds these too.) A
    /// transit in the last hours of the ephemeris data gives
    /// [`Error::NoCoverage`] if a part of it needs positions that they do
    /// not hold.
    ///
    /// ```
    /// # fn main() -> astroeph::Result<()> {
    /// # #[cfg(feature = "embedded")] {
    /// # use astroeph::{Body, Engine, Time};
    /// # let eph = Engine::load_built_in()?;
    /// let a = Time::from_utc(2030, 1, 1, 0, 0, 0.0)?;
    /// let b = Time::from_utc(2040, 1, 1, 0, 0, 0.0)?;
    /// let next = eph.transits(Body::Mercury, a, b)?; // 2032 Nov 13, 2039 Nov 7
    /// assert_eq!(next.len(), 2);
    /// # } Ok(()) }
    /// ```
    pub fn transits(&self, planet: Body, start: Time, end: Time) -> Result<Vec<Transit>> {
        self.transits_from(planet, None, start, end)
    }

    /// Transits of Mercury or Venus as seen from `place`. Those with the Sun
    /// below the horizon throughout are included with `visible = false`.
    pub fn transits_at(
        &self,
        planet: Body,
        place: &Place,
        start: Time,
        end: Time,
    ) -> Result<Vec<LocalTransit>> {
        let altitude = |t: EventTime| -> Result<f64> {
            Ok(self
                .altitude_azimuth(Body::Sun, place, t.time)?
                .altitude_deg)
        };
        let options = crate::RiseSetOptions::default();
        self.transits_from(planet, Some(place), start, end)?
            .into_iter()
            .map(|transit| {
                let EclipsePhase { begin, end } = transit.exterior;
                let (a, m, b) = (
                    altitude(begin)?,
                    altitude(transit.greatest)?,
                    altitude(end)?,
                );
                // Standard refraction and the upper limb: about −0.83° airless.
                let visible = a.max(m).max(b) > -0.833
                    || self
                        .rise_set(Body::Sun, place, begin.time, end.time, &options)?
                        .iter()
                        .any(|r| matches!(r.kind, EventKind::Rise | EventKind::Set));
                Ok(LocalTransit {
                    transit,
                    sun_altitude_begin_deg: a,
                    sun_altitude_deg: m,
                    sun_altitude_end_deg: b,
                    visible,
                })
            })
            .collect()
    }
}
