//! Lunar occultations: the Moon passing in front of a planet or a star.
//!
//! # Global search (somewhere on the Earth)
//!
//! Seen along the direction `u` of the target (a star: infinitely far; a
//! planet: its geocentric apparent direction), the Moon's centre passes the
//! Earth's centre at the distance `d = |r_Moon × u|` (geocentric Moon
//! vector `r_Moon`, km), measured in the plane perpendicular to `u` (the
//! "fundamental plane" of eclipse theory). The occultation is seen
//! somewhere on the Earth when the Moon's shadow cylinder, of radius
//! `R_Moon (+ the target's apparent radius projected to the Moon's
//! distance)`, touches the Earth: `d < R_Earth + R_Moon + ρ`. The
//! reported instant is the minimum of `d` (close to geocentric
//! conjunction), and `gamma = d / R_Earth` as for eclipses, negative when
//! the shadow's axis passes south of the Earth's centre (the Moon's centre
//! south of the target).
//!
//! # Local circumstances
//!
//! For an observer the topocentric apparent separation `s` of the target's
//! centre from the Moon's centre is followed; with the Moon's topocentric
//! semi-diameter `SD☾` and the target's `SDₜ` (0 for a star):
//! disappearance and reappearance of the target's **centre** are the roots of
//! `s = SD☾`; the occultation is total when the minimum separation is below
//! `SD☾ − SDₜ`, partial (grazing) otherwise. Altitudes are airless; check
//! the Sun's altitude for daylight.
//!
//! # Sources
//!
//! * Fundamental-plane geometry: *Explanatory Supplement to the
//!   Astronomical Almanac*, 3rd ed. (2013) ch. 11; W. Chauvenet, *Manual of
//!   Spherical and Practical Astronomy* (1891) vol. I (occultations).
//! * Radii: Moon 1737.4 km, Earth 6378.137 km (equatorial, WGS 84), planets
//!   from [`crate::visibility::equatorial_radius_km`].

use crate::coords::GroundPoint;
use crate::ephemeris::state::cross;
use crate::events::{EventTime, bounds};
use crate::frames::{Frame, FrameRotation};
use crate::search::{Minimum, minimize, minimum_held, reach, reach_time, root_after, root_before};
use crate::stars::Star;
use crate::visibility::equatorial_radius_km;
use crate::{Body, Correction, Engine, Error, Place, Result, State, Time};

const DAY: f64 = 86_400.0;
const MOON_RADIUS_KM: f64 = 1_737.4;
const EARTH_RADIUS_KM: f64 = 6_378.137;

/// What the Moon occults.
#[derive(Debug, Clone, Copy, PartialEq)]
pub enum OccultationTarget {
    /// A planet (Mercury–Pluto) or the Sun (a solar eclipse).
    Body(Body),
    /// A star from catalogue astrometry.
    Star(Star),
}

/// An occultation seen somewhere on the Earth.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Occultation {
    /// What is occulted.
    pub target: OccultationTarget,
    /// Instant of closest approach in the fundamental plane.
    pub greatest: EventTime,
    /// Distance of the shadow axis from the Earth's centre in Earth radii,
    /// positive if it passes north, negative if south.
    pub gamma: f64,
}

/// An occultation seen from one place.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct LocalOccultation {
    /// What is occulted.
    pub target: OccultationTarget,
    /// `true` if the target's centre passes behind the Moon; `false` for a
    /// graze (the Moon's limb covers only part of a planet's disc).
    pub central: bool,
    /// Disappearance and reappearance of the target's centre (`None` for a
    /// graze in which the centre stays uncovered).
    pub disappearance: Option<EventTime>,
    /// Reappearance of the target's centre.
    pub reappearance: Option<EventTime>,
    /// Moment of least topocentric separation.
    pub maximum: EventTime,
    /// Least separation of the centres in units of the Moon's
    /// semi-diameter (0 = central, 1 = on the limb).
    pub min_separation_moon_radii: f64,
    /// Moon's airless altitude at maximum, degrees.
    pub moon_altitude_deg: f64,
    /// Sun's airless altitude at maximum, degrees (above about −6°: in
    /// daylight or bright twilight).
    pub sun_altitude_deg: f64,
}

fn norm(a: [f64; 3]) -> f64 {
    (a[0] * a[0] + a[1] * a[1] + a[2] * a[2]).sqrt()
}
fn unit(a: [f64; 3]) -> [f64; 3] {
    let n = norm(a);
    [a[0] / n, a[1] / n, a[2] / n]
}
fn angle(a: [f64; 3], b: [f64; 3]) -> f64 {
    norm(cross(a, b)).atan2(a[0] * b[0] + a[1] * b[1] + a[2] * b[2])
}

impl Engine {
    /// Apparent geocentric or topocentric state of the target.
    fn target_state(
        &self,
        target: &OccultationTarget,
        place: Option<&Place>,
        t: Time,
    ) -> Result<State> {
        match (target, place) {
            (OccultationTarget::Body(b), None) => {
                self.sight(*b, Body::Earth, t, Correction::Apparent)
            }
            (OccultationTarget::Body(b), Some(o)) => self.sight_at(*b, o, t, Correction::Apparent),
            (OccultationTarget::Star(s), None) => self.observe_star(s, t),
            (OccultationTarget::Star(s), Some(o)) => self.observe_star_at(s, o, t),
        }
    }

    fn target_radius_km(target: &OccultationTarget) -> f64 {
        match target {
            OccultationTarget::Body(b) => equatorial_radius_km(*b).unwrap_or(0.0),
            OccultationTarget::Star(_) => 0.0,
        }
    }

    /// Fundamental-plane distance of the Moon from the Earth's centre (km),
    /// and the shadow radius at the Earth (km).
    fn occ_geom(&self, target: &OccultationTarget, x: f64) -> Result<(f64, f64)> {
        let t = Time::from_tdb_seconds(x)?;
        let moon = self.sight(Body::Moon, Body::Earth, t, Correction::Apparent)?;
        let tgt = self.target_state(target, None, t)?;
        let u = unit(tgt.position);
        let d = norm(cross(moon.position, u));
        // The target's apparent radius, carried to the Moon's distance.
        let rho = Self::target_radius_km(target) / norm(tgt.position) * norm(moon.position);
        Ok((d, EARTH_RADIUS_KM + MOON_RADIUS_KM + rho))
    }

    /// 1 if the shadow's axis passes the Earth's centre on the north side
    /// (towards the celestial pole) at `x`, −1 if on the south side.
    fn side(&self, target: &OccultationTarget, x: f64) -> Result<f64> {
        let t = Time::from_tdb_seconds(x)?;
        let rot = FrameRotation::new(Frame::TrueEquatorOfDate, t);
        let m = rot
            .apply(&self.sight(Body::Moon, Body::Earth, t, Correction::Apparent)?)
            .position;
        let u = unit(rot.apply(&self.target_state(target, None, t)?).position);
        // The part of the Moon's vector perpendicular to the target.
        let along = m[0] * u[0] + m[1] * u[1] + m[2] * u[2];
        Ok((m[2] - along * u[2]).signum())
    }

    /// Where on the Earth the target is exactly behind the Moon's centre at
    /// `t` (WGS 84 sea level), or `None` if that line misses the Earth. The occultation is
    /// visible (in a band about one lunar diameter wide, ≈ 3475 km for a
    /// star, wider at low altitude) around this central line.
    ///
    /// Geometry: the line from the target (apparent geocentric place; for a
    /// star, its direction) through the Moon's centre, intersected with the
    /// ellipsoid, then rotated to the Earth-fixed frame by apparent sidereal
    /// time. Diurnal aberration (≤ 0.3″) is ignored.
    pub fn occultation_center(
        &self,
        target: OccultationTarget,
        t: Time,
    ) -> Result<Option<GroundPoint>> {
        const F: f64 = 1.0 / 298.257_223_563;
        let rot = FrameRotation::new(Frame::TrueEquatorOfDate, t);
        let mut m = rot
            .apply(&self.sight(Body::Moon, Body::Earth, t, Correction::Apparent)?)
            .position;
        let mut d = rot.apply(&self.target_state(&target, None, t)?).position;
        // Stretch the polar axis so the ellipsoid becomes a sphere.
        let k = 1.0 / (1.0 - F);
        m[2] *= k;
        d[2] *= k;
        // A star is at infinity: the line is parallel to its direction. A
        // planet is at a finite distance: the line runs from it through the
        // Moon (its parallax matters: ~16″ for Mars at 0.55 AU).
        let u = match target {
            OccultationTarget::Star(_) => unit([-d[0], -d[1], -d[2]]),
            OccultationTarget::Body(_) => unit([m[0] - d[0], m[1] - d[1], m[2] - d[2]]),
        };
        let mu = m[0] * u[0] + m[1] * u[1] + m[2] * u[2];
        let disc =
            mu * mu - (m[0] * m[0] + m[1] * m[1] + m[2] * m[2]) + EARTH_RADIUS_KM * EARTH_RADIUS_KM;
        if disc < 0.0 {
            return Ok(None);
        }
        let lam = -mu - disc.sqrt();
        let p = [
            m[0] + lam * u[0],
            m[1] + lam * u[1],
            (m[2] + lam * u[2]) / k,
        ];
        let tc = t.tt_centuries();
        let (ut1a, ut1b) = t.ut1_jd_with(&self.delta_t);
        let (_, gast) = crate::precnut::nutation_and_gast(ut1a, ut1b, tc);
        let rho = (p[0] * p[0] + p[1] * p[1]).sqrt();
        let lat = p[2].atan2((1.0 - F) * (1.0 - F) * rho).to_degrees();
        let lon = (p[1].atan2(p[0]) - gast).to_degrees();
        Ok(Some(GroundPoint {
            latitude_deg: lat,
            longitude_deg: (lon + 540.0).rem_euclid(360.0) - 180.0,
        }))
    }

    /// Lunar occultations of `target` visible somewhere on the Earth with
    /// greatest occultation between `start` and `end`.
    ///
    /// One that the ephemeris data hold only in part, at their very end, is
    /// left out if its greatest phase is not among them.
    pub fn occultations(
        &self,
        target: OccultationTarget,
        start: Time,
        end: Time,
    ) -> Result<Vec<Occultation>> {
        let target = match target {
            OccultationTarget::Body(b) => OccultationTarget::Body(b.canonical()),
            star => star,
        };
        if matches!(target, OccultationTarget::Body(Body::Moon | Body::Earth)) {
            return Err(Error::OutOfRange(
                "the Moon cannot occult itself or the Earth",
            ));
        }
        let (x0, x1) = bounds(start, end)?;
        // Conjunctions: the Moon's direction passes the target's. The
        // separation is sampled every 6 hours (the Moon moves ~3°); each
        // local minimum below 3° is refined in the fundamental plane.
        let sep = |x: f64| -> Result<f64> {
            let t = Time::from_tdb_seconds(x)?;
            let m = self.sight(Body::Moon, Body::Earth, t, Correction::Apparent)?;
            let g = self.target_state(&target, None, t)?;
            Ok(angle(m.position, g.position))
        };
        const STEP: f64 = 6.0 * 3600.0;
        let mut out = Vec::new();
        // The last three samples: (time, separation).
        let mut last = [(f64::NAN, f64::NAN); 3];
        let mut sample = |next: f64| -> Result<()> {
            last = [last[1], last[2], (next, sep(next)?)];
            let [(xa, a), (_, m), (xb, b)] = last;
            if !(m <= a && m < b && m < 3f64.to_radians()) {
                return Ok(());
            }
            let tg = minimize(|x| Ok(self.occ_geom(&target, x)?.0), xa, xb)?;
            if tg < x0 || tg > x1 {
                return Ok(());
            }
            let (d, limit) = self.occ_geom(&target, tg)?;
            if d < limit {
                out.push(Occultation {
                    target,
                    greatest: self.event_time(tg)?,
                    gamma: d / EARTH_RADIUS_KM * self.side(&target, tg)?,
                });
            }
            Ok(())
        };
        // Up to two steps beyond the span asked for, or as far as the
        // ephemeris goes; there a second sample close to the end tells
        // whether the separation still falls.
        const CLOSE: f64 = 10.0;
        let probe = |x: f64| sep(x).map(|_| ());
        let first = reach(probe, x0, -STEP)?;
        let last = reach(probe, x1, 2.0 * STEP)?;
        if first > x0 - STEP {
            sample(first)?;
            sample(first + CLOSE)?;
        }
        let mut next = x0 - STEP;
        while next <= last {
            if next > first + CLOSE || first == x0 - STEP {
                sample(next)?;
            }
            next += STEP;
        }
        if last < x1 + 2.0 * STEP {
            next -= STEP;
            for x in [last - CLOSE, last] {
                if x > next && x > first + CLOSE {
                    sample(x)?;
                }
            }
        }
        Ok(out)
    }

    /// Lunar occultations of `target` seen from `place` between `start`
    /// and `end` (any altitude: check `moon_altitude_deg` and
    /// `sun_altitude_deg` for what is observable).
    ///
    /// Gives [`Error::NoCoverage`] for an occultation in the last hours of
    /// the ephemeris data if a part of it needs positions that they do not
    /// hold.
    pub fn occultations_at(
        &self,
        target: OccultationTarget,
        place: &Place,
        start: Time,
        end: Time,
    ) -> Result<Vec<LocalOccultation>> {
        let r_t = Self::target_radius_km(&target);
        // (separation, Moon SD, target SD), radians, topocentric apparent.
        let geom = |x: f64| -> Result<(f64, f64, f64)> {
            let t = Time::from_tdb_seconds(x)?;
            let m = self.sight_at(Body::Moon, place, t, Correction::Apparent)?;
            let g = self.target_state(&target, Some(place), t)?;
            let sd_m = (MOON_RADIUS_KM / norm(m.position)).asin();
            let sd_t = if r_t > 0.0 {
                (r_t / norm(g.position)).min(1.0).asin()
            } else {
                0.0
            };
            Ok((angle(m.position, g.position), sd_m, sd_t))
        };
        // The most that the local maximum is before or after the greatest
        // occultation.
        const APART: f64 = 0.15 * DAY;
        let (s0, s1) = bounds(start, end)?;
        let probe = |x: f64| geom(x).map(|_| ());
        let from = reach_time(probe, start, -DAY)?;
        let to = reach_time(probe, end, DAY)?;
        let mut out = Vec::new();
        let mut near: Vec<f64> = self
            .occultations(target, from, to)?
            .iter()
            .map(|occ| occ.greatest.time.tdb_seconds())
            .collect();
        // Where the ephemeris ends before the greatest occultation, the
        // local maximum may still be inside.
        for (edge, beyond) in [(from.tdb_seconds(), s0 - DAY), (to.tdb_seconds(), s1 + DAY)] {
            if (edge - beyond).abs() > 1.0 && near.iter().all(|x| (x - edge).abs() > 0.5 * DAY) {
                near.push(edge);
            }
        }
        near.sort_by(f64::total_cmp);
        for x0 in near {
            if x0 < s0 - APART || x0 > s1 + APART {
                continue;
            }
            let separation = |x: f64| Ok(geom(x)?.0);
            let found = minimize(separation, x0 - APART, x0 + APART);
            let Minimum::At(tm) = minimum_held(found, separation, x0, APART)? else {
                continue;
            };
            if tm < s0 || tm > s1 {
                continue;
            }
            let (s, sd_m, sd_t) = geom(tm)?;
            if s >= sd_m + sd_t {
                continue;
            }
            let central = s < sd_m;
            let limb = |x: f64| -> Result<f64> {
                let (s, sd_m, _) = geom(x)?;
                Ok(s - sd_m)
            };
            let (dis, rea) = if central {
                (
                    Some(self.event_time(root_before(limb, tm)?)?),
                    Some(self.event_time(root_after(limb, tm)?)?),
                )
            } else {
                (None, None)
            };
            let t = Time::from_tdb_seconds(tm)?;
            out.push(LocalOccultation {
                target,
                central,
                disappearance: dis,
                reappearance: rea,
                maximum: self.event_time(tm)?,
                min_separation_moon_radii: s / sd_m,
                moon_altitude_deg: self.altitude_azimuth(Body::Moon, place, t)?.altitude_deg,
                sun_altitude_deg: self.altitude_azimuth(Body::Sun, place, t)?.altitude_deg,
            });
        }
        Ok(out)
    }
}
