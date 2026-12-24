//! Solar eclipses.

use super::candidates::Candidate;
use super::{
    DAY, EARTH_A, EARTH_F, EclipsePhase, MOON_R, NO_ECLIPSE_FACTOR, SUN_R, angle, covered_fraction,
    cross, dot, julian_date, norm, saros_series, sub,
};
use crate::events::{EventTime, bounds};
use crate::frames::{Frame, FrameRotation};
use crate::search::{
    Minimum, minimize, minimize_smooth, minimum_held, reach_time, root_after, root_before,
};
use crate::{Body, Correction, Engine, Place, Result, State, Time, precnut};

/// Kind of solar eclipse.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
pub enum SolarEclipseKind {
    /// Only the penumbra reaches the Earth.
    Partial,
    /// The Moon covers the Sun entirely somewhere.
    Total,
    /// The Moon is too small: a ring of Sun remains.
    Annular,
    /// Total along part of the path, annular at the ends.
    Hybrid,
}

/// Earth-fixed ground point of the shadow axis (km), umbra radius there
/// (km), unit vector towards the Sun (Earth-fixed).
type AxisGround = ([f64; 3], f64, [f64; 3]);

/// Where the shadow axis meets the Earth at one instant: a point of the
/// central line of a total, annular or hybrid eclipse.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct CentralLinePoint {
    /// Geodetic latitude, degrees (WGS 84).
    pub latitude_deg: f64,
    /// Longitude, degrees east of Greenwich (−180, 180].
    pub longitude_deg: f64,
    /// The Sun's (airless, centre) altitude there, degrees.
    pub sun_altitude_deg: f64,
    /// Width of the path of totality/annularity there, perpendicular to the
    /// path on the ground, km.
    pub path_width_km: f64,
    /// `true` where the eclipse is total (umbra), `false` annular (antumbra).
    pub total: bool,
}

/// Global circumstances of a solar eclipse.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct SolarEclipse {
    /// Kind.
    pub kind: SolarEclipseKind,
    /// Instant of greatest eclipse (shadow axis closest to the Earth's centre).
    /// For a non-central eclipse `magnitude` is the largest seen anywhere,
    /// which can come up to a minute or so from this instant.
    pub greatest: EventTime,
    /// Shadow-axis distance from the Earth's centre in equatorial radii,
    /// positive north.
    pub gamma: f64,
    /// Magnitude (see the module docs).
    pub magnitude: f64,
    /// `true` if the shadow axis meets the Earth.
    pub central: bool,
    /// Penumbra first touches the Earth.
    pub partial_begin: EventTime,
    /// Penumbra last touches the Earth.
    pub partial_end: EventTime,
    /// Central line begins / ends (only for central eclipses).
    pub central_begin: Option<EventTime>,
    /// See `central_begin`.
    pub central_end: Option<EventTime>,
    /// Number of its saros series (NASA's numbering).
    pub saros: i32,
}

/// A solar eclipse seen from one place.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct LocalSolarEclipse {
    /// Kind as seen from here: Partial, Total or Annular.
    pub kind: SolarEclipseKind,
    /// Moment of maximum eclipse here.
    pub maximum: EventTime,
    /// Fraction of the Sun's diameter covered at maximum.
    pub magnitude: f64,
    /// Fraction of the Sun's disc area covered at maximum.
    pub obscuration: f64,
    /// First and last contact (C1, C4).
    pub partial: EclipsePhase,
    /// Second and third contact (C2, C3) for total or annular.
    pub central: Option<EclipsePhase>,
    /// Sun's altitude at maximum, degrees (negative: below the horizon).
    pub sun_altitude_deg: f64,
    /// Number of its saros series (NASA's numbering).
    pub saros: i32,
}

/// What a solar eclipse looks like from one place at one moment.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct SolarEclipseDetails {
    /// Partial, Total or Annular at this moment; `None`: the Moon does not
    /// touch the Sun.
    pub kind: Option<SolarEclipseKind>,
    /// Fraction of the Sun's diameter covered (0 without an eclipse).
    pub magnitude: f64,
    /// Fraction of the Sun's disc area covered, 0–1.
    pub obscuration: f64,
    /// Moon's apparent diameter divided by the Sun's.
    pub diameter_ratio: f64,
    /// Distance between the centres of the Sun and the Moon, degrees.
    pub separation_deg: f64,
    /// Sun's airless altitude, degrees (negative: below the horizon, so
    /// nothing is seen).
    pub sun_altitude_deg: f64,
    /// Sun's azimuth, degrees from north through east.
    pub sun_azimuth_deg: f64,
}

/// Total solar eclipse of 2024 April 8: saros 139.
const SOLAR_SAROS_REFERENCE: (f64, i64) = (2_460_409.263, 139);

/// Shadow geometry of the Moon at one instant (stretched coordinates, km).
struct SolarGeom {
    /// From the Earth's centre to the closest point of the axis.
    closest: [f64; 3],
    d: f64,
    z: f64,
    north: f64,
    sun_moon: f64,
    /// How far, per unit of true shadow radius, the shadow reaches towards
    /// the Earth's centre in the stretched frame. Stretching the coordinate
    /// along the Earth's axis turns the ellipsoid into a sphere but also the
    /// shadow's circular cross-section into a slight ellipse; near the poles
    /// that adds up to ~11 km to the penumbra's reach (1 when unstretched).
    widen: f64,
}

impl SolarGeom {
    fn tan_sec(sin: f64) -> (f64, f64) {
        let cos = (1.0 - sin * sin).sqrt();
        (sin / cos, 1.0 / cos)
    }
    fn r_pen(&self, z: f64) -> f64 {
        let (t, s) = Self::tan_sec((SUN_R + MOON_R) / self.sun_moon);
        z * t + MOON_R * s
    }
    fn r_umb(&self, z: f64) -> f64 {
        let (t, s) = Self::tan_sec((SUN_R - MOON_R) / self.sun_moon);
        MOON_R * s - z * t
    }
    /// Penumbra's reach towards the Earth's centre at the centre's distance.
    fn pen_reach(&self) -> f64 {
        self.r_pen(self.z) * self.widen
    }
}

impl Engine {
    pub(super) fn sun_moon_equator(&self, t: Time) -> Result<([f64; 3], [f64; 3])> {
        let rot = FrameRotation::new(Frame::TrueEquatorOfDate, t);
        let s = rot.apply(&self.sight(Body::Sun, Body::Earth, t, Correction::Apparent)?);
        let m = rot.apply(&self.sight(Body::Moon, Body::Earth, t, Correction::Apparent)?);
        Ok((s.position, m.position))
    }

    fn solar_geom(&self, x: f64) -> Result<SolarGeom> {
        self.solar_geom_k(x, 1.0 / (1.0 - EARTH_F))
    }

    /// Shadow geometry with the coordinate along the Earth's axis scaled by
    /// `k` (`a/b`: Earth becomes a sphere; 1: true geocentric distances).
    fn solar_geom_k(&self, x: f64, k: f64) -> Result<SolarGeom> {
        let (s0, m0) = self.sun_moon_equator(Time::from_tdb_seconds(x)?)?;
        let (mut s, mut m) = (s0, m0);
        s[2] *= k;
        m[2] *= k;
        let sm = sub(m, s);
        let dist = norm(sm);
        let u = [sm[0] / dist, sm[1] / dist, sm[2] / dist];
        let w = [-m[0], -m[1], -m[2]];
        let z = dot(w, u);
        let perp = [w[0] - z * u[0], w[1] - z * u[1], w[2] - z * u[2]];
        let d = norm(perp);
        // Support of the stretched shadow cylinder along the unit vector e
        // from the axis to the centre: r·|P(S e)|, with S the stretch and P
        // the projection perpendicular to the true axis.
        let widen = if k == 1.0 || d == 0.0 {
            1.0
        } else {
            let sm0 = sub(m0, s0);
            let n0 = norm(sm0);
            let ut = [sm0[0] / n0, sm0[1] / n0, sm0[2] / n0];
            let v = [perp[0] / d, perp[1] / d, k * perp[2] / d];
            let a = dot(v, ut);
            norm([v[0] - a * ut[0], v[1] - a * ut[1], v[2] - a * ut[2]])
        };
        Ok(SolarGeom {
            closest: [-perp[0], -perp[1], -perp[2]],
            d,
            z,
            north: -perp[2],
            sun_moon: dist,
            widen,
        })
    }

    /// The point on the Earth's surface (sea level) nearest the shadow axis:
    /// where a non-central eclipse is deepest.
    fn limb_observer(&self, x: f64) -> Result<Place> {
        let t = Time::from_tdb_seconds(x)?;
        let g = self.solar_geom(x)?;
        let c = g.closest;
        let n = norm(c);
        let q = [
            EARTH_A * c[0] / n,
            EARTH_A * c[1] / n,
            EARTH_A * c[2] / n * (1.0 - EARTH_F),
        ];
        let tc = t.tt_centuries();
        let (ut1a, ut1b) = t.ut1_jd_with(&self.delta_t);
        let (_, gast) = precnut::nutation_and_gast(ut1a, ut1b, tc);
        let rho = (q[0] * q[0] + q[1] * q[1]).sqrt();
        let lat = q[2].atan2((1.0 - EARTH_F) * (1.0 - EARTH_F) * rho);
        let lon = q[1].atan2(q[0]) - gast;
        let lon_deg = (lon.to_degrees() + 540.0).rem_euclid(360.0) - 180.0;
        Place::new(lat.to_degrees(), lon_deg, 0.0)
    }

    /// Earth-fixed position (km) of the shadow axis's first intersection
    /// with the WGS 84 ellipsoid at `x` (TDB seconds), with the umbra radius
    /// there (km, negative: antumbra) and the unit vector towards the Sun
    /// (Earth-fixed); `None` if the axis misses the Earth.
    fn axis_ground(&self, x: f64) -> Result<Option<AxisGround>> {
        let t = Time::from_tdb_seconds(x)?;
        let k = 1.0 / (1.0 - EARTH_F);
        let (s0, m0) = self.sun_moon_equator(t)?;
        let (mut s, mut m) = (s0, m0);
        s[2] *= k;
        m[2] *= k;
        let sm = sub(m, s);
        let dist = norm(sm);
        let u = [sm[0] / dist, sm[1] / dist, sm[2] / dist];
        let mu = dot(m, u);
        let disc = mu * mu - dot(m, m) + EARTH_A * EARTH_A;
        if disc < 0.0 {
            return Ok(None);
        }
        let lam = -mu - disc.sqrt();
        let mut p = [m[0] + lam * u[0], m[1] + lam * u[1], m[2] + lam * u[2]];
        let g = SolarGeom {
            closest: [0.0; 3],
            d: 0.0,
            z: lam,
            north: 0.0,
            sun_moon: dist,
            widen: 1.0,
        };
        let r2 = g.r_umb(lam);
        p[2] /= k;
        let to_sun = sub(s0, p);
        let ns = norm(to_sun);
        let ds = [to_sun[0] / ns, to_sun[1] / ns, to_sun[2] / ns];
        let tc = t.tt_centuries();
        let (ut1a, ut1b) = t.ut1_jd_with(&self.delta_t);
        let (_, th) = precnut::nutation_and_gast(ut1a, ut1b, tc);
        let (sn, cs) = th.sin_cos();
        let rot = |v: [f64; 3]| [cs * v[0] + sn * v[1], -sn * v[0] + cs * v[1], v[2]];
        Ok(Some((rot(p), r2, rot(ds))))
    }

    /// The point of the central line at `t`: where the shadow axis meets the
    /// Earth, with the Sun's altitude and the path width there. `None` when
    /// the axis misses the Earth (no central eclipse at that instant).
    ///
    /// The width is that of the shadow cone's cross-section (radius `r₂` at
    /// the surface) projected on the local horizontal plane and measured
    /// perpendicular to the ground track (the track from the axis point
    /// 10 s before and after, in Earth-fixed coordinates). The Moon is a
    /// smooth sphere of radius 1737.4 km; real limb valleys and mountains
    /// shift the edges by up to ~1 km.
    pub fn solar_eclipse_center(&self, t: Time) -> Result<Option<CentralLinePoint>> {
        let x = t.tdb_seconds();
        let Some((p, r2, ds)) = self.axis_ground(x)? else {
            return Ok(None);
        };
        let rho = (p[0] * p[0] + p[1] * p[1]).sqrt();
        let lat = p[2].atan2((1.0 - EARTH_F) * (1.0 - EARTH_F) * rho);
        let lon = p[1].atan2(p[0]);
        let n = [lat.cos() * lon.cos(), lat.cos() * lon.sin(), lat.sin()];
        let sin_h = dot(n, ds).clamp(-1.0, 1.0);
        let (a, b) = (self.axis_ground(x - 10.0)?, self.axis_ground(x + 10.0)?);
        let width = match (a, b) {
            (Some((pa, _, _)), Some((pb, _, _))) if sin_h > 1e-6 => {
                let v = sub(pb, pa);
                let vn = dot(v, n);
                let vh = [v[0] - vn * n[0], v[1] - vn * n[1], v[2] - vn * n[2]];
                let lv = norm(vh);
                let e1 = cross(n, ds);
                let l1 = norm(e1);
                if lv > 0.0 && l1 > 1e-12 {
                    let vh = [vh[0] / lv, vh[1] / lv, vh[2] / lv];
                    let w = cross(n, vh);
                    let e1 = [e1[0] / l1, e1[1] / l1, e1[2] / l1];
                    let e2 = cross(n, e1);
                    let r = r2.abs();
                    2.0 * ((r * dot(e1, w)).powi(2) + (r / sin_h * dot(e2, w)).powi(2)).sqrt()
                } else {
                    2.0 * r2.abs()
                }
            }
            _ => 2.0 * r2.abs() / sin_h.max(1e-6),
        };
        Ok(Some(CentralLinePoint {
            latitude_deg: lat.to_degrees(),
            longitude_deg: (lon.to_degrees() + 540.0).rem_euclid(360.0) - 180.0,
            sun_altitude_deg: sin_h.asin().to_degrees(),
            path_width_km: width,
            total: r2 > 0.0,
        }))
    }

    /// Topocentric Sun–Moon separation and semidiameters, radians.
    fn local_geom(&self, place: &Place, x: f64) -> Result<(f64, f64, f64)> {
        let t = Time::from_tdb_seconds(x)?;
        let s: State = self.sight_at(Body::Sun, place, t, Correction::Apparent)?;
        let m: State = self.sight_at(Body::Moon, place, t, Correction::Apparent)?;
        Ok((
            angle(s.position, m.position),
            (SUN_R / s.distance_km()).asin(),
            (MOON_R / m.distance_km()).asin(),
        ))
    }

    /// What `place` sees of a solar eclipse at the moment `t`: how much
    /// of the Sun is covered and where it stands. Use it to follow an
    /// eclipse minute by minute; [`Engine::solar_eclipses_at`] finds them.
    pub fn solar_eclipse_details_at(&self, place: &Place, t: Time) -> Result<SolarEclipseDetails> {
        let (sep, ss, sm) = self.local_geom(place, t.tdb_seconds())?;
        let kind = if sep >= ss + sm {
            None
        } else if sep >= (ss - sm).abs() {
            Some(SolarEclipseKind::Partial)
        } else if sm > ss {
            Some(SolarEclipseKind::Total)
        } else {
            Some(SolarEclipseKind::Annular)
        };
        let sun = self.altitude_azimuth(Body::Sun, place, t)?;
        Ok(SolarEclipseDetails {
            kind,
            magnitude: ((ss + sm - sep) / (2.0 * ss)).max(0.0),
            obscuration: covered_fraction(ss, sm, sep),
            diameter_ratio: sm / ss,
            separation_deg: sep.to_degrees(),
            sun_altitude_deg: sun.altitude_deg,
            sun_azimuth_deg: sun.azimuth_deg,
        })
    }

    /// How far the penumbra is from touching the Earth at `x`, km (negative
    /// during an eclipse).
    fn solar_contact(&self, x: f64) -> Result<f64> {
        let g = self.solar_geom(x)?;
        Ok(g.d - EARTH_A - g.pen_reach())
    }

    /// The greatest eclipse at a new Moon, if it brings one.
    fn greatest_solar_eclipse(&self, candidate: Candidate) -> Result<Option<Minimum>> {
        let x0 = candidate.time();
        // Near new Moon the shadow axis passes the Earth's centre in a
        // nearly straight line inclined to the line of conjunction by
        // under 6°, so its closest approach is at least 0.98 of its
        // distance at conjunction: no eclipse if even that misses.
        let g0 = self.solar_geom(x0)?;
        if matches!(candidate, Candidate::Syzygy(_))
            && NO_ECLIPSE_FACTOR * g0.d > EARTH_A + g0.pen_reach()
        {
            return Ok(None);
        }
        let off = |x: f64| Ok(self.solar_geom_k(x, 1.0)?.d.powi(2));
        const HALF: f64 = 0.4 * DAY;
        let found = minimize_smooth(off, x0 - HALF, x0 + HALF, x0);
        let greatest = minimum_held(found, off, x0, HALF)?;
        if let Minimum::At(tg) = greatest {
            if self.solar_contact(tg)? >= 0.0 {
                return Ok(None);
            }
        }
        Ok(Some(greatest))
    }

    /// Solar eclipses with greatest eclipse between `start` and `end`.
    ///
    /// An eclipse within half a day of the end of the ephemeris data gives
    /// [`Error::NoCoverage`](crate::Error::NoCoverage) if a part of it needs
    /// positions that they do not hold.
    pub fn solar_eclipses(&self, start: Time, end: Time) -> Result<Vec<SolarEclipse>> {
        let mut out = Vec::new();
        let (s0, s1) = bounds(start, end)?;
        for candidate in self.eclipse_candidates(0.0, s0, s1)? {
            let Some(Minimum::At(tg)) = self.greatest_solar_eclipse(candidate)? else {
                continue;
            };
            if tg < s0 || tg > s1 {
                continue;
            }
            let contact = |x: f64| self.solar_contact(x);
            let g = self.solar_geom(tg)?;
            let central = g.d < EARTH_A;
            // Non-central: greatest eclipse is the largest magnitude seen at
            // the surface point nearest the axis (on the Earth's limb).
            let mut limb_mag = 0.0;
            if !central {
                let local_mag = |x: f64| -> Result<f64> {
                    let (sep, ss, sm) = self.local_geom(&self.limb_observer(x)?, x)?;
                    Ok(if sep < (ss - sm).abs() {
                        sm / ss
                    } else {
                        (ss + sm - sep) / (2.0 * ss)
                    })
                };
                let tm = minimize(|x| Ok(-local_mag(x)?), tg - 3600.0, tg + 3600.0)?;
                limb_mag = local_mag(tm)?;
            }
            let central_edge = |x: f64| -> Result<f64> { Ok(self.solar_geom(x)?.d - EARTH_A) };
            let (cb, ce) = if central {
                (
                    Some(root_before(central_edge, tg)?),
                    Some(root_after(central_edge, tg)?),
                )
            } else {
                (None, None)
            };
            let (kind, magnitude) = if central {
                let zs = g.z - (EARTH_A * EARTH_A - g.d * g.d).sqrt();
                // Total where the axis meets the surface nearest the Moon; a
                // hybrid if the umbra's vertex falls short of the surface
                // anywhere along the path, which happens first at its ends
                // (on the limb, at the Earth's centre's distance).
                let total_here = g.r_umb(zs) > 0.0;
                let total_at_end = |x: Option<f64>| -> Result<bool> {
                    Ok(match x {
                        Some(x) => {
                            let e = self.solar_geom(x)?;
                            e.r_umb(e.z) > 0.0
                        }
                        None => true,
                    })
                };
                let kind = if !total_here {
                    SolarEclipseKind::Annular
                } else if total_at_end(cb)? && total_at_end(ce)? {
                    SolarEclipseKind::Total
                } else {
                    SolarEclipseKind::Hybrid
                };
                let mag = (MOON_R / zs) / (SUN_R / (g.sun_moon + zs));
                (kind, mag)
            } else {
                let r2 = g.r_umb(g.z) * g.widen;
                let kind = if g.d < EARTH_A + r2.abs() {
                    if r2 > 0.0 {
                        SolarEclipseKind::Total
                    } else {
                        SolarEclipseKind::Annular
                    }
                } else {
                    SolarEclipseKind::Partial
                };
                (kind, limb_mag)
            };
            let (cb, ce) = (
                cb.map(|x| self.event_time(x)).transpose()?,
                ce.map(|x| self.event_time(x)).transpose()?,
            );
            out.push(SolarEclipse {
                kind,
                greatest: self.event_time(tg)?,
                gamma: {
                    let t = self.solar_geom_k(tg, 1.0)?;
                    t.d / EARTH_A * t.north.signum()
                },
                magnitude,
                central,
                partial_begin: self.event_time(root_before(contact, tg)?)?,
                partial_end: self.event_time(root_after(contact, tg)?)?,
                central_begin: cb,
                central_end: ce,
                saros: saros_series(julian_date(tg), SOLAR_SAROS_REFERENCE, 137.0),
            });
        }
        Ok(out)
    }

    /// Solar eclipses at `place` with their local maximum between `start`
    /// and `end`, using topocentric apparent positions. Those with the Sun
    /// below the horizon are included: check `sun_altitude_deg`, the Sun's
    /// altitude at maximum, and its altitude at the contacts.
    pub fn solar_eclipses_at(
        &self,
        place: &Place,
        start: Time,
        end: Time,
    ) -> Result<Vec<LocalSolarEclipse>> {
        // The most that the local maximum is before or after the greatest
        // eclipse on the Earth.
        const APART: f64 = 0.25 * DAY;
        let geom = |x: f64| self.local_geom(place, x);
        let (s0, s1) = bounds(start, end)?;
        let probe = |x: f64| geom(x).map(|_| ());
        let from = reach_time(probe, start, -APART)?.tdb_seconds();
        let to = reach_time(probe, end, APART)?.tdb_seconds();
        let mut out = Vec::new();
        for candidate in self.eclipse_candidates(0.0, from, to)? {
            let x0 = match self.greatest_solar_eclipse(candidate)? {
                Some(Minimum::At(x)) => Time::from_tdb_seconds(x)?.tdb_seconds(),
                Some(Minimum::Beyond(x)) => x,
                None => continue,
            };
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
            let (sep, ss, sm) = geom(tm)?;
            if sep >= ss + sm {
                continue;
            }
            let c14 = |x: f64| -> Result<f64> {
                let (d, a, b) = geom(x)?;
                Ok(d - (a + b))
            };
            let c23 = |x: f64| -> Result<f64> {
                let (d, a, b) = geom(x)?;
                Ok(d - (a - b).abs())
            };
            let inner = sep < (ss - sm).abs();
            let kind = match (inner, sm > ss) {
                (false, _) => SolarEclipseKind::Partial,
                (true, true) => SolarEclipseKind::Total,
                (true, false) => SolarEclipseKind::Annular,
            };
            let t = Time::from_tdb_seconds(tm)?;
            out.push(LocalSolarEclipse {
                kind,
                maximum: self.event_time(tm)?,
                magnitude: (ss + sm - sep) / (2.0 * ss),
                obscuration: covered_fraction(ss, sm, sep),
                partial: EclipsePhase {
                    begin: self.event_time(root_before(c14, tm)?)?,
                    end: self.event_time(root_after(c14, tm)?)?,
                },
                central: if inner {
                    Some(EclipsePhase {
                        begin: self.event_time(root_before(c23, tm)?)?,
                        end: self.event_time(root_after(c23, tm)?)?,
                    })
                } else {
                    None
                },
                sun_altitude_deg: self.altitude_azimuth(Body::Sun, place, t)?.altitude_deg,
                saros: saros_series(julian_date(x0), SOLAR_SAROS_REFERENCE, 137.0),
            });
        }
        Ok(out)
    }
}
