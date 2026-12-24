//! Lunar nodes and apogee.
//!
//! * **Mean** node and apogee: polynomials of J. Meeus, *Astronomical
//!   Algorithms*, 2nd ed. (1998), chapter 47: mean longitude of the Moon
//!   L′ (eq. 47.1), mean anomaly M′ (eq. 47.4) and longitude of the mean
//!   ascending node Ω (eq. 47.7); mean perigee = L′ − M′, mean apogee =
//!   perigee + 180°, reduced from the Moon's inclined mean orbit to the
//!   ecliptic. These refer to the mean ecliptic and mean equinox of date.
//! * **True** (osculating) node and apogee: from the Moon's geocentric
//!   position and velocity in the ephemeris, as the node and apocentre of
//!   the two-body orbit with `μ = GM(Earth) + GM(Moon)`; angular momentum
//!   `h = r × v`, eccentricity vector `e = (v × h)/μ − r/|r|` (e.g. Vallado,
//!   *Fundamentals of Astrodynamics and Applications*, 4th ed., §2.5).

use crate::coords::Spherical;
use crate::ephemeris::state::{cross, dot, scale, sub3};
use crate::frames::{self, Frame};
use crate::{Body, Engine, Error, Result, Time};

/// GM of the Earth plus the Moon, km³/s² (DE440, Park et al. 2021).
const GM_EARTH_MOON: f64 = 403_503.235_625;

/// A computed lunar point.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
pub enum LunarPoint {
    /// Mean ascending node (Meeus eq. 47.7).
    MeanNode,
    /// Osculating ("true") ascending node of the geocentric lunar orbit.
    TrueNode,
    /// Mean apogee (Meeus: mean perigee L′ − M′, plus 180°).
    MeanApogee,
    /// Osculating apogee of the geocentric lunar orbit.
    OsculatingApogee,
    /// Apogee interpolated between the Moon's actual apogee passages: what
    /// the Moon really does, without the osculating apogee's large swings.
    InterpolatedApogee,
}

/// Position of a [`LunarPoint`].
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct PointPosition {
    /// Longitude in the requested frame, degrees `[0, 360)` (right ascension
    /// for equatorial frames).
    pub longitude_deg: f64,
    /// Latitude, degrees (declination for equatorial frames).
    pub latitude_deg: f64,
    /// Distance from the Earth's centre, km, for the osculating and the
    /// interpolated apogee; 0 for the nodes and the mean apogee.
    pub distance_km: f64,
}

fn poly_deg(c0: f64, c1: f64, c2: f64, d3: f64, d4: f64, t: f64) -> f64 {
    // Meeus' form: c0 + c1 T + c2 T² + T³/d3 + T⁴/d4.
    c0 + t * (c1 + t * (c2 + t * (1.0 / d3 + t / d4)))
}

/// Longitude of the mean ascending node, degrees, mean ecliptic and equinox
/// of date. `t`: Julian centuries of TT from J2000. Meeus (1998) eq. 47.7.
pub fn mean_node_longitude(t: f64) -> f64 {
    poly_deg(
        125.044_547_9,
        -1_934.136_289_1,
        0.002_075_4,
        467_441.0,
        -60_616_000.0,
        t,
    )
    .rem_euclid(360.0)
}

/// Mean longitude of the Moon L′, degrees (Meeus eq. 47.1).
pub fn mean_longitude(t: f64) -> f64 {
    poly_deg(
        218.316_447_7,
        481_267.881_234_21,
        -0.001_578_6,
        538_841.0,
        -65_194_000.0,
        t,
    )
    .rem_euclid(360.0)
}

/// Mean anomaly of the Moon M′, degrees (Meeus eq. 47.4).
pub fn mean_anomaly(t: f64) -> f64 {
    poly_deg(
        134.963_396_4,
        477_198.867_505_5,
        0.008_741_4,
        69_699.0,
        -14_712_000.0,
        t,
    )
    .rem_euclid(360.0)
}

/// Inclination of the Moon's mean orbit to the ecliptic, degrees (NASA
/// NSSDCA, *Moon Fact Sheet*).
const MEAN_INCLINATION_DEG: f64 = 5.145;

/// The mean apogee's "longitude in the orbit": along the ecliptic to the
/// ascending node, then along the Moon's orbit. Degrees.
fn mean_apogee_in_orbit(t: f64) -> f64 {
    (mean_longitude(t) - mean_anomaly(t) + 180.0).rem_euclid(360.0)
}

/// Ecliptic longitude and latitude of the mean apogee, degrees, mean
/// ecliptic and equinox of date. `t`: Julian centuries of TT from J2000.
///
/// The apogee lies on the Moon's orbit, inclined by 5°.1, so it is up to
/// that far from the ecliptic, and its ecliptic longitude differs by up to
/// 0°.12 from the longitude in the orbit that the polynomials give.
pub fn mean_apogee(t: f64) -> (f64, f64) {
    let node = mean_node_longitude(t);
    let (s, c) = (mean_apogee_in_orbit(t) - node).to_radians().sin_cos();
    let (si, ci) = MEAN_INCLINATION_DEG.to_radians().sin_cos();
    let lon = node + (s * ci).atan2(c).to_degrees();
    (lon.rem_euclid(360.0), (s * si).asin().to_degrees())
}

impl Engine {
    /// Position of a lunar node or apogee at time `t`, in `frame` (use
    /// [`Frame::TrueEclipticOfDate`] for apparent tropical longitude,
    /// [`Frame::MeanEclipticOfDate`] for the mean equinox).
    ///
    /// The true node is the node on the ecliptic of `frame` if that is an
    /// ecliptic frame (latitude exactly 0), otherwise on the true ecliptic of
    /// date, with its direction expressed in `frame`.
    pub fn lunar_point(&self, point: LunarPoint, t: Time, frame: Frame) -> Result<PointPosition> {
        let tc = t.tt_centuries();
        if !tc.is_finite() {
            return Err(Error::NotFinite);
        }
        let to_frame = frames::frame_matrix(frame, tc);
        let out = |v: [f64; 3], distance_km: f64| {
            let (lon, lat, _) = frames::to_spherical(frames::apply(&to_frame, v));
            PointPosition {
                longitude_deg: lon,
                latitude_deg: lat,
                distance_km,
            }
        };
        match point {
            LunarPoint::MeanNode | LunarPoint::MeanApogee => {
                let (lon, lat) = if point == LunarPoint::MeanNode {
                    (mean_node_longitude(tc), 0.0)
                } else {
                    mean_apogee(tc)
                };
                // Direction in the mean ecliptic of date → ICRF → frame.
                let ((s, c), (sb, cb)) = (lon.to_radians().sin_cos(), lat.to_radians().sin_cos());
                let m = frames::frame_matrix(Frame::MeanEclipticOfDate, tc);
                Ok(out(frames::apply_transpose(&m, [cb * c, cb * s, sb]), 0.0))
            }
            LunarPoint::InterpolatedApogee => {
                let (lon, lat, km) = self.interpolated_apogee(t).map_err(|e| match e {
                    // Name the time asked for, not the passage's.
                    Error::NoCoverage { naif_id, .. } => Error::NoCoverage {
                        naif_id,
                        tdb_seconds: t.tdb_seconds(),
                    },
                    e => e,
                })?;
                let ((sl, cl), (sb, cb)) = (lon.to_radians().sin_cos(), lat.to_radians().sin_cos());
                let m = frames::frame_matrix(Frame::MeanEclipticOfDate, tc);
                Ok(out(frames::apply_transpose(&m, [cb * cl, cb * sl, sb]), km))
            }
            LunarPoint::TrueNode | LunarPoint::OsculatingApogee => {
                let st = self.state(Body::Moon, Body::Earth, t)?;
                let (r, v) = (st.position, st.velocity);
                let h = cross(r, v);
                if point == LunarPoint::TrueNode {
                    // The node on the ecliptic: of the requested frame if it
                    // is an ecliptic frame, else of the true ecliptic of
                    // date; then expressed in the requested frame.
                    let plane = match frame {
                        Frame::EclipticJ2000
                        | Frame::MeanEclipticOfDate
                        | Frame::TrueEclipticOfDate => frame,
                        _ => Frame::TrueEclipticOfDate,
                    };
                    let pm = frames::frame_matrix(plane, tc);
                    let hp = frames::apply(&pm, h);
                    let node = frames::apply_transpose(&pm, [-hp[1], hp[0], 0.0]);
                    let mut p = out(node, 0.0);
                    if plane == frame {
                        p.latitude_deg = 0.0; // exactly, by construction
                    }
                    return Ok(p);
                }
                let rn = dot(r, r).sqrt();
                let e = sub3(scale(cross(v, h), 1.0 / GM_EARTH_MOON), scale(r, 1.0 / rn));
                let en = dot(e, e).sqrt();
                let a = 1.0 / (2.0 / rn - dot(v, v) / GM_EARTH_MOON);
                if !(en > 0.0 && en < 1.0 && a > 0.0) {
                    return Err(Error::InvalidKernel("lunar orbit is not elliptic"));
                }
                Ok(out(scale(e, -1.0 / en), a * (1.0 + en)))
            }
        }
    }
}

/// Anomalistic month, seconds.
const ANOMALISTIC_MONTH: f64 = 27.554_55 * 86_400.0;
/// Apogee passages used to interpolate, half before and half after. With 12
/// the result is within about 1′ of what more passages give (8: 4′).
const PASSAGES: usize = 12;

impl Engine {
    /// One apogee passage of the Moon near `x` (TDB s): its time, the
    /// Moon's longitude then minus the mean apogee's, its latitude (degrees,
    /// mean ecliptic of date) and its distance (km).
    fn apogee_passage(&self, x: f64) -> Result<[f64; 4]> {
        let radial = |x: f64| -> Result<f64> {
            let s = self.state(Body::Moon, Body::Earth, Time::from_tdb_seconds(x)?)?;
            Ok(dot(s.position, s.velocity))
        };
        // The distance grows before an apogee and shrinks after it; passages
        // stay within 2 days of the mean ones.
        let (a, b) = (x - 4.0 * 86_400.0, x + 4.0 * 86_400.0);
        let (fa, fb) = (radial(a)?, radial(b)?);
        if !(fa > 0.0 && fb < 0.0) {
            return Err(Error::NoConvergence);
        }
        let x = crate::search::brent(radial, a, b, fa, fb, 0.1)?;
        let t = Time::from_tdb_seconds(x)?;
        let Spherical {
            longitude_deg: lon,
            latitude_deg: lat,
            distance_km: km,
        } = self
            .state(Body::Moon, Body::Earth, t)?
            .to_frame(Frame::MeanEclipticOfDate, t)
            .spherical();
        let mean = mean_apogee_in_orbit(t.tt_centuries());
        Ok([x, crate::coords::angle_difference(lon, mean), lat, km])
    }

    /// Longitude and latitude (degrees, mean ecliptic of date) and distance
    /// (km) of the apogee at `t`, by polynomial interpolation through the
    /// six passages before and the six after `t`. Needs data for about six
    /// months on each side.
    fn interpolated_apogee(&self, t: Time) -> Result<(f64, f64, f64)> {
        let x = t.tdb_seconds();
        let tc = t.tt_centuries();
        // Mean apogee passages are where the mean anomaly is 180°.
        let since = (mean_anomaly(tc) - 180.0).rem_euclid(360.0) / 360.0 * ANOMALISTIC_MONTH;
        let passage = |k: i32| self.apogee_passage(x - since + f64::from(k) * ANOMALISTIC_MONTH);
        // The last actual passage before t may be one off from the mean one.
        let half = PASSAGES as i32 / 2;
        let last = if passage(1)?[0] <= x {
            1
        } else if passage(0)?[0] <= x {
            0
        } else {
            -1
        };
        let mut p = [[0.0; 4]; PASSAGES];
        for (i, q) in p.iter_mut().enumerate() {
            *q = passage(last - half + 1 + i as i32)?;
        }
        let mut sum = [0.0; 3];
        for i in 0..PASSAGES {
            let mut w = 1.0;
            for j in 0..PASSAGES {
                if j != i {
                    w *= (x - p[j][0]) / (p[i][0] - p[j][0]);
                }
            }
            for (s, v) in sum.iter_mut().zip(&p[i][1..]) {
                *s += w * v;
            }
        }
        Ok((mean_apogee_in_orbit(tc) + sum[0], sum[1], sum[2]))
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn meeus_examples() {
        // Meeus (1998) example 47.a, 1992 April 12, 0h TD (JDE 2448724.5):
        // L′ = 134.290182°, M′ = 5.150833°.
        let t = (2_448_724.5 - 2_451_545.0) / 36_525.0;
        assert!(
            (mean_longitude(t) - 134.290_182).abs() < 2e-6,
            "{}",
            mean_longitude(t)
        );
        assert!(
            (mean_anomaly(t) - 5.150_833).abs() < 2e-6,
            "{}",
            mean_anomaly(t)
        );
        // Meeus example 22.a, 1987 April 10, 0h TD (JDE 2446895.5): Ω = 11.2531°.
        let t = (2_446_895.5 - 2_451_545.0) / 36_525.0;
        assert!(
            (mean_node_longitude(t) - 11.2531).abs() < 1e-4,
            "{}",
            mean_node_longitude(t)
        );
    }
}

#[cfg(all(test, feature = "std"))]
mod engine_tests {
    use super::*;

    fn kernel() -> Engine {
        let built_in = concat!(env!("CARGO_MANIFEST_DIR"), "/data/de440_1600-2599ce.aeph");
        let path = std::env::var("AEPH_DE440").unwrap_or_else(|_| built_in.into());
        Engine::load_file(path).unwrap()
    }

    #[test]
    fn true_points_stay_near_mean_points() {
        let eph = kernel();
        let mut max_node: f64 = 0.0;
        let mut max_apo: f64 = 0.0;
        for k in 0..400 {
            let t = Time::from_tdb_seconds(k as f64 * 9.13 * 86_400.0).unwrap();
            let f = Frame::MeanEclipticOfDate;
            let d = |a: f64, b: f64| ((a - b + 540.0).rem_euclid(360.0) - 180.0).abs();
            let mn = eph.lunar_point(LunarPoint::MeanNode, t, f).unwrap();
            let tn = eph.lunar_point(LunarPoint::TrueNode, t, f).unwrap();
            let ma = eph.lunar_point(LunarPoint::MeanApogee, t, f).unwrap();
            let oa = eph.lunar_point(LunarPoint::OsculatingApogee, t, f).unwrap();
            max_node = max_node.max(d(mn.longitude_deg, tn.longitude_deg));
            max_apo = max_apo.max(d(ma.longitude_deg, oa.longitude_deg));
            assert!(tn.latitude_deg == 0.0 && mn.latitude_deg.abs() < 1e-9);
            assert!(
                (oa.latitude_deg).abs() < 5.4 && (380_000.0..420_000.0).contains(&oa.distance_km)
            );
        }
        // The true node swings about ±1.7° around the mean node; the
        // osculating apogee up to about ±30° around the mean apogee.
        assert!(max_node > 1.0 && max_node < 2.0, "{max_node}");
        assert!(max_apo > 10.0 && max_apo < 40.0, "{max_apo}");
    }

    #[test]
    fn mean_apogee_lies_on_the_moons_mean_orbit() {
        for k in -100..100 {
            let t = k as f64 * 0.0137;
            let (lon, lat) = mean_apogee(t);
            let node = mean_node_longitude(t);
            // On a circle inclined by i: tan β = tan i · sin(λ − Ω).
            let on_circle =
                MEAN_INCLINATION_DEG.to_radians().tan() * (lon - node).to_radians().sin();
            assert!((lat.to_radians().tan() - on_circle).abs() < 1e-12);
            // The reduction to the ecliptic is at most tan²(i/2) = 0°.1157.
            let d = crate::coords::angle_difference(lon, mean_apogee_in_orbit(t));
            assert!(d.abs() < 0.1158, "{d}");
        }
    }
}
