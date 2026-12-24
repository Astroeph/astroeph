//! Orbital elements of the planets and the Moon, and the positions of their
//! nodes and apsides (mean or osculating).
//!
//! # Osculating elements
//!
//! The two-body (Keplerian) orbit that a body would follow from its
//! position and velocity at one instant, relative to a centre: the Sun for
//! the planets, the Earth for the Moon. The gravitational parameter is
//! `μ = GM_centre + GM_body` (DE440 values), the physically consistent
//! two-body choice, and the one JPL Horizons uses;
//! [`elements_from_state`] takes any `μ`. For Mars to Pluto they are the
//! orbit of the planet with its moons (the system's barycentre): the planet
//! alone also circles that point in days, which would show as false swings
//! of the orbit (over half an AU in Pluto's aphelion).
//! The reference plane is the xy-plane of the chosen [`Frame`] (normally
//! [`Frame::EclipticJ2000`] or an ecliptic of date).
//!
//! # Mean elements
//!
//! Mean orbits of Mercury–Neptune from E. M. Standish, *Keplerian Elements
//! for Approximate Positions of the Major Planets*, JPL Solar System
//! Dynamics (Table 2a, elements and their linear rates on the mean ecliptic
//! and equinox of J2000, and Table 2b, further terms of the mean anomaly of
//! Jupiter to Neptune; retrieved 2026-12-14 from
//! `ssd.jpl.nasa.gov/planets/approx_pos.html`). They are valid from 3000 BC
//! to AD 3000. The table has no Pluto. For it, and outside those years,
//! [`NodeMethod::Mean`] returns an error. For the Moon's mean
//! node and apogee use [`crate::LunarPoint`].
//!
//! # Nodes and apsides
//!
//! The ascending node is where the orbit crosses the reference plane going
//! north (true anomaly `ν = −ω`), the descending node `ν = π − ω`; the
//! perihelion `ν = 0` and the aphelion `ν = π`, each at its distance on the
//! orbit `r = a(1 − e²) / (1 + e cos ν)`. They are returned as points in
//! space, heliocentric (geocentric for the Moon) and geocentric.
//!
//! # Sources
//!
//! * State vector ↔ elements: D. A. Vallado, *Fundamentals of
//!   Astrodynamics and Applications*, 4th ed. (2013), §2.5 (RV2COE), §2.6
//!   (COE2RV); J. Meeus, *Astronomical Algorithms*, 2nd ed. (1998), ch. 30,
//!   33.
//! * GM values: R. S. Park et al., *AJ* 161:105 (2021) (DE440).
//! * Mean elements: Standish (JPL SSD), as above. The J2000 ecliptic of
//!   that table is turned into ICRF axes with the obliquity 84381.448″
//!   (JPL's ECLIPJ2000 frame).

use crate::ephemeris::state::cross;
use crate::frames::{Frame, FrameRotation};
use crate::{AU_KM, Body, Engine, Error, Result, State, Time};
use core::f64::consts::{PI, TAU};

const DAY: f64 = 86_400.0;

/// GM, km³/s² (DE440, Park et al. 2021).
pub fn gm_km3_s2(body: Body) -> Option<f64> {
    Some(match body.canonical() {
        Body::Sun => 132_712_440_041.279_42,
        Body::Mercury => 22_031.868_551,
        Body::Venus => 324_858.592,
        Body::Earth => 398_600.435_507,
        Body::Moon => 4_902.800_118,
        Body::EarthMoonBarycenter => 398_600.435_507 + 4_902.800_118,
        Body::Mars => 42_828.375_816,
        Body::Jupiter => 126_712_764.1,
        Body::Saturn => 37_940_584.841_8,
        Body::Uranus => 5_794_556.4,
        Body::Neptune => 6_836_527.100_58,
        Body::Pluto => 975.5,
        _ => return None,
    })
}

/// Keplerian elements of an orbit at one instant. Angles in degrees,
/// distances in AU, referred to the xy-plane and x-axis of a frame.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Elements {
    /// Semi-major axis, AU (negative for hyperbolic orbits).
    pub semi_major_axis_au: f64,
    /// Eccentricity.
    pub eccentricity: f64,
    /// Inclination to the reference plane, degrees.
    pub inclination_deg: f64,
    /// Longitude of the ascending node Ω, degrees.
    pub node_deg: f64,
    /// Argument of perihelion ω, degrees.
    pub arg_perihelion_deg: f64,
    /// Longitude of perihelion ϖ = Ω + ω, degrees.
    pub perihelion_longitude_deg: f64,
    /// Mean anomaly M, degrees (elliptic orbits; hyperbolic: the hyperbolic
    /// mean anomaly).
    pub mean_anomaly_deg: f64,
    /// True anomaly ν, degrees.
    pub true_anomaly_deg: f64,
    /// Mean longitude L = ϖ + M, degrees.
    pub mean_longitude_deg: f64,
    /// Mean motion, degrees per day.
    pub mean_motion_deg_day: f64,
    /// Sidereal period, days (`None` unless elliptic).
    pub period_days: Option<f64>,
    /// Perihelion distance q, AU.
    pub perihelion_distance_au: f64,
    /// Aphelion distance Q, AU (`None` unless elliptic).
    pub aphelion_distance_au: Option<f64>,
    /// Time of perihelion passage, TDB Julian date (the nearest one).
    pub perihelion_time_jd_tdb: f64,
}

/// Osculating elements from a state (position km, velocity km/s, any
/// inertial axes) relative to the attracting centre, for gravitational
/// parameter `mu_km3_s2`, at `et` (TDB seconds from J2000, for the
/// perihelion time). The reference plane is the xy-plane of the axes.
pub fn elements_from_state(s: &State, mu_km3_s2: f64, et: f64) -> Result<Elements> {
    let (r, v) = (s.position, s.velocity);
    if !(r.iter().chain(v.iter()).all(|x| x.is_finite()) && mu_km3_s2 > 0.0 && et.is_finite()) {
        return Err(Error::NotFinite);
    }
    let rn = norm(r);
    if rn == 0.0 {
        return Err(Error::OutOfRange(
            "orbital elements of a body at its centre",
        ));
    }
    let mu = mu_km3_s2;
    let h = cross(r, v);
    let hn = norm(h);
    if hn == 0.0 {
        return Err(Error::OutOfRange("rectilinear orbit has no elements"));
    }
    let v2 = dot(v, v);
    let rv = dot(r, v);
    let ev: [f64; 3] = core::array::from_fn(|i| ((v2 - mu / rn) * r[i] - rv * v[i]) / mu);
    let e = norm(ev);
    let energy = v2 / 2.0 - mu / rn;
    let p = hn * hn / mu;
    let inc = (h[2] / hn).clamp(-1.0, 1.0).acos();
    // Node vector n = k × h.
    let n = [-h[1], h[0], 0.0];
    let nn = norm(n);
    let node = if nn > 1e-14 * hn {
        n[1].atan2(n[0])
    } else {
        0.0
    };
    // Argument of latitude u (from the node) and true anomaly.
    let (un, ux) = if nn > 1e-14 * hn {
        let nhat = [n[0] / nn, n[1] / nn, 0.0];
        let w = cross(h, nhat);
        (dot(r, w) / hn, dot(r, nhat))
    } else {
        (r[1] * h[2].signum(), r[0])
    };
    let u = un.atan2(ux);
    let nu = if e > 1e-14 {
        // ν from e·cos ν = p/r − 1 and e·sin ν = (r·v) √(p/μ) / r.
        (rv * (p / mu).sqrt() / rn).atan2(p / rn - 1.0)
    } else {
        u
    };
    let omega = (u - nu).rem_euclid(TAU);
    let q = p / (1.0 + e);
    let (a, mean_anom, n_rad_s) = if e < 1.0 {
        let a = -mu / (2.0 * energy);
        let ea = 2.0 * (((1.0 - e) / (1.0 + e)).sqrt() * (nu / 2.0).tan()).atan();
        let m = (ea - e * ea.sin()).rem_euclid(TAU);
        (a, m, (mu / (a * a * a)).sqrt())
    } else if e > 1.0 {
        let a = -mu / (2.0 * energy); // negative
        let f = 2.0 * (((e - 1.0) / (e + 1.0)).sqrt() * (nu / 2.0).tan()).atanh();
        let m = e * f.sinh() - f;
        (a, m, (mu / (-a * a * a)).sqrt())
    } else {
        // Parabolic: Barker, M = s + s³/3 with s = tan(ν/2), n = √(μ/(2q³)).
        let s3 = (nu / 2.0).tan();
        (
            f64::INFINITY,
            s3 + s3 * s3 * s3 / 3.0,
            (mu / (2.0 * q * q * q)).sqrt(),
        )
    };
    // Nearest perihelion passage.
    let mut m_signed = mean_anom;
    if e < 1.0 && m_signed > PI {
        m_signed -= TAU;
    }
    let tp_et = et - m_signed / n_rad_s;
    let deg = |x: f64| x.to_degrees();
    let n360 = |x: f64| x.rem_euclid(360.0) % 360.0;
    let node_d = n360(deg(node));
    let omega_d = n360(deg(omega));
    let elliptic = e < 1.0;
    Ok(Elements {
        semi_major_axis_au: a / AU_KM,
        eccentricity: e,
        inclination_deg: deg(inc),
        node_deg: node_d,
        arg_perihelion_deg: omega_d,
        perihelion_longitude_deg: n360(node_d + omega_d),
        mean_anomaly_deg: if elliptic {
            n360(deg(mean_anom))
        } else {
            deg(mean_anom)
        },
        true_anomaly_deg: n360(deg(nu)),
        mean_longitude_deg: n360(node_d + omega_d + deg(mean_anom)),
        mean_motion_deg_day: deg(n_rad_s) * DAY,
        period_days: elliptic.then_some(TAU / n_rad_s / DAY),
        perihelion_distance_au: q / AU_KM,
        aphelion_distance_au: elliptic.then_some(a * (1.0 + e) / AU_KM),
        perihelion_time_jd_tdb: 2_451_545.0 + tp_et / DAY,
    })
}

/// Mean or osculating nodes and apsides.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
pub enum NodeMethod {
    /// From the mean orbit (Standish, JPL; Mercury–Neptune, 3000 BC to
    /// AD 3000).
    Mean,
    /// From the osculating orbit at the instant.
    Osculating,
}

/// A point of an orbit: positions in km, ICRF axes.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct OrbitPoint {
    /// Relative to the orbit's centre (Sun; Earth for the Moon).
    pub from_center: [f64; 3],
    /// Relative to the Earth's centre (geometric, no light-time).
    pub geocentric: [f64; 3],
}

/// Nodes and apsides of an orbit.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct NodesApsides {
    /// Ascending node.
    pub ascending_node: OrbitPoint,
    /// Descending node.
    pub descending_node: OrbitPoint,
    /// Perihelion (perigee for the Moon).
    pub perihelion: OrbitPoint,
    /// Aphelion (apogee); `None` for an orbit that is not elliptic.
    pub aphelion: Option<OrbitPoint>,
    /// The elements the points were computed from.
    pub elements: Elements,
}

/// Standish Table 2a: a (AU), e, I, L, ϖ, Ω (deg) and rates per century.
const MEAN: [(Body, [f64; 6], [f64; 6]); 8] = [
    (
        Body::Mercury,
        [
            0.38709843,
            0.20563661,
            7.00559432,
            252.25166724,
            77.45771895,
            48.33961819,
        ],
        [
            0.00000000,
            0.00002123,
            -0.00590158,
            149472.67486623,
            0.15940013,
            -0.12214182,
        ],
    ),
    (
        Body::Venus,
        [
            0.72332102,
            0.00676399,
            3.39777545,
            181.97970850,
            131.76755713,
            76.67261496,
        ],
        [
            -0.00000026,
            -0.00005107,
            0.00043494,
            58517.81560260,
            0.05679648,
            -0.27274174,
        ],
    ),
    (
        Body::EarthMoonBarycenter,
        [
            1.00000018,
            0.01673163,
            -0.00054346,
            100.46691572,
            102.93005885,
            -5.11260389,
        ],
        [
            -0.00000003,
            -0.00003661,
            -0.01337178,
            35999.37306329,
            0.31795260,
            -0.24123856,
        ],
    ),
    (
        Body::Mars,
        [
            1.52371243,
            0.09336511,
            1.85181869,
            -4.56813164,
            -23.91744784,
            49.71320984,
        ],
        [
            0.00000097,
            0.00009149,
            -0.00724757,
            19140.29934243,
            0.45223625,
            -0.26852431,
        ],
    ),
    (
        Body::Jupiter,
        [
            5.20248019,
            0.04853590,
            1.29861416,
            34.33479152,
            14.27495244,
            100.29282654,
        ],
        [
            -0.00002864,
            0.00018026,
            -0.00322699,
            3034.90371757,
            0.18199196,
            0.13024619,
        ],
    ),
    (
        Body::Saturn,
        [
            9.54149883,
            0.05550825,
            2.49424102,
            50.07571329,
            92.86136063,
            113.63998702,
        ],
        [
            -0.00003065,
            -0.00032044,
            0.00451969,
            1222.11494724,
            0.54179478,
            -0.25015002,
        ],
    ),
    (
        Body::Uranus,
        [
            19.18797948,
            0.04685740,
            0.77298127,
            314.20276625,
            172.43404441,
            73.96250215,
        ],
        [
            -0.00020455,
            -0.00001550,
            -0.00180155,
            428.49512595,
            0.09266985,
            0.05739699,
        ],
    ),
    (
        Body::Neptune,
        [
            30.06952752,
            0.00895439,
            1.77005520,
            304.22289287,
            46.68158724,
            131.78635853,
        ],
        [
            0.00006447,
            0.00000818,
            0.00022400,
            218.46515314,
            0.01009938,
            -0.00606302,
        ],
    ),
];

/// Terms of the mean anomaly `M = L − ϖ + b T² + c cos fT + s sin fT`
/// (Table 2b): b, c, s and f in degrees, T in centuries from J2000.
const MEAN_ANOMALY: [(Body, [f64; 4]); 4] = [
    (
        Body::Jupiter,
        [-0.00012452, 0.06064060, -0.35635438, 38.35125000],
    ),
    (
        Body::Saturn,
        [0.00025899, -0.13434469, 0.87320147, 38.35125000],
    ),
    (
        Body::Uranus,
        [0.00058331, -0.97731848, 0.17689245, 7.67025000],
    ),
    (
        Body::Neptune,
        [-0.00041348, 0.68346318, -0.10162547, 7.67025000],
    ),
];
/// First and last moment of the table, centuries from J2000.
const MEAN_SPAN: core::ops::RangeInclusive<f64> = -50.0..=10.01;

/// Obliquity of JPL's ECLIPJ2000 frame, radians.
const ECLIPJ2000_OBLIQUITY: f64 = 84_381.448 / 3600.0 * PI / 180.0;

/// Rotation ICRF → JPL's ECLIPJ2000 (about x by the obliquity).
fn icrf_to_eclipj2000() -> crate::frames::Matrix3 {
    let (se, ce) = ECLIPJ2000_OBLIQUITY.sin_cos();
    [[1.0, 0.0, 0.0], [0.0, ce, se], [0.0, -se, ce]]
}

/// Mean elements (on JPL's J2000 ecliptic) at `t`.
fn mean_elements(body: Body, t: Time) -> Result<Elements> {
    let body = if body == Body::Earth {
        Body::EarthMoonBarycenter
    } else {
        body
    };
    let (_, e0, r) = MEAN.iter().find(|m| m.0 == body).ok_or(Error::OutOfRange(
        "mean elements exist for Mercury to Neptune (and the Earth–Moon barycentre)",
    ))?;
    let tc = t.tt_centuries();
    if !MEAN_SPAN.contains(&tc) {
        return Err(Error::OutOfRange(
            "mean elements are valid from 3000 BC to AD 3000",
        ));
    }
    let el: [f64; 6] = core::array::from_fn(|i| e0[i] + r[i] * tc);
    let (a, e, inc, l, varpi, node) = (el[0], el[1], el[2], el[3], el[4], el[5]);
    let n360 = |x: f64| x.rem_euclid(360.0) % 360.0;
    let more = match MEAN_ANOMALY.iter().find(|m| m.0 == body) {
        Some((_, [b, c, s, f])) => {
            let (sin, cos) = (f * tc).to_radians().sin_cos();
            b * tc * tc + c * cos + s * sin
        }
        None => 0.0,
    };
    let m = n360(l - varpi + more);
    // Mean motion from the rate of the mean longitude, degrees per day.
    let n_deg = r[3] / 36_525.0;
    // True anomaly from M (Kepler's equation).
    let mr = m.to_radians();
    let mut ea = mr;
    for _ in 0..50 {
        let d = (ea - e * ea.sin() - mr) / (1.0 - e * ea.cos());
        ea -= d;
        if d.abs() < 1e-15 {
            break;
        }
    }
    let nu = 2.0 * (((1.0 + e) / (1.0 - e)).sqrt() * (ea / 2.0).tan()).atan();
    let msigned = if m > 180.0 { m - 360.0 } else { m };
    Ok(Elements {
        semi_major_axis_au: a,
        eccentricity: e,
        inclination_deg: inc,
        node_deg: n360(node),
        arg_perihelion_deg: n360(varpi - node),
        perihelion_longitude_deg: n360(varpi),
        mean_anomaly_deg: m,
        true_anomaly_deg: n360(nu.to_degrees()),
        mean_longitude_deg: n360(varpi + m),
        mean_motion_deg_day: n_deg,
        period_days: Some(360.0 / n_deg),
        perihelion_distance_au: a * (1.0 - e),
        aphelion_distance_au: Some(a * (1.0 + e)),
        perihelion_time_jd_tdb: {
            let (a1, b1) = t.tdb_jd();
            a1 + b1 - msigned / n_deg
        },
    })
}

/// Unit vectors P (to perihelion) and Q (90° ahead) for Ω, ω, i (radians).
fn pq(node: f64, omega: f64, inc: f64) -> ([f64; 3], [f64; 3]) {
    let (so, co) = node.sin_cos();
    let (sw, cw) = omega.sin_cos();
    let (si, ci) = inc.sin_cos();
    (
        [co * cw - so * sw * ci, so * cw + co * sw * ci, sw * si],
        [-co * sw - so * cw * ci, -so * sw + co * cw * ci, cw * si],
    )
}

impl Engine {
    /// Osculating elements of `body` at `t`, heliocentric (geocentric for
    /// the Moon), with `μ = GM_centre + GM_body`, referred to the
    /// xy-plane of `frame` (e.g. [`Frame::EclipticJ2000`] or
    /// [`Frame::TrueEclipticOfDate`]).
    pub fn orbital_elements(&self, body: Body, t: Time, frame: Frame) -> Result<Elements> {
        let body = body.canonical();
        let (center, s) = self.relative_state(body, t)?;
        let mu = gm_km3_s2(center).unwrap_or(0.0) + gm_km3_s2(body).unwrap_or(0.0);
        // Inertial velocity expressed in the frame's axes (no frame-rotation
        // term: the orbit is that of the inertial motion).
        let m = FrameRotation::new(frame, t).matrix;
        let s = State {
            position: crate::frames::apply(&m, s.position),
            velocity: crate::frames::apply(&m, s.velocity),
        };
        elements_from_state(&s, mu, t.tdb_seconds())
    }

    fn relative_state(&self, body: Body, t: Time) -> Result<(Body, State)> {
        match body {
            Body::Sun | Body::SolarSystemBarycenter => {
                Err(Error::OutOfRange("the Sun has no heliocentric orbit"))
            }
            Body::Moon => Ok((Body::Earth, self.state(Body::Moon, Body::Earth, t)?)),
            _ => {
                let et = t.tdb_seconds();
                let id = self.resolve_system(body, et)?;
                let s = self.state_by_id(id, self.resolve(Body::Sun, et)?, et)?;
                Ok((Body::Sun, s))
            }
        }
    }

    /// Nodes and apsides of `body`'s orbit at `t` (mean or osculating),
    /// referred to the ecliptic: osculating ones to the true ecliptic of
    /// date, mean ones to the J2000 ecliptic of the mean-element table.
    pub fn nodes_and_apsides(
        &self,
        body: Body,
        t: Time,
        method: NodeMethod,
    ) -> Result<NodesApsides> {
        let body = body.canonical();
        // `to_frame` rotates ICRF → the elements' frame; points go back
        // with its transpose.
        let (el, to_frame): (Elements, crate::frames::Matrix3) = match method {
            NodeMethod::Osculating => (
                self.orbital_elements(body, t, Frame::TrueEclipticOfDate)?,
                FrameRotation::new(Frame::TrueEclipticOfDate, t).matrix,
            ),
            NodeMethod::Mean => {
                if body == Body::Moon {
                    return Err(Error::OutOfRange(
                        "for the Moon's mean node and apogee use Engine::lunar_point",
                    ));
                }
                (mean_elements(body, t)?, icrf_to_eclipj2000())
            }
        };
        let to_icrf = |v: [f64; 3]| crate::frames::apply_transpose(&to_frame, v);
        let center = if body == Body::Moon {
            Body::Earth
        } else {
            Body::Sun
        };
        let center_geo = if center == Body::Earth {
            [0.0; 3]
        } else {
            self.state(Body::Sun, Body::Earth, t)?.position
        };
        let (p, q) = pq(
            el.node_deg.to_radians(),
            el.arg_perihelion_deg.to_radians(),
            el.inclination_deg.to_radians(),
        );
        let e = el.eccentricity;
        let semi_latus = el.perihelion_distance_au * (1.0 + e) * AU_KM;
        let point = |nu: f64| -> Option<OrbitPoint> {
            let den = 1.0 + e * nu.cos();
            if den <= 1e-12 {
                return None;
            }
            let r = semi_latus / den;
            let (s, c) = nu.sin_cos();
            let v = to_icrf(core::array::from_fn(|i| r * (c * p[i] + s * q[i])));
            Some(OrbitPoint {
                from_center: v,
                geocentric: core::array::from_fn(|i| v[i] + center_geo[i]),
            })
        };
        let w = el.arg_perihelion_deg.to_radians();
        let missing = || Error::OutOfRange("node at infinity on an open orbit");
        Ok(NodesApsides {
            ascending_node: point(-w).ok_or_else(missing)?,
            descending_node: point(PI - w).ok_or_else(missing)?,
            perihelion: point(0.0).ok_or_else(missing)?,
            aphelion: if e < 1.0 { point(PI) } else { None },
            elements: el,
        })
    }
}

fn dot(a: [f64; 3], b: [f64; 3]) -> f64 {
    a[0] * b[0] + a[1] * b[1] + a[2] * b[2]
}
fn norm(a: [f64; 3]) -> f64 {
    dot(a, a).sqrt()
}
#[cfg(test)]
mod tests {
    use super::*;

    /// Elements → state (Vallado COE2RV) for round-trip tests.
    fn state_of(a: f64, e: f64, i: f64, node: f64, w: f64, nu: f64, mu: f64) -> State {
        let p = a * (1.0 - e * e);
        let (pv, qv) = pq(node, w, i);
        let r = p / (1.0 + e * nu.cos());
        let (s, c) = nu.sin_cos();
        let k = (mu / p).sqrt();
        State {
            position: core::array::from_fn(|j| r * (c * pv[j] + s * qv[j])),
            velocity: core::array::from_fn(|j| k * (-s * pv[j] + (e + c) * qv[j])),
        }
    }

    #[test]
    fn elements_round_trip() {
        let mu = 132_712_440_041.279_42;
        for &(e, i, node, w, nu) in &[
            (0.2, 0.3, 1.0, 2.0, 0.5),
            (0.0167, 0.0001, 3.0, 5.0, 4.0),
            (0.7, 2.5, 0.1, 0.2, 3.0),
            (1.5, 0.4, 2.0, 1.0, 0.8),
        ] {
            let a = if e < 1.0 { 1.5 * AU_KM } else { -2.0 * AU_KM };
            let s = state_of(a, e, i, node, w, nu, mu);
            let el = elements_from_state(&s, mu, 0.0).unwrap();
            let d = |x: f64, y: f64| ((x - y.to_degrees() + 540.0).rem_euclid(360.0) - 180.0).abs();
            assert!((el.eccentricity - e).abs() < 1e-12, "{e}");
            assert!((el.semi_major_axis_au - a / AU_KM).abs() < 1e-9);
            assert!(d(el.inclination_deg, i) < 1e-9);
            assert!(d(el.node_deg, node) < 1e-9, "{} {node}", el.node_deg);
            assert!(
                d(el.arg_perihelion_deg, w) < 1e-9,
                "{} {w}",
                el.arg_perihelion_deg
            );
            assert!(d(el.true_anomaly_deg, nu) < 1e-9);
        }
    }

    #[test]
    fn mean_elements_are_tabulated_values_at_j2000() {
        let el = mean_elements(Body::Mars, Time::J2000).unwrap();
        assert!((el.node_deg - 49.71320984).abs() < 1e-6);
        assert!((el.perihelion_longitude_deg - (360.0 - 23.91744784)).abs() < 1e-6);
        assert!((el.period_days.unwrap() - 687.0).abs() < 0.5);
        assert!(mean_elements(Body::Pluto, Time::J2000).is_err());
    }

    /// With the terms of Table 2b, and the years both tables are for.
    #[test]
    fn mean_anomalies_of_the_outer_planets() {
        // L − ϖ of Table 2a plus c of Table 2b, by hand.
        for (body, m) in [
            (Body::Jupiter, 34.33479152 - 14.27495244 + 0.06064060),
            (Body::Saturn, 50.07571329 - 92.86136063 + 360.0 - 0.13434469),
            (Body::Uranus, 314.20276625 - 172.43404441 - 0.97731848),
            (Body::Neptune, 304.22289287 - 46.68158724 + 0.68346318),
        ] {
            let el = mean_elements(body, Time::J2000).unwrap();
            assert!((el.mean_anomaly_deg - m).abs() < 1e-9, "{body:?}");
            let l = el.perihelion_longitude_deg + el.mean_anomaly_deg - el.mean_longitude_deg;
            assert!((l / 360.0 - (l / 360.0).round()).abs() < 1e-12, "{body:?}");
        }
        let at = |year| {
            let cal = crate::time::Calendar::Standard;
            let t = Time::from_calendar(crate::TimeScale::TT, year, 6, 1, 0, 0, 0.0, cal);
            mean_elements(Body::Jupiter, t.unwrap()).map(|e| e.mean_anomaly_deg)
        };
        assert!(at(-2999).is_ok() && at(3000).is_ok());
        for year in [-13_000, -3001, 3002, 17_000] {
            assert!(matches!(at(year), Err(Error::OutOfRange(_))), "{year}");
        }
    }
}
