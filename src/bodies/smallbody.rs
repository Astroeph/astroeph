//! Asteroids and comets from osculating orbital elements, by numerical
//! integration through the planets' gravity.
//!
//! # Method
//!
//! 1. Heliocentric osculating elements (ecliptic and equinox J2000, as
//!    published by the JPL Small-Body Database) give the initial state by the
//!    two-body solution: Kepler's equation for elliptic orbits, its
//!    hyperbolic form for `e > 1`, and Barker's equation for `e ≈ 1`.
//!    Ecliptic J2000 is turned into ICRF axes with the obliquity
//!    84381.448″ (the value that defines JPL's J2000 ecliptic frame).
//! 2. The barycentric state is integrated with the Dormand–Prince 5(4)
//!    Runge–Kutta method (adaptive step), under the Newtonian attraction of
//!    the Sun, the eight planets (system barycentres for Mars–Neptune), the
//!    Moon and Pluto, at the DE440 positions, plus the Sun's post-Newtonian
//!    (Schwarzschild) term.
//! 3. Positions between steps come from cubic Hermite interpolation of the
//!    stored states; observing adds light-time, deflection and aberration
//!    exactly as for planets.
//!
//! 4. Comets: optional non-gravitational acceleration
//!    ([`NonGravitational`], [`Engine::integrate_orbit_with`]) by the model of
//!    Marsden, Sekanina & Yeomans (1973): `a = g(r) (A1 r̂ + A2 t̂ + A3 n̂)`
//!    with radial `r̂`, normal `n̂ = (r × v)/|r × v|` and transverse
//!    `t̂ = n̂ × r̂` (heliocentric), and the water-ice sublimation law
//!    `g(r) = α (r/r₀)^−m (1 + (r/r₀)^n)^−k`, `α = 0.111262`, `r₀ = 2.808 AU`,
//!    `m = 2.15`, `n = 5.093`, `k = 4.6142`. `A1–A3` (AU/day²) are those
//!    published with the JPL Small-Body Database orbit.
//!
//! Not modelled: perturbations by other asteroids (JPL's orbit solutions
//! include the 16 largest), the asteroid Yarkovsky force and the delay
//! parameter `DT` of asymmetric comet models. Expect arcsecond-level drift
//! over several years from the element epoch; integrate from elements with
//! an epoch close to the times of interest.
//!
//! # Sources
//!
//! * Two-body motion: Meeus (1998) ch. 30, 33, 34; *Explanatory Supplement*
//!   3rd ed. (2013) ch. 8.
//! * J. R. Dormand, P. J. Prince, "A family of embedded Runge–Kutta
//!   formulae", J. Comp. Appl. Math. 6 (1980) 19.
//! * Schwarzschild term: IERS Conventions (2010), Technical Note 36,
//!   eq. 10.12.
//! * GM values: R. S. Park et al., "The JPL Planetary and Lunar Ephemerides
//!   DE440 and DE441", AJ 161:105 (2021).
//! * B. G. Marsden, Z. Sekanina, D. K. Yeomans, "Comets and nongravitational
//!   forces. V", AJ 78, 211 (1973), eq. (4) and Table I.
//! * Element frame: JPL SBDB / NAIF definition of the ECLIPJ2000 frame
//!   (IAU 1976 obliquity 84381.448″).

use crate::events::Zodiac;
use crate::frames::{Frame, FrameRotation};
use crate::{
    AU_KM, Body, Correction, Engine, Error, Place, Result, SPEED_OF_LIGHT_KM_S, State, Time,
};

const DAY: f64 = 86_400.0;
/// GM of the Sun, km³/s² (DE440).
const GM_SUN: f64 = 132_712_440_041.279_42;
/// Perturbers and their GM, km³/s² (DE440).
const PERTURBERS: [(Body, f64); 11] = [
    (Body::Sun, GM_SUN),
    (Body::Mercury, 22_031.868_551),
    (Body::Venus, 324_858.592),
    (Body::Earth, 398_600.435_507),
    (Body::Moon, 4_902.800_118),
    (Body::Mars, 42_828.375_816),
    (Body::Jupiter, 126_712_764.1),
    (Body::Saturn, 37_940_584.841_8),
    (Body::Uranus, 5_794_556.4),
    (Body::Neptune, 6_836_527.100_58),
    (Body::Pluto, 975.5),
];
/// Obliquity defining JPL's J2000 ecliptic, radians (84381.448″).
const ECLIPJ2000_OBLIQUITY: f64 = 84_381.448 / 3600.0 * core::f64::consts::PI / 180.0;

/// Comet non-gravitational parameters (AU/day²), as published with JPL
/// Small-Body Database orbits: radial `a1`, transverse `a2`, normal `a3`.
#[derive(Debug, Clone, Copy, PartialEq, Default)]
pub struct NonGravitational {
    /// Radial parameter A1, AU/day².
    pub a1: f64,
    /// Transverse parameter A2, AU/day².
    pub a2: f64,
    /// Normal parameter A3, AU/day².
    pub a3: f64,
}

impl NonGravitational {
    fn check(&self) -> Result<()> {
        if [self.a1, self.a2, self.a3]
            .iter()
            .all(|x| x.is_finite() && x.abs() < 1e-5)
        {
            Ok(())
        } else {
            Err(Error::OutOfRange(
                "non-gravitational parameters must be finite and |A| < 1e-5 AU/d²",
            ))
        }
    }

    /// Acceleration (km/s²) at heliocentric position `r` and velocity `v`.
    fn accel(&self, r: [f64; 3], v: [f64; 3]) -> [f64; 3] {
        const ALPHA: f64 = 0.111_262_042_6;
        const R0: f64 = 2.808;
        const M: f64 = 2.15;
        const N: f64 = 5.093;
        const K: f64 = 4.6142;
        let rn = (r[0] * r[0] + r[1] * r[1] + r[2] * r[2]).sqrt();
        let h = [
            r[1] * v[2] - r[2] * v[1],
            r[2] * v[0] - r[0] * v[2],
            r[0] * v[1] - r[1] * v[0],
        ];
        let hn = (h[0] * h[0] + h[1] * h[1] + h[2] * h[2]).sqrt();
        if !(rn > 0.0 && hn > 0.0) {
            return [0.0; 3];
        }
        let x = rn / AU_KM / R0;
        let g = ALPHA * x.powf(-M) * (1.0 + x.powf(N)).powf(-K);
        let ru: [f64; 3] = core::array::from_fn(|i| r[i] / rn);
        let nu: [f64; 3] = core::array::from_fn(|i| h[i] / hn);
        let tu = [
            nu[1] * ru[2] - nu[2] * ru[1],
            nu[2] * ru[0] - nu[0] * ru[2],
            nu[0] * ru[1] - nu[1] * ru[0],
        ];
        // AU/day² → km/s².
        let k = g * AU_KM / (DAY * DAY);
        core::array::from_fn(|i| k * (self.a1 * ru[i] + self.a2 * tu[i] + self.a3 * nu[i]))
    }
}

/// Heliocentric osculating orbital elements, ecliptic and equinox J2000.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct OrbitalElements {
    /// Osculation epoch, Julian Date (TDB).
    pub epoch_jd: f64,
    /// Perihelion distance, AU.
    pub q_au: f64,
    /// Eccentricity.
    pub eccentricity: f64,
    /// Inclination, degrees.
    pub i_deg: f64,
    /// Longitude of the ascending node, degrees.
    pub node_deg: f64,
    /// Argument of perihelion, degrees.
    pub peri_deg: f64,
    /// Time of perihelion passage, Julian Date (TDB).
    pub tp_jd: f64,
}

impl OrbitalElements {
    /// From semi-major axis and mean anomaly at the epoch (elliptic orbits).
    #[allow(clippy::too_many_arguments)]
    pub fn from_mean_anomaly(
        epoch_jd: f64,
        a_au: f64,
        e: f64,
        i_deg: f64,
        node_deg: f64,
        peri_deg: f64,
        mean_anomaly_deg: f64,
    ) -> Result<OrbitalElements> {
        if !(a_au > 0.0 && (0.0..1.0).contains(&e)) {
            return Err(Error::OutOfRange(
                "mean-anomaly elements need a > 0 and 0 <= e < 1",
            ));
        }
        let n = mean_motion(a_au); // rad/day
        Ok(OrbitalElements {
            epoch_jd,
            q_au: a_au * (1.0 - e),
            eccentricity: e,
            i_deg,
            node_deg,
            peri_deg,
            tp_jd: epoch_jd - mean_anomaly_deg.to_radians() / n,
        })
    }

    fn check(&self) -> Result<()> {
        let v = [
            self.epoch_jd,
            self.q_au,
            self.eccentricity,
            self.i_deg,
            self.node_deg,
            self.peri_deg,
            self.tp_jd,
        ];
        if !v.iter().all(|x| x.is_finite()) {
            return Err(Error::NotFinite);
        }
        if !(self.q_au > 0.0 && self.eccentricity >= 0.0) {
            return Err(Error::OutOfRange("need q > 0 and e >= 0"));
        }
        Ok(())
    }

    /// Heliocentric two-body state at the epoch: km and km/s, ICRF axes.
    pub fn heliocentric_state(&self) -> Result<State> {
        self.check()?;
        let mu = GM_SUN * DAY * DAY / (AU_KM * AU_KM * AU_KM); // AU³/day²
        let dt = self.epoch_jd - self.tp_jd;
        let (q, e) = (self.q_au, self.eccentricity);
        // Position and velocity in the orbital plane (x towards perihelion),
        // AU and AU/day.
        let (x, y, vx, vy) = if (e - 1.0).abs() < 1e-8 {
            // Barker's equation: s³ + 3s = W. Solved for |W|: before
            // perihelion W is negative and the sum would lose its digits.
            let w = 3.0 * (mu / (2.0 * q * q * q)).sqrt() * dt;
            let z = (w.abs() + (w * w + 4.0).sqrt()) / 2.0;
            let s = (z.cbrt() - 1.0 / z.cbrt()).copysign(w);
            let sdot = (mu / (2.0 * q * q * q)).sqrt() / (1.0 + s * s);
            (
                q * (1.0 - s * s),
                2.0 * q * s,
                -2.0 * q * s * sdot,
                2.0 * q * sdot,
            )
        } else if e < 1.0 {
            let a = q / (1.0 - e);
            let n = (mu / (a * a * a)).sqrt();
            let m = (n * dt).rem_euclid(core::f64::consts::TAU);
            let mut ea = if e > 0.8 { core::f64::consts::PI } else { m };
            for _ in 0..100 {
                let d = (ea - e * ea.sin() - m) / (1.0 - e * ea.cos());
                ea -= d;
                if d.abs() < 1e-15 {
                    break;
                }
            }
            let (se, ce) = ea.sin_cos();
            let b = a * (1.0 - e * e).sqrt();
            let den = 1.0 - e * ce;
            (a * (ce - e), b * se, -a * n * se / den, b * n * ce / den)
        } else {
            let a = q / (e - 1.0);
            let n = (mu / (a * a * a)).sqrt();
            let m = n * dt;
            let mut h = (2.0 * m / e).asinh();
            for _ in 0..200 {
                let d = (e * h.sinh() - h - m) / (e * h.cosh() - 1.0);
                h -= d;
                if d.abs() < 1e-15 {
                    break;
                }
            }
            let (sh, ch) = (h.sinh(), h.cosh());
            let b = a * (e * e - 1.0).sqrt();
            let den = e * ch - 1.0;
            (a * (e - ch), b * sh, -a * n * sh / den, b * n * ch / den)
        };
        let (so, co) = self.node_deg.to_radians().sin_cos();
        let (sw, cw) = self.peri_deg.to_radians().sin_cos();
        let (si, ci) = self.i_deg.to_radians().sin_cos();
        let p = [co * cw - so * sw * ci, so * cw + co * sw * ci, sw * si];
        let qv = [-co * sw - so * cw * ci, -so * sw + co * cw * ci, cw * si];
        let (se, ce) = ECLIPJ2000_OBLIQUITY.sin_cos();
        let to_eq = |v: [f64; 3]| [v[0], ce * v[1] - se * v[2], se * v[1] + ce * v[2]];
        let r = to_eq(core::array::from_fn(|k| (x * p[k] + y * qv[k]) * AU_KM));
        let v = to_eq(core::array::from_fn(|k| {
            (vx * p[k] + vy * qv[k]) * AU_KM / DAY
        }));
        if !r.iter().chain(&v).all(|x| x.is_finite()) {
            return Err(Error::OutOfRange("orbital elements too extreme"));
        }
        Ok(State {
            position: r,
            velocity: v,
        })
    }
}

fn mean_motion(a_au: f64) -> f64 {
    let mu = GM_SUN * DAY * DAY / (AU_KM * AU_KM * AU_KM);
    (mu / (a_au * a_au * a_au)).sqrt()
}

/// How many steps the integration of an orbit over `seconds` may try: four
/// times what it should need, which is some 500 a turn (more for long
/// ellipses) and one every two days, and 100,000 more (about a second). An
/// error if the orbit is too small for its many turns.
fn most_steps(elements: &OrbitalElements, seconds: f64) -> Result<usize> {
    let days = seconds / DAY;
    let mut need = days / 2.0;
    if elements.eccentricity < 1.0 {
        let a = elements.q_au / (1.0 - elements.eccentricity);
        let turns = days * mean_motion(a) / core::f64::consts::TAU;
        // The smallest known orbits, of asteroids inside the Earth's orbit,
        // are over 0.4 AU.
        if a < 0.3 && turns > 1_000.0 {
            return Err(Error::OutOfRange(
                "integrate_orbit: too many turns of an orbit this close to the Sun",
            ));
        }
        need += 500.0 * turns;
    }
    Ok((100_000.0 + 4.0 * need).min(5_000_000.0) as usize)
}

/// One integrator step: TDB seconds from J2000, position (km), velocity (km/s).
type Step = (f64, [f64; 3], [f64; 3]);

/// An integrated trajectory: barycentric states at the integrator's steps.
#[derive(Debug, Clone)]
pub struct SmallBody {
    /// `(TDB seconds from J2000, position km, velocity km/s)`, increasing.
    steps: Vec<Step>,
}

impl SmallBody {
    /// Start of the integrated span, TDB seconds from J2000.
    pub fn start_tdb_seconds(&self) -> f64 {
        self.steps[0].0
    }

    /// End of the integrated span, TDB seconds from J2000.
    pub fn end_tdb_seconds(&self) -> f64 {
        self.steps[self.steps.len() - 1].0
    }

    /// Number of integrator steps stored.
    pub fn len(&self) -> usize {
        self.steps.len()
    }

    /// `true` if no steps are stored (never, for a value from
    /// [`Engine::integrate_orbit`]).
    pub fn is_empty(&self) -> bool {
        self.steps.is_empty()
    }

    /// Barycentric state (km, km/s, ICRF) at `et` (TDB seconds from J2000).
    pub fn barycentric_state(&self, et: f64) -> Result<State> {
        let (a, b) = (self.start_tdb_seconds(), self.end_tdb_seconds());
        if !(et >= a && et <= b) {
            return Err(Error::OutOfRange("time outside the integrated span"));
        }
        if let [(_, position, velocity)] = self.steps[..] {
            return Ok(State { position, velocity });
        }
        let k = self
            .steps
            .partition_point(|s| s.0 <= et)
            .clamp(1, self.steps.len() - 1);
        let (t0, p0, v0) = self.steps[k - 1];
        let (t1, p1, v1) = self.steps[k];
        let h = t1 - t0;
        let s = if h > 0.0 { (et - t0) / h } else { 0.0 };
        // Cubic Hermite basis and derivatives.
        let (s2, s3) = (s * s, s * s * s);
        let (h00, h10, h01, h11) = (
            2.0 * s3 - 3.0 * s2 + 1.0,
            s3 - 2.0 * s2 + s,
            -2.0 * s3 + 3.0 * s2,
            s3 - s2,
        );
        let (d00, d10, d01, d11) = (
            6.0 * s2 - 6.0 * s,
            3.0 * s2 - 4.0 * s + 1.0,
            -6.0 * s2 + 6.0 * s,
            3.0 * s2 - 2.0 * s,
        );
        Ok(State {
            position: core::array::from_fn(|i| {
                h00 * p0[i] + h10 * h * v0[i] + h01 * p1[i] + h11 * h * v1[i]
            }),
            velocity: core::array::from_fn(|i| {
                if h > 0.0 {
                    (d00 * p0[i] + d01 * p1[i]) / h + d10 * v0[i] + d11 * v1[i]
                } else {
                    v0[i]
                }
            }),
        })
    }
}

impl Engine {
    /// Barycentric acceleration (km/s²) of a massless body at `r` (km) at
    /// `et`, and the Sun's position and velocity for the relativistic term.
    fn accel(
        &self,
        et: f64,
        r: [f64; 3],
        v: [f64; 3],
        ng: Option<&NonGravitational>,
    ) -> Result<[f64; 3]> {
        let t = Time::from_tdb_seconds(et)?;
        let mut acc = [0.0; 3];
        for (body, gm) in PERTURBERS {
            let id = self.resolve_system(body, t.tdb_seconds())?;
            let s = self.state_by_id(id, 0, t.tdb_seconds())?;
            let d: [f64; 3] = core::array::from_fn(|i| r[i] - s.position[i]);
            let dn2 = d[0] * d[0] + d[1] * d[1] + d[2] * d[2];
            let dn = dn2.sqrt();
            let f = gm / (dn2 * dn);
            for i in 0..3 {
                acc[i] -= f * d[i];
            }
            if body == Body::Sun {
                // Schwarzschild term (IERS 2010 eq. 10.12, heliocentric).
                let c2 = SPEED_OF_LIGHT_KM_S * SPEED_OF_LIGHT_KM_S;
                let vr: [f64; 3] = core::array::from_fn(|i| v[i] - s.velocity[i]);
                let v2 = vr[0] * vr[0] + vr[1] * vr[1] + vr[2] * vr[2];
                let rv = d[0] * vr[0] + d[1] * vr[1] + d[2] * vr[2];
                let k = gm / (c2 * dn2 * dn);
                for i in 0..3 {
                    acc[i] += k * ((4.0 * gm / dn - v2) * d[i] + 4.0 * rv * vr[i]);
                }
                if let Some(ng) = ng {
                    let a = ng.accel(d, vr);
                    for i in 0..3 {
                        acc[i] += a[i];
                    }
                }
            }
        }
        Ok(acc)
    }

    /// A pure two-body (Keplerian) orbit around the Sun from fixed elements
    /// over `[start, end]` (TDB), with no planetary perturbations: for
    /// hypothetical or fictitious bodies defined by published elements, or
    /// a quick approximation. The heliocentric two-body position is added to
    /// the Sun's barycentric position from the ephemeris; observing then
    /// works as for [`Engine::integrate_orbit`] results.
    pub fn kepler_orbit(
        &self,
        elements: &OrbitalElements,
        start: Time,
        end: Time,
    ) -> Result<SmallBody> {
        elements.heliocentric_state()?;
        let (a, b) = (start.tdb_seconds(), end.tdb_seconds());
        if !(a.is_finite() && b.is_finite()) || b < a {
            return Err(Error::OutOfRange("need start <= end"));
        }
        if b - a > 1.0e4 * 365.25 * DAY {
            return Err(Error::OutOfRange(
                "kepler_orbit: span longer than 10 000 years",
            ));
        }
        // Step: at most a day, and short near the Sun (a fraction of the
        // perihelion time scale ∝ q^1.5, 58.13 days for q = 1 AU), which
        // keeps the cubic Hermite interpolation well below 1 km.
        let step = (0.01 * elements.q_au.powf(1.5) * 58.13 * DAY).clamp(600.0, DAY);
        let n = (((b - a) / step).ceil() as usize).max(1);
        if n > 4_000_000 {
            return Err(Error::OutOfRange(
                "kepler_orbit: span too long for an orbit this close to the Sun",
            ));
        }
        let mut steps = Vec::with_capacity(n + 1);
        for k in 0..=n {
            let et = if k == n { b } else { a + k as f64 * step };
            let jd = 2_451_545.0 + et / DAY;
            let h = OrbitalElements {
                epoch_jd: jd,
                ..*elements
            }
            .heliocentric_state()?;
            let sun = self.state(
                Body::Sun,
                Body::SolarSystemBarycenter,
                Time::from_tdb_seconds(et)?,
            )?;
            steps.push((
                et,
                core::array::from_fn(|i| h.position[i] + sun.position[i]),
                core::array::from_fn(|i| h.velocity[i] + sun.velocity[i]),
            ));
        }
        Ok(SmallBody { steps })
    }

    /// Integrate an orbit from its elements over `[start, end]` (TDB), the
    /// element epoch need not lie inside. Positions are then available from
    /// [`SmallBody::barycentric_state`] and the observing methods.
    ///
    /// The time it takes grows with the turns around the Sun (some 5 ms
    /// each). More than 1,000 turns of an orbit smaller than 0.3 AU,
    /// where no asteroid or comet is known to stay, are an error, as is an
    /// orbit that cannot be followed ([`Error::NoConvergence`]).
    pub fn integrate_orbit(
        &self,
        elements: &OrbitalElements,
        start: Time,
        end: Time,
    ) -> Result<SmallBody> {
        self.integrate_orbit_with(elements, None, start, end)
    }

    /// As [`Engine::integrate_orbit`], with a comet's non-gravitational
    /// parameters (`None`: gravity only).
    pub fn integrate_orbit_with(
        &self,
        elements: &OrbitalElements,
        nongrav: Option<NonGravitational>,
        start: Time,
        end: Time,
    ) -> Result<SmallBody> {
        if let Some(ng) = &nongrav {
            ng.check()?;
        }
        let ng = nongrav.as_ref();
        let helio = elements.heliocentric_state()?;
        let et0 = (elements.epoch_jd - 2_451_545.0) * DAY;
        let sun = self.state(
            Body::Sun,
            Body::SolarSystemBarycenter,
            Time::from_tdb_seconds(et0)?,
        )?;
        let y0 = (helio.position, helio.velocity);
        let y0 = (
            core::array::from_fn(|i| y0.0[i] + sun.position[i]),
            core::array::from_fn(|i| y0.1[i] + sun.velocity[i]),
        );
        let (a, b) = (start.tdb_seconds(), end.tdb_seconds());
        if !(a.is_finite() && b.is_finite()) || b < a {
            return Err(Error::OutOfRange("need start <= end"));
        }
        let most = most_steps(elements, et0 - a.min(et0) + (b.max(et0) - et0))?;
        let mut steps = Vec::new();
        // Integrate backwards to `a` (if needed), then forwards to `b`.
        let lo = a.min(et0);
        let hi = b.max(et0);
        let mut back = if lo < et0 {
            self.propagate(et0, y0, lo, ng, most)?
        } else {
            Vec::new()
        };
        back.reverse();
        steps.extend(back);
        steps.push((et0, y0.0, y0.1));
        if hi > et0 {
            steps.extend(self.propagate(et0, y0, hi, ng, most)?);
        }
        Ok(SmallBody { steps })
    }

    /// Dormand–Prince 5(4) from `t0` to `t1` (either direction); returns the
    /// accepted steps after `t0`. An error after trying `most` steps.
    fn propagate(
        &self,
        t0: f64,
        y0: ([f64; 3], [f64; 3]),
        t1: f64,
        ng: Option<&NonGravitational>,
        most: usize,
    ) -> Result<Vec<Step>> {
        type Y = [f64; 6];
        let f = |t: f64, y: &Y| -> Result<Y> {
            let a = self.accel(t, [y[0], y[1], y[2]], [y[3], y[4], y[5]], ng)?;
            Ok([y[3], y[4], y[5], a[0], a[1], a[2]])
        };
        const C: [f64; 7] = [0.0, 0.2, 0.3, 0.8, 8.0 / 9.0, 1.0, 1.0];
        const A: [[f64; 6]; 7] = [
            [0.0; 6],
            [0.2, 0.0, 0.0, 0.0, 0.0, 0.0],
            [3.0 / 40.0, 9.0 / 40.0, 0.0, 0.0, 0.0, 0.0],
            [44.0 / 45.0, -56.0 / 15.0, 32.0 / 9.0, 0.0, 0.0, 0.0],
            [
                19372.0 / 6561.0,
                -25360.0 / 2187.0,
                64448.0 / 6561.0,
                -212.0 / 729.0,
                0.0,
                0.0,
            ],
            [
                9017.0 / 3168.0,
                -355.0 / 33.0,
                46732.0 / 5247.0,
                49.0 / 176.0,
                -5103.0 / 18656.0,
                0.0,
            ],
            [
                35.0 / 384.0,
                0.0,
                500.0 / 1113.0,
                125.0 / 192.0,
                -2187.0 / 6784.0,
                11.0 / 84.0,
            ],
        ];
        const B5: [f64; 7] = [
            35.0 / 384.0,
            0.0,
            500.0 / 1113.0,
            125.0 / 192.0,
            -2187.0 / 6784.0,
            11.0 / 84.0,
            0.0,
        ];
        const B4: [f64; 7] = [
            5179.0 / 57600.0,
            0.0,
            7571.0 / 16695.0,
            393.0 / 640.0,
            -92097.0 / 339200.0,
            187.0 / 2100.0,
            1.0 / 40.0,
        ];
        let dir = if t1 >= t0 { 1.0 } else { -1.0 };
        let mut t = t0;
        let mut y: Y = [y0.0[0], y0.0[1], y0.0[2], y0.1[0], y0.1[1], y0.1[2]];
        let mut h = dir * 0.5 * DAY;
        let mut out = Vec::new();
        let mut k0 = f(t, &y)?;
        // Per-step error target: 1e-12 of the heliocentric scale (position
        // ~1 mm at 1 AU) and of the velocity scale.
        let mut guard = 0usize;
        while (t1 - t) * dir > 0.0 {
            guard += 1;
            if guard > most {
                return Err(Error::NoConvergence);
            }
            if (t + h - t1) * dir > 0.0 {
                h = t1 - t;
            }
            if t + h == t {
                return Err(Error::NoConvergence); // steps too short to count
            }
            let mut k = [[0.0; 6]; 7];
            k[0] = k0;
            for s in 1..7 {
                let mut ys = y;
                for (j, kj) in k.iter().enumerate().take(s) {
                    for i in 0..6 {
                        ys[i] += h * A[s][j] * kj[i];
                    }
                }
                k[s] = f(t + C[s] * h, &ys)?;
            }
            let mut y5 = y;
            let mut err = 0.0f64;
            for i in 0..6 {
                let mut s5 = 0.0;
                let mut s4 = 0.0;
                for s in 0..7 {
                    s5 += B5[s] * k[s][i];
                    s4 += B4[s] * k[s][i];
                }
                y5[i] += h * s5;
                let scale = if i < 3 {
                    1e-12 * (y[i].abs().max(AU_KM * 0.1))
                } else {
                    1e-12 * (y[i].abs().max(1.0))
                };
                let e = (h * (s5 - s4)).abs() / scale;
                // Not a number (`max` would skip it) or infinite: a step
                // through the Sun. Try a shorter one.
                err = if e.is_finite() && y5[i].is_finite() {
                    err.max(e)
                } else {
                    f64::INFINITY
                };
            }
            if err <= 1.0 {
                t += h;
                y = y5;
                k0 = k[6];
                out.push((t, [y[0], y[1], y[2]], [y[3], y[4], y[5]]));
            }
            let factor = if err == 0.0 {
                5.0
            } else {
                (0.9 * err.powf(-0.2)).clamp(0.2, 5.0)
            };
            h *= factor;
            // Keep dense output accurate: at most 2 days per step.
            if h.abs() > 2.0 * DAY {
                h = dir * 2.0 * DAY;
            }
        }
        Ok(out)
    }

    fn observe_track(
        &self,
        body: &SmallBody,
        obs: State,
        et: f64,
        corr: Correction,
    ) -> Result<State> {
        let c = SPEED_OF_LIGHT_KM_S;
        let mut tau = 0.0;
        if corr != Correction::None {
            for _ in 0..20 {
                let p = body.barycentric_state(et - tau)?.position;
                let r: [f64; 3] = core::array::from_fn(|i| p[i] - obs.position[i]);
                let nt = (r[0] * r[0] + r[1] * r[1] + r[2] * r[2]).sqrt() / c;
                let done = (nt - tau).abs() < 1e-9;
                tau = nt;
                if done {
                    break;
                }
            }
        }
        let tgt = body.barycentric_state(et - tau)?;
        let r: [f64; 3] = core::array::from_fn(|i| tgt.position[i] - obs.position[i]);
        let dist = (r[0] * r[0] + r[1] * r[1] + r[2] * r[2]).sqrt();
        let mut out = State {
            position: r,
            velocity: core::array::from_fn(|i| tgt.velocity[i] - obs.velocity[i]),
        };
        if dist > 0.0 && corr != Correction::None {
            let mut u: [f64; 3] = core::array::from_fn(|i| r[i] / dist);
            if corr == Correction::Apparent {
                u = self.deflect_all(u, tgt.position, &obs, et, None)?;
            }
            if matches!(corr, Correction::LightTimeAberration | Correction::Apparent) {
                let beta = core::array::from_fn(|i| obs.velocity[i] / c);
                let a = crate::ephemeris::apparent::aberrate(u, beta);
                out.position = core::array::from_fn(|i| a[i] * dist);
            }
        }
        Ok(out)
    }

    /// Geocentric position of an integrated small body at `t` (ICRF; km,
    /// km/s), with the chosen corrections.
    pub fn observe_small_body(&self, body: &SmallBody, t: Time, corr: Correction) -> Result<State> {
        let earth = self.state(Body::Earth, Body::SolarSystemBarycenter, t)?;
        self.observe_track(body, earth, t.tdb_seconds(), corr)
    }

    /// Topocentric position of an integrated small body seen from `place`.
    pub fn observe_small_body_at(
        &self,
        body: &SmallBody,
        place: &Place,
        t: Time,
        corr: Correction,
    ) -> Result<State> {
        let earth = self.state(Body::Earth, Body::SolarSystemBarycenter, t)?;
        self.observe_track(
            body,
            earth.add(&place.gcrs_state_with(&self.earth_orientation(t))),
            t.tdb_seconds(),
            corr,
        )
    }

    /// Apparent geocentric ecliptic longitude of a small body, degrees.
    pub fn small_body_longitude(&self, body: &SmallBody, t: Time, zodiac: Zodiac) -> Result<f64> {
        let s = FrameRotation::new(Frame::TrueEclipticOfDate, t).apply(&self.observe_small_body(
            body,
            t,
            Correction::Apparent,
        )?);
        let lon = s.spherical().longitude_deg;
        let ayan = match zodiac {
            Zodiac::Tropical => 0.0,
            Zodiac::Sidereal(a) => a.value(t)?.true_deg,
        };
        Ok((lon - ayan).rem_euclid(360.0) % 360.0)
    }
}

/// Brightness model of an asteroid or comet.
///
/// * [`SmallBodyMagnitude::HG`]: the IAU H, G system (E. Bowell et al.,
///   "Application of photometric models to asteroids", in *Asteroids II*,
///   Univ. Arizona Press 1989, pp. 524–556):
///   `V = H + 5 log(r Δ) − 2.5 log[(1 − G) Φ₁ + G Φ₂]`,
///   `Φᵢ = exp(−Aᵢ tan(α/2)^Bᵢ)`, A₁ = 3.33, B₁ = 0.63, A₂ = 1.87, B₂ = 1.22.
///   H and G are listed for every numbered asteroid (JPL SBDB, MPC).
/// * [`SmallBodyMagnitude::Comet`]: total ("T-mag") magnitude of a comet in
///   the convention of the JPL Small-Body Database and Horizons:
///   `m = M1 + 5 log Δ + K1 log r` (K1 = 2.5 n for activity ∝ r⁻ⁿ).
///
/// `r` = Sun–body and `Δ` = observer–body distance in AU, `α` the phase
/// angle.
#[derive(Debug, Clone, Copy, PartialEq)]
pub enum SmallBodyMagnitude {
    /// Asteroid: absolute magnitude H and slope parameter G.
    HG {
        /// Absolute magnitude.
        h: f64,
        /// Slope parameter (0.15 if unknown).
        g: f64,
    },
    /// Comet: total absolute magnitude M1 and slope K1.
    Comet {
        /// Total absolute magnitude.
        m1: f64,
        /// Activity slope (JPL "k1").
        k1: f64,
    },
}

impl SmallBodyMagnitude {
    /// Apparent magnitude for distances `r_au`, `delta_au` and phase angle
    /// `phase_deg`.
    pub fn magnitude(&self, r_au: f64, delta_au: f64, phase_deg: f64) -> Result<f64> {
        if !(r_au.is_finite() && delta_au.is_finite() && phase_deg.is_finite()) {
            return Err(Error::NotFinite);
        }
        if r_au <= 0.0 || delta_au <= 0.0 || !(0.0..=180.0).contains(&phase_deg) {
            return Err(Error::OutOfRange("magnitude: r, Δ > 0 and phase 0–180°"));
        }
        match *self {
            SmallBodyMagnitude::HG { h, g } => {
                if !(h.is_finite() && g.is_finite()) {
                    return Err(Error::NotFinite);
                }
                let t = (phase_deg.to_radians() / 2.0).tan();
                let p1 = (-3.33 * t.powf(0.63)).exp();
                let p2 = (-1.87 * t.powf(1.22)).exp();
                let f = (1.0 - g) * p1 + g * p2;
                if f <= 0.0 {
                    return Err(Error::OutOfRange("H, G: phase function not positive"));
                }
                Ok(h + 5.0 * (r_au * delta_au).log10() - 2.5 * f.log10())
            }
            SmallBodyMagnitude::Comet { m1, k1 } => {
                if !(m1.is_finite() && k1.is_finite()) {
                    return Err(Error::NotFinite);
                }
                Ok(m1 + 5.0 * delta_au.log10() + k1 * r_au.log10())
            }
        }
    }
}

/// Brightness of a small body and what it depends on.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct SmallBodyAppearance {
    /// Apparent magnitude.
    pub magnitude: f64,
    /// Distance from the Sun, AU.
    pub sun_distance_au: f64,
    /// Distance from the Earth, AU.
    pub earth_distance_au: f64,
    /// Phase angle Sun–body–Earth, degrees.
    pub phase_angle_deg: f64,
}

impl Engine {
    /// Apparent geocentric magnitude of an integrated small body at `t`,
    /// with `r`, `Δ` and the phase angle from its light-time corrected
    /// position.
    pub fn small_body_magnitude(
        &self,
        body: &SmallBody,
        t: Time,
        model: SmallBodyMagnitude,
    ) -> Result<SmallBodyAppearance> {
        let geo = self.observe_small_body(body, t, Correction::LightTime)?;
        let d = geo.position;
        let delta = geo.distance_km();
        let lt = delta / SPEED_OF_LIGHT_KM_S;
        let tb = Time::from_tdb_seconds(t.tdb_seconds() - lt)?;
        let earth = self.state(Body::Earth, Body::SolarSystemBarycenter, t)?;
        let sun = self.state(Body::Sun, Body::SolarSystemBarycenter, tb)?;
        // Sun → body at the emission time.
        let h = [
            earth.position[0] + d[0] - sun.position[0],
            earth.position[1] + d[1] - sun.position[1],
            earth.position[2] + d[2] - sun.position[2],
        ];
        let r = (h[0] * h[0] + h[1] * h[1] + h[2] * h[2]).sqrt();
        if r == 0.0 || delta == 0.0 {
            return Err(Error::OutOfRange("small body at the Sun or the Earth"));
        }
        // Phase angle: between body→Sun (−h) and body→Earth (−d).
        let c = (h[0] * d[0] + h[1] * d[1] + h[2] * d[2]) / (r * delta);
        let phase = c.clamp(-1.0, 1.0).acos().to_degrees();
        let (r_au, d_au) = (r / AU_KM, delta / AU_KM);
        Ok(SmallBodyAppearance {
            magnitude: model.magnitude(r_au, d_au, phase)?,
            sun_distance_au: r_au,
            earth_distance_au: d_au,
            phase_angle_deg: phase,
        })
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn hg_and_comet_magnitudes_match_horizons() {
        // JPL Horizons 2026: (1) Ceres, H = 3.34, G = 0.12; (2) 2P/Encke,
        // M1 = 16, k1 = 4.5 — r, Δ, S-T-O and APmag / T-mag as listed.
        let ceres = SmallBodyMagnitude::HG { h: 3.34, g: 0.12 };
        for (r, d, a, m) in [
            (2.887018170189, 2.774_408_884_205_87, 19.8728, 8.893),
            (2.834912297077, 3.580_468_995_340_21, 11.8550, 9.120),
            (2.776822394168, 3.778_747_184_574_62, 2.6491, 8.739),
            (2.658948179780, 2.361_465_598_106_68, 21.8692, 8.429),
        ] {
            let v = ceres.magnitude(r, d, a).unwrap();
            assert!((v - m).abs() < 0.0015, "{v} {m}");
        }
        let encke = SmallBodyMagnitude::Comet { m1: 16.0, k1: 4.5 };
        for (r, d, m) in [
            (3.797736282463, 4.229_085_911_398_35, 21.739),
            (0.981809876068, 0.893_189_673_562_75, 15.719),
        ] {
            let v = encke.magnitude(r, d, 10.0).unwrap();
            assert!((v - m).abs() < 0.0015, "{v} {m}");
        }
        assert!(ceres.magnitude(-1.0, 1.0, 0.0).is_err());
        assert!(ceres.magnitude(1.0, 1.0, f64::NAN).is_err());
    }

    fn energy_and_h(s: &State) -> (f64, [f64; 3]) {
        let r = s.position;
        let v = s.velocity;
        let rn = (r[0] * r[0] + r[1] * r[1] + r[2] * r[2]).sqrt();
        let v2 = v[0] * v[0] + v[1] * v[1] + v[2] * v[2];
        (
            v2 / 2.0 - GM_SUN / rn,
            [
                r[1] * v[2] - r[2] * v[1],
                r[2] * v[0] - r[0] * v[2],
                r[0] * v[1] - r[1] * v[0],
            ],
        )
    }

    /// The two sides of a parabola mirror each other: a day before
    /// perihelion is as far from the Sun as a day after it.
    #[test]
    fn parabolas_are_symmetric() {
        for (q, days) in [
            (0.0055, 1_000.0),
            (0.0055, 20_000.0),
            (0.001, 20_000.0),
            (1.0, 50.0),
        ] {
            let at = |dt: f64| {
                let o = OrbitalElements {
                    epoch_jd: 2_451_545.0 + dt,
                    q_au: q,
                    eccentricity: 1.0,
                    i_deg: 0.0,
                    node_deg: 0.0,
                    peri_deg: 0.0,
                    tp_jd: 2_451_545.0,
                };
                o.heliocentric_state().unwrap().distance_km()
            };
            let (before, after) = (at(-days), at(days));
            assert!(
                (before / after - 1.0).abs() < 1e-14,
                "q = {q}, {days} days: {before} {after}"
            );
        }
    }

    #[test]
    fn two_body_conics() {
        // Elliptic: vis-viva energy −μ/2a, perihelion distance at t = tp.
        let e = OrbitalElements::from_mean_anomaly(2_451_545.0, 2.5, 0.2, 10.0, 80.0, 70.0, 0.0)
            .unwrap();
        let s = e.heliocentric_state().unwrap();
        let (en, h) = energy_and_h(&s);
        let a_km = 2.5 * AU_KM;
        assert!((en + GM_SUN / (2.0 * a_km)).abs() / en.abs() < 1e-12);
        let rn = (s.position.iter().map(|x| x * x).sum::<f64>()).sqrt();
        assert!((rn - 2.0 * AU_KM).abs() < 1e-3);
        // Angular momentum normal tilted by i from the ecliptic pole.
        let hn = (h.iter().map(|x| x * x).sum::<f64>()).sqrt();
        let (se, ce) = ECLIPJ2000_OBLIQUITY.sin_cos();
        let pole = [0.0, -se, ce];
        let cosi = (h[0] * pole[0] + h[1] * pole[1] + h[2] * pole[2]) / hn;
        assert!((cosi.acos().to_degrees() - 10.0).abs() < 1e-9);
        // Hyperbolic and parabolic at perihelion: r = q; parabolic energy 0.
        for ecc in [1.5, 1.0] {
            let o = OrbitalElements {
                epoch_jd: 2_451_545.0,
                q_au: 1.2,
                eccentricity: ecc,
                i_deg: 5.0,
                node_deg: 1.0,
                peri_deg: 2.0,
                tp_jd: 2_451_545.0,
            };
            let s = o.heliocentric_state().unwrap();
            let rn = (s.position.iter().map(|x| x * x).sum::<f64>()).sqrt();
            assert!((rn - 1.2 * AU_KM).abs() < 1e-3);
            let (en, _) = energy_and_h(&s);
            let expect = if ecc == 1.0 {
                0.0
            } else {
                GM_SUN / (2.0 * 1.2 * AU_KM / (ecc - 1.0))
            };
            assert!(
                (en - expect).abs() < 1e-9 * GM_SUN / AU_KM,
                "{ecc}: {en} vs {expect}"
            );
        }
        // Away from perihelion all three still satisfy the energy equation.
        for ecc in [0.9999, 1.0, 1.0001] {
            let o = OrbitalElements {
                epoch_jd: 2_451_600.0,
                q_au: 0.5,
                eccentricity: ecc,
                i_deg: 5.0,
                node_deg: 1.0,
                peri_deg: 2.0,
                tp_jd: 2_451_545.0,
            };
            let s = o.heliocentric_state().unwrap();
            let (en, _) = energy_and_h(&s);
            let expect = if ecc == 1.0 {
                0.0
            } else {
                -GM_SUN * (1.0 - ecc) / (2.0 * 0.5 * AU_KM)
            };
            assert!(
                (en - expect).abs() < 1e-6 * GM_SUN / AU_KM,
                "{ecc}: {en} vs {expect}"
            );
        }
    }
}
