//! Apparent places: light-time, light deflection and aberration.

use super::engine::Engine;
use crate::ephemeris::body::Body;
use crate::ephemeris::centers;
use crate::ephemeris::state::{State, add3, cross, dot, scale, sub3};
use crate::reference::place::{EARTH_ROTATION_RATE, EarthOrientation, Place};
use crate::time::Time;
use crate::{Error, Result, SPEED_OF_LIGHT_KM_S};

/// Which corrections [`Engine::observe`] applies.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
#[non_exhaustive]
pub enum Correction {
    /// Geometric: both bodies at the same instant. Same as [`Engine::state`].
    None,
    /// Astrometric: the target where it was when the light now arriving left
    /// it (light-time correction). Matches JPL/NAIF `"LT"`.
    LightTime,
    /// Apparent direction: light-time plus stellar aberration due to the
    /// observer's barycentric velocity (relativistic formula). Matches
    /// JPL/NAIF `"LT+S"` to within second-order aberration terms (< 1 mas).
    /// Gravitational light deflection is not applied.
    LightTimeAberration,
    /// Apparent place: light-time, gravitational light deflection by the
    /// Sun, Jupiter and Saturn, then stellar aberration. This is what an
    /// (airless) telescope sees; JPL Horizons' "apparent" quantities use
    /// the same corrections. Behind the disc of one of these three bodies,
    /// where the target cannot be seen, that body bends nothing.
    Apparent,
}

/// Engine, time and observer position (as bits) a [`Deflectors`] is for.
type DeflectorsKey = (u64, u64, [u64; 3]);

/// A body that bends light: its NAIF id, barycentric state, GM and radius.
#[derive(Clone, Copy)]
struct Deflector {
    id: i32,
    position: [f64; 3],
    /// From where it was a light-time earlier (km/s); good to 1e-4.
    velocity: [f64; 3],
    gm: f64,
    radius: f64,
}

impl Deflector {
    /// Whether this is the body with ID `target`, or its planetary system.
    fn is(&self, target: Option<i32>) -> bool {
        target.is_some_and(|t| t == self.id || centers::barycenter(t) == Some(self.id))
    }

    /// Whether the body's own disc covers `target` (km), seen from `obs`
    /// (km) along unit direction `p`: the line of sight passes the centre
    /// closer than the radius, ahead of the observer and before the target.
    ///
    /// That light never arrives, and the formula of [`deflect`] holds only
    /// outside the mass: taken inside, it grows without limit towards the
    /// centre (94″ for Mercury behind the Sun). So there is no deflection
    /// then, which is also what JPL Horizons gives. The position steps by
    /// the deflection at the edge (1.75″ for the Sun) as the target goes
    /// behind the disc and comes out again.
    fn hides(&self, p: [f64; 3], target: [f64; 3], obs: [f64; 3]) -> bool {
        let ahead = sub3(self.position, obs);
        let miss = cross(ahead, p);
        dot(miss, miss) < self.radius * self.radius
            && dot(ahead, p) > 0.0
            && dot(sub3(target, self.position), p) > 0.0
    }
}

type Deflectors = [Option<Deflector>; DEFLECTORS.len()];

std::thread_local! {
    /// The last [`Engine::deflectors`] answer: engine, time and observer.
    static LAST_DEFLECTORS: core::cell::Cell<Option<(DeflectorsKey, Deflectors)>> =
        const { core::cell::Cell::new(None) };
}

impl Engine {
    /// State of `target` as seen from `observer` at time `t` (the reception
    /// time), with the chosen [`Correction`]. km, km/s, ICRF axes.
    ///
    /// Light-time is solved by iteration in the barycentric frame:
    /// `τ = |r_target(t − τ) − r_observer(t)| / c` (Newtonian light
    /// propagation; the relativistic Shapiro delay, at most ~0.1 ms, is
    /// ignored). Source: G. H. Kaplan, USNO Circular 179 (2005), §7;
    /// *Explanatory Supplement to the Astronomical Almanac*, 3rd ed. (2013),
    /// ch. 7.
    ///
    /// Aberration uses the relativistic (Lorentz) formula for the apparent
    /// direction `u′ = [u/γ + β(1 + u·β/(1 + 1/γ))] / (1 + u·β)` with
    /// `β = v_observer / c` (same sources). The returned velocity is the rate
    /// of change of the returned position: it includes the changes of the
    /// light-time, of the deflection and of the aberration (the observer's
    /// acceleration).
    pub fn observe(
        &self,
        target: Body,
        observer: Body,
        t: Time,
        corr: Correction,
    ) -> Result<State> {
        if matches!(corr, Correction::None | Correction::LightTime) {
            return self.sight(target, observer, t, corr);
        }
        let et = t.tdb_seconds();
        if !et.is_finite() {
            return Err(Error::NotFinite);
        }
        let oi = self.resolve(observer, et)?;
        let obs = self.shared_state(oi, 0, et, true)?;
        let acc = self.acceleration(oi, et)?;
        self.observe_from_barycentric(target, obs, et, corr, Some(acc))
    }

    /// [`Engine::observe`] for internal use where only the direction
    /// matters: the velocity leaves out the changes of deflection and
    /// aberration (up to 0.4″ a day).
    pub(crate) fn sight(
        &self,
        target: Body,
        observer: Body,
        t: Time,
        corr: Correction,
    ) -> Result<State> {
        let et = t.tdb_seconds();
        if !et.is_finite() {
            return Err(Error::NotFinite);
        }
        if corr == Correction::None {
            return self.state(target, observer, t);
        }
        let oi = self.resolve(observer, et)?;
        let obs = self.shared_state(oi, 0, et, true)?;
        self.observe_from_barycentric(target, obs, et, corr, None)
    }

    /// Barycentric acceleration of a body, km/s², from its velocity an hour
    /// before and after (from one side only at the edge of the data).
    fn acceleration(&self, id: i32, et: f64) -> Result<[f64; 3]> {
        const H: f64 = 3_600.0;
        let at = |x: f64| match self.shared_state(id, 0, x, true) {
            Ok(s) => Ok((s.velocity, x)),
            Err(Error::NoCoverage { .. }) => Ok((self.shared_state(id, 0, et, true)?.velocity, et)),
            Err(e) => Err(e),
        };
        let ((a, x0), (b, x1)) = (at(et - H)?, at(et + H)?);
        if x1 <= x0 {
            return Err(Error::OutOfRange("speed: data shorter than an hour"));
        }
        Ok(scale(sub3(b, a), 1.0 / (x1 - x0)))
    }

    /// State of `target` as seen from a place on the Earth (topocentric),
    /// GCRS axes, km and km/s, with the chosen [`Correction`]. The observer's
    /// position and velocity (Earth rotation) come from
    /// [`Place::gcrs_state`]; everything else is as in
    /// [`Engine::observe`]. To get apparent right ascension and declination
    /// of date, rotate the result with
    /// [`State::to_frame`]`(`[`Frame::TrueEquatorOfDate`](crate::Frame)`, t)`.
    pub fn observe_at(
        &self,
        target: Body,
        place: &Place,
        t: Time,
        corr: Correction,
    ) -> Result<State> {
        let et = t.tdb_seconds();
        if !et.is_finite() {
            return Err(Error::NotFinite);
        }
        let eo = self.earth_orientation(t);
        if matches!(corr, Correction::None | Correction::LightTime) {
            return self.observe_from_with(target, place, t, corr, &eo);
        }
        let ei = self.resolve(Body::Earth, et)?;
        let local = place.gcrs_state_with(&eo);
        let obs = self.shared_state(ei, 0, et, true)?.add(&local);
        // The place circles the Earth's axis (the last row of the true
        // equator of date): a = ω × v.
        let spin = scale(eo.npb[2], EARTH_ROTATION_RATE);
        let acc = add3(self.acceleration(ei, et)?, cross(spin, local.velocity));
        self.observe_from_barycentric(target, obs, et, corr, Some(acc))
    }

    /// [`Engine::observe_at`] for internal use where only the direction
    /// matters (see [`Engine::sight`]).
    pub(crate) fn sight_at(
        &self,
        target: Body,
        place: &Place,
        t: Time,
        corr: Correction,
    ) -> Result<State> {
        self.observe_from_with(target, place, t, corr, &self.earth_orientation(t))
    }

    /// [`Engine::sight_at`] with the Earth's orientation already known.
    pub(crate) fn observe_from_with(
        &self,
        target: Body,
        place: &Place,
        t: Time,
        corr: Correction,
        eo: &EarthOrientation,
    ) -> Result<State> {
        let et = t.tdb_seconds();
        if !et.is_finite() {
            return Err(Error::NotFinite);
        }
        let earth = self.shared_state(self.resolve(Body::Earth, et)?, 0, et, true)?;
        let obs = earth.add(&place.gcrs_state_with(eo));
        if corr == Correction::None {
            let ti = self.resolve(target, et)?;
            return Ok(self.state_by_id(ti, 0, et)?.sub(&obs));
        }
        self.observe_from_barycentric(target, obs, et, corr, None)
    }

    /// Light-time (and optionally deflection and aberration) for an observer
    /// with barycentric state `obs` at `et`. With the observer's acceleration
    /// the velocity is the exact rate of the position; without it the changes
    /// of deflection and aberration are left out.
    fn observe_from_barycentric(
        &self,
        target: Body,
        obs: State,
        et: f64,
        corr: Correction,
        acceleration: Option<[f64; 3]>,
    ) -> Result<State> {
        let c = SPEED_OF_LIGHT_KM_S;
        // Light-time τ solves f(τ) = |r_target(t − τ) − r_observer(t)|/c − τ = 0.
        // Start from the distance and its rate at t itself, then Newton steps
        // using the target's velocity: f′(τ) = −1 − ṙ/c, with ṙ the rate of
        // change of the distance with emission time. The step left after
        // the first is of order a τ²/c (a the target's acceleration), tens
        // of microseconds, so the second state evaluated is normally the
        // final one.
        let ti0 = self.resolve(target, et)?;
        let s0 = self.state_by_id(ti0, 0, et)?;
        let r0 = sub3(s0.position, obs.position);
        let d0 = dot(r0, r0).sqrt();
        let rdot0 = if d0 > 0.0 {
            dot(r0, s0.velocity) / d0
        } else {
            0.0
        };
        let mut tau = d0 / (c + rdot0);
        let mut converged = false;
        let mut ti = ti0;
        let mut tgt = State::default();
        for _ in 0..20 {
            // Far from J2000 the time is coarse (61 µs at ±12,000 years, in
            // which the Moon moves 1.8 m with the Earth), so et − τ is
            // rounded; `tau` becomes the light-time of the instant actually
            // evaluated, and the step below makes up the difference.
            let te = et - tau;
            tau = et - te;
            ti = self.resolve(target, te)?;
            tgt = self.state_by_id(ti, 0, te)?;
            let r = sub3(tgt.position, obs.position);
            let d = dot(r, r).sqrt();
            let rdot = if d > 0.0 {
                dot(r, tgt.velocity) / d
            } else {
                0.0
            };
            let step = (d / c - tau) / (1.0 + rdot / c);
            // In a step under 1 ms the target moves along a straight line:
            // its acceleration (under 1e-3 km/s² even for close moons) adds
            // less than 1e-9 km, so no new evaluation is needed.
            if step.abs() <= 1e-3 {
                for (p, v) in tgt.position.iter_mut().zip(tgt.velocity) {
                    *p -= v * step;
                }
                converged = true;
                break;
            }
            tau += step;
        }
        if !converged {
            return Err(Error::NoConvergence);
        }
        let r = sub3(tgt.position, obs.position);
        let dist = dot(r, r).sqrt();
        let mut out = State {
            position: r,
            velocity: sub3(tgt.velocity, obs.velocity),
        };
        if dist > 0.0 {
            // dτ/dt = r̂·(v_t − v_o) / (c + r̂·v_t); dr/dt = v_t(1 − dτ/dt) − v_o.
            let mut u = scale(r, 1.0 / dist);
            let dtau = dot(u, sub3(tgt.velocity, obs.velocity)) / (c + dot(u, tgt.velocity));
            out.velocity = sub3(scale(tgt.velocity, 1.0 - dtau), obs.velocity);
            if corr == Correction::Apparent {
                u = self.deflect_all(u, tgt.position, &obs, et, Some(ti))?;
            }
            if matches!(corr, Correction::LightTimeAberration | Correction::Apparent) {
                out.position = scale(aberrate(u, scale(obs.velocity, 1.0 / c)), dist);
                if let Some(acc) = acceleration {
                    out.velocity = self.apparent_rate(&tgt, dtau, &obs, acc, et, corr, Some(ti))?;
                }
            }
        }
        Ok(out)
    }

    /// Rate of the apparent position (deflected and aberrated direction ×
    /// distance): the same formulas a minute before and after `et`, with the
    /// target, the observer and the deflecting bodies moved along their known
    /// motion, so no further ephemeris position is needed. `dtau` is the rate
    /// of the light-time. Whether a deflecting body hides the target is
    /// decided once, at `et`, so the step at the edge of its disc never
    /// enters the rate.
    #[allow(clippy::too_many_arguments)]
    fn apparent_rate(
        &self,
        target: &State,
        dtau: f64,
        obs: &State,
        acc: [f64; 3],
        et: f64,
        corr: Correction,
        skip: Option<i32>,
    ) -> Result<[f64; 3]> {
        const H: f64 = 60.0;
        let masses = if corr == Correction::Apparent {
            self.deflectors(obs.position, et)?
        } else {
            [None; DEFLECTORS.len()]
        };
        let line = sub3(target.position, obs.position);
        let line = scale(line, 1.0 / dot(line, line).sqrt());
        let bends = |m: &&Deflector| !m.is(skip) && !m.hides(line, target.position, obs.position);
        let at = |h: f64| {
            let o = add3(
                obs.position,
                add3(scale(obs.velocity, h), scale(acc, 0.5 * h * h)),
            );
            let ov = add3(obs.velocity, scale(acc, h));
            let p = add3(target.position, scale(target.velocity, h * (1.0 - dtau)));
            let r = sub3(p, o);
            let d = dot(r, r).sqrt();
            let mut u = scale(r, 1.0 / d);
            for m in masses.iter().flatten().filter(bends) {
                let b = add3(m.position, scale(m.velocity, h));
                u = deflect(u, p, o, b, m.gm);
            }
            scale(aberrate(u, scale(ov, 1.0 / SPEED_OF_LIGHT_KM_S)), d)
        };
        Ok(scale(sub3(at(H), at(-H)), 1.0 / (2.0 * H)))
    }

    /// The bodies of [`DEFLECTORS`] this ephemeris has, each where it was
    /// when light reaching `obs` at `et` passed it (approximately: one
    /// light-time from the observer). The last answer is kept per thread:
    /// every target of a chart needs the same one.
    fn deflectors(&self, obs: [f64; 3], et: f64) -> Result<Deflectors> {
        let key = (self.uid, et.to_bits(), obs.map(f64::to_bits));
        match LAST_DEFLECTORS.with(|l| l.get()) {
            Some((k, d)) if k == key => return Ok(d),
            _ => {}
        }
        let c = SPEED_OF_LIGHT_KM_S;
        let mut out: Deflectors = [None; DEFLECTORS.len()];
        for (slot, (body, gm, radius)) in out.iter_mut().zip(DEFLECTORS) {
            let Ok(bi) = self.resolve_system(body, et) else {
                continue;
            };
            let now = self.shared_state(bi, 0, et, false)?.position;
            let lt = dot(sub3(now, obs), sub3(now, obs)).sqrt() / c;
            if lt * c < radius {
                // The observer itself: a planet's centre is up to 312 km
                // from the barycentre its system is taken at.
                continue;
            }
            let s = match self.shared_state(bi, 0, et - lt, false) {
                Ok(s) => s,
                Err(Error::NoCoverage { .. }) => continue,
                Err(e) => return Err(e),
            };
            *slot = Some(Deflector {
                id: bi,
                position: s.position,
                velocity: scale(sub3(now, s.position), 1.0 / lt),
                gm,
                radius,
            });
        }
        LAST_DEFLECTORS.with(|l| l.set(Some((key, out))));
        Ok(out)
    }

    /// Gravitational light deflection by every body in [`DEFLECTORS`] the
    /// ephemeris has, except `skip`, the target itself, and any that hides
    /// the target ([`Deflector::hides`]): `u` is the unit
    /// direction observer → target, `target` the target's barycentric
    /// position at emission (km), `obs` the observer's barycentric state.
    pub(crate) fn deflect_all(
        &self,
        u: [f64; 3],
        target: [f64; 3],
        obs: &State,
        et: f64,
        skip: Option<i32>,
    ) -> Result<[f64; 3]> {
        let mut out = u;
        for m in self.deflectors(obs.position, et)?.iter().flatten() {
            if !m.is(skip) && !m.hides(u, target, obs.position) {
                out = deflect(out, target, obs.position, m.position, m.gm);
            }
        }
        Ok(out)
    }
}

/// Bodies whose gravity deflects light in [`Correction::Apparent`], with GM
/// (km³/s², DE440: Park et al. 2021, AJ 161:105) and radius (km; the Sun's of
/// IAU 2015 Resolution B3, the planets' at the equator: Archinal et al. 2018,
/// Celest. Mech. Dyn. Astron. 130:22). Jupiter and Saturn matter
/// only within a few arcminutes of their discs (≤ 16 and 6 mas at the limb);
/// taking them at their systems' barycentres changes that by under 0.1 mas.
const DEFLECTORS: [(Body, f64, f64); 3] = [
    (Body::Sun, 132_712_440_041.279_42, 695_700.0),
    (Body::Jupiter, 126_712_764.1, 71_492.0),
    (Body::Saturn, 37_940_584.841_8, 60_268.0),
];

/// Gravitational deflection of light from a body at `target` (barycentric,
/// km, at emission) seen from `obs` (km) along unit direction `p`, by a
/// mass `gm` at `defl` (km): post-Newtonian formula
/// `p′ = p + (2GM / c²E) · [(p·q) e − (e·p) q] / (1 + q·e)`,
/// `q` = unit vector deflector → target, `e` = unit vector deflector →
/// observer, `E` = |observer − deflector|. Sources: S. A. Klioner, "A
/// practical relativistic model for microarcsecond astrometry in space",
/// AJ 125:1580 (2003); G. H. Kaplan, USNO Circular 179 (2005), ch. 7;
/// *Explanatory Supplement to the Astronomical Almanac*, 3rd ed. (2013),
/// ch. 7. Returns a unit vector.
fn deflect(p: [f64; 3], target: [f64; 3], obs: [f64; 3], defl: [f64; 3], gm: f64) -> [f64; 3] {
    let c = SPEED_OF_LIGHT_KM_S;
    let qv = sub3(target, defl);
    let ev = sub3(obs, defl);
    let qn = dot(qv, qv).sqrt();
    let en = dot(ev, ev).sqrt();
    if qn == 0.0 || en == 0.0 {
        return p;
    }
    let q = scale(qv, 1.0 / qn);
    let e = scale(ev, 1.0 / en);
    let qe = 1.0 + dot(q, e);
    if qe < 1e-12 {
        // Target exactly behind the deflector's centre: undefined.
        return p;
    }
    let k = 2.0 * gm / (c * c * en) / qe;
    let pq = dot(p, q);
    let ep = dot(e, p);
    let d = add3(p, scale(sub3(scale(e, pq), scale(q, ep)), k));
    scale(d, 1.0 / dot(d, d).sqrt())
}

/// Relativistic aberration of unit direction `u` for an observer moving with
/// velocity `beta` (in units of c). Returns a unit vector.
pub(crate) fn aberrate(u: [f64; 3], beta: [f64; 3]) -> [f64; 3] {
    let b2 = dot(beta, beta);
    let ginv = (1.0 - b2).max(0.0).sqrt();
    let f1 = dot(u, beta);
    let f2 = 1.0 + f1 / (1.0 + ginv);
    let p = scale(add3(scale(u, ginv), scale(beta, f2)), 1.0 / (1.0 + f1));
    let n = dot(p, p).sqrt();
    scale(p, 1.0 / n)
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::AU_KM;

    /// Only what is behind the disc is hidden: not what passes in front of
    /// it, stands beside it, or is on the other side of the sky.
    #[test]
    fn what_a_disc_hides() {
        let sun = Deflector {
            id: 10,
            position: [0.0; 3],
            velocity: [0.0; 3],
            gm: DEFLECTORS[0].1,
            radius: DEFLECTORS[0].2,
        };
        let earth = [AU_KM, 0.0, 0.0];
        let hidden = |target: [f64; 3]| {
            let r = sub3(target, earth);
            sun.hides(scale(r, 1.0 / dot(r, r).sqrt()), target, earth)
        };
        assert!(hidden([-AU_KM, 0.0, 0.0]) && hidden([-AU_KM, 1.3e6, 0.0]));
        assert!(!hidden([-AU_KM, 1.5e6, 0.0]));
        assert!(!hidden([0.3 * AU_KM, 0.0, 0.0]));
        assert!(!hidden([5.0 * AU_KM, 0.0, 0.0]));
    }

    #[test]
    fn aberration_properties() {
        let u = [0.6, 0.8, 0.0];
        let beta = [1.0e-4, 0.0, 0.0];
        let a = aberrate(u, beta);
        assert!((dot(a, a) - 1.0).abs() < 1e-15);
        // First order: u' ≈ u + β − (u·β)u.
        let first = sub3(add3(u, beta), scale(u, dot(u, beta)));
        for k in 0..3 {
            assert!((a[k] - first[k]).abs() < 1e-8);
        }
        // No velocity: no change.
        assert_eq!(aberrate(u, [0.0; 3]), u);
    }
}
