//! Event search: ingresses, stations, aspects, Moon phases, equinoxes and
//! solstices, returns.
//!
//! All events here are **geocentric** and defined on apparent ecliptic
//! longitudes (light-time, deflection and aberration applied; true ecliptic
//! and equinox of date, IAU 2006/2000A), tropical or sidereal ([`Zodiac`]).
//! Such events happen at a definite instant of Terrestrial Time; expressed in
//! UT (civil time) they inherit the uncertainty of ΔT, which every result
//! reports ([`EventTime::ut_uncertainty_s`]).
//!
//! # Method
//!
//! A quantity `a(t)` (an angle) is sampled on a grid fine enough that it
//! cannot move more than a quarter of the spacing between targets in one
//! step; where a body moves faster than expected (an asteroid passing close
//! to the Earth) the step is halved until that holds. Every crossing of a
//! target is refined with Brent's method ([`crate::search::brent`]) to 1 ms.
//! Where the quantity turns back between two samples close to a target, the
//! turning point is looked at too, so two crossings on either side of a
//! station are both found (those less than some seconds apart can be
//! missed). Stations are roots of the longitude rate, computed as a central
//! difference over ±1 hour.
//!
//! # Sources
//!
//! * Definitions of phases, equinoxes and solstices: J. Meeus, *Astronomical
//!   Algorithms*, 2nd ed. (1998) ch. 27 and 49 (also used for test values).
//! * Root finding: R. P. Brent (1973), see [`crate::search`].

pub use super::position::{Position, Zodiac};
use crate::coords::Spherical;
use crate::frames::{Frame, FrameRotation};
use crate::search::{Levels, Scan, brent, for_steps, scan};
use crate::{Body, Correction, Engine, Error, Result, Time};

/// When an event happens.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct EventTime {
    /// The instant (exact in TT/TDB to about 1 ms).
    pub time: Time,
    /// 1-sigma uncertainty of the instant expressed in UT1 (from ΔT),
    /// seconds. Zero-uncertainty in TT; this is what a civil clock sees.
    pub ut_uncertainty_s: f64,
}

/// A body entering a new division of the zodiac (a sign, …).
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Ingress {
    /// When.
    pub at: EventTime,
    /// Index of the division entered, `0..(360 / division)` (for signs:
    /// 0 = Aries … 11 = Pisces).
    pub index: u32,
    /// `true` if moving forward (direct), `false` if moving back
    /// (retrograde).
    pub direct: bool,
}

/// A station: the apparent longitude stops and reverses.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Station {
    /// When.
    pub at: EventTime,
    /// `true`: turns retrograde; `false`: turns direct.
    pub retrograde: bool,
    /// Longitude at the station, degrees (in the zodiac asked for).
    pub longitude_deg: f64,
}

/// Principal Moon phases.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
pub enum MoonPhase {
    /// Moon − Sun longitude = 0°.
    New,
    /// 90°.
    FirstQuarter,
    /// 180°.
    Full,
    /// 270°.
    LastQuarter,
}

/// Equinoxes and solstices (by the Sun's apparent tropical longitude).
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
pub enum Season {
    /// 0°: March equinox.
    MarchEquinox,
    /// 90°: June solstice.
    JuneSolstice,
    /// 180°: September equinox.
    SeptemberEquinox,
    /// 270°: December solstice.
    DecemberSolstice,
}

/// Fastest apparent geocentric motion in longitude, degrees/day (bounds,
/// used to choose a safe sampling step).
fn max_rate(body: Body) -> f64 {
    match body {
        Body::Moon => 16.5,
        Body::Sun => 1.1,
        Body::Mercury => 2.3,
        Body::Venus => 1.3,
        Body::Mars => 0.9,
        Body::Jupiter => 0.3,
        Body::Saturn => 0.15,
        Body::Uranus | Body::Neptune | Body::Pluto => 0.1,
        Body::TrueLilith => 10.0,
        _ => 2.5,
    }
}

/// Longest sampling step, seconds. The osculating node and apogee waver
/// within days, with stations only hours apart.
fn longest_step(body: Body) -> f64 {
    match body {
        Body::TrueNode | Body::TrueLilith => 0.25 * DAY,
        _ => DAY,
    }
}

const DAY: f64 = 86_400.0;

pub(crate) fn bounds(start: Time, end: Time) -> Result<(f64, f64)> {
    let (a, b) = (start.tdb_seconds(), end.tdb_seconds());
    if !(a.is_finite() && b.is_finite()) || b < a {
        return Err(Error::OutOfRange("need start <= end"));
    }
    Ok((a, b))
}

/// `f` at `x − h` and `x + h`, and the time between them. Near the end of
/// the data `h` is made as small as it takes, so the difference stays
/// centred on `x`; within a second of the end the value at `x` stands in for
/// the one outside.
fn difference(f: impl Fn(f64) -> Result<f64>, x: f64, h: f64) -> Result<(f64, f64, f64)> {
    let mut h = h;
    let (mut a, mut b) = (f(x - h), f(x + h));
    while h > 1.0
        && (matches!(a, Err(Error::NoCoverage { .. }))
            || matches!(b, Err(Error::NoCoverage { .. })))
    {
        h *= 0.5;
        (a, b) = (f(x - h), f(x + h));
    }
    match (a, b) {
        (Err(Error::NoCoverage { .. }), b) => Ok((f(x)?, b?, h)),
        (a, Err(Error::NoCoverage { .. })) => Ok((a?, f(x)?, h)),
        (a, b) => Ok((a?, b?, 2.0 * h)),
    }
}

/// Sampling step for the difference of two longitudes, seconds.
fn step_between(a: Body, b: Body) -> f64 {
    (0.2 * 90.0 / (max_rate(a) + max_rate(b)) * DAY)
        .min(longest_step(a))
        .min(longest_step(b))
}

/// The search for the times an angle passes a multiple of `div` degrees plus
/// `offset`: in one step it may move a quarter of the way to the next one,
/// and at most 22.5°.
fn angle_scan(div: f64, offset: f64) -> (Levels, f64) {
    let levels = Levels::Angle {
        spacing: div,
        offset,
    };
    (levels, 0.25 * div.min(90.0))
}

/// Every time in `[x0, x1]` the angle `f` (degrees) passes a multiple of
/// `div` (plus `offset`). Returns `(x, angle, forward)`, the angle being the
/// middle of the division entered: `div` / 2 above the multiple passed when
/// moving forward, below it when moving back.
pub(crate) fn sawtooth<F>(
    f: F,
    x0: f64,
    x1: f64,
    step: f64,
    div: f64,
    offset: f64,
) -> Result<Vec<(f64, f64, bool)>>
where
    F: FnMut(f64) -> Result<f64>,
{
    let (levels, limit) = angle_scan(div, offset);
    let half = 0.5 * div;
    Ok(scan(f, x0, x1, step, levels, limit, 1e-3)?
        .into_iter()
        .map(|c| {
            let side = if c.rising { half } else { -half };
            (c.x, c.level + side, c.rising)
        })
        .collect())
}

impl Engine {
    /// The event at `x` TDB seconds past J2000.
    pub(crate) fn event_time(&self, x: f64) -> Result<EventTime> {
        let time = Time::from_tdb_seconds(x)?;
        Ok(EventTime {
            time,
            ut_uncertainty_s: self.delta_t(time).uncertainty_seconds,
        })
    }

    /// Times when `body` enters each new division of `division_deg` degrees
    /// (30 = signs; any equal division of the circle works), direct or
    /// retrograde, between `start` and `end`.
    pub fn ingresses(
        &self,
        body: Body,
        division_deg: f64,
        start: Time,
        end: Time,
        zodiac: Zodiac,
    ) -> Result<Vec<Ingress>> {
        let body = body.canonical();
        check_division(division_deg)?;
        let (x0, x1) = bounds(start, end)?;
        let step = (0.2 * division_deg / max_rate(body) * DAY).min(longest_step(body));
        let f = |x: f64| self.longitude(body, Time::from_tdb_seconds(x)?, zodiac);
        sawtooth(f, x0, x1, step, division_deg, 0.0)?
            .into_iter()
            .map(|(x, after, forward)| {
                Ok(Ingress {
                    at: self.event_time(x)?,
                    index: division_index(after, division_deg),
                    direct: forward,
                })
            })
            .collect()
    }

    /// Times when the apparent longitude of `body` equals `longitude_deg`
    /// (for example a solar or lunar return to a natal longitude).
    pub fn longitude_crossings(
        &self,
        body: Body,
        longitude_deg: f64,
        start: Time,
        end: Time,
        zodiac: Zodiac,
    ) -> Result<Vec<EventTime>> {
        let body = body.canonical();
        if !longitude_deg.is_finite() {
            return Err(Error::NotFinite);
        }
        let (x0, x1) = bounds(start, end)?;
        let step = (0.2 * 90.0 / max_rate(body) * DAY).min(longest_step(body));
        let f = |x: f64| self.longitude(body, Time::from_tdb_seconds(x)?, zodiac);
        sawtooth(f, x0, x1, step, 360.0, longitude_deg)?
            .into_iter()
            .map(|(x, _, _)| self.event_time(x))
            .collect()
    }

    /// Times when the heliocentric longitude of `body` equals
    /// `longitude_deg` (heliocentric ingresses and returns).
    pub fn heliocentric_longitude_crossings(
        &self,
        body: Body,
        longitude_deg: f64,
        start: Time,
        end: Time,
        zodiac: Zodiac,
    ) -> Result<Vec<EventTime>> {
        let body = body.canonical();
        if !longitude_deg.is_finite() {
            return Err(Error::NotFinite);
        }
        let (x0, x1) = bounds(start, end)?;
        // Heliocentric motion is always direct; Mercury reaches 6.4°/day.
        let rate = match body {
            Body::Mercury => 6.5,
            Body::Venus => 1.7,
            Body::Earth | Body::EarthMoonBarycenter => 1.05,
            b => max_rate(b),
        };
        let step = (0.2 * 90.0 / rate * DAY).min(DAY);
        let f = |x: f64| self.heliocentric_longitude(body, Time::from_tdb_seconds(x)?, zodiac);
        sawtooth(f, x0, x1, step, 360.0, longitude_deg)?
            .into_iter()
            .map(|(x, _, _)| self.event_time(x))
            .collect()
    }

    /// Times when `longitude(a) − longitude(b)` equals `angle_deg` (mod
    /// 360): aspects, Moon phases, conjunctions. For an aspect in either
    /// direction, search `angle` and `360 − angle`; for several bodies or
    /// angles, [`Engine::all_aspects`] is much faster.
    pub fn aspects(
        &self,
        a: Body,
        b: Body,
        angle_deg: f64,
        start: Time,
        end: Time,
    ) -> Result<Vec<EventTime>> {
        let a = a.canonical();
        let b = b.canonical();
        if !angle_deg.is_finite() {
            return Err(Error::NotFinite);
        }
        let (x0, x1) = bounds(start, end)?;
        let f = self.longitude_between(a, b);
        sawtooth(f, x0, x1, step_between(a, b), 360.0, angle_deg)?
            .into_iter()
            .map(|(x, _, _)| self.event_time(x))
            .collect()
    }

    /// Every aspect between any two of `bodies` between `start` and `end`,
    /// in time order: the times when their apparent longitudes are one of
    /// `angles_deg` (0–180) apart, whichever of the two is ahead.
    ///
    /// The same events as [`Engine::aspects`] for each pair, `angle` and
    /// `360 − angle`, but the positions are computed once for all of them.
    /// Aspects at the same instant come in the order of the pairs in
    /// `bodies`, then of `angles_deg`.
    ///
    /// ```
    /// # fn main() -> astroeph::Result<()> {
    /// # #[cfg(feature = "embedded")] {
    /// # use astroeph::{Body, Engine, Time};
    /// # let eph = Engine::load_built_in()?;
    /// let a = Time::from_utc(2020, 12, 1, 0, 0, 0.0)?;
    /// let b = Time::from_utc(2021, 1, 1, 0, 0, 0.0)?;
    /// let bodies = [Body::Sun, Body::Jupiter, Body::Saturn];
    /// let found = eph.all_aspects(&bodies, &[0.0, 90.0, 180.0], a, b)?;
    /// // The great conjunction of 2020 December 21.
    /// assert_eq!(found.len(), 1);
    /// assert_eq!((found[0].first, found[0].second), (Body::Jupiter, Body::Saturn));
    /// # } Ok(()) }
    /// ```
    pub fn all_aspects(
        &self,
        bodies: &[Body],
        angles_deg: &[f64],
        start: Time,
        end: Time,
    ) -> Result<Vec<AspectEvent>> {
        if angles_deg.iter().any(|a| !a.is_finite()) {
            return Err(Error::NotFinite);
        }
        if angles_deg.iter().any(|a| !(0.0..=180.0).contains(a)) {
            return Err(Error::OutOfRange("aspect angles must be 0 to 180 degrees"));
        }
        let (x0, x1) = bounds(start, end)?;
        let asked = bodies;
        let bodies: Vec<Body> = asked.iter().map(|b| b.canonical()).collect();
        // One search for each pair, angle and side (which body is ahead).
        struct Search {
            pair: (usize, usize),
            angle_deg: f64,
            step: f64,
            scan: Scan,
        }
        let mut searches = Vec::new();
        for (i, &a) in bodies.iter().enumerate() {
            for (j, &b) in bodies.iter().enumerate().skip(i + 1) {
                for &angle in angles_deg {
                    let other = (angle > 0.0 && angle < 180.0).then_some(360.0 - angle);
                    for target in [Some(angle), other].into_iter().flatten() {
                        let (levels, limit) = angle_scan(360.0, target);
                        searches.push(Search {
                            pair: (i, j),
                            angle_deg: angle,
                            step: step_between(a, b),
                            scan: Scan::new(levels, limit, 1e-3),
                        });
                    }
                }
            }
        }
        // The pairs with the same step share their samples.
        let mut steps: Vec<f64> = searches.iter().map(|s| s.step).collect();
        steps.sort_by(f64::total_cmp);
        steps.dedup();
        for step in steps {
            let used: Vec<bool> = (0..bodies.len())
                .map(|k| {
                    searches
                        .iter()
                        .any(|s| s.step == step && (s.pair.0 == k || s.pair.1 == k))
                })
                .collect();
            let sampled: Vec<Body> = bodies
                .iter()
                .zip(&used)
                .filter_map(|(&b, &used)| used.then_some(b))
                .collect();
            // Where each body is among those sampled.
            let mut place = vec![0; bodies.len()];
            let mut n = 0;
            for (p, &used) in place.iter_mut().zip(&used) {
                *p = n;
                n += usize::from(used);
            }
            for_steps(x0, x1, step, |x| {
                let l = self.longitudes(&sampled, Time::from_tdb_seconds(x)?, Zodiac::Tropical)?;
                for s in searches.iter_mut().filter(|s| s.step == step) {
                    let (i, j) = s.pair;
                    let mut f = self.longitude_between(bodies[i], bodies[j]);
                    s.scan.push(&mut f, x, l[place[i]] - l[place[j]])?;
                }
                Ok(())
            })?;
        }
        let mut out = Vec::new();
        for s in searches {
            let (i, j) = s.pair;
            let mut f = self.longitude_between(bodies[i], bodies[j]);
            for c in s.scan.finish(&mut f)? {
                out.push(AspectEvent {
                    at: self.event_time(c.x)?,
                    first: asked[i],
                    second: asked[j],
                    angle_deg: s.angle_deg,
                });
            }
        }
        // A stable sort keeps the order of pairs and angles for equal times.
        out.sort_by(|p, q| {
            let (p, q) = (p.at.time.tdb_seconds(), q.at.time.tdb_seconds());
            p.total_cmp(&q)
        });
        Ok(out)
    }

    /// Longitude of `a` minus that of `b` against TDB seconds, degrees.
    fn longitude_between(&self, a: Body, b: Body) -> impl Fn(f64) -> Result<f64> + '_ {
        move |x| {
            let l = self.longitudes(&[a, b], Time::from_tdb_seconds(x)?, Zodiac::Tropical)?;
            Ok(l[0] - l[1])
        }
    }

    /// New, first-quarter, full and last-quarter Moons between `start` and
    /// `end` (geocentric apparent longitudes of Moon and Sun differ by 0°,
    /// 90°, 180°, 270°).
    pub fn moon_phases(&self, start: Time, end: Time) -> Result<Vec<MoonPhaseEvent>> {
        let (x0, x1) = bounds(start, end)?;
        self.lunar_elongation_crossings(90.0, 0.0, x0, x1)?
            .into_iter()
            .map(|(x, k)| {
                let phase = match k {
                    0 => MoonPhase::New,
                    1 => MoonPhase::FirstQuarter,
                    2 => MoonPhase::Full,
                    _ => MoonPhase::LastQuarter,
                };
                Ok(MoonPhaseEvent {
                    phase,
                    at: self.event_time(x)?,
                })
            })
            .collect()
    }

    /// TDB seconds, in time order, at which the Moon's apparent elongation
    /// in longitude from the Sun passes `offset + k·div` degrees (`div` is
    /// 90 or 360), between `x0` and `x1`, with each crossing's `k`.
    ///
    /// The elongation always increases (11–15.4° a day): a crossing of a
    /// value follows the previous crossing (of the value `div` lower) after
    /// `div`/360 of a synodic month, give or take 0.3 day for `div` = 360
    /// and 1.6 days for 90. The first crossing is found by sampling; each
    /// later one by secant steps from that prediction, checked inside a
    /// bracket of ±1.5 (or ±2.5) days; a bracket without the crossing
    /// (which the motion rules out) falls back to sampling, so none is
    /// skipped.
    pub(crate) fn lunar_elongation_crossings(
        &self,
        div: f64,
        offset: f64,
        x0: f64,
        x1: f64,
    ) -> Result<Vec<(f64, usize)>> {
        const SYNODIC: f64 = 29.530_589 * DAY;
        const MEAN_RATE: f64 = 360.0 / SYNODIC;
        let n = (360.0 / div).round() as usize;
        let spacing = SYNODIC / n as f64;
        let half = if n == 1 { 1.5 * DAY } else { 2.5 * DAY };
        let f = |x: f64| -> Result<f64> {
            let l = self.longitudes(
                &[Body::Moon, Body::Sun],
                Time::from_tdb_seconds(x)?,
                Zodiac::Tropical,
            )?;
            Ok(l[0] - l[1])
        };
        let index = |after: f64| -> usize {
            (((after - offset).rem_euclid(360.0) / div).floor() as usize).min(n - 1)
        };
        let step = 0.2 * 90.0 / 16.5 * DAY;
        let first_forward = |a: f64, b: f64| -> Result<Option<(f64, usize)>> {
            Ok(sawtooth(f, a, b, step, div, offset)?
                .into_iter()
                .find(|&(_, _, forward)| forward)
                .map(|(x, after, _)| (x, index(after))))
        };
        // Whether anything is left is decided at the end of the window, not
        // beyond it, where the ephemeris may have no data.
        let at_end = f(x1)?;
        let mut out = Vec::new();
        let Some(mut last) = first_forward(x0, (x0 + spacing + half).min(x1))? else {
            return Ok(out);
        };
        out.push(last);
        loop {
            let (xl, kl) = last;
            let k = (kl + 1) % n;
            let target = offset + k as f64 * div;
            let g = |x: f64| -> Result<f64> {
                let a = f(x)? - target;
                Ok((a + 180.0).rem_euclid(360.0) - 180.0)
            };
            let guess = xl + spacing;
            let a = guess - half;
            if a > x1 {
                break;
            }
            let mut b = guess + half;
            if b > x1 {
                if (at_end - target + 180.0).rem_euclid(360.0) < 180.0 {
                    break;
                }
                b = x1;
            }
            let guess = guess.min(b);
            let mut next = None;
            let (mut xp, mut gp) = (guess, g(guess)?);
            let mut x = xp - gp / MEAN_RATE;
            for _ in 0..8 {
                if !(a..=b).contains(&x) {
                    break;
                }
                let gx = g(x)?;
                let dx = if gx == gp {
                    0.0
                } else {
                    gx * (x - xp) / (gx - gp)
                };
                if dx.abs() < 1e-3 {
                    next = Some((x - dx, k));
                    break;
                }
                (xp, gp) = (x, gx);
                x -= dx;
            }
            if next.is_none() {
                let (ga, gb) = (g(a)?, g(b)?);
                next = if ga < 0.0 && gb >= 0.0 {
                    Some((brent(&g, a, b, ga, gb, 1e-3)?, k))
                } else {
                    first_forward((xl + 0.5 * DAY).min(b), b)?
                };
            }
            match next {
                Some(c) if c.0 <= x1 => {
                    out.push(c);
                    last = c;
                }
                _ => break,
            }
        }
        Ok(out)
    }

    /// Equinoxes and solstices between `start` and `end`.
    pub fn seasons(&self, start: Time, end: Time) -> Result<Vec<SeasonEvent>> {
        Ok(self
            .ingresses(Body::Sun, 90.0, start, end, Zodiac::Tropical)?
            .into_iter()
            .map(|i| {
                let season = match i.index {
                    0 => Season::MarchEquinox,
                    1 => Season::JuneSolstice,
                    2 => Season::SeptemberEquinox,
                    _ => Season::DecemberSolstice,
                };
                SeasonEvent { season, at: i.at }
            })
            .collect())
    }

    /// Stations (retrograde and direct) of `body` between `start` and `end`.
    /// The Sun and Moon never station; for them the result is empty.
    pub fn stations(
        &self,
        body: Body,
        start: Time,
        end: Time,
        zodiac: Zodiac,
    ) -> Result<Vec<Station>> {
        let body = body.canonical();
        let (x0, x1) = bounds(start, end)?;
        if matches!(body, Body::Sun | Body::Moon) {
            return Ok(Vec::new());
        }
        const H: f64 = 3600.0;
        let speed = |x: f64| -> Result<f64> {
            let at = |x: f64| self.longitude(body, Time::from_tdb_seconds(x)?, zodiac);
            let (a, b, span) = difference(at, x, H)?;
            Ok(((b - a + 540.0).rem_euclid(360.0) - 180.0) / span * DAY)
        };
        // The speed of a planet changes by at most 0.2° a day in a day.
        let step = longest_step(body);
        scan(speed, x0, x1, step, Levels::Zero, 0.5, 1.0)?
            .into_iter()
            .map(|c| {
                let at = self.event_time(c.x)?;
                Ok(Station {
                    at,
                    retrograde: !c.rising,
                    longitude_deg: self.longitude(body, at.time, zodiac)?,
                })
            })
            .collect()
    }
}

/// Two bodies at one of the angles asked for, and when.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct AspectEvent {
    /// When.
    pub at: EventTime,
    /// The body that comes first in the list given to
    /// [`Engine::all_aspects`].
    pub first: Body,
    /// The other one.
    pub second: Body,
    /// The angle between their longitudes, as asked for, degrees (0–180).
    pub angle_deg: f64,
}

/// A phase of the Moon and when it happens.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct MoonPhaseEvent {
    /// Which phase.
    pub phase: MoonPhase,
    /// When.
    pub at: EventTime,
}

/// An equinox or solstice and when it happens.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct SeasonEvent {
    /// Which one.
    pub season: Season,
    /// When.
    pub at: EventTime,
}

/// A passage through a closest or farthest point.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct DistanceExtremum {
    /// When.
    pub at: EventTime,
    /// `true` for the farthest point (apogee, aphelion), `false` for the
    /// closest (perigee, perihelion).
    pub farthest: bool,
    /// Distance at that moment, km (geometric).
    pub distance_km: f64,
}

/// A crossing of the ecliptic (a node passage), or a latitude extreme.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct LatitudeEvent {
    /// When.
    pub at: EventTime,
    /// For node passages: `true` going north (ascending node). For
    /// extremes: `true` at the northernmost point.
    pub north: bool,
    /// Apparent ecliptic longitude at that moment (true equinox of date),
    /// degrees.
    pub longitude_deg: f64,
    /// Apparent ecliptic latitude at that moment, degrees.
    pub latitude_deg: f64,
}

impl Engine {
    /// Times of closest and farthest geometric distance of `body` from
    /// `center` between `start` and `end` (Moon: perigee and apogee with
    /// `center` = Earth; planets: perihelion and aphelion with `center` =
    /// Sun, or closest approach to the Earth). Found as roots of the radial
    /// velocity `r·v`, to 1 ms.
    pub fn closest_and_farthest(
        &self,
        body: Body,
        center: Body,
        start: Time,
        end: Time,
    ) -> Result<Vec<DistanceExtremum>> {
        let (x0, x1) = bounds(start, end)?;
        let radial = |x: f64| -> Result<f64> {
            let s = self.state(body, center, Time::from_tdb_seconds(x)?)?;
            let r = s.position;
            let v = s.velocity;
            Ok((r[0] * v[0] + r[1] * v[1] + r[2] * v[2]) / s.distance_km())
        };
        // Extremes of the same kind are at least ~half a synodic or
        // anomalistic period apart; 12 h steps resolve the Moon and every
        // planet seen from the Sun or the Earth.
        let found = crate::search::crossings(radial, x0, x1, DAY / 2.0, 1e-3, |_, _| true)?;
        found
            .into_iter()
            .map(|(x, rising)| {
                let at = self.event_time(x)?;
                Ok(DistanceExtremum {
                    at,
                    farthest: !rising,
                    distance_km: self.state(body, center, at.time)?.distance_km(),
                })
            })
            .collect()
    }

    /// Passages of `body` through the ecliptic (its apparent geocentric
    /// ecliptic latitude, true ecliptic of date, crossing 0°): ascending and
    /// descending nodes of the Moon or a planet, between `start` and `end`.
    pub fn node_crossings(&self, body: Body, start: Time, end: Time) -> Result<Vec<LatitudeEvent>> {
        let body = body.canonical();
        let (x0, x1) = bounds(start, end)?;
        let lat = |x: f64| -> Result<f64> { Ok(self.ecliptic_lon_lat(body, x)?.1) };
        let step = if body == Body::Moon {
            DAY / 2.0
        } else {
            2.0 * DAY
        };
        crate::search::crossings(lat, x0, x1, step, 1e-3, |_, _| true)?
            .into_iter()
            .map(|(x, rising)| self.latitude_event(body, x, rising))
            .collect()
    }

    /// Greatest northern and southern apparent geocentric ecliptic latitude
    /// of `body` between `start` and `end` (roots of the latitude rate).
    pub fn latitude_extremes(
        &self,
        body: Body,
        start: Time,
        end: Time,
    ) -> Result<Vec<LatitudeEvent>> {
        let body = body.canonical();
        let (x0, x1) = bounds(start, end)?;
        const H: f64 = 600.0;
        let rate = |x: f64| -> Result<f64> {
            let (a, b, _) = difference(|x| Ok(self.ecliptic_lon_lat(body, x)?.1), x, H)?;
            Ok(b - a)
        };
        let step = if body == Body::Moon {
            DAY / 2.0
        } else {
            2.0 * DAY
        };
        crate::search::crossings(rate, x0, x1, step, 1.0, |_, _| true)?
            .into_iter()
            .map(|(x, rising)| self.latitude_event(body, x, !rising))
            .collect()
    }

    fn ecliptic_lon_lat(&self, body: Body, x: f64) -> Result<(f64, f64)> {
        let t = Time::from_tdb_seconds(x)?;
        let s = self.sight(body, Body::Earth, t, Correction::Apparent)?;
        let Spherical {
            longitude_deg: lon,
            latitude_deg: lat,
            ..
        } = FrameRotation::new(Frame::TrueEclipticOfDate, t)
            .apply(&s)
            .spherical();
        Ok((lon, lat))
    }

    fn latitude_event(&self, body: Body, x: f64, north: bool) -> Result<LatitudeEvent> {
        let at = self.event_time(x)?;
        let (lon, lat) = self.ecliptic_lon_lat(body, x)?;
        Ok(LatitudeEvent {
            at,
            north,
            longitude_deg: lon.rem_euclid(360.0) % 360.0,
            latitude_deg: lat,
        })
    }
}

/// Accepts divisions of at least 0.01° that cut the circle into equal parts.
fn check_division(d: f64) -> Result<()> {
    let parts = 360.0 / d;
    if !(0.01..=360.0).contains(&d) || (parts - parts.round()).abs() > 1e-6 {
        return Err(Error::OutOfRange(
            "division must be 360 degrees divided by a whole number, at least 0.01",
        ));
    }
    Ok(())
}

/// Index of the division containing angle `a` (degrees).
pub(crate) fn division_index(a: f64, div: f64) -> u32 {
    let n = (360.0 / div).round().max(1.0) as u32;
    ((a.rem_euclid(360.0) / div).floor() as u32) % n
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn sawtooth_finds_forward_and_backward_crossings() {
        // angle(x) = 50 sin(x / 10): passes 0 and ±30 boundaries back and forth.
        let f = |x: f64| Ok(50.0 * (x / 10.0).sin());
        let ev = sawtooth(f, 0.1, 62.0, 0.5, 30.0, 0.0).unwrap();
        let fwd: Vec<_> = ev.iter().filter(|e| e.2).map(|e| e.0).collect();
        let back: Vec<_> = ev.iter().filter(|e| !e.2).map(|e| e.0).collect();
        // Boundary 30: x = 10·asin(0.6) on the way up, then 10·(π − asin 0.6) down.
        let up = 10.0 * 0.6f64.asin();
        assert!(fwd.iter().any(|&x| (x - up).abs() < 1e-3), "{fwd:?}");
        assert!(
            back.iter()
                .any(|&x| (x - (10.0 * core::f64::consts::PI - up)).abs() < 1e-3)
        );
        assert_eq!(division_index(31.0, 30.0), 1);
        assert_eq!(division_index(-1.0, 30.0), 11);
        assert_eq!(division_index(359.999, 360.0 / 27.0), 26);
    }
}
