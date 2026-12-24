//! Heliacal phenomena: the first and last days a planet or star can be
//! seen in the morning or evening twilight, by the arcus visionis method.
//!
//! # Definition
//!
//! A body is **visible in the morning** of a day if, at its last rising
//! before sunrise, the Sun is at least `AV` (the *arcus visionis*) below the
//! horizon; **visible in the evening** if, at its first setting after
//! sunset, the Sun is at least `AV` below the horizon. Risings and settings
//! are of the body's centre on a sea-level horizon with standard
//! refraction (34′); the Sun's altitude is airless, centre.
//!
//! Scanning day by day, the transitions give the four classical phenomena:
//!
//! | Event | Also called |
//! |---|---|
//! | [`HeliacalKind::MorningFirst`] | heliacal rising (first morning visibility) |
//! | [`HeliacalKind::MorningLast`] | last morning visibility (Mercury, Venus); for outer planets and stars the acronychal rising: the last rising seen in the evening, so the event falls in evening twilight |
//! | [`HeliacalKind::EveningFirst`] | first evening visibility (Mercury, Venus); for outer planets and stars the cosmic setting: the first setting seen before dawn, so the event falls in morning twilight |
//! | [`HeliacalKind::EveningLast`] | heliacal setting (last evening visibility) |
//!
//! The arcus visionis depends on the body's brightness and the sky; the
//! classical values of Ptolemy are given by [`arcus_visionis_ptolemy`]
//! (Saturn 11°, Jupiter 10°, Mars 11½°, Venus 5°, Mercury 10°). For stars
//! supply a value (typically 10°–12° for first-magnitude stars, larger
//! for fainter ones). For a physical
//! model of sky brightness and extinction see [`vislimit`](crate::vislimit).
//!
//! # Sources
//!
//! * Arcus visionis method and Ptolemy's values: Ptolemy, *Almagest* XIII.7,
//!   tr. G. J. Toomer, *Ptolemy's Almagest* (1984); O. Neugebauer, *A History
//!   of Ancient Mathematical Astronomy* (1975) vol. I, pp. 234–235.
//! * Rising and setting: [`crate::riseset`].

use crate::events::{EventTime, bounds};
use crate::riseset::{EventKind, Limb, Refraction, RiseSetEvent, RiseSetOptions};
use crate::search::reach_time;
use crate::stars::Star;
use crate::{Body, Correction, Engine, Error, Place, Result, Time};

const DAY: f64 = 86_400.0;

/// What to find heliacal phenomena for.
#[derive(Debug, Clone, Copy, PartialEq)]
pub enum HeliacalTarget {
    /// A planet (or the Moon).
    Body(Body),
    /// A star.
    Star(Star),
}

/// The four phenomena.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
pub enum HeliacalKind {
    /// First morning visibility (heliacal rising).
    MorningFirst,
    /// Last morning visibility (Mercury, Venus); acronychal rising for
    /// outer planets and stars (an evening event).
    MorningLast,
    /// First evening visibility (Mercury, Venus); cosmic setting for outer
    /// planets and stars (a morning event).
    EveningFirst,
    /// Last evening visibility (heliacal setting).
    EveningLast,
}

/// A heliacal phenomenon.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct HeliacalEvent {
    /// Which phenomenon.
    pub kind: HeliacalKind,
    /// The body's rising (morning) or setting (evening) on the day of the
    /// phenomenon.
    pub at: EventTime,
    /// The Sun's airless altitude at that moment, degrees (≤ −AV).
    pub sun_altitude_deg: f64,
}

/// Ptolemy's arcus visionis for the five planets, degrees (*Almagest*
/// XIII.7); `None` for other bodies.
pub fn arcus_visionis_ptolemy(body: Body) -> Option<f64> {
    match body.canonical() {
        Body::Saturn => Some(11.0),
        Body::Jupiter => Some(10.0),
        Body::Mars => Some(11.5),
        Body::Venus => Some(5.0),
        Body::Mercury => Some(10.0),
        _ => None,
    }
}

/// The span searched for heliacal phenomena: some days around the one asked
/// for, or as far as the ephemeris goes.
pub(crate) struct Days {
    pub start: Time,
    pub end: Time,
    /// Times before and after these are outside the ephemeris.
    held: (f64, f64),
}

impl Days {
    /// Whether the ephemeris goes as far as `x`.
    pub(crate) fn holds(&self, x: f64) -> bool {
        (self.held.0..=self.held.1).contains(&x)
    }
}

impl Engine {
    /// Two days before `start` to two days after `end`, or as far as the
    /// ephemeris holds the Sun and `body`.
    pub(crate) fn days_around(
        &self,
        body: Option<Body>,
        place: &Place,
        start: Time,
        end: Time,
    ) -> Result<Days> {
        const PAD: f64 = 2.0 * DAY;
        let probe = |x: f64| -> Result<()> {
            let t = Time::from_tdb_seconds(x)?;
            for b in [Some(Body::Sun), body].into_iter().flatten() {
                self.sight_at(b, place, t, Correction::Apparent)?;
            }
            Ok(())
        };
        let (a, b) = (
            reach_time(probe, start, -PAD)?,
            reach_time(probe, end, PAD)?,
        );
        // Unless they are the full two days away, they are where it ends.
        let (x0, x1) = (a.tdb_seconds(), b.tdb_seconds());
        let first = (start.tdb_seconds() - x0 < PAD - 0.5).then_some(x0);
        let last = (x1 - end.tdb_seconds() < PAD - 0.5).then_some(x1);
        Ok(Days {
            start: a,
            end: b,
            held: (
                first.unwrap_or(f64::NEG_INFINITY),
                last.unwrap_or(f64::INFINITY),
            ),
        })
    }

    /// Heliacal phenomena of `target` seen from `place` between `start`
    /// and `end`, with arcus visionis `arcus_visionis_deg` (degrees of solar
    /// depression needed to see the body at the horizon).
    ///
    /// The phenomena are found by comparing each day with the ones before
    /// and after. In the last two days of the ephemeris data, and the first
    /// two, a phenomenon that this leaves undecided is left out.
    pub fn heliacal_events(
        &self,
        target: HeliacalTarget,
        place: &Place,
        start: Time,
        end: Time,
        arcus_visionis_deg: f64,
    ) -> Result<Vec<HeliacalEvent>> {
        if !(arcus_visionis_deg.is_finite() && (0.0..=30.0).contains(&arcus_visionis_deg)) {
            return Err(Error::OutOfRange("arcus visionis must be in 0°–30°"));
        }
        if matches!(target, HeliacalTarget::Body(Body::Sun | Body::Earth)) {
            return Err(Error::OutOfRange(
                "no heliacal phenomena for the Sun or Earth",
            ));
        }
        let (x0, x1) = bounds(start, end)?;
        let seen = match &target {
            HeliacalTarget::Body(b) => Some(*b),
            HeliacalTarget::Star(_) => None,
        };
        let days = self.days_around(seen, place, start, end)?;
        let (a, b) = (days.start, days.end);
        let body_opts = RiseSetOptions {
            refraction: Refraction::Standard,
            limb: Limb::Center,
            horizon_altitude_deg: 0.0,
        };
        let sun_ev = self.rise_set(Body::Sun, place, a, b, &RiseSetOptions::default())?;
        let obj_ev = match &target {
            HeliacalTarget::Body(body) => self.rise_set(*body, place, a, b, &body_opts)?,
            HeliacalTarget::Star(s) => self.star_rise_set(s, place, a, b, &body_opts)?,
        };
        let times = |evs: &[RiseSetEvent], k: EventKind| -> Vec<f64> {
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
        let sun_alt = |x: f64| -> Result<f64> {
            Ok(self
                .altitude_azimuth(Body::Sun, place, Time::from_tdb_seconds(x)?)?
                .altitude_deg)
        };
        // Per day: (instant of the body's event, Sun altitude), if any.
        let mut morning = Vec::new();
        for &sr in sunrises.iter().filter(|&&sr| days.holds(sr - DAY)) {
            let r = rises
                .iter()
                .rev()
                .find(|&&r| r < sr && r > sr - DAY)
                .copied();
            morning.push(match r {
                Some(r) => Some((r, sun_alt(r)?)),
                None => None,
            });
        }
        let mut evening = Vec::new();
        for &ss in sunsets.iter().filter(|&&ss| days.holds(ss + DAY)) {
            let s = sets.iter().find(|&&s| s > ss && s < ss + DAY).copied();
            evening.push(match s {
                Some(s) => Some((s, sun_alt(s)?)),
                None => None,
            });
        }
        let av = arcus_visionis_deg;
        let mut out = Vec::new();
        let mut push = |kind, (x, alt): (f64, f64)| -> Result<()> {
            if x >= x0 && x <= x1 {
                out.push(HeliacalEvent {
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
            let vis = |d: Option<(f64, f64)>| d.filter(|&(_, alt)| alt <= -av);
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
