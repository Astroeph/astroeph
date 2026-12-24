//! Where a body is in the zodiac and how it moves.

use crate::coords::{Spherical, angle_difference, ecliptic_to_equatorial};
use crate::frames::{Frame, FrameRotation};
use crate::sidereal::Ayanamsha;
use crate::{Body, Correction, Engine, Error, Place, Result, Time, precnut};

/// Which zodiac longitudes are measured in.
#[derive(Debug, Clone, Copy, PartialEq)]
pub enum Zodiac {
    /// From the true equinox of date.
    Tropical,
    /// From a sidereal zero point: tropical minus the true ayanamsha.
    Sidereal(Ayanamsha),
}

/// Where a body is in the zodiac and how it moves (see
/// [`Engine::position`]).
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Position {
    /// Apparent ecliptic longitude, degrees in `[0, 360)`, in the zodiac
    /// asked for.
    pub longitude_deg: f64,
    /// Apparent ecliptic latitude, degrees (north positive).
    pub latitude_deg: f64,
    /// Distance, AU (0 for the nodes and mean Lilith, which have none).
    pub distance_au: f64,
    /// Change of longitude, degrees per day (negative: retrograde).
    pub longitude_speed_deg_day: f64,
    /// Change of latitude, degrees per day.
    pub latitude_speed_deg_day: f64,
    /// Change of distance, AU per day (negative: coming closer).
    pub distance_speed_au_day: f64,
    /// `true` if the longitude is decreasing.
    pub retrograde: bool,
    /// Apparent right ascension, degrees in `[0, 360)` (true equator and
    /// equinox of date; the same in every zodiac).
    pub right_ascension_deg: f64,
    /// Apparent declination, degrees (north positive).
    pub declination_deg: f64,
    /// Change of right ascension, degrees per day.
    pub right_ascension_speed_deg_day: f64,
    /// Change of declination, degrees per day.
    pub declination_speed_deg_day: f64,
}

/// Seconds before and after, for speeds found from differences.
const STEP: f64 = 60.0;

const EARTH_FROM_EARTH: Error = Error::OutOfRange("position of the Earth from the Earth");

impl Engine {
    /// Apparent geocentric ecliptic longitude of `body` at `t`, degrees in
    /// `[0, 360)`, on the true ecliptic and equinox of date (tropical) or
    /// minus the true ayanamsha (sidereal).
    pub fn longitude(&self, body: Body, t: Time, zodiac: Zodiac) -> Result<f64> {
        Ok(self.longitudes(&[body], t, zodiac)?[0])
    }

    /// [`Engine::longitude`] for several bodies at once (the frame
    /// rotation and ayanamsha are computed once).
    pub fn longitudes(&self, bodies: &[Body], t: Time, zodiac: Zodiac) -> Result<Vec<f64>> {
        let rot = FrameRotation::new(Frame::TrueEclipticOfDate, t);
        let ayan = match zodiac {
            Zodiac::Tropical => 0.0,
            Zodiac::Sidereal(a) => a.value(t)?.true_deg,
        };
        bodies
            .iter()
            .map(|b| {
                let b = b.canonical();
                if b == Body::Earth {
                    return Err(EARTH_FROM_EARTH);
                }
                let lon = match self.point_position(b, t) {
                    Some(p) => p?.longitude_deg,
                    None => {
                        let s = self.sight(b, Body::Earth, t, Correction::Apparent)?;
                        rot.apply(&s).spherical().longitude_deg
                    }
                };
                Ok((lon - ayan).rem_euclid(360.0) % 360.0)
            })
            .collect()
    }

    /// Everything about where `body` is, seen from the Earth's centre:
    /// apparent longitude, latitude and distance, their speeds, and whether
    /// it is retrograde.
    ///
    /// Speeds are the actual change of the apparent coordinates, including
    /// the changes of light-time, light bending and aberration.
    pub fn position(&self, body: Body, t: Time, zodiac: Zodiac) -> Result<Position> {
        Ok(self.positions(&[body], t, zodiac)?[0])
    }

    /// [`Engine::position`] for several bodies at once, e.g. a whole chart.
    pub fn positions(&self, bodies: &[Body], t: Time, zodiac: Zodiac) -> Result<Vec<Position>> {
        self.positions_from(bodies, None, t, zodiac)
    }

    /// [`Engine::position`] as seen from a place on Earth. The speeds
    /// include the observer's motion with the turning Earth, which matters
    /// for the Moon. (The nodes, Lilith and the
    /// hypothetical planets are given as from the Earth's centre.)
    pub fn position_at(
        &self,
        body: Body,
        place: &Place,
        t: Time,
        zodiac: Zodiac,
    ) -> Result<Position> {
        Ok(self.positions_at(&[body], place, t, zodiac)?[0])
    }

    /// [`Engine::position_at`] for several bodies at once.
    pub fn positions_at(
        &self,
        bodies: &[Body],
        place: &Place,
        t: Time,
        zodiac: Zodiac,
    ) -> Result<Vec<Position>> {
        self.positions_from(bodies, Some(place), t, zodiac)
    }

    /// Tropical position of date of a lunar point or a hypothetical planet; `None` for real bodies.
    fn point_position(&self, body: Body, t: Time) -> Option<Result<Spherical>> {
        if let Some(p) = body.lunar_point() {
            let p = self.lunar_point(p, t, Frame::TrueEclipticOfDate);
            return Some(p.map(|p| Spherical {
                longitude_deg: p.longitude_deg,
                latitude_deg: p.latitude_deg,
                distance_km: p.distance_km,
            }));
        }
        let h = body.hypothetical()?;
        let p = self.hypothetical_position(h, t);
        Some(p.map(|p| Spherical {
            longitude_deg: p.longitude_deg,
            latitude_deg: p.latitude_deg,
            distance_km: p.distance_au * crate::AU_KM,
        }))
    }

    fn positions_from(
        &self,
        bodies: &[Body],
        place: Option<&Place>,
        t: Time,
        zodiac: Zodiac,
    ) -> Result<Vec<Position>> {
        let bodies: Vec<Body> = bodies.iter().map(|b| b.canonical()).collect();
        if bodies.contains(&Body::Earth) {
            return Err(EARTH_FROM_EARTH);
        }
        let ecliptic = FrameRotation::new(Frame::TrueEclipticOfDate, t);
        let equator = FrameRotation::new(Frame::TrueEquatorOfDate, t);
        let (ayanamsha, ayanamsha_speed) = match zodiac {
            Zodiac::Tropical => (0.0, 0.0),
            Zodiac::Sidereal(a) => {
                let at = |h: f64| -> Result<f64> { Ok(a.value(t.add_seconds(h)?)?.true_deg) };
                let per_day = 86_400.0 / (2.0 * STEP);
                (
                    a.value(t)?.true_deg,
                    angle_difference(at(STEP)?, at(-STEP)?) * per_day,
                )
            }
        };
        bodies
            .iter()
            .map(|&b| {
                let mut p = match (self.point_with_speed(b, t)?, place) {
                    (Some(p), _) => p,
                    (None, place) => {
                        let s = match place {
                            Some(o) => self.observe_at(b, o, t, Correction::Apparent)?,
                            None => self.observe(b, Body::Earth, t, Correction::Apparent)?,
                        };
                        let (ecl, equ) = (ecliptic.apply(&s), equator.apply(&s));
                        let (c, v) = (ecl.spherical(), ecl.spherical_rates());
                        let (e, w) = (equ.spherical(), equ.spherical_rates());
                        Position {
                            longitude_deg: c.longitude_deg,
                            latitude_deg: c.latitude_deg,
                            distance_au: c.distance_km / crate::AU_KM,
                            longitude_speed_deg_day: v.longitude_deg_day,
                            latitude_speed_deg_day: v.latitude_deg_day,
                            distance_speed_au_day: v.distance_km_s * 86_400.0 / crate::AU_KM,
                            retrograde: false,
                            right_ascension_deg: e.longitude_deg,
                            declination_deg: e.latitude_deg,
                            right_ascension_speed_deg_day: w.longitude_deg_day,
                            declination_speed_deg_day: w.latitude_deg_day,
                        }
                    }
                };
                p.longitude_deg = (p.longitude_deg - ayanamsha).rem_euclid(360.0) % 360.0;
                p.longitude_speed_deg_day -= ayanamsha_speed;
                p.retrograde = p.longitude_speed_deg_day < 0.0;
                Ok(p)
            })
            .collect()
    }

    /// Tropical [`Position`] of a lunar point or a hypothetical planet, its
    /// speeds from a minute before and after `t` (at the edge of the data,
    /// from one side only); `None` for real bodies.
    fn point_with_speed(&self, body: Body, t: Time) -> Result<Option<Position>> {
        let at = |t: Time| -> Option<Result<[f64; 5]>> {
            let p = match self.point_position(body, t)? {
                Ok(p) => p,
                Err(e) => return Some(Err(e)),
            };
            let tc = t.tt_centuries();
            let obliquity = (precnut::mean_obliquity(tc) + precnut::nutation(tc).1).to_degrees();
            Some(
                ecliptic_to_equatorial(p.longitude_deg, p.latitude_deg, obliquity).map(|e| {
                    [
                        p.longitude_deg,
                        p.latitude_deg,
                        p.distance_km / crate::AU_KM,
                        e.right_ascension_deg,
                        e.declination_deg,
                    ]
                }),
            )
        };
        let Some(p) = at(t) else { return Ok(None) };
        let p = p?;
        let side = |h: f64| match at(t.add_seconds(h)?) {
            Some(Ok(q)) => Ok((q, STEP)),
            None | Some(Err(Error::NoCoverage { .. })) => Ok((p, 0.0)),
            Some(Err(e)) => Err(e),
        };
        let ((p0, h0), (p1, h1)) = (side(-STEP)?, side(STEP)?);
        if h0 + h1 == 0.0 {
            return Err(Error::OutOfRange("speed: data shorter than a minute"));
        }
        let per_day = 86_400.0 / (h0 + h1);
        Ok(Some(Position {
            longitude_deg: p[0],
            latitude_deg: p[1],
            distance_au: p[2],
            longitude_speed_deg_day: angle_difference(p1[0], p0[0]) * per_day,
            latitude_speed_deg_day: (p1[1] - p0[1]) * per_day,
            distance_speed_au_day: (p1[2] - p0[2]) * per_day,
            retrograde: false,
            right_ascension_deg: p[3],
            declination_deg: p[4],
            right_ascension_speed_deg_day: angle_difference(p1[3], p0[3]) * per_day,
            declination_speed_deg_day: (p1[4] - p0[4]) * per_day,
        }))
    }

    /// Heliocentric ecliptic longitude of `body` at `t`, degrees in
    /// `[0, 360)`: its geometric position relative to the Sun, on the true
    /// ecliptic and equinox of date (tropical) or minus the true ayanamsha.
    pub fn heliocentric_longitude(&self, body: Body, t: Time, zodiac: Zodiac) -> Result<f64> {
        let body = body.canonical();
        if matches!(body, Body::Sun | Body::Moon) {
            return Err(Error::OutOfRange(
                "heliocentric longitude of the Sun or Moon",
            ));
        }
        let s = self.state(body, Body::Sun, t)?;
        let lon = FrameRotation::new(Frame::TrueEclipticOfDate, t)
            .apply(&s)
            .spherical()
            .longitude_deg;
        let ayan = match zodiac {
            Zodiac::Tropical => 0.0,
            Zodiac::Sidereal(a) => a.value(t)?.true_deg,
        };
        Ok((lon - ayan).rem_euclid(360.0) % 360.0)
    }
}

#[cfg(all(test, feature = "embedded"))]
mod tests {
    use super::*;

    /// Every speed is the change of the position itself, also for a place on
    /// the turning Earth and for planets close to the Sun.
    #[test]
    fn speeds_are_the_change_of_the_positions() {
        const H: f64 = 120.0;
        let eph = Engine::load_built_in().unwrap();
        let place = Place::new(27.7172, 85.324, 1400.0).unwrap();
        let zodiac = Zodiac::Sidereal(Ayanamsha::Lahiri);
        for k in 0..60 {
            let t =
                Time::from_jd(crate::TimeScale::TT, 2_440_000.5 + k as f64 * 211.37, 0.0).unwrap();
            let (a, b) = (t.add_seconds(-H).unwrap(), t.add_seconds(H).unwrap());
            for body in Body::ALL[..11]
                .iter()
                .copied()
                .filter(|b| *b != Body::Earth)
            {
                for place in [None, Some(&place)] {
                    let at = |t| eph.positions_from(&[body], place, t, zodiac).unwrap()[0];
                    let (p, q, s) = (at(a), at(b), at(t));
                    let per_day = 86_400.0 / (2.0 * H);
                    let rate = |x: f64, y: f64| angle_difference(y, x) * per_day;
                    // Degrees a day; 2e-5 is 0.07″. The parallax of the Moon
                    // changes fast, so differences are less exact.
                    let limit = if body == Body::Moon { 1.5e-4 } else { 2e-5 };
                    for (speed, change) in [
                        (
                            s.longitude_speed_deg_day,
                            rate(p.longitude_deg, q.longitude_deg),
                        ),
                        (
                            s.latitude_speed_deg_day,
                            rate(p.latitude_deg, q.latitude_deg),
                        ),
                        (
                            s.right_ascension_speed_deg_day,
                            rate(p.right_ascension_deg, q.right_ascension_deg),
                        ),
                        (
                            s.declination_speed_deg_day,
                            rate(p.declination_deg, q.declination_deg),
                        ),
                    ] {
                        assert!(
                            (speed - change).abs() < limit,
                            "{body:?} {k} {}: {speed} {change}",
                            place.is_some()
                        );
                    }
                }
            }
        }
    }
}
