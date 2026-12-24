//! New and full Moons that can bring an eclipse.
//!
//! The Moon's mean motion tells when each new or full Moon comes, within
//! 0.7 day, and how far the Moon then is from a node of its orbit. With the
//! mean argument of latitude `F` at the mean new or full Moon, there is no
//! eclipse when `|sin F| > 0.36` (J. Meeus, *Astronomical Algorithms*, 2nd
//! ed. ch. 54). Even with a wide margin that leaves out seven in ten
//! without a look at the ephemeris.

use super::DAY;
use crate::ephemeris::aeph::physics::mean_arguments_at;
use crate::search::{brent, reach};
use crate::{Body, Engine, Result, Time, Zodiac};

/// Meeus's limit with a wide margin.
const LIMIT: f64 = 0.45;
/// How far the true new or full Moon can be from the expected one, s.
const HALF: f64 = 0.5 * DAY;
/// The most that the greatest eclipse is before or after the new or full
/// Moon (some 20 minutes), with a wide margin, s.
const NEAR: f64 = 0.2 * DAY;

/// Where to look for an eclipse.
#[derive(Debug, Clone, Copy, PartialEq)]
pub(super) enum Candidate {
    /// At this new or full Moon.
    Syzygy(f64),
    /// Close to this time: the ephemeris ends there, just short of a new or
    /// full Moon.
    Edge(f64),
}

impl Candidate {
    pub(super) fn time(self) -> f64 {
        match self {
            Candidate::Syzygy(x) | Candidate::Edge(x) => x,
        }
    }
}
/// Mean rates of the Moon's elongation and argument of latitude, degrees
/// per second.
const RATE: f64 = 445_267.111_403_4 / (36_525.0 * DAY);
const RATE_F: f64 = 483_202.017_523_3 / (36_525.0 * DAY);

/// When new (`phase` 0) or full (180) Moons that can bring an eclipse are
/// expected between `x0` and `x1`, within some 0.05 day (TDB seconds).
fn expected(phase: f64, x0: f64, x1: f64) -> impl Iterator<Item = f64> {
    let margin = 2.0 * DAY;
    let first = ((mean_arguments_at(x0 - margin)[1] - phase) / 360.0).ceil();
    let mut mean = x0 - margin;
    (0..)
        .map_while(move |i| {
            // The mean new or full Moon.
            let goal = phase + 360.0 * (first + f64::from(i));
            let mut a = mean_arguments_at(mean);
            for _ in 0..2 {
                mean += (goal - a[1]) / RATE;
                a = mean_arguments_at(mean);
            }
            let f = a[4] + (goal - a[1]) * (RATE_F / RATE);
            let possible = f.to_radians().sin().abs() <= LIMIT;
            // The largest terms that separate the true one from it (Meeus ch. 49).
            let (sun, moon) = (a[2].to_radians(), a[3].to_radians());
            let days = 0.173 * sun.sin() - 0.407 * moon.sin() + 0.016 * (2.0 * moon).sin();
            (mean <= x1 + margin).then_some((possible, mean + days * DAY))
        })
        .filter_map(|(possible, x)| possible.then_some(x))
}

impl Engine {
    /// The times (TDB seconds, in order) when the Moon's apparent longitude
    /// is the Sun's plus `phase` (0 or 180) degrees, without those that
    /// cannot bring an eclipse with its greatest phase between `x0` and
    /// `x1`. That is why some lie just outside.
    pub(super) fn eclipse_candidates(
        &self,
        phase: f64,
        x0: f64,
        x1: f64,
    ) -> Result<Vec<Candidate>> {
        // Degrees still to go (negative) or past, in (−180, 180].
        let past = |x: f64| -> Result<f64> {
            let l = self.longitudes(
                &[Body::Moon, Body::Sun],
                Time::from_tdb_seconds(x)?,
                Zodiac::Tropical,
            )?;
            Ok((l[0] - l[1] - phase + 180.0).rem_euclid(360.0) - 180.0)
        };
        let mut out = Vec::new();
        // An error if the ephemeris does not hold the whole span.
        let probe = |x: f64| past(x).map(|_| ());
        let (start, end) = (x0, x1);
        let (x0, x1) = (reach(probe, start, -NEAR)?, reach(probe, end, NEAR)?);
        // Where the ephemeris ends just short of a new or full Moon, the
        // greatest eclipse may still be inside.
        let at_edge = |edge: f64, beyond: f64| -> Result<Option<Candidate>> {
            if edge == beyond {
                return Ok(None);
            }
            let to_go = past(edge)? * (edge - beyond).signum();
            let near = (0.0..NEAR * RATE).contains(&to_go)
                && expected(phase, edge - DAY, edge + DAY).any(|x| (x - edge).abs() < DAY);
            Ok(near.then_some(Candidate::Edge(edge)))
        };
        out.extend(at_edge(x0, start - NEAR)?);
        for guess in expected(phase, x0, x1) {
            let (a, b) = ((guess - HALF).max(x0), (guess + HALF).min(x1));
            if a >= b {
                continue;
            }
            // Secant steps, the first with the mean rate.
            let mut xp = guess.clamp(a, b);
            let mut gp = past(xp)?;
            let mut x = xp - gp / RATE;
            let mut found = None;
            for _ in 0..8 {
                if !(a..=b).contains(&x) {
                    break;
                }
                let gx = past(x)?;
                let dx = if gx == gp {
                    0.0
                } else {
                    gx * (x - xp) / (gx - gp)
                };
                if dx.abs() < 1e-3 {
                    found = Some(x - dx);
                    break;
                }
                (xp, gp) = (x, gx);
                x -= dx;
            }
            if found.is_none() {
                let (ga, gb) = (past(a)?, past(b)?);
                if ga < 0.0 && gb >= 0.0 {
                    found = Some(brent(past, a, b, ga, gb, 1e-3)?);
                }
            }
            out.extend(
                found
                    .filter(|x| (x0..=x1).contains(x))
                    .map(Candidate::Syzygy),
            );
        }
        out.extend(at_edge(x1, end + NEAR)?);
        Ok(out)
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    /// The Sun passes a node every 173.3 days, and at least one new Moon is
    /// near each time: the next is never more than six lunations away.
    #[test]
    fn expected_new_moons() {
        let year = 365.25 * DAY;
        for century in [-130.0, -20.0, 0.0, 1.0, 150.0] {
            let x0 = century * 100.0 * year;
            let all: Vec<f64> = expected(0.0, x0, x0 + 100.0 * year).collect();
            assert!((300..420).contains(&all.len()), "{century}: {}", all.len());
            for w in all.windows(2) {
                let days = (w[1] - w[0]) / DAY;
                assert!((28.5..179.0).contains(&days), "{century}: {days}");
            }
        }
        // The eclipse of 2024 April 8, new Moon at 18:21 UT.
        let x = 765_872_529.0;
        let near = expected(0.0, x - 10.0 * DAY, x + 10.0 * DAY).next();
        assert!((near.unwrap() - x).abs() < 0.05 * DAY, "{near:?}");
    }
}
