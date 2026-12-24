//! Lunar eclipses.

use super::candidates::Candidate;
use super::{
    DAY, EARTH_A, EARTH_F, EclipsePhase, MOON_R, NO_ECLIPSE_FACTOR, SUN_R, angle, julian_date,
    norm, saros_series,
};
use crate::events::{EventTime, bounds};
use crate::search::{Minimum, minimize_smooth, minimum_held, root_after, root_before};
use crate::{Body, Engine, Place, Result, Time};

/// Kind of lunar eclipse.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
pub enum LunarEclipseKind {
    /// Only the penumbra touches the Moon.
    Penumbral,
    /// Part of the Moon enters the umbra.
    Partial,
    /// The whole Moon is inside the umbra.
    Total,
}

/// How the Earth's atmosphere enlarges its shadow.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash, Default)]
pub enum ShadowEnlargement {
    /// Earth's radius enlarged by 1/85 (Danjon 1951).
    #[default]
    Danjon,
    /// Shadow radii enlarged by 1/50 (Chauvenet 1891).
    Chauvenet,
    /// No enlargement (geometric shadow).
    None,
}

/// Altitudes at the beginning and end of an eclipse phase.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct ContactAltitudes {
    /// At its beginning, degrees.
    pub begin_deg: f64,
    /// At its end, degrees.
    pub end_deg: f64,
}

/// Global circumstances of a lunar eclipse.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct LunarEclipse {
    /// Kind.
    pub kind: LunarEclipseKind,
    /// Instant of greatest eclipse (Moon closest to the shadow centre).
    pub greatest: EventTime,
    /// Umbral magnitude (negative for penumbral eclipses).
    pub umbral_magnitude: f64,
    /// Penumbral magnitude.
    pub penumbral_magnitude: f64,
    /// Penumbral phase begins (P1) and ends (P4).
    pub penumbral: EclipsePhase,
    /// Partial (umbral) phase begins (U1) and ends (U4).
    pub partial: Option<EclipsePhase>,
    /// Totality begins (U2) and ends (U3).
    pub total: Option<EclipsePhase>,
    /// Number of its saros series (NASA's numbering).
    pub saros: i32,
}

/// How deep the Moon is in the Earth's shadow at one moment (the same from
/// everywhere on Earth).
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct LunarEclipseDetails {
    /// Penumbral, Partial or Total at this moment; `None`: the Moon is
    /// outside the shadow.
    pub kind: Option<LunarEclipseKind>,
    /// Fraction of the Moon's diameter inside the umbra (negative: outside;
    /// above 1: deeper than just total).
    pub umbral_magnitude: f64,
    /// The same for the penumbra.
    pub penumbral_magnitude: f64,
    /// Distance between the Moon's centre and the shadow's, degrees.
    pub separation_deg: f64,
}

/// Total lunar eclipse of 2025 September 7: saros 128.
const LUNAR_SAROS_REFERENCE: (f64, i64) = (2_460_926.258, 128);

/// Lunar shadow geometry: Moon's angular distance from the shadow centre and
/// the angular radii, radians.
struct LunarGeom {
    d: f64,
    umbra: f64,
    penumbra: f64,
    moon_sd: f64,
}

/// A lunar eclipse seen from one place.
#[derive(Debug, Clone, PartialEq)]
pub struct LocalLunarEclipse {
    /// The eclipse (global circumstances; contacts are the same everywhere).
    pub eclipse: LunarEclipse,
    /// Moon's airless topocentric altitude at greatest eclipse, degrees.
    pub moon_altitude_at_greatest_deg: f64,
    /// Moon's altitude at the penumbral contacts P1 and P4.
    pub moon_altitude_penumbral: ContactAltitudes,
    /// Moon's altitude at the umbral contacts U1 and U4 (partial eclipses).
    pub moon_altitude_umbral: Option<ContactAltitudes>,
    /// Moonrise and moonset (almanac convention) between P1 and P4.
    pub moon_rise_set: Vec<crate::RiseSetEvent>,
    /// `true` if the Moon is above the horizon (upper limb, standard
    /// refraction) at some moment between P1 and P4.
    pub visible: bool,
}

impl Engine {
    fn lunar_geom(&self, x: f64, rule: ShadowEnlargement) -> Result<LunarGeom> {
        let (s, m) = self.sun_moon_equator(Time::from_tdb_seconds(x)?)?;
        let earth_r = EARTH_A * (1.0 - 0.5 * EARTH_F);
        let (rs, rm) = (norm(s), norm(m));
        let pi_m = (earth_r / rm).asin();
        let pi_s = (EARTH_A / rs).asin();
        let sun_sd = (SUN_R / rs).asin();
        let (umbra, penumbra) = match rule {
            ShadowEnlargement::Danjon => {
                let p = pi_m * (1.0 + 1.0 / 85.0);
                (p + pi_s - sun_sd, p + pi_s + sun_sd)
            }
            ShadowEnlargement::Chauvenet => {
                (1.02 * (pi_m + pi_s - sun_sd), 1.02 * (pi_m + pi_s + sun_sd))
            }
            ShadowEnlargement::None => (pi_m + pi_s - sun_sd, pi_m + pi_s + sun_sd),
        };
        Ok(LunarGeom {
            d: angle(m, [-s[0], -s[1], -s[2]]),
            umbra,
            penumbra,
            moon_sd: (MOON_R / rm).asin(),
        })
    }

    /// How deep the Moon is in the Earth's shadow at the moment `t`;
    /// [`Engine::lunar_eclipses`] finds the eclipses.
    pub fn lunar_eclipse_details(
        &self,
        t: Time,
        rule: ShadowEnlargement,
    ) -> Result<LunarEclipseDetails> {
        let g = self.lunar_geom(t.tdb_seconds(), rule)?;
        let magnitude = |r: f64| (r + g.moon_sd - g.d) / (2.0 * g.moon_sd);
        let (umbral, penumbral) = (magnitude(g.umbra), magnitude(g.penumbra));
        Ok(LunarEclipseDetails {
            kind: if umbral >= 1.0 {
                Some(LunarEclipseKind::Total)
            } else if umbral > 0.0 {
                Some(LunarEclipseKind::Partial)
            } else if penumbral > 0.0 {
                Some(LunarEclipseKind::Penumbral)
            } else {
                None
            },
            umbral_magnitude: umbral,
            penumbral_magnitude: penumbral,
            separation_deg: g.d.to_degrees(),
        })
    }

    /// Lunar eclipses (including penumbral) with greatest eclipse between
    /// `start` and `end`.
    ///
    /// An eclipse within half a day of the end of the ephemeris data gives
    /// [`Error::NoCoverage`](crate::Error::NoCoverage) if a part of it needs
    /// positions that they do not hold.
    pub fn lunar_eclipses(
        &self,
        start: Time,
        end: Time,
        rule: ShadowEnlargement,
    ) -> Result<Vec<LunarEclipse>> {
        let mut out = Vec::new();
        let (s0, s1) = bounds(start, end)?;
        for candidate in self.eclipse_candidates(180.0, s0, s1)? {
            let x0 = candidate.time();
            // As for solar eclipses: no eclipse if even 0.98 of the Moon's
            // distance from the shadow's centre at opposition misses.
            let g0 = self.lunar_geom(x0, rule)?;
            if matches!(candidate, Candidate::Syzygy(_))
                && NO_ECLIPSE_FACTOR * g0.d > g0.penumbra + g0.moon_sd
            {
                continue;
            }
            let off = |x: f64| Ok(self.lunar_geom(x, rule)?.d.powi(2));
            const HALF: f64 = 0.4 * DAY;
            let found = minimize_smooth(off, x0 - HALF, x0 + HALF, x0);
            let Minimum::At(tg) = minimum_held(found, off, x0, HALF)? else {
                continue;
            };
            if tg < s0 || tg > s1 {
                continue;
            }
            let g = self.lunar_geom(tg, rule)?;
            let pen_mag = (g.penumbra + g.moon_sd - g.d) / (2.0 * g.moon_sd);
            if pen_mag <= 0.0 {
                continue;
            }
            let umb_mag = (g.umbra + g.moon_sd - g.d) / (2.0 * g.moon_sd);
            let phase_pair = |sign: f64, umbral: bool| -> Result<EclipsePhase> {
                let f = |x: f64| -> Result<f64> {
                    let g = self.lunar_geom(x, rule)?;
                    let r = if umbral { g.umbra } else { g.penumbra };
                    Ok(g.d - (r + sign * g.moon_sd))
                };
                Ok(EclipsePhase {
                    begin: self.event_time(root_before(f, tg)?)?,
                    end: self.event_time(root_after(f, tg)?)?,
                })
            };
            let kind = if umb_mag >= 1.0 {
                LunarEclipseKind::Total
            } else if umb_mag > 0.0 {
                LunarEclipseKind::Partial
            } else {
                LunarEclipseKind::Penumbral
            };
            out.push(LunarEclipse {
                kind,
                greatest: self.event_time(tg)?,
                umbral_magnitude: umb_mag,
                penumbral_magnitude: pen_mag,
                penumbral: phase_pair(1.0, false)?,
                partial: if umb_mag > 0.0 {
                    Some(phase_pair(1.0, true)?)
                } else {
                    None
                },
                total: if umb_mag >= 1.0 {
                    Some(phase_pair(-1.0, true)?)
                } else {
                    None
                },
                saros: saros_series(julian_date(tg), LUNAR_SAROS_REFERENCE, 129.0),
            });
        }
        Ok(out)
    }

    /// Lunar eclipses between `start` and `end` with what `place` sees
    /// of each: the Moon's altitude at the contacts and moonrise/moonset
    /// during the eclipse. Eclipses with the Moon below the horizon
    /// throughout are included with `visible = false`.
    pub fn lunar_eclipses_at(
        &self,
        place: &Place,
        start: Time,
        end: Time,
        rule: ShadowEnlargement,
    ) -> Result<Vec<LocalLunarEclipse>> {
        let alt = |t: Time| -> Result<f64> {
            Ok(self.altitude_azimuth(Body::Moon, place, t)?.altitude_deg)
        };
        let opts = crate::RiseSetOptions::default();
        // Standard refraction and the upper limb: about −0.83° airless.
        let up = |a: f64| a > -0.833;
        let mut out = Vec::new();
        for e in self.lunar_eclipses(start, end, rule)? {
            let (p1, p4) = (e.penumbral.begin.time, e.penumbral.end.time);
            let rs = self.rise_set(Body::Moon, place, p1, p4, &opts)?;
            let rs: Vec<_> = rs
                .into_iter()
                .filter(|r| matches!(r.kind, crate::EventKind::Rise | crate::EventKind::Set))
                .collect();
            let penumbral = ContactAltitudes {
                begin_deg: alt(p1)?,
                end_deg: alt(p4)?,
            };
            let ag = alt(e.greatest.time)?;
            let au = match e.partial {
                Some(p) => Some(ContactAltitudes {
                    begin_deg: alt(p.begin.time)?,
                    end_deg: alt(p.end.time)?,
                }),
                None => None,
            };
            let visible =
                up(penumbral.begin_deg) || up(penumbral.end_deg) || up(ag) || !rs.is_empty();
            out.push(LocalLunarEclipse {
                eclipse: e,
                moon_altitude_at_greatest_deg: ag,
                moon_altitude_penumbral: penumbral,
                moon_altitude_umbral: au,
                moon_rise_set: rs,
                visible,
            });
        }
        Ok(out)
    }
}
