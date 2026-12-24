//! Hypothetical bodies: the eight "transneptunian" points of the Hamburg
//! School (Witte, Sieggrün) and Sevin's Transpluto.
//!
//! These are not real planets; they are used in Uranian astrology. Each is
//! defined here from published sources only.
//!
//! # Transpluto (Isis)
//!
//! É. Sevin, "Nouveaux aperçus sur la planète transplutonienne X",
//! *Comptes rendus de l'Académie des Sciences* 223 (1946) 653–655: an
//! elliptic orbit in the ecliptic (mean ecliptic and equinox of 1947.0),
//! a = 77.755 AU, e = 0.300, longitude of perihelion 0.7°, perihelion
//! passage 1772.76, period 685.65 Julian years; heliocentric longitude
//! 124.4° at 1947.0 (reproduced to 0.05°, see the tests).
//!
//! # Witte–Sieggrün bodies
//!
//! Circular, heliocentric, in the ecliptic of date, at the distances
//! tabulated by L. B. Finley ("Astronomical data for the transneptunian
//! factors of Alfred Witte and Friedrich Sieggrün", Uranian Institute,
//! rev. 2019).
//!
//! The motion is taken from the Hamburg School's own yearly ephemeris:
//! "Ephemerides of the Trans-Neptunian Planets", H. Niggemann (ed.),
//! *Rules for Planetary Pictures* (New York, 1959), the three table pages
//! before p. VII (archive.org item `rulesforplanetar00nigg`). It gives
//! each body's longitude, to 1′, on the day the Sun passes it in each year
//! 1880–1990. On that day the geocentric and heliocentric longitudes are
//! the same, so the table fixes the heliocentric motion directly. The
//! period and the longitude at J1900.0 of each body are a straight-line fit
//! to 23 of those rows (every fifth year).
//!
//! How well the model reproduces the table, 1880–1990: Zeus, Kronos,
//! Apollon, Admetos, Vulkanus and Poseidon within 1.5′ (the table's own
//! rounding); Hades within 3.3′ and Cupido within 4.6′. For those two the
//! table drifts in a slow wave that a uniform motion cannot follow; it is
//! not modelled, because a curved fit would run away outside 1880–1990.
//! One row reads differently from its neighbours and is left out (Admetos
//! 1940, 9′ off).
//!
//! Older positions printed from the same ephemerides agree to about the
//! same degree: *Niebo Gwiaździste* 3 (1937), and the *Journal of
//! Geocosmic Research* 1 (1975) no. 3 p. 49 (see the tests).
//! Neglected: light time and aberration (≤ 0.01° at these distances).

use crate::coords::Spherical;
use crate::frames::{self, Frame};
use crate::{AU_KM, Body, Correction, Engine, Error, Result, State, Time};

/// A hypothetical body.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
pub enum Hypothetical {
    /// Cupido (Witte).
    Cupido,
    /// Hades (Witte).
    Hades,
    /// Zeus (Witte).
    Zeus,
    /// Kronos (Witte).
    Kronos,
    /// Apollon (Sieggrün).
    Apollon,
    /// Admetos (Sieggrün).
    Admetos,
    /// Vulkanus (Sieggrün).
    Vulkanus,
    /// Poseidon (Sieggrün).
    Poseidon,
    /// Transpluto / Isis (Sevin 1946).
    Transpluto,
}

impl Hypothetical {
    /// Every hypothetical planet.
    pub const ALL: [Hypothetical; 9] = [
        Hypothetical::Cupido,
        Hypothetical::Hades,
        Hypothetical::Zeus,
        Hypothetical::Kronos,
        Hypothetical::Apollon,
        Hypothetical::Admetos,
        Hypothetical::Vulkanus,
        Hypothetical::Poseidon,
        Hypothetical::Transpluto,
    ];

    /// English name, e.g. `"Cupido"`.
    pub fn name(&self) -> &'static str {
        match self {
            Hypothetical::Cupido => "Cupido",
            Hypothetical::Hades => "Hades",
            Hypothetical::Zeus => "Zeus",
            Hypothetical::Kronos => "Kronos",
            Hypothetical::Apollon => "Apollon",
            Hypothetical::Admetos => "Admetos",
            Hypothetical::Vulkanus => "Vulkanus",
            Hypothetical::Poseidon => "Poseidon",
            Hypothetical::Transpluto => "Transpluto",
        }
    }

    /// Witte–Sieggrün circular elements: (tropical period in Julian years,
    /// distance in AU, heliocentric longitude of date at J1900.0 in
    /// degrees). Period and longitude are fitted to Witte's yearly table
    /// (see the module docs); the distances are Finley's.
    fn circular(&self) -> Option<(f64, f64, f64)> {
        Some(match self {
            Hypothetical::Cupido => (261.739, 41.000, 105.1498),
            Hypothetical::Hades => (354.785, 50.667, 337.3023),
            Hypothetical::Zeus => (448.885, 59.210, 104.1987),
            Hypothetical::Kronos => (514.529, 64.800, 17.9731),
            Hypothetical::Apollon => (576.313, 70.362, 138.0580),
            Hypothetical::Admetos => (616.650, 73.736, 351.3408),
            Hypothetical::Vulkanus => (661.609, 77.446, 55.8896),
            Hypothetical::Poseidon => (743.050, 83.494, 165.5185),
            Hypothetical::Transpluto => return None,
        })
    }
}

/// Where a hypothetical body is, on the true ecliptic and equinox of date.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct HypotheticalPosition {
    /// Tropical longitude, degrees in `[0, 360)`.
    pub longitude_deg: f64,
    /// Latitude, degrees, north positive.
    pub latitude_deg: f64,
    /// Distance, AU.
    pub distance_au: f64,
}

const J1900: f64 = 2_415_020.0;
/// 1947.0 as a Julian date (Julian year count from J2000).
const EPOCH_1947: f64 = crate::time::J2000 - 53.0 * 365.25;

/// Sevin's Transpluto: heliocentric longitude and radius (AU) on the mean
/// ecliptic and equinox of 1947.0 at Julian date `jd`.
pub(crate) fn transpluto_heliocentric_1947(jd: f64) -> Result<(f64, f64)> {
    if !jd.is_finite() {
        return Err(Error::NotFinite);
    }
    let (a, e, peri, tp, period) = (77.755, 0.300, 0.7_f64, 1772.76, 685.65);
    let year = 2000.0 + (jd - crate::time::J2000) / 365.25;
    let m = ((year - tp) / period * 360.0)
        .rem_euclid(360.0)
        .to_radians();
    let mut ea = m;
    for _ in 0..60 {
        let d = (ea - e * ea.sin() - m) / (1.0 - e * ea.cos());
        ea -= d;
        if d.abs() < 1e-15 {
            break;
        }
    }
    let nu = 2.0 * ((1.0 + e).sqrt() * (ea / 2.0).sin()).atan2((1.0 - e).sqrt() * (ea / 2.0).cos());
    let r = a * (1.0 - e * ea.cos());
    Ok(((peri + nu.to_degrees()).rem_euclid(360.0), r))
}

impl Engine {
    /// Heliocentric position of a hypothetical body at `t`.
    pub fn hypothetical_heliocentric_position(
        &self,
        body: Hypothetical,
        t: Time,
    ) -> Result<HypotheticalPosition> {
        let v = self.hypothetical_helio_icrf(body, t)?;
        let s = State {
            position: v,
            velocity: [0.0; 3],
        };
        let Spherical {
            longitude_deg: lon,
            latitude_deg: lat,
            distance_km: d,
        } = s.to_frame(Frame::TrueEclipticOfDate, t).spherical();
        Ok(HypotheticalPosition {
            longitude_deg: lon,
            latitude_deg: lat,
            distance_au: d / AU_KM,
        })
    }

    /// Geocentric position of a hypothetical body at `t`, without light-time
    /// or aberration.
    pub fn hypothetical_position(
        &self,
        body: Hypothetical,
        t: Time,
    ) -> Result<HypotheticalPosition> {
        let h = self.hypothetical_helio_icrf(body, t)?;
        let earth = self.observe(Body::Earth, Body::Sun, t, Correction::None)?;
        let s = State {
            position: [
                h[0] - earth.position[0],
                h[1] - earth.position[1],
                h[2] - earth.position[2],
            ],
            velocity: [0.0; 3],
        };
        let Spherical {
            longitude_deg: lon,
            latitude_deg: lat,
            distance_km: d,
        } = s.to_frame(Frame::TrueEclipticOfDate, t).spherical();
        Ok(HypotheticalPosition {
            longitude_deg: lon,
            latitude_deg: lat,
            distance_au: d / AU_KM,
        })
    }

    /// Heliocentric position on ICRF axes, km.
    fn hypothetical_helio_icrf(&self, body: Hypothetical, t: Time) -> Result<[f64; 3]> {
        let (j1, j2) = t.tt_jd();
        let jd = j1 + j2;
        if !jd.is_finite() {
            return Err(Error::NotFinite);
        }
        let (frame_t, lon, r) = match body.circular() {
            Some((period, a, l0)) => {
                let n = 360.0 / (period * 365.25);
                (t, (l0 + n * (jd - J1900)).rem_euclid(360.0), a)
            }
            None => {
                let (l, r) = transpluto_heliocentric_1947(jd)?;
                (Time::from_jd(crate::TimeScale::TT, EPOCH_1947, 0.0)?, l, r)
            }
        };
        let (s, c) = lon.to_radians().sin_cos();
        let ecl = [r * AU_KM * c, r * AU_KM * s, 0.0];
        let frame = if body == Hypothetical::Transpluto {
            Frame::MeanEclipticOfDate
        } else {
            Frame::TrueEclipticOfDate
        };
        let m = frames::frame_matrix(frame, frame_t.tt_centuries());
        Ok(frames::apply_transpose(&m, ecl))
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn sevin_transpluto() {
        // Sevin 1946: heliocentric longitude 124.4° at 1947.0, and his
        // three "observed" longitudes 348.7° (1761.0), 83.7° (1868.5),
        // 112.1° (1919.5) to the accuracy of his own fit.
        let (l, _) = transpluto_heliocentric_1947(EPOCH_1947).unwrap();
        assert!((l - 124.4).abs() < 0.05, "{l}");
        let y = |yr: f64| crate::time::J2000 + (yr - 2000.0) * 365.25;
        for (yr, want, tol) in [
            (1761.0, 348.7, 1.5),
            (1868.5, 83.7, 1.5),
            (1919.5, 112.1, 1.5),
        ] {
            let (l, _) = transpluto_heliocentric_1947(y(yr)).unwrap();
            let d = ((l - want + 180.0).rem_euclid(360.0) - 180.0).abs();
            assert!(d < tol, "{yr}: {l} vs {want}");
        }
        assert!(transpluto_heliocentric_1947(f64::NAN).is_err());
    }
}
