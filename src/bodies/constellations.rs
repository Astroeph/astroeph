//! The constellation a place in the sky belongs to.
//!
//! The 88 constellations have had official boundaries since 1930, all along
//! lines of constant right ascension and declination of the equinox 1875.
//! So a direction is turned from the ICRS to the mean equator and equinox of
//! 1875 (IAU 2006 precession; within about 1″ of the older precession the
//! boundaries were drawn with) and looked up in the table of southern
//! boundaries, from north to south: the first one below the place, at its
//! right ascension, tells the constellation.
//!
//! These are areas of different sizes, not the twelve equal signs of the
//! zodiac: the Sun also passes through Ophiuchus.
//!
//! # Sources
//!
//! * E. Delporte, *Délimitation scientifique des constellations (tables et
//!   cartes)* (Cambridge 1930).
//! * N. G. Roman, "Identification of a constellation from a position",
//!   *PASP* 99, 695 (1987): the table and how to look it up.

use crate::frames::{Frame, FrameRotation, Matrix3, apply, apply_transpose, to_spherical};
use crate::generated::constellation_table::{BOUNDARIES, CONSTELLATIONS};
use crate::{Body, Correction, Engine, Error, Place, Result, Time, Zodiac};
use std::sync::OnceLock;

/// One of the 88 constellations.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
pub struct Constellation {
    /// Latin name, e.g. `"Ophiuchus"`.
    pub name: &'static str,
    /// The IAU's abbreviation, e.g. `"Oph"`.
    pub abbreviation: &'static str,
}

/// The equinox B1875.0 in Julian centuries from J2000.
const B1875: f64 = (2_405_889.258_55 - 2_451_545.0) / 36_525.0;

/// All 88 constellations, sorted by name.
pub fn all() -> &'static [Constellation; 88] {
    &CONSTELLATIONS
}

/// The constellation at a place given in right ascension and declination of
/// the ICRS (J2000), degrees, as star catalogues give them.
///
/// ```
/// let c = astroeph::constellations::find(88.79, 7.41)?; // Betelgeuse
/// assert_eq!((c.name, c.abbreviation), ("Orion", "Ori"));
/// # Ok::<(), astroeph::Error>(())
/// ```
pub fn find(ra_deg: f64, dec_deg: f64) -> Result<Constellation> {
    Ok(containing(unit(ra_deg, dec_deg)?))
}

/// [`find`] for right ascension and declination on the true equator and
/// equinox of date, degrees. Apparent places, as in
/// [`Position`](crate::Position), are up to 20″ off by the Earth's motion;
/// it matters only that close to a border.
pub fn find_of_date(ra_deg: f64, dec_deg: f64, t: Time) -> Result<Constellation> {
    let of_date = FrameRotation::new(Frame::TrueEquatorOfDate, t);
    let direction = apply_transpose(of_date.matrix(), unit(ra_deg, dec_deg)?);
    Ok(containing(direction))
}

fn unit(ra_deg: f64, dec_deg: f64) -> Result<[f64; 3]> {
    if !(ra_deg.is_finite() && dec_deg.is_finite()) {
        return Err(Error::NotFinite);
    }
    if dec_deg.abs() > 90.0 {
        return Err(Error::OutOfRange("declination beyond ±90°"));
    }
    let ((sa, ca), (sd, cd)) = (
        ra_deg.to_radians().sin_cos(),
        dec_deg.to_radians().sin_cos(),
    );
    Ok([cd * ca, cd * sa, sd])
}

/// The constellation in a direction on ICRS axes.
fn containing(direction: [f64; 3]) -> Constellation {
    static TO_1875: OnceLock<Matrix3> = OnceLock::new();
    let m = TO_1875.get_or_init(|| crate::precnut::bias_precession_matrix(B1875));
    let (ra, dec, _) = to_spherical(apply(m, direction));
    CONSTELLATIONS[lookup(ra * 240.0, dec * 60.0)]
}

/// Right ascension in seconds of time, declination in arcminutes, equinox 1875.
fn lookup(ra: f64, dec: f64) -> usize {
    BOUNDARIES
        .iter()
        .find(|&&(from, to, south, _)| {
            dec >= f64::from(south) && ra >= f64::from(from) && ra < f64::from(to)
        })
        // The last row is the whole sky down to the south pole.
        .map_or(BOUNDARIES[BOUNDARIES.len() - 1].3, |b| b.3)
        .into()
}

impl Engine {
    /// The constellation `body` is in at `t`, seen from the Earth's centre.
    ///
    /// ```
    /// # fn main() -> astroeph::Result<()> {
    /// # #[cfg(feature = "embedded")] {
    /// # use astroeph::{Body, Engine, Time};
    /// # let eph = Engine::load_built_in()?;
    /// let t = Time::from_utc(2026, 12, 10, 0, 0, 0.0)?;
    /// assert_eq!(eph.constellation(Body::Sun, t)?.name, "Ophiuchus");
    /// # } Ok(()) }
    /// ```
    pub fn constellation(&self, body: Body, t: Time) -> Result<Constellation> {
        self.constellation_from(body, None, t)
    }

    /// The constellation `body` is in at `t`, seen from `place` (matters for
    /// the Moon, which moves by up to 1°).
    pub fn constellation_at(&self, body: Body, place: &Place, t: Time) -> Result<Constellation> {
        self.constellation_from(body, Some(place), t)
    }

    fn constellation_from(
        &self,
        body: Body,
        place: Option<&Place>,
        t: Time,
    ) -> Result<Constellation> {
        if body.lunar_point().is_some() || Body::HYPOTHETICAL.contains(&body) {
            let p = self.position(body, t, Zodiac::Tropical)?;
            return find_of_date(p.right_ascension_deg, p.declination_deg, t);
        }
        // Aberration moves the stars around the body just as much, and the
        // boundaries with them: it is left out.
        let s = match place {
            None => self.sight(body, Body::Earth, t, Correction::LightTime)?,
            Some(p) => self.sight_at(body, p, t, Correction::LightTime)?,
        };
        Ok(containing(s.position))
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn every_place_has_one_and_every_one_a_place() {
        let mut seen = [false; 88];
        for d in -180..=180 {
            for a in 0..1440 {
                seen[lookup(f64::from(a) * 60.0, f64::from(d) * 30.0)] = true;
            }
        }
        assert!(seen.iter().all(|&s| s));
        assert_eq!(find(0.0, 90.0).unwrap().name, "Ursa Minor");
        assert_eq!(find(0.0, -90.0).unwrap().name, "Octans");
        assert_eq!(find(-271.21, 7.41), find(88.79, 7.41));
        assert!(find(0.0, 90.1).is_err() && find(f64::NAN, 0.0).is_err());
        assert!(all().windows(2).all(|w| w[0].name < w[1].name));
    }

    /// Every built-in star with a Bayer or Flamsteed designation lies in the
    /// constellation it is named after, except 20 which the boundaries of
    /// 1930 cut off (such as 10 UMa, now in Lynx) or which moved out since
    /// (rho Aql, in Delphinus).
    #[test]
    fn stars_are_in_the_constellation_they_are_named_after() {
        let mut out = Vec::new();
        let mut checked = 0;
        for s in crate::stars::all() {
            let Some((_, of)) = s.bayer.rsplit_once(' ') else {
                continue;
            };
            if !all().iter().any(|c| c.abbreviation == of) {
                continue; // an HD number
            }
            checked += 1;
            let c = find(s.star.ra_deg, s.star.dec_deg).unwrap();
            if c.abbreviation != of {
                out.push(format!("{} in {}", s.bayer, c.abbreviation));
            }
        }
        assert!(checked > 1200, "{checked}");
        assert_eq!(out.len(), 20, "of {checked}: {out:?}");
        assert!(out.contains(&"rho Aql in Del".into()), "{out:?}");
    }
}
