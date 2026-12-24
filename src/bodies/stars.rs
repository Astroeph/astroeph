//! Fixed stars: apparent places from catalogue astrometry, a built-in list
//! of bright reference stars, and star-anchored ayanamshas (True Chitra and
//! others).
//!
//! # Method
//!
//! The catalogue gives, at its epoch, ICRS right ascension `α`, declination
//! `δ`, proper motion `μα* = μα cos δ` and `μδ`, parallax `ϖ` and radial
//! velocity `v_r`. With `u₀` the unit vector to the star and
//! `p_α = (−sin α, cos α, 0)`, `p_δ = (−sin δ cos α, −sin δ sin α, cos δ)`,
//! the barycentric position at the epoch is `u₀ / ϖ` (AU, `ϖ` in radians)
//! and the space velocity `(μα* p_α + μδ p_δ)/ϖ + v_r u₀`; the star moves
//! uniformly in a straight line. The observer's barycentric position is
//! subtracted (parallax), then light deflection by the Sun, Jupiter and
//! Saturn and annual (+ diurnal, for a place on Earth) aberration are
//! applied, exactly as for solar-system bodies (see
//! [`crate::Correction::Apparent`]). Stars without a parallax are put at
//! 10¹² AU.
//!
//! # Sources
//!
//! * Space motion and apparent place: *Explanatory Supplement to the
//!   Astronomical Almanac*, 3rd ed. (2013) ch. 7; G. H. Kaplan, USNO
//!   Circular 179 (2005) ch. 3 and 7.
//! * Built-in stars ([`NAMED_STARS`]): names from the IAU Catalog of Star
//!   Names; positions, motions, parallaxes, radial velocities and V
//!   magnitudes from the *Fifth Fundamental Catalogue* (FK5), W. Fricke et
//!   al., Veröff. Astron. Rechen-Inst. Heidelberg 32 (1988) and 33 (1991),
//!   epoch J2000. The FK5 is made from ground-based observations; its
//!   places are today good to about 0.2″ (nine in ten within 0.5″; close
//!   double stars such as Castor up to 3″, α Centauri up to 7″). Its axes
//!   are taken as those of the ICRS, a difference of less than 0.05″.
//! * The other stars of the FK5 to magnitude 6 ([`nth`], [`all`]): the same
//!   catalogue; their designations from Wikidata (CC0).
//! * 64 named stars that the FK5 leaves out, many of them double or
//!   variable (Meissa, Rotanev, Mira, Alnitak, ...): L. Boss, *Preliminary
//!   General Catalogue of 6188 Stars for the Epoch 1900* (1910), brought to
//!   the FK5 system; about 1″ today (a few double stars up to 4″). See [`Catalogue`].

use crate::events::Zodiac;
use crate::frames::{Frame, FrameRotation};
use crate::sidereal::Ayanamsha;
use crate::{AU_KM, Engine, Error, Place, Result, SPEED_OF_LIGHT_KM_S, State, Time};

const MAS: f64 = core::f64::consts::PI / (180.0 * 3600.0 * 1000.0);
const JULIAN_YEAR_S: f64 = 365.25 * 86_400.0;

/// Catalogue astrometry of a star (ICRS).
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Star {
    /// Right ascension at the catalogue epoch, degrees.
    pub ra_deg: f64,
    /// Declination at the catalogue epoch, degrees.
    pub dec_deg: f64,
    /// Catalogue epoch, Julian Date (TT/TDB).
    pub epoch_jd: f64,
    /// Proper motion in right ascension times cos δ, mas/year.
    pub pm_ra_mas_yr: f64,
    /// Proper motion in declination, mas/year.
    pub pm_dec_mas_yr: f64,
    /// Parallax, mas (0 or negative: unknown, star put at 10¹² AU).
    pub parallax_mas: f64,
    /// Radial velocity, km/s (positive receding).
    pub radial_velocity_km_s: f64,
}

/// A built-in star.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct NamedStar {
    /// IAU name; empty if it has none.
    pub name: &'static str,
    /// Bayer, Flamsteed or other designation, e.g. `"alpha Vir"`,
    /// `"61 Cyg"`, `"HD 1279"`; empty if none.
    pub bayer: &'static str,
    /// Hipparcos catalogue number (an identifier only), 0 if none is given.
    pub hip: u32,
    /// Henry Draper (HD) number, 0 if none is given.
    pub hd: u32,
    /// V magnitude; of most variable stars, at their brightest.
    pub magnitude: f64,
    /// Where the astrometry comes from, and so how good it is.
    pub catalogue: Catalogue,
    /// Astrometry (epoch J2000).
    pub star: Star,
}

/// The catalogue a built-in star's place comes from.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
#[non_exhaustive]
pub enum Catalogue {
    /// *Fifth Fundamental Catalogue* (1988, 1991): about 0.2″ today.
    Fk5,
    /// L. Boss, *Preliminary General Catalogue* (1910), for stars the FK5
    /// leaves out: about 1″ today (a few double stars up to 4″), growing by
    /// 1″ to 2″ per century. No
    /// parallax or radial velocity. Good for charts, not for occultations.
    Boss1910,
}

pub(crate) const fn j2000(
    ra_deg: f64,
    dec_deg: f64,
    pm_ra_mas_yr: f64,
    pm_dec_mas_yr: f64,
    parallax_mas: f64,
    radial_velocity_km_s: f64,
) -> Star {
    Star {
        ra_deg,
        dec_deg,
        epoch_jd: crate::time::J2000,
        pm_ra_mas_yr,
        pm_dec_mas_yr,
        parallax_mas,
        radial_velocity_km_s,
    }
}

/// Indian names and older spellings of stars that the IAU lists under
/// another name. The IAU gives Toliman to alpha Centauri B alone; here it is
/// the traditional name of the whole system, as Rigil Kentaurus is.
const OTHER_NAMES: [(&str, &str); 10] = [
    ("Chitra", "Spica"),
    ("Pushya", "Asellus Australis"),
    ("Agena", "Hadar"),
    ("Benetnasch", "Alkaid"),
    ("Etamin", "Eltanin"),
    ("Giedi", "Algedi"),
    ("Graffias", "Acrab"),
    ("Rigil Kent", "Rigil Kentaurus"),
    ("Toliman", "Rigil Kentaurus"),
    ("Bungula", "Rigil Kentaurus"),
];

/// Sagittarius A*, the radio source at the centre of the Galaxy: ICRS
/// position at J2000 and apparent proper motion (the reflection of the
/// Sun's orbit), M. J. Reid & A. Brunthaler, *ApJ* 616, 872 (2004). No
/// parallax (direction only).
pub const SGR_A_STAR: Star = Star {
    ra_deg: 266.416_837_08,
    dec_deg: -29.007_810_56,
    epoch_jd: 2_451_545.0,
    pm_ra_mas_yr: -3.151,
    pm_dec_mas_yr: -5.547,
    parallax_mas: 0.0,
    radial_velocity_km_s: 0.0,
};

pub use crate::generated::star_catalog::NAMED_STARS;
use crate::generated::star_catalog::OTHER_STARS;

/// Number of built-in stars: [`NAMED_STARS`] and every other star of the FK5
/// to magnitude 6.
pub const COUNT: usize = NAMED_STARS.len() + OTHER_STARS.len();

/// The built-in star with this number, from 0: first [`NAMED_STARS`], then
/// the stars without an IAU name.
pub fn nth(index: usize) -> Option<NamedStar> {
    match index.checked_sub(NAMED_STARS.len()) {
        None => NAMED_STARS.get(index).copied(),
        Some(i) => OTHER_STARS.get(i).map(PackedStar::unpack),
    }
}

/// All built-in stars, in the order of [`nth`].
pub fn all() -> impl Iterator<Item = NamedStar> {
    (0..COUNT).filter_map(nth)
}

/// A star of the FK5 without an IAU name, in the units the catalogue is
/// printed in.
pub(crate) struct PackedStar {
    /// ASCII, filled up with spaces.
    pub designation: [u8; 12],
    pub hd: u32,
    /// Right ascension, 0.001 s.
    pub ra: u32,
    /// Declination, 0.01″.
    pub dec: i32,
    /// Proper motion in right ascension, 0.001 s per century.
    pub pm_ra: i32,
    /// Proper motion in declination, 0.01″ per century.
    pub pm_dec: i32,
    /// V magnitude × 100.
    pub magnitude: i16,
    /// Parallax, 0.1 mas.
    pub parallax: u16,
    /// Radial velocity, 0.1 km/s.
    pub radial_velocity: i16,
}

impl PackedStar {
    fn designation(&'static self) -> &'static str {
        core::str::from_utf8(&self.designation)
            .unwrap_or("")
            .trim_end()
    }

    fn unpack(&'static self) -> NamedStar {
        let dec_deg = f64::from(self.dec) / 360_000.0;
        NamedStar {
            name: "",
            bayer: self.designation(),
            hip: 0,
            hd: self.hd,
            magnitude: f64::from(self.magnitude) / 100.0,
            catalogue: Catalogue::Fk5,
            star: j2000(
                f64::from(self.ra) / 240_000.0,
                dec_deg,
                f64::from(self.pm_ra) * 0.15 * dec_deg.to_radians().cos(),
                f64::from(self.pm_dec) / 10.0,
                f64::from(self.parallax) / 10.0,
                f64::from(self.radial_velocity) / 10.0,
            ),
        }
    }
}

/// Full name and three-letter form, from alpha to omega.
const GREEK_LETTERS: [(&str, &str); 24] = [
    ("alpha", "alf"),
    ("beta", "bet"),
    ("gamma", "gam"),
    ("delta", "del"),
    ("epsilon", "eps"),
    ("zeta", "zet"),
    ("eta", "eta"),
    ("theta", "the"),
    ("iota", "iot"),
    ("kappa", "kap"),
    ("lambda", "lam"),
    ("mu", "mu"),
    ("nu", "nu"),
    ("xi", "xi"),
    ("omicron", "omi"),
    ("pi", "pi"),
    ("rho", "rho"),
    ("sigma", "sig"),
    ("tau", "tau"),
    ("upsilon", "ups"),
    ("phi", "phi"),
    ("chi", "chi"),
    ("psi", "psi"),
    ("omega", "ome"),
];

/// The full name of a Greek letter given in full, in three letters or as the
/// letter itself, with any number after it (`"pi3"`, `"π3"`).
fn greek(word: &str) -> Option<String> {
    let word = word.to_lowercase();
    let split = word
        .find(|c: char| c.is_ascii_digit())
        .unwrap_or(word.len());
    let (letter, digit) = word.split_at(split);
    // α to ω, which Unicode has in order with a second sigma (ς) before σ.
    let symbol = |i: usize| char::from_u32(0x3B1 + i as u32 + u32::from(i >= 17));
    let (full, _) = GREEK_LETTERS.iter().enumerate().find_map(|(i, g)| {
        let same = letter == g.0
            || letter == g.1
            || (letter == "alp" && i == 0)
            || letter.chars().eq(symbol(i));
        same.then_some(g)
    })?;
    Some(format!("{full}{digit}"))
}

/// Finds a built-in star by any common identifier:
///
/// * an IAU name, `"Chitra"`, `"Pushya"`, or an older spelling such as
///   `"Agena"` or `"Etamin"`;
/// * `"HIP 32349"` (stars with an IAU name) or `"HD 48915"`;
/// * a Bayer designation: `"alpha CMa"`, `"alf CMa"`, `"Alp CMa"`,
///   `"α CMa"`, `"pi3 Ori"`;
/// * a Flamsteed number, for stars without a Bayer letter: `"61 Cyg"`.
///
/// Case and extra spaces are ignored. For any other star, fill in a
/// [`Star`] from a catalogue.
pub fn find(query: &str) -> Option<NamedStar> {
    let words: Vec<&str> = query.split_whitespace().collect();
    if let [first, second] = words.as_slice() {
        if let Ok(n) = second.parse::<u32>() {
            let is = |catalogue: &str| n != 0 && first.eq_ignore_ascii_case(catalogue);
            let (hip, hd) = (is("hip"), is("hd"));
            return all().find(|s| (hip && s.hip == n) || (hd && s.hd == n));
        }
        if let Some(letter) = greek(first) {
            return named(&format!("{letter} {second}"));
        }
    }
    named(&words.join(" "))
}

/// A built-in star by name or designation, ignoring case (where two differ
/// only by it, such as `"A Cen"` and `"a Cen"`, the exact one).
pub fn named(name: &str) -> Option<NamedStar> {
    if name.is_empty() {
        return None;
    }
    let name = OTHER_NAMES
        .iter()
        .find(|(other, _)| other.eq_ignore_ascii_case(name))
        .map_or(name, |(_, iau)| iau);
    NAMED_STARS
        .iter()
        .find(|s| s.name.eq_ignore_ascii_case(name) || s.bayer.eq_ignore_ascii_case(name))
        .copied()
        .or_else(|| {
            let same = |exact: bool| {
                OTHER_STARS.iter().find(|s| {
                    let d = s.designation();
                    d == name || (!exact && d.eq_ignore_ascii_case(name))
                })
            };
            same(true).or_else(|| same(false)).map(PackedStar::unpack)
        })
}

impl Star {
    /// Barycentric position (km, ICRF) at `et` (TDB seconds from J2000), and
    /// whether the distance is real (parallax known).
    pub fn barycentric_position(&self, et: f64) -> ([f64; 3], bool) {
        let (sa, ca) = self.ra_deg.to_radians().sin_cos();
        let (sd, cd) = self.dec_deg.to_radians().sin_cos();
        let u0 = [cd * ca, cd * sa, sd];
        let pa = [-sa, ca, 0.0];
        let pd = [-sd * ca, -sd * sa, cd];
        let years = (et - (self.epoch_jd - 2_451_545.0) * 86_400.0) / JULIAN_YEAR_S;
        let (mra, mde) = (self.pm_ra_mas_yr * MAS, self.pm_dec_mas_yr * MAS);
        if self.parallax_mas > 0.0 {
            let dist_au = 1.0 / (self.parallax_mas * MAS);
            let vr_au_yr = self.radial_velocity_km_s * JULIAN_YEAR_S / AU_KM;
            let p = core::array::from_fn(|i| {
                let v = (mra * pa[i] + mde * pd[i]) * dist_au + vr_au_yr * u0[i];
                (u0[i] * dist_au + v * years) * AU_KM
            });
            (p, true)
        } else {
            let d: [f64; 3] = core::array::from_fn(|i| u0[i] + (mra * pa[i] + mde * pd[i]) * years);
            let n = (d[0] * d[0] + d[1] * d[1] + d[2] * d[2]).sqrt();
            (core::array::from_fn(|i| d[i] / n * 1e12 * AU_KM), false)
        }
    }
}

impl Engine {
    fn star_apparent(&self, star: &Star, obs: State, t: Time) -> Result<State> {
        if ![
            star.ra_deg,
            star.dec_deg,
            star.pm_ra_mas_yr,
            star.pm_dec_mas_yr,
            star.parallax_mas,
            star.radial_velocity_km_s,
            star.epoch_jd,
        ]
        .iter()
        .all(|x| x.is_finite())
        {
            return Err(Error::NotFinite);
        }
        let et = t.tdb_seconds();
        let (p, _) = star.barycentric_position(et);
        let r: [f64; 3] = core::array::from_fn(|i| p[i] - obs.position[i]);
        let dist = (r[0] * r[0] + r[1] * r[1] + r[2] * r[2]).sqrt();
        if !(dist > 0.0 && dist.is_finite()) {
            return Err(Error::OutOfRange("star: distance or motion too large"));
        }
        let u = core::array::from_fn(|i| r[i] / dist);
        let u = self.deflect_all(u, p, &obs, et, None)?;
        let beta = core::array::from_fn(|i| obs.velocity[i] / SPEED_OF_LIGHT_KM_S);
        let a = crate::ephemeris::apparent::aberrate(u, beta);
        Ok(State {
            position: core::array::from_fn(|i| a[i] * dist),
            velocity: [0.0; 3],
        })
    }

    /// Apparent geocentric place of a star at `t` (ICRF axes; position in
    /// km with the right direction, and the right distance when the parallax
    /// is known; velocity zero). Rotate with [`FrameRotation`] for RA/Dec of
    /// date or ecliptic coordinates.
    pub fn observe_star(&self, star: &Star, t: Time) -> Result<State> {
        let earth = self.state(crate::Body::Earth, crate::Body::SolarSystemBarycenter, t)?;
        self.star_apparent(star, earth, t)
    }

    /// Apparent topocentric place of a star seen from `place` (adds
    /// diurnal aberration and, negligibly, diurnal parallax).
    pub fn observe_star_at(&self, star: &Star, place: &Place, t: Time) -> Result<State> {
        let earth = self.state(crate::Body::Earth, crate::Body::SolarSystemBarycenter, t)?;
        self.star_apparent(
            star,
            earth.add(&place.gcrs_state_with(&self.earth_orientation(t))),
            t,
        )
    }

    /// Apparent geocentric ecliptic longitude of a star, degrees, tropical
    /// (true ecliptic and equinox of date) or sidereal.
    pub fn star_longitude(&self, star: &Star, t: Time, zodiac: Zodiac) -> Result<f64> {
        let s =
            FrameRotation::new(Frame::TrueEclipticOfDate, t).apply(&self.observe_star(star, t)?);
        let lon = s.spherical().longitude_deg;
        let ayan = match zodiac {
            Zodiac::Tropical => 0.0,
            Zodiac::Sidereal(a) => a.value(t)?.true_deg,
        };
        Ok((lon - ayan).rem_euclid(360.0) % 360.0)
    }

    /// An ayanamsha that puts `star` at sidereal longitude `longitude_deg`
    /// at `t`: its apparent tropical longitude minus `longitude_deg`. True
    /// Chitra (Chitrapaksha with Spica exactly at 180°):
    /// `star_ayanamsha(&named("Spica").unwrap().star, 180.0, t)`.
    ///
    /// The result is an [`Ayanamsha::Custom`] anchored at `t` (its *mean*
    /// value is set so that the *true* value, including nutation, equals the
    /// star's offset). It can be used at nearby instants: it then moves with
    /// IAU 2006 precession instead of with the star, which differs by the
    /// star's proper motion and aberration (≲ 0.1″ per year, ≲ 20″ over a
    /// year from aberration) — recompute it per instant for strictness.
    pub fn star_ayanamsha(&self, star: &Star, longitude_deg: f64, t: Time) -> Result<Ayanamsha> {
        if !longitude_deg.is_finite() {
            return Err(Error::NotFinite);
        }
        let lon = self.star_longitude(star, t, Zodiac::Tropical)?;
        let true_value = (lon - longitude_deg + 180.0).rem_euclid(360.0) - 180.0;
        let probe = Ayanamsha::Custom {
            epoch_jd_tt: {
                let (a, b) = t.tt_jd();
                a + b
            },
            value_deg: true_value,
        }
        .value(t)?;
        let nutation = probe.true_deg - probe.mean_deg;
        Ok(Ayanamsha::Custom {
            epoch_jd_tt: {
                let (a, b) = t.tt_jd();
                a + b
            },
            value_deg: true_value - nutation,
        })
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn catalogue_lookup() {
        let sirius = named("Sirius").unwrap();
        for q in [
            "HIP 32349",
            "HD 48915",
            "alpha CMa",
            "alf CMa",
            "Alp  cma",
            " sirius ",
        ] {
            let found = find(q).unwrap();
            assert_eq!(found.star, sirius.star, "{q}");
            assert!((found.magnitude + 1.46).abs() < 0.02, "{q}");
        }
        for q in ["zeta Tuc", "zet Tuc", "ζ Tuc", "HD 1581", " ZETA  tuc"] {
            assert_eq!(find(q).map(|s| s.bayer), Some("zeta Tuc"), "{q}");
        }
        assert_eq!(find("σ Sgr").unwrap().name, "Nunki");
        assert_eq!(find("ω Psc").unwrap().bayer, "omega Psc");
        assert_eq!(find("61 Cyg").unwrap().hd, 201_091);
        // Two stars whose designations differ only by case.
        assert_eq!(find("a Pup").unwrap().bayer, "a Pup");
        assert_eq!(find("A Pup").unwrap().bayer, "A Pup");
        assert_eq!(named("Chitra"), named("Spica"));
        assert_eq!(named("pushya"), named("delta Cnc"));
        assert_eq!(find("lam Aqr"), find("Hydor"));
        for (other, iau) in OTHER_NAMES {
            assert!(named(iau).is_some(), "{iau}");
            assert_eq!(find(other), find(iau), "{other}");
            assert!(!NAMED_STARS.iter().any(|s| s.name == other), "{other}");
        }
        for q in ["", " ", "omega99 Xyz", "HIP 0", "HD 0", "nonexistent"] {
            assert!(find(q).is_none(), "{q}");
        }
    }

    #[test]
    fn every_star_is_complete_and_unique() {
        assert_eq!(NAMED_STARS.len(), 332);
        assert_eq!(COUNT, 1935);
        let stars: Vec<NamedStar> = all().collect();
        assert_eq!(stars.len(), COUNT);
        assert!(nth(COUNT).is_none());
        for (i, s) in stars.iter().enumerate() {
            let id = format!("{i} {} {}", s.name, s.bayer);
            assert_eq!(nth(i).as_ref(), Some(s));
            assert!((0.0..360.0).contains(&s.star.ra_deg), "{id}");
            assert!(s.star.dec_deg.abs() <= 90.0, "{id}");
            assert!((-2.0..9.0).contains(&s.magnitude), "{id}");
            assert!(s.star.parallax_mas >= 0.0, "{id}");
            assert_eq!(s.name.is_empty(), i >= NAMED_STARS.len(), "{id}");
            assert!(!s.name.is_empty() || !s.bayer.is_empty(), "{id}");
            for q in [s.name, s.bayer] {
                assert!(q.is_empty() || find(q).as_ref() == Some(s), "{id}");
            }
            for other in &stars[i + 1..] {
                assert!(s.name.is_empty() || s.name != other.name, "{id}");
                assert!(s.bayer.is_empty() || s.bayer != other.bayer, "{id}");
                assert!(s.hip == 0 || s.hip != other.hip, "{id}");
                assert!(s.hd == 0 || s.hd != other.hd, "{id}");
                assert!(s.star != other.star, "{id} and {}", other.bayer);
            }
        }
    }

    #[test]
    fn stars_without_a_name_have_the_printed_values() {
        // FK5 12 as printed: zeta Tuc, 0h20m04.251s −64°52′29.25″, proper
        // motion +26.778 s and +116.39″ a century, V 4.23, 0.134″, +8.7 km/s.
        let s = named("zeta Tuc").unwrap();
        assert_eq!((s.name, s.hip, s.hd), ("", 0, 1581));
        assert_eq!(s.catalogue, Catalogue::Fk5);
        let ra = 15.0 * (20.0 / 60.0 + 4.251 / 3600.0);
        let dec = -(64.0 + 52.0 / 60.0 + 29.25 / 3600.0_f64);
        assert!((s.star.ra_deg - ra).abs() < 1e-9, "{}", s.star.ra_deg);
        assert!((s.star.dec_deg - dec).abs() < 1e-9, "{}", s.star.dec_deg);
        let pm_ra = 267.78 * 15.0 * dec.to_radians().cos();
        assert!((s.star.pm_ra_mas_yr - pm_ra).abs() < 1e-6);
        assert!((s.star.pm_dec_mas_yr - 1163.9).abs() < 1e-9);
        assert!((s.magnitude - 4.23).abs() < 1e-12);
        assert!((s.star.parallax_mas - 134.0).abs() < 1e-9);
        assert!((s.star.radial_velocity_km_s - 8.7).abs() < 1e-9);
    }

    #[test]
    fn boss_stars_fall_next_to_their_fk5_neighbours() {
        // Alcor is 709″ from Mizar (both catalogues: Boss prints 13h19m54.032s
        // +55°26′51.03″ and 13h21m13.257s +55°30′32.33″ for 1900).
        let (mizar, alcor) = (named("Mizar").unwrap(), named("Alcor").unwrap());
        assert_eq!(mizar.catalogue, Catalogue::Fk5);
        assert_eq!(alcor.catalogue, Catalogue::Boss1910);
        let sep = |a: &NamedStar, b: &NamedStar| {
            let ra = (a.star.ra_deg - b.star.ra_deg) * a.star.dec_deg.to_radians().cos();
            ra.hypot(a.star.dec_deg - b.star.dec_deg) * 3600.0
        };
        assert!((sep(&mizar, &alcor) - 709.0).abs() < 2.0);
        assert_eq!(
            NAMED_STARS
                .iter()
                .filter(|s| s.catalogue == Catalogue::Boss1910)
                .count(),
            64
        );
    }

    #[test]
    fn motion_through_space() {
        // At the catalogue epoch the direction is the catalogue's: FK5 498,
        // 13h 25m 11.587s.
        let et = 0.0;
        let (p, real) = named("Spica").unwrap().star.barycentric_position(et);
        assert!(real);
        let ra = p[1].atan2(p[0]).to_degrees().rem_euclid(360.0);
        let printed = 15.0 * (13.0 + 25.0 / 60.0 + 11.587 / 3600.0);
        assert!((ra - printed).abs() < 1e-7, "{ra}");
        // Barnard-like check with Arcturus: 100 years of proper motion move
        // it by ≈ √(1093² + 2000²) mas × 100 ≈ 228″.
        let arct = named("Arcturus").unwrap().star;
        let (a, _) = arct.barycentric_position(et);
        let (b, _) = arct.barycentric_position(et + 100.0 * JULIAN_YEAR_S);
        let ang = {
            let c = [
                a[1] * b[2] - a[2] * b[1],
                a[2] * b[0] - a[0] * b[2],
                a[0] * b[1] - a[1] * b[0],
            ];
            ((c[0] * c[0] + c[1] * c[1] + c[2] * c[2]).sqrt())
                .atan2(a[0] * b[0] + a[1] * b[1] + a[2] * b[2])
        };
        let arcsec = ang.to_degrees() * 3600.0;
        assert!((arcsec - 227.9).abs() < 0.5, "{arcsec}");
    }
}
