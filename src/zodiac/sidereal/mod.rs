//! Ayanamshas: the offset between the tropical zodiac (measured from the
//! equinox) and a sidereal zodiac (fixed to the stars), and sidereal
//! longitudes.
//!
//! # Model
//!
//! An ayanamsha is defined by one published value: the tropical longitude
//! `A₀` of the sidereal zodiac's 0° point at an epoch `t₀`, measured on the
//! mean ecliptic from the mean equinox of date. The 0° point is taken as a
//! fixed direction in space (it does not share the motion of any star). At
//! another time `t` the **mean ayanamsha** is the longitude of that same
//! direction on the mean ecliptic and equinox of `t`, computed with the
//! IAU 2006 precession matrices of [`crate::frames`]. This carries the value
//! with the full precession model, not a linear rate, and includes the slow
//! motion of the ecliptic itself.
//!
//! The **true ayanamsha** adds the nutation in longitude Δψ (IAU 2000A_R06),
//! because apparent tropical longitudes are measured from the true equinox.
//! Sidereal longitude = longitude on the true ecliptic of date − true
//! ayanamsha.
//!
//! # Sources
//!
//! * Lahiri: *Report of the Calendar Reform Committee*, Government of India,
//!   CSIR, New Delhi (1955), Part A, "Final Recommendations", item 7:
//!   "The value of this ayanamsa would amount to 23° 15′ 0″ on 21st March,
//!   1956", increasing "with the usual annual rate, the mean value of which
//!   is about 50″.27". The report gives no hour and does not say mean or
//!   true. India's Positional Astronomy Centre, which computes the official
//!   calendar, takes it as the **true** longitude at 0h UT (A. K. Bhatnagar,
//!   "Effect of the New Equinox Definition on the Zero-Point of Longitude of
//!   the Indian Calendar", IAU Symposium 141 (1990), p. 186), and so does this
//!   crate. (An hour later or earlier changes the result by 0.006″.)
//! * Fagan–Bradley: the "synetic vernal point" (SVP) at mean sidereal
//!   longitude 335° 57′ 28.64″ (Pisces 5° 57′ 28.64″) for the epoch B1950.0,
//!   i.e. an ayanamsha of 24° 02′ 31.36″; C. Fagan and D. Bradley,
//!   *American Astrology* (1950s), as restated in C. Fagan & R. C. Firebrace,
//!   *A Primer of Sidereal Astrology* (1971). Carried with IAU 2006 precession
//!   like Lahiri.
//! * Sri Yukteshwar: "The astronomical reference books show the Vernal
//!   Equinox now to be 20°54′36″ distant from the first point of Aries",
//!   Swami Sri Yukteswar Giri, *The Holy Science* (1894), Introduction; the
//!   introduction is dated 26th Falgun, A.D. 1894, taken here as 1894 March
//!   9, 0h TT (a day changes the value by 0.14″). Carried with IAU 2006
//!   precession.
//! * B. V. Raman: "Subtract 397 from the year of birth (A.D.). Multiply the
//!   remainder by 50⅓″", B. V. Raman, *Hindu Predictive Astrology* (1938),
//!   and *A Manual of Hindu Astrology* (1935). This is a **linear formula**,
//!   not a fixed point carried by precession; it is evaluated with the
//!   fractional Julian year `Y = 2000 + (JD_TT − 2451545) / 365.25`
//!   (Raman's own example: 1918 → 21° 15′ 57″).
//! * Krishnamurti (new KP): `A = B + (T·P + T²·a) / 3600″` with
//!   `B = 22° 22′ 30″` on 1900 April 15, `P = 50.2388475″` per year,
//!   `a = 0.000111″` per year², `T` in Julian years from that date;
//!   K. Balachandran, "A Review of KP Ayanamsas" (published formula for
//!   K. S. Krishnamurti's ayanamsha). Several KP variants circulate, which
//!   differ by up to a few arcminutes; use [`Ayanamsha::Custom`] for another.
//! * Star-anchored ayanamshas put a star at a fixed sidereal longitude. The
//!   star's **mean place of date** is used (catalogue position moved by its
//!   proper motion, then precessed to the mean ecliptic and equinox of
//!   date; no annual aberration, which would make the ayanamsha swing by
//!   ±20″ over the year): mean ayanamsha = star's mean tropical longitude −
//!   the fixed longitude; true = mean + Δψ. Star data: FK5
//!   (Fricke et al. 1988, 1991). The anchors:
//!   - True Chitra: Spica at 180° (the Chitrapaksha principle of the
//!     *Report of the Calendar Reform Committee*, 1955).
//!   - True Revati: ζ Psc at 359° 50′, the polar longitude of Revatī's
//!     junction star in the *Sūrya Siddhānta* ch. VIII (E. Burgess,
//!     translation, *JAOS* 6, 1860).
//!   - True Pushya: δ Cnc at 106°, P. V. R. Narasimha Rao, "Pushya-paksha
//!     ayanamsa" (2010s).
//!   - True Mula: λ Sco at 240° (the start of Mula nakshatra), K. Chandra
//!     Hari, "Mula ayanamsa" (2000s).
//!   - Aldebaran at 15° Taurus: C. Fagan, *Zodiacs Old and New* (1951),
//!     the Babylonian sidereal zodiac with Aldebaran and Antares at 15° of
//!     Taurus and Scorpio.
//!   - Galactic Centre at 0° Sagittarius: Sgr A* (Reid & Brunthaler,
//!     *ApJ* 616, 872, 2004) at 240°.
//!   - Galactic Centre at mid-Mula (246° 40′), in equatorial coordinates:
//!     E. Wilhelm's instructions as quoted by H. Malaska, "Tertiary
//!     Progressions and Trigger Transits in Vedic Astrology" (2014). He
//!     also measures the planets equatorially; this gives the origin only.
//!   - Galactic Centre at 0° Capricorn (270°): D. Cochrane, as commonly
//!     cited; his primary text was not available to check.
//! * Babylonian: P. J. Huber, "Ueber den Nullpunkt der babylonischen
//!   Ekliptik", *Centaurus* 5 (1958) 192 (λ_Bab − λ_trop = 3.08° − 1.3828° Y,
//!   Y in centuries of astronomical years); J. P. Britton, "Studies in
//!   Babylonian lunar theory III", *Arch. Hist. Exact Sci.* 64 (2010) 617
//!   (constant 3.20° ± 0.1°). Both lines describe antiquity; the zodiac is
//!   fixed by their value in −100 and carried with precession.
//! * Sūrya Siddhānta libration: *Sūrya Siddhānta* III.9–12 and I.34, tr.
//!   E. Burgess, *JAOS* 6 (1860): 600 revolutions of the librating circle
//!   per Mahāyuga, the bhuja of the result × 3/10 (amplitude 27°).
//! * Galactic equator node: IAU 1958 galactic coordinates (A. Blaauw et al.,
//!   *MNRAS* 121, 123 (1960)), pole in ICRS from *The Hipparcos and Tycho
//!   Catalogues*, ESA SP-1200 (1997) vol. 1 §1.5.3. Who first used it as an
//!   ayanamsha is not known to us; it is offered as a geometric definition.
//! * Polar longitude (Indian *dhruvaka*): the longitude of the ecliptic
//!   point that has the star's right ascension (mean equator and ecliptic
//!   of date), the coordinate of the junction stars in the *Sūrya
//!   Siddhānta* ch. VIII; see Burgess (1860) notes to ch. VIII.
//! * J2000, J1900, B1950: ayanamsha zero at that epoch (the equinox of the
//!   epoch carried with precession), for longitudes "of a fixed epoch".
//! * Precession: IAU 2006 (IERS Conventions 2010, §5.6.4), via
//!   [`crate::frames::frame_matrix`].

mod junction_stars;
mod projections;
#[cfg(test)]
mod tests;

pub use junction_stars::{JunctionStar, SURYA_SIDDHANTA_JUNCTION_STARS, polar_to_ecliptic};
pub use projections::{
    INVARIABLE_PLANE_INCLINATION_DEG, INVARIABLE_PLANE_NODE_DEG, invariable_plane_matrix,
    sidereal_position, sidereal_position_fixed_ecliptic, sidereal_position_invariable_plane,
};

use crate::error::plain_name;
use crate::frames::Frame;
use crate::{Error, Result, Time, TimeScale, frames, precnut};

/// A sidereal zodiac definition.
#[derive(Debug, Clone, Copy, PartialEq)]
#[non_exhaustive]
pub enum Ayanamsha {
    /// Lahiri (Chitrapaksha), as adopted by the Indian Calendar Reform
    /// Committee (1955) and used for India's official calendar: 23° 15′ 0″
    /// (true, with nutation) on 1956 March 21, 0h.
    Lahiri,
    /// Fagan–Bradley (Western sidereal): 24° 02′ 31.36″ at B1950.0 (mean).
    FaganBradley,
    /// Sri Yukteshwar: 20° 54′ 36″ in A.D. 1894 (*The Holy Science*).
    Yukteshwar,
    /// B. V. Raman: `(year − 397) × 50⅓″`, a linear formula.
    Raman,
    /// Krishnamurti Paddhati (new KP, Balachandran's formula):
    /// 22° 22′ 30″ on 1900 April 15 plus 50.2388475″/yr and 0.000111″/yr².
    Krishnamurti,
    /// True Chitra (Chitrapaksha): Spica (α Vir) at sidereal 180°.
    TrueChitra,
    /// True Revati: ζ Piscium at 359° 50′ (*Sūrya Siddhānta* VIII).
    TrueRevati,
    /// True Pushya: δ Cancri at 106° (P. V. R. Narasimha Rao).
    TruePushya,
    /// True Mula: λ Scorpii (Shaula) at 240°, the start of Mula
    /// (K. Chandra Hari).
    TrueMula,
    /// Aldebaran at 15° Taurus (45°) (C. Fagan, *Zodiacs Old and New*).
    Aldebaran15Tau,
    /// The Galactic Centre (Sgr A*) at 0° Sagittarius (240°).
    GalacticCenter0Sag,
    /// The Galactic Centre at the middle of Mula nakshatra, 246° 40′
    /// (Ernst Wilhelm), measured from the celestial pole ("Dhruva"): the
    /// ecliptic point with the Galactic Centre's right ascension.
    GalacticCenterMidMula,
    /// The Galactic Centre at 0° Capricorn, 270° (David Cochrane).
    GalacticCenter0Cap,
    /// The galactic equator's node on the ecliptic (the one in
    /// Sagittarius) at 0° Sagittarius, 240°: pure geometry with the IAU
    /// galactic pole.
    GalacticEquator0Sag,
    /// Babylonian zodiac after P. J. Huber (1958): −4° 27.8′ in the year
    /// −100, carried with precession.
    BabylonianHuber,
    /// Babylonian zodiac after J. P. Britton (2010): −4° 35.0′ in the year
    /// −100, carried with precession.
    BabylonianBritton,
    /// Babylonian zodiac after F. X. Kugler, *Sternkunde und Sterndienst in
    /// Babel* I (1907) p. 173: in the year −120 the vernal point lay 4° 36′
    /// east of the Babylonian 0° Aries (ayanamsha −4° 36′), carried with
    /// precession.
    BabylonianKugler,
    /// Lahiri exactly as computed by India's Positional Astronomy Centre
    /// for the *Indian Astronomical Ephemeris* (2021 and later editions,
    /// "Indian Calendar" notes): mean ayanamsha
    /// `23°51′25.53″ + 5028.796195″T + 1.1054348″T² + 0.00007964″T³
    /// − 0.00023857″T⁴ − 0.0000000383″T⁵` (T in Julian centuries TT from
    /// J2000), true = mean + nutation. The same definition as
    /// [`Ayanamsha::Lahiri`], within 1″, with their precession formula.
    LahiriIae,
    /// R. DeLuce, *Constellational Astrology According to the Hindu
    /// System* (1963), "The Ayanamsha": zero at the beginning of the
    /// Christian era, 26° 24′ 47″ in 1900, changing by 50¼″ a year.
    DeLuce,
    /// The *Sūrya Siddhānta*'s own position of Chitra (Spica): polar
    /// longitude 180° (VIII.2–9, Burgess 1860).
    SuryaSiddhantaChitra,
    /// The *Sūrya Siddhānta*'s own position of Revati (ζ Piscium): polar
    /// longitude 359° 50′ (VIII.2–9, Burgess 1860).
    SuryaSiddhantaRevati,
    /// K. Chandra Hari, "True rationale of Sūrya Siddhānta", *IJHS* 32
    /// (1997) 183: zero ayanamsha at the mean equinox of AD 238 March 23
    /// (Kali 3339), carried with precession.
    ChandraHari,
    /// S. Sheoran, *The Science of Time and Timeline of World History*
    /// (2017) ch. 5, Table 1.16: δ Cancri (Asellus Australis) fixed at
    /// 103° 29′ 32.9375″ of the 27-nakshatra zodiac (Aśvinī = 0°). His
    /// twelve signs start 3° 20′ later (0° Aries = 3° 20′ into Aśvinī):
    /// subtract 3° 20′ more for sign positions in his system.
    TrueSheoran,
    /// The sidereal zero point that R. Mercier traces to Hipparchus' star
    /// positions ("On the originality of Indian mathematical astronomy",
    /// §8.g): the great circle through α Ari, β Ari, ζ Psc and opposite
    /// Spica meets the ecliptic 9° 23′ ± 5′ from Hipparchus' equinox.
    /// Ayanamsha −9° 23′ in −127, carried with precession.
    Hipparchus,
    /// Āryabhaṭa: zero at noon of 499 March 21 at Laṅkā/Ujjain, when the
    /// sidereal and tropical Sun were meant to coincide (Āryabhaṭīya,
    /// Kālakriyā 10, tr. W. E. Clark 1930; Mercier, op. cit.).
    Aryabhata,
    /// Kugler (1907) p. 121, from the third-kind Jupiter tables: ayanamsha
    /// −5° 9′ in the year −100.
    BabylonianKugler2,
    /// Kugler (1907) pp. 172–173, from the lunar tables: the equinox at
    /// 4° 20.5′ of the Babylonian ecliptic in −102 (ayanamsha −4° 20.5′).
    BabylonianKugler3,
    /// Djwhal Khul as given by P. Lindsay, "Aquarius 2,117 AD" (2006,
    /// rev. 2020): the equinox precesses into the first degree of
    /// Aquarius in 2117, i.e. ayanamsha 30° at 2117.0, carried with
    /// precession.
    DjwhalKhul,
    /// The *Sūrya Siddhānta*'s librating ayanamsha (III.9–12): ±27° over a
    /// 7200-year cycle from the start of the Kali Yuga.
    SuryaSiddhantaLibration,
    /// R. Gil Brand, "Der siderische Zodiak" (Deutscher Astrologen-Verband,
    /// 2020): the Galactic Centre at the golden section of the arc from
    /// 0° Scorpio to 0° Aquarius, "immer auf 4°22'37'' Schütze"
    /// (244° 22′ 37″).
    GalacticCenterGilBrand,
    /// N. A. Fiorenza, "Sidereal Astrology & Earth's Precessional Cross"
    /// (lunarplanner.com, 2001–2009): the galactic equator's node in
    /// Sagittarius at 5° Sagittarius (245°); 25° 00′ 00″ in 2000, by his
    /// rounding.
    GalacticEquatorFiorenza,
    /// N. C. Lahiri's own earlier ayanamsha, *Panchanga Darpan* (1940;
    /// 2nd ed. 1967, Introduction): Spica's mean place at 180°, mean value
    /// `22°26′45.50″ + 50.25748″T + 0.00011115″T²` (T in Julian years from
    /// 1900 January 1, Greenwich noon). His footnote: add 52.2″ for the
    /// Government of India value of 1956.
    Lahiri1940,
    /// Lahiri's ayanamsha as his *Indian Ephemeris* states its origin
    /// (2019 ed., Introduction): zero at the vernal equinox of AD 285
    /// (March 22), when Spica's tropical and sidereal longitudes were
    /// both 180°, carried with precession.
    LahiriVp285,
    /// K. Senthilathiban, *Study of KP Ayanamsa with Modern Precession
    /// Theories* (2019), eqn. 18: zero at the equinox of AD 291 March 21,
    /// 04:09 UT, with IAU 2006 precession: mean
    /// `85606.70378147″ + 5028.796195″T + 1.1054348″T²` (T in Julian
    /// centuries from J2000).
    KrishnamurtiSenthilathiban,
    /// Āryabhaṭa, with the mean Sun: his mean Sun stands at sidereal 0° at
    /// noon of 499 March 21 (as for [`Ayanamsha::Aryabhata`]), and the real
    /// mean Sun of that moment marks the zero point, not the equinox.
    AryabhataMeanSun,
    /// The *Sūrya Siddhānta*, with the mean Sun: 3600 of its years of
    /// 365.258 756 days after the Kali epoch (midnight at Ujjain, −3101
    /// February 17/18) its mean Sun stands at sidereal 0°; the real mean
    /// Sun of that moment marks the zero point.
    SuryaSiddhantaMeanSun,
    /// The galactic equator's node in Sagittarius at the middle of Mula,
    /// 246° 40′: pure geometry with the IAU galactic pole.
    GalacticEquatorMidMula,
    /// The node of the galactic equator as measured today, at 0°
    /// Sagittarius: the pole of M. T. Karim & E. E. Mamajek, *MNRAS* 465
    /// (2017) 472, exactly 90° from Sagittarius A*.
    GalacticEquatorModern0Sag,
    /// Zero at the equinox of AD 522 (Śaka 444 elapsed), the zero year of
    /// Gaṇeśa's *Grahalāghava* (1520) and of the tradition that counts 23
    /// years on from Āryabhaṭa's 499; carried with precession.
    Aryabhata522,
    /// Zero at J2000.0: longitudes on the mean ecliptic and equinox of
    /// J2000 carried with precession (sidereal "J2000" coordinates).
    J2000,
    /// Zero at J1900.0 (JD 2415020.0).
    J1900,
    /// Zero at B1950.0.
    B1950,
    /// Any star placed at a chosen sidereal longitude (mean place of date
    /// with proper motion; see the module notes).
    Star {
        /// The star's catalogue astrometry.
        star: crate::stars::Star,
        /// Its sidereal longitude, degrees.
        longitude_deg: f64,
    },
    /// Any star placed at a chosen **polar** longitude (Indian *dhruvaka*:
    /// the longitude of the ecliptic point on the star's hour circle, as
    /// the *Sūrya Siddhānta* tabulates its junction stars).
    PolarStar {
        /// The star's catalogue astrometry.
        star: crate::stars::Star,
        /// Its sidereal polar longitude, degrees.
        polar_longitude_deg: f64,
    },
    /// A linear formula `(year − zero_year) × rate`, like Raman's
    /// (`zero_year = 397`, `rate = 50⅓″`); `year` is the fractional Julian
    /// year of TT.
    Linear {
        /// Year in which the ayanamsha is zero.
        zero_year: f64,
        /// Annual increase, arcseconds per year.
        arcsec_per_year: f64,
    },
    /// Any ayanamsha given by its mean value at an epoch.
    Custom {
        /// Epoch, Julian date in TT.
        epoch_jd_tt: f64,
        /// Mean ayanamsha at the epoch, degrees.
        value_deg: f64,
    },
}

/// Julian date (TT) of 1956 March 21, 0h.
const LAHIRI_EPOCH_JD_TT: f64 = 2_435_553.5;

/// Mean ayanamsha then: the true one, 23° 15′ 0″, less the nutation in
/// longitude at that moment, +16.778″ (IAU 2000A_R06).
const LAHIRI_VALUE_DEG: f64 = 23.25 - 16.778 / 3600.0;

/// B1950.0 as a Julian date (TT): JD 2433282.4235.
const B1950_JD_TT: f64 = 2_433_282.423_459_05;

/// 24° 02′ 31.36″.
const FAGAN_BRADLEY_VALUE_DEG: f64 = 24.0 + 2.0 / 60.0 + 31.36 / 3600.0;

/// 1894 March 9, 0h TT.
const YUKTESHWAR_EPOCH_JD_TT: f64 = 2_412_896.5;

/// 20° 54′ 36″.
const YUKTESHWAR_VALUE_DEG: f64 = 20.0 + 54.0 / 60.0 + 36.0 / 3600.0;

/// 1900 April 15, 0h TT.
const KP_EPOCH_JD_TT: f64 = 2_415_124.5;

/// Ujjain's longitude, 75.77° E, as a fraction of a day.
const UJJAIN_DAYS: f64 = 75.77 / 360.0;

/// For an instant about AD 499, `jd_ut`: its Julian date in TT and the mean
/// tropical longitude of the Sun in degrees (J. Meeus, *Astronomical
/// Algorithms*, 2nd ed., eq. 25.2). ΔT in 500 is 5710 s (Espenak & Meeus
/// 2006).
fn mean_sun_at(jd_ut: f64) -> (f64, f64) {
    let jd_tt = jd_ut + 5710.0 / 86_400.0;
    let t = (jd_tt - crate::time::J2000) / 36_525.0;
    let longitude = 280.466_46 + t * (36_000.769_83 + t * 0.000_303_2);
    (jd_tt, wrap180(longitude))
}

/// An ayanamsha value at a time.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct AyanamshaValue {
    /// Mean ayanamsha (from the mean equinox of date), degrees.
    pub mean_deg: f64,
    /// True ayanamsha = mean + nutation in longitude, degrees. Subtract it
    /// from longitudes on the true ecliptic and equinox of date.
    pub true_deg: f64,
}

impl Ayanamsha {
    fn definition(&self) -> Result<(f64, f64)> {
        match *self {
            Ayanamsha::Lahiri => Ok((LAHIRI_EPOCH_JD_TT, LAHIRI_VALUE_DEG)),
            Ayanamsha::FaganBradley => Ok((B1950_JD_TT, FAGAN_BRADLEY_VALUE_DEG)),
            Ayanamsha::Yukteshwar => Ok((YUKTESHWAR_EPOCH_JD_TT, YUKTESHWAR_VALUE_DEG)),
            // Julian calendar −120 January 1.0 (astronomical year −120).
            Ayanamsha::BabylonianKugler => Ok((1_677_227.5, -(4.0 + 36.0 / 60.0))),
            // Julian −100 and −102 January 1.0.
            Ayanamsha::BabylonianKugler2 => Ok((1_684_532.5, -(5.0 + 9.0 / 60.0))),
            Ayanamsha::BabylonianKugler3 => Ok((1_683_802.5, -(4.0 + 20.5 / 60.0))),
            // Julian 238 March 23.0.
            Ayanamsha::ChandraHari => Ok((1_808_068.5, 0.0)),
            // λ_Bab − λ_trop = 3.08° (Britton 3.20°) − 1.3828° × centuries:
            // a straight line that holds in antiquity, taken at −100.
            Ayanamsha::BabylonianHuber => Ok((1_684_532.5, -(1.3828 + 3.08))),
            Ayanamsha::BabylonianBritton => Ok((1_684_532.5, -(1.3828 + 3.20))),
            // Julian −127 March 24.0.
            Ayanamsha::Hipparchus => Ok((1_674_753.5, -(9.0 + 23.0 / 60.0))),
            // Julian 499 March 21, noon on the meridian of Ujjain (75.77° E).
            Ayanamsha::Aryabhata => Ok((1_903_396.5 + 0.5 - UJJAIN_DAYS, 0.0)),
            // Julian 522 March 20.0.
            Ayanamsha::Aryabhata522 => Ok((1_911_796.5, 0.0)),
            Ayanamsha::AryabhataMeanSun => Ok(mean_sun_at(1_903_396.5 + 0.5 - UJJAIN_DAYS)),
            Ayanamsha::SuryaSiddhantaMeanSun => {
                Ok(mean_sun_at(588_465.5 - UJJAIN_DAYS + 3600.0 * 365.258_756))
            }
            // Gregorian 2117 January 1.0.
            Ayanamsha::DjwhalKhul => Ok((2_494_278.5, 30.0)),
            // Julian 285 March 22.0.
            Ayanamsha::LahiriVp285 => Ok((1_825_234.5, 0.0)),
            Ayanamsha::J2000 => Ok((crate::time::J2000, 0.0)),
            Ayanamsha::J1900 => Ok((2_415_020.0, 0.0)),
            Ayanamsha::B1950 => Ok((B1950_JD_TT, 0.0)),
            Ayanamsha::Custom {
                epoch_jd_tt,
                value_deg,
            } => {
                if !epoch_jd_tt.is_finite() || !value_deg.is_finite() {
                    return Err(Error::NotFinite);
                }
                Ok((epoch_jd_tt, value_deg))
            }
            _ => Err(Error::OutOfRange("ayanamsha has no epoch value")),
        }
    }

    /// The mean and true ayanamsha at `t`.
    pub fn value(&self, t: Time) -> Result<AyanamshaValue> {
        let tc = t.tt_centuries();
        if let Some((star, polar_longitude_deg)) = self.polar_anchor() {
            let mean = star_mean_polar_ayanamsha(&star, polar_longitude_deg, t)?;
            let (dpsi, _) = precnut::nutation(tc);
            return Ok(AyanamshaValue {
                mean_deg: mean,
                true_deg: mean + dpsi.to_degrees(),
            });
        }
        if let Some(node_lon) = self.galactic_node_longitude() {
            let pole = match self {
                Ayanamsha::GalacticEquatorModern0Sag => GALACTIC_POLE_2017,
                _ => GALACTIC_POLE_IAU,
            };
            let mean = galactic_node_ayanamsha(t, pole, node_lon);
            let (dpsi, _) = precnut::nutation(tc);
            return Ok(AyanamshaValue {
                mean_deg: mean,
                true_deg: mean + dpsi.to_degrees(),
            });
        }
        if let Some((star, lon)) = self.anchor_star() {
            let mean = star_mean_ayanamsha(&star, lon, t)?;
            let (dpsi, _) = precnut::nutation(tc);
            return Ok(AyanamshaValue {
                mean_deg: mean,
                true_deg: mean + dpsi.to_degrees(),
            });
        }
        if let Some(mean) = self.formula(t) {
            let (dpsi, _) = precnut::nutation(tc);
            return Ok(AyanamshaValue {
                mean_deg: mean,
                true_deg: mean + dpsi.to_degrees(),
            });
        }
        let (epoch, a0) = self.definition()?;
        let t0 = Time::from_jd(TimeScale::TT, epoch, 0.0)?.tt_centuries();
        // The sidereal 0° point: on the mean ecliptic of t₀, at tropical
        // longitude a0. Express it in the ICRF, then on the mean ecliptic of t.
        let (s, c) = a0.to_radians().sin_cos();
        let m0 = frames::frame_matrix(Frame::MeanEclipticOfDate, t0);
        let p = frames::apply_transpose(&m0, [c, s, 0.0]);
        let m1 = frames::frame_matrix(Frame::MeanEclipticOfDate, tc);
        let (lon, _, _) = frames::to_spherical(frames::apply(&m1, p));
        // Keep the value continuous through 0° and 360° (ayanamshas are
        // negative before their zero epoch).
        let mean = a0 + wrap180(lon - a0);
        let (dpsi, _) = precnut::nutation(tc);
        Ok(AyanamshaValue {
            mean_deg: mean,
            true_deg: mean + dpsi.to_degrees(),
        })
    }
}

impl Ayanamsha {
    /// Every named ayanamsha (not `Star`, `Linear` or `Custom`), for listings.
    pub const ALL: [Ayanamsha; 42] = [
        Ayanamsha::Lahiri,
        Ayanamsha::FaganBradley,
        Ayanamsha::Yukteshwar,
        Ayanamsha::Raman,
        Ayanamsha::Krishnamurti,
        Ayanamsha::TrueChitra,
        Ayanamsha::TrueRevati,
        Ayanamsha::TruePushya,
        Ayanamsha::TrueMula,
        Ayanamsha::Aldebaran15Tau,
        Ayanamsha::GalacticCenter0Sag,
        Ayanamsha::GalacticCenterMidMula,
        Ayanamsha::GalacticCenter0Cap,
        Ayanamsha::GalacticEquator0Sag,
        Ayanamsha::BabylonianHuber,
        Ayanamsha::BabylonianBritton,
        Ayanamsha::SuryaSiddhantaLibration,
        Ayanamsha::J2000,
        Ayanamsha::J1900,
        Ayanamsha::B1950,
        Ayanamsha::BabylonianKugler,
        Ayanamsha::LahiriIae,
        Ayanamsha::DeLuce,
        Ayanamsha::SuryaSiddhantaChitra,
        Ayanamsha::SuryaSiddhantaRevati,
        Ayanamsha::ChandraHari,
        Ayanamsha::TrueSheoran,
        Ayanamsha::Hipparchus,
        Ayanamsha::Aryabhata,
        Ayanamsha::BabylonianKugler2,
        Ayanamsha::BabylonianKugler3,
        Ayanamsha::DjwhalKhul,
        Ayanamsha::GalacticCenterGilBrand,
        Ayanamsha::GalacticEquatorFiorenza,
        Ayanamsha::Lahiri1940,
        Ayanamsha::LahiriVp285,
        Ayanamsha::KrishnamurtiSenthilathiban,
        Ayanamsha::AryabhataMeanSun,
        Ayanamsha::SuryaSiddhantaMeanSun,
        Ayanamsha::GalacticEquatorMidMula,
        Ayanamsha::GalacticEquatorModern0Sag,
        Ayanamsha::Aryabhata522,
    ];

    /// A number for this ayanamsha that never changes between versions, for
    /// other languages and for storage. `None` for the ones with values of
    /// their own (`Star`, `PolarStar`, `Linear`, `Custom`).
    pub fn code(&self) -> Option<i32> {
        Some(match self {
            Ayanamsha::Lahiri => 1,
            Ayanamsha::FaganBradley => 2,
            Ayanamsha::Yukteshwar => 3,
            Ayanamsha::Raman => 4,
            Ayanamsha::Krishnamurti => 5,
            Ayanamsha::TrueChitra => 6,
            Ayanamsha::TrueRevati => 7,
            Ayanamsha::TruePushya => 8,
            Ayanamsha::TrueMula => 9,
            Ayanamsha::Aldebaran15Tau => 10,
            Ayanamsha::GalacticCenter0Sag => 11,
            Ayanamsha::GalacticCenterMidMula => 12,
            Ayanamsha::GalacticCenter0Cap => 13,
            Ayanamsha::GalacticEquator0Sag => 14,
            Ayanamsha::BabylonianHuber => 15,
            Ayanamsha::BabylonianBritton => 16,
            Ayanamsha::SuryaSiddhantaLibration => 17,
            Ayanamsha::J2000 => 18,
            Ayanamsha::J1900 => 19,
            Ayanamsha::B1950 => 20,
            Ayanamsha::BabylonianKugler => 21,
            Ayanamsha::LahiriIae => 22,
            Ayanamsha::DeLuce => 23,
            Ayanamsha::SuryaSiddhantaChitra => 24,
            Ayanamsha::SuryaSiddhantaRevati => 25,
            Ayanamsha::ChandraHari => 26,
            Ayanamsha::TrueSheoran => 27,
            Ayanamsha::Hipparchus => 28,
            Ayanamsha::Aryabhata => 29,
            Ayanamsha::BabylonianKugler2 => 30,
            Ayanamsha::BabylonianKugler3 => 31,
            Ayanamsha::DjwhalKhul => 32,
            Ayanamsha::GalacticCenterGilBrand => 33,
            Ayanamsha::GalacticEquatorFiorenza => 34,
            Ayanamsha::Lahiri1940 => 35,
            Ayanamsha::LahiriVp285 => 36,
            Ayanamsha::KrishnamurtiSenthilathiban => 37,
            Ayanamsha::AryabhataMeanSun => 38,
            Ayanamsha::SuryaSiddhantaMeanSun => 39,
            Ayanamsha::GalacticEquatorMidMula => 40,
            Ayanamsha::GalacticEquatorModern0Sag => 41,
            Ayanamsha::Aryabhata522 => 42,
            Ayanamsha::Star { .. }
            | Ayanamsha::PolarStar { .. }
            | Ayanamsha::Linear { .. }
            | Ayanamsha::Custom { .. } => return None,
        })
    }

    /// The ayanamsha with this [`Ayanamsha::code`].
    pub fn from_code(code: i32) -> Option<Ayanamsha> {
        Ayanamsha::ALL.into_iter().find(|a| a.code() == Some(code))
    }

    /// A short English name.
    pub fn name(&self) -> &'static str {
        match self {
            Ayanamsha::Lahiri => "Lahiri",
            Ayanamsha::FaganBradley => "Fagan-Bradley",
            Ayanamsha::Yukteshwar => "Sri Yukteshwar",
            Ayanamsha::Raman => "B. V. Raman",
            Ayanamsha::Krishnamurti => "Krishnamurti (KP)",
            Ayanamsha::TrueChitra => "True Chitra",
            Ayanamsha::TrueRevati => "True Revati",
            Ayanamsha::TruePushya => "True Pushya",
            Ayanamsha::TrueMula => "True Mula",
            Ayanamsha::Aldebaran15Tau => "Aldebaran 15 Taurus",
            Ayanamsha::GalacticCenter0Sag => "Galactic Centre 0 Sagittarius",
            Ayanamsha::GalacticCenterMidMula => "Galactic Centre mid-Mula (Wilhelm)",
            Ayanamsha::GalacticCenter0Cap => "Galactic Centre 0 Capricorn (Cochrane)",
            Ayanamsha::GalacticEquator0Sag => "Galactic equator node 0 Sagittarius",
            Ayanamsha::BabylonianHuber => "Babylonian (Huber)",
            Ayanamsha::BabylonianBritton => "Babylonian (Britton)",
            Ayanamsha::BabylonianKugler => "Babylonian (Kugler)",
            Ayanamsha::LahiriIae => "Lahiri (Indian Astronomical Ephemeris)",
            Ayanamsha::DeLuce => "DeLuce",
            Ayanamsha::SuryaSiddhantaChitra => "Surya Siddhanta (Chitra)",
            Ayanamsha::SuryaSiddhantaRevati => "Surya Siddhanta (Revati)",
            Ayanamsha::ChandraHari => "Chandra Hari (AD 238)",
            Ayanamsha::TrueSheoran => "True Sheoran",
            Ayanamsha::Hipparchus => "Hipparchus (-127)",
            Ayanamsha::AryabhataMeanSun => "Aryabhata (499, mean Sun)",
            Ayanamsha::Aryabhata522 => "Aryabhata (522, Saka 444)",
            Ayanamsha::SuryaSiddhantaMeanSun => "Surya Siddhanta (mean Sun)",
            Ayanamsha::GalacticEquatorMidMula => "Galactic equator mid-Mula",
            Ayanamsha::GalacticEquatorModern0Sag => "Galactic equator 0 Sagittarius (2017 pole)",
            Ayanamsha::Aryabhata => "Aryabhata (499)",
            Ayanamsha::BabylonianKugler2 => "Babylonian (Kugler 2)",
            Ayanamsha::BabylonianKugler3 => "Babylonian (Kugler 3)",
            Ayanamsha::DjwhalKhul => "Djwhal Khul",
            Ayanamsha::GalacticCenterGilBrand => "Galactic Centre (Gil Brand)",
            Ayanamsha::GalacticEquatorFiorenza => "Galactic equator (Fiorenza)",
            Ayanamsha::Lahiri1940 => "Lahiri (1940, Panchanga Darpan)",
            Ayanamsha::LahiriVp285 => "Lahiri (VP285)",
            Ayanamsha::KrishnamurtiSenthilathiban => "KP (Senthilathiban)",
            Ayanamsha::SuryaSiddhantaLibration => "Surya Siddhanta (libration)",
            Ayanamsha::PolarStar { .. } => "Star (polar longitude)",
            Ayanamsha::Linear { .. } => "Linear formula",
            Ayanamsha::J2000 => "J2000",
            Ayanamsha::J1900 => "J1900",
            Ayanamsha::B1950 => "B1950",
            Ayanamsha::Star { .. } => "Star",
            Ayanamsha::Custom { .. } => "Custom",
        }
    }

    /// The star and its sidereal longitude, for star-anchored ayanamshas.
    fn polar_anchor(&self) -> Option<(crate::stars::Star, f64)> {
        let ss = |n: &str| {
            SURYA_SIDDHANTA_JUNCTION_STARS
                .iter()
                .find(|j| j.name == n)
                .map(|j| j.polar_longitude_deg)
        };
        Some(match *self {
            Ayanamsha::PolarStar {
                star,
                polar_longitude_deg,
            } => (star, polar_longitude_deg),
            Ayanamsha::SuryaSiddhantaChitra => (crate::stars::named("Spica")?.star, ss("Chitra")?),
            Ayanamsha::SuryaSiddhantaRevati => (crate::stars::named("Revati")?.star, ss("Revati")?),
            Ayanamsha::GalacticCenterMidMula => (crate::stars::SGR_A_STAR, 246.0 + 40.0 / 60.0),
            _ => return None,
        })
    }

    /// Sidereal longitude given to the galactic equator's node, for the
    /// ayanamshas defined by it.
    fn galactic_node_longitude(&self) -> Option<f64> {
        match self {
            Ayanamsha::GalacticEquator0Sag | Ayanamsha::GalacticEquatorModern0Sag => Some(240.0),
            Ayanamsha::GalacticEquatorMidMula => Some(246.0 + 40.0 / 60.0),
            Ayanamsha::GalacticEquatorFiorenza => Some(245.0),
            _ => None,
        }
    }

    fn anchor_star(&self) -> Option<(crate::stars::Star, f64)> {
        let named = |n: &str| crate::stars::named(n).map(|s| s.star);
        Some(match *self {
            Ayanamsha::TrueChitra => (named("Spica")?, 180.0),
            Ayanamsha::TrueRevati => (named("Revati")?, 359.0 + 50.0 / 60.0),
            Ayanamsha::TruePushya => (named("Pushya")?, 106.0),
            Ayanamsha::TrueMula => (named("Shaula")?, 240.0),
            Ayanamsha::Aldebaran15Tau => (named("Aldebaran")?, 45.0),
            Ayanamsha::TrueSheoran => (
                named("Asellus Australis")?,
                103.0 + 29.0 / 60.0 + 32.9375 / 3600.0,
            ),
            Ayanamsha::GalacticCenter0Sag => (crate::stars::SGR_A_STAR, 240.0),
            Ayanamsha::GalacticCenter0Cap => (crate::stars::SGR_A_STAR, 270.0),
            Ayanamsha::GalacticCenterGilBrand => (
                crate::stars::SGR_A_STAR,
                244.0 + 22.0 / 60.0 + 37.0 / 3600.0,
            ),
            Ayanamsha::Star {
                star,
                longitude_deg,
            } => (star, longitude_deg),
            _ => return None,
        })
    }

    /// Mean value of the ayanamshas defined by a formula in time (degrees),
    /// `None` for those defined by a fixed point.
    fn formula(&self, t: Time) -> Option<f64> {
        let (a, b) = t.tt_jd();
        match self {
            Ayanamsha::Raman => {
                let year = 2000.0 + ((a - crate::time::J2000) + b) / 365.25;
                Some((year - 397.0) * (50.0 + 1.0 / 3.0) / 3600.0)
            }
            Ayanamsha::Linear {
                zero_year,
                arcsec_per_year,
            } => {
                let year = 2000.0 + ((a - crate::time::J2000) + b) / 365.25;
                Some((year - zero_year) * arcsec_per_year / 3600.0)
            }
            Ayanamsha::SuryaSiddhantaLibration => {
                // Kali Yuga epoch (3102 BC Feb 18, midnight) and the
                // Sūrya Siddhānta's sidereal year (I.34: 365 d 15 gh 31 v
                // 31.4 p = 365.258 756 d). 600 librations per Mahāyuga
                // (4 320 000 years): one per 7200 years; the bhuja of the
                // libration angle times 3/10, positive in the present half.
                let years = ((a - 588_465.5) + b) / 365.258_756;
                let theta = (years / 7200.0 * 360.0).to_radians();
                Some(-0.3 * theta.sin().asin().to_degrees())
            }
            Ayanamsha::DeLuce => {
                let year = 2000.0 + ((a - crate::time::J2000) + b) / 365.25;
                let base = 26.0 + 24.0 / 60.0 + 47.0 / 3600.0;
                Some(base + (year - 1900.0) * 50.25 / 3600.0)
            }
            Ayanamsha::LahiriIae => {
                let t = ((a - crate::time::J2000) + b) / 36_525.0;
                let arcsec = 85_885.53
                    + t * (5_028.796_195
                        + t * (1.105_434_8
                            + t * (0.000_079_64 + t * (-0.000_238_57 - t * 0.000_000_038_3))));
                Some(arcsec / 3600.0)
            }
            Ayanamsha::Lahiri1940 => {
                let yrs = ((a - 2_415_021.0) + b) / 365.25;
                let arcsec =
                    22.0 * 3600.0 + 26.0 * 60.0 + 45.50 + yrs * (50.257_48 + yrs * 0.000_111_15);
                Some(arcsec / 3600.0)
            }
            Ayanamsha::KrishnamurtiSenthilathiban => {
                let t = ((a - crate::time::J2000) + b) / 36_525.0;
                Some((85_606.703_781_47 + t * (5_028.796_195 + t * 1.105_434_8)) / 3600.0)
            }
            Ayanamsha::Krishnamurti => {
                let yrs = ((a - KP_EPOCH_JD_TT) + b) / 365.25;
                let base = 22.0 + 22.0 / 60.0 + 30.0 / 3600.0;
                Some(base + (yrs * 50.238_847_5 + yrs * yrs * 0.000_111) / 3600.0)
            }
            _ => None,
        }
    }
}

/// Mean ayanamsha that puts `star` (its mean place of date: proper motion
/// and precession, no aberration or nutation) at sidereal `longitude_deg`.
fn star_mean_ayanamsha(star: &crate::stars::Star, longitude_deg: f64, t: Time) -> Result<f64> {
    if ![
        star.ra_deg,
        star.dec_deg,
        star.pm_ra_mas_yr,
        star.pm_dec_mas_yr,
        star.parallax_mas,
        star.epoch_jd,
        longitude_deg,
    ]
    .iter()
    .all(|x| x.is_finite())
    {
        return Err(Error::NotFinite);
    }
    let (p, _) = star.barycentric_position(t.tdb_seconds());
    let m = frames::frame_matrix(Frame::MeanEclipticOfDate, t.tt_centuries());
    let (lon, _, _) = frames::to_spherical(frames::apply(&m, p));
    Ok(wrap180(lon - longitude_deg))
}

/// Mean ayanamsha putting `star`'s polar longitude (the ecliptic point
/// with the star's right ascension of date) at `polar_longitude_deg`.
fn star_mean_polar_ayanamsha(
    star: &crate::stars::Star,
    polar_longitude_deg: f64,
    t: Time,
) -> Result<f64> {
    if !(polar_longitude_deg.is_finite() && star.ra_deg.is_finite() && star.dec_deg.is_finite()) {
        return Err(Error::NotFinite);
    }
    let tc = t.tt_centuries();
    let (p, _) = star.barycentric_position(t.tdb_seconds());
    let m = frames::frame_matrix(Frame::MeanEquatorOfDate, tc);
    let v = frames::apply(&m, p);
    let ra = v[1].atan2(v[0]);
    let eps = precnut::mean_obliquity(tc);
    let lon = ra.sin().atan2(ra.cos() * eps.cos()).to_degrees();
    Ok(wrap180(lon - polar_longitude_deg))
}

/// Galactic pole (ICRS right ascension and declination, degrees): the IAU
/// 1958 system transferred to J2000/ICRS, *Hipparcos Catalogue* vol. 1,
/// §1.5.3.
const GALACTIC_POLE_IAU: (f64, f64) = (192.859_48, 27.128_25);

/// Galactic pole exactly 90° from Sagittarius A* (± 0.01°, ± 0.02°), Karim
/// & Mamajek (2017), solution 2.
const GALACTIC_POLE_2017: (f64, f64) = (192.728, 26.863);

/// Mean ayanamsha putting the galactic equator's node on the mean
/// ecliptic of date (the node in Sagittarius) at `node_longitude_deg`.
fn galactic_node_ayanamsha(t: Time, pole: (f64, f64), node_longitude_deg: f64) -> f64 {
    let (a, d) = (pole.0.to_radians(), pole.1.to_radians());
    let g = [d.cos() * a.cos(), d.cos() * a.sin(), d.sin()];
    let m = frames::frame_matrix(Frame::MeanEclipticOfDate, t.tt_centuries());
    let ge = frames::apply(&m, g);
    // Node direction: ecliptic pole (0, 0, 1) × galactic pole.
    let n = [-ge[1], ge[0], 0.0];
    let mut lon = n[1].atan2(n[0]).to_degrees();
    // The node in Sagittarius (near 270°), not the one in Gemini.
    if (lon - 270.0).to_radians().cos() < 0.0 {
        lon += 180.0;
    }
    wrap180(lon - node_longitude_deg)
}

fn wrap180(x: f64) -> f64 {
    (x + 180.0).rem_euclid(360.0) - 180.0
}

/// Reads the [`Ayanamsha::name`] or the Rust name of an ayanamsha, ignoring case,
/// spaces and punctuation.
impl core::str::FromStr for Ayanamsha {
    type Err = Error;

    fn from_str(s: &str) -> Result<Ayanamsha> {
        let wanted = plain_name(s);
        // The Indian Calendar Reform Committee's ayanamsha is `Lahiri`.
        if wanted == plain_name("Lahiri ICRC") {
            return Ok(Ayanamsha::Lahiri);
        }
        Ayanamsha::ALL
            .into_iter()
            .find(|x| plain_name(x.name()) == wanted || plain_name(&format!("{x:?}")) == wanted)
            .ok_or_else(|| Error::UnknownName(s.into()))
    }
}

impl Ayanamsha {
    /// The epoch at which the ayanamsha is defined by a value (Lahiri 1956,
    /// Fagan–Bradley 1950, KP 1900, J2000 …), as a TT [`Time`]; `None` for
    /// star-anchored and formula ayanamshas, which have no defining epoch.
    pub fn epoch(&self) -> Option<Time> {
        let (jd, _) = self.definition().ok()?;
        Time::from_jd(TimeScale::TT, jd, 0.0).ok()
    }
}
