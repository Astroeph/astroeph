use super::*;
use crate::Calendar;
use crate::State;
use crate::coords::{Ecliptic, Spherical};

#[test]
fn codes_never_change() {
    assert_eq!(Ayanamsha::Lahiri.code(), Some(1));
    assert_eq!(Ayanamsha::Krishnamurti.code(), Some(5));
    assert_eq!(Ayanamsha::J2000.code(), Some(18));
    assert_eq!(Ayanamsha::KrishnamurtiSenthilathiban.code(), Some(37));
    assert_eq!(Ayanamsha::from_code(0), None);
    assert_eq!(Ayanamsha::GalacticEquatorModern0Sag.code(), Some(41));
    assert_eq!(Ayanamsha::Aryabhata522.code(), Some(42));
    assert_eq!(Ayanamsha::from_code(43), None);
    for a in Ayanamsha::ALL {
        assert_eq!(Ayanamsha::from_code(a.code().unwrap()), Some(a));
        assert_eq!(a.name().parse(), Ok(a));
        assert_eq!(format!("{a:?}").parse(), Ok(a));
    }
    assert!("Star".parse::<Ayanamsha>().is_err());
}

#[test]
fn more_primary_source_ayanamshas() {
    let at = |a: Ayanamsha, jd: f64| {
        a.value(Time::from_jd(TimeScale::TT, jd, 0.0).unwrap())
            .unwrap()
            .mean_deg
    };
    // Zero at their epochs.
    assert!(at(Ayanamsha::ChandraHari, 1_808_068.5).abs() < 1e-9);
    assert!((at(Ayanamsha::Hipparchus, 1_674_753.5) + 9.0 + 23.0 / 60.0).abs() < 1e-9);
    assert!(at(Ayanamsha::DjwhalKhul, 2_494_278.5) - 30.0 < 1e-9);
    // Kugler's three readings agree within about a degree today.
    let now = 2_461_389.5;
    let k = [
        at(Ayanamsha::BabylonianKugler, now),
        at(Ayanamsha::BabylonianKugler2, now),
        at(Ayanamsha::BabylonianKugler3, now),
    ];
    assert!(k.iter().all(|v| (v - 25.0).abs() < 1.0), "{k:?}");
    // Mercier: the Indian sidereal origin (defined by ζ Psc, α/β Ari and
    // anti-Spica; ζ Psc at 359° 43′) lies 9° 23′ ± 5′ from the
    // Hipparchian origin of −127. The Sūrya Siddhānta's Revati puts
    // ζ Psc at 359° 50′, 7′ from Mercier's value.
    let d = at(Ayanamsha::Hipparchus, now) - at(Ayanamsha::SuryaSiddhantaRevati, now);
    assert!(d.abs() < 0.25, "{d}");
    // Chandra Hari (1997, p. 186): 46° 40′ at the Kali epoch (−3101
    // Feb 18) — within his own rounding and precession model.
    let kali = at(Ayanamsha::ChandraHari, 588_465.5);
    assert!((kali + 46.0 + 40.0 / 60.0).abs() < 1.0, "{kali}");
    // Sheoran: about 1° more than Lahiri today; his calibration puts
    // the winter solstice of −4173 Jan 21 at 0° Pisces (330°) of the
    // nakshatra zodiac, i.e. an ayanamsha of −60° then (to the proper
    // motion of δ Cnc over 6000 years).
    let sh = at(Ayanamsha::TrueSheoran, now);
    assert!((sh - 25.2).abs() < 0.5, "{sh}");
    let old = at(Ayanamsha::TrueSheoran, 196_889.5);
    assert!((old + 60.0).abs() < 1.5, "{old}");
}

#[test]
fn surya_siddhanta_table_and_deluce() {
    let t = &SURYA_SIDDHANTA_JUNCTION_STARS;
    let get = |n: &str| t.iter().find(|j| j.name == n).unwrap();
    // The classical anchors: Chitra 180°, Revati 359° 50′, Abhijit
    // 266° 40′, Ashvini 8°.
    assert_eq!(get("Chitra").polar_longitude_deg, 180.0);
    assert!((get("Revati").polar_longitude_deg - (359.0 + 50.0 / 60.0)).abs() < 1e-12);
    assert!((get("Abhijit").polar_longitude_deg - (266.0 + 40.0 / 60.0)).abs() < 1e-12);
    assert_eq!(get("Ashvini").polar_longitude_deg, 8.0);
    assert!(
        t.windows(2)
            .all(|w| w[0].polar_longitude_deg < w[1].polar_longitude_deg)
    );
    // Burgess's own reduction of Chitra to true coordinates (ε = 24°):
    // 180° 48′ and 1° 50′ S.
    let Ecliptic {
        longitude_deg: l,
        latitude_deg: b,
    } = polar_to_ecliptic(180.0, -2.0, 24.0).unwrap();
    assert!((l - (180.0 + 48.0 / 60.0)).abs() < 1.0 / 60.0, "{l}");
    assert!((b + (1.0 + 50.0 / 60.0)).abs() < 1.0 / 60.0, "{b}");
    // DeLuce's own worked values: 1940 → 26° 58′ 17″, 1960 → 27° 15′ 02″.
    for (year, want) in [
        (1940.0, 26.0 + 58.0 / 60.0 + 17.0 / 3600.0),
        (1960.0, 27.0 + 15.0 / 60.0 + 2.0 / 3600.0),
    ] {
        let jd = crate::time::J2000 + (year - 2000.0) * 365.25;
        let v = Ayanamsha::DeLuce
            .value(Time::from_jd(TimeScale::TT, jd, 0.0).unwrap())
            .unwrap();
        assert!(
            (v.mean_deg - want).abs() * 3600.0 < 0.5,
            "{year}: {}",
            v.mean_deg
        );
    }
    // SS Chitra is about 0.8° from True Chitra (polar vs ecliptic).
    let t2 = Time::from_jd(TimeScale::TT, 2_461_389.5, 0.0).unwrap();
    let d = Ayanamsha::SuryaSiddhantaChitra.value(t2).unwrap().mean_deg
        - Ayanamsha::TrueChitra.value(t2).unwrap().mean_deg;
    assert!((d.abs() - 0.8).abs() < 0.15, "{d}");
}

#[test]
fn lahiri_iae_and_kugler() {
    // IAE: 23° 15′ 00″ is the TRUE ayanamsha at 1956 March 21, 0h TT
    // (to their precession model, < 1″), as for our Lahiri.
    let e = Time::from_jd(TimeScale::TT, 2_435_553.5, 0.0).unwrap();
    let iae = Ayanamsha::LahiriIae.value(e).unwrap();
    assert!(
        (iae.true_deg - 23.25).abs() * 3600.0 < 1.0,
        "{}",
        iae.true_deg
    );
    for jd in [2_435_553.5, 2_451_545.0, 2_461_389.5] {
        let t = Time::from_jd(TimeScale::TT, jd, 0.0).unwrap();
        let d = Ayanamsha::Lahiri.value(t).unwrap().mean_deg
            - Ayanamsha::LahiriIae.value(t).unwrap().mean_deg;
        assert!((d * 3600.0).abs() < 1.0, "{}", d * 3600.0);
    }
    // Kugler: −4° 36′ in −120, about +4.7° by 400 (precession ≈ 1.39°
    // per century over the 520 years).
    let k0 = Ayanamsha::BabylonianKugler
        .value(Time::from_jd(TimeScale::TT, 1_677_227.5, 0.0).unwrap())
        .unwrap();
    assert!((k0.mean_deg + 4.6).abs() < 1e-9);
    let k1 = Ayanamsha::BabylonianKugler
        .value(Time::from_jd(TimeScale::TT, 2_451_545.0, 0.0).unwrap())
        .unwrap();
    // Close to the other Babylonian reconstructions (Huber 24.58° at 2000).
    assert!((k1.mean_deg - 24.6).abs() < 1.0, "{}", k1.mean_deg);
}

#[test]
fn fixed_ecliptic_projection() {
    // A point on the J2000 ecliptic at λ = 100°, β = 0, 1 AU.
    let eps = 84_381.406f64.to_radians() / 3600.0;
    let lam = 100f64.to_radians();
    let ecl = [lam.cos(), lam.sin(), 0.0];
    let p = [
        ecl[0],
        ecl[1] * eps.cos() - ecl[2] * eps.sin(),
        ecl[1] * eps.sin() + ecl[2] * eps.cos(),
    ];
    let st = State {
        position: p.map(|x| x * crate::AU_KM),
        velocity: [0.0; 3],
    };
    let j2000 = Ayanamsha::J2000.epoch().unwrap();
    // J2000 ayanamsha on the J2000 ecliptic: the J2000 longitude itself
    // (to the 23 mas ICRF frame bias this hand-made point ignores).
    let Spherical {
        longitude_deg: lon,
        latitude_deg: lat,
        ..
    } = sidereal_position_fixed_ecliptic(&st, Ayanamsha::J2000, j2000).unwrap();
    assert!(
        (lon - 100.0).abs() < 1e-5 && lat.abs() < 1e-5,
        "{lon} {lat}"
    );
    // At its epoch, Lahiri on the fixed ecliptic = Lahiri of date.
    let e = Ayanamsha::Lahiri.epoch().unwrap();
    let a = sidereal_position_fixed_ecliptic(&st, Ayanamsha::Lahiri, e)
        .unwrap()
        .longitude_deg;
    let b = sidereal_position(&st, e, Ayanamsha::Lahiri)
        .unwrap()
        .longitude_deg;
    assert!((a - b).abs() * 3600.0 < 0.5, "{a} {b}");
    assert!(Ayanamsha::TrueChitra.epoch().is_none());
}

fn tt(y: i32, m: u32, d: u32) -> Time {
    Time::from_calendar(TimeScale::TT, y, m, d, 0, 0, 0.0, Calendar::Gregorian).unwrap()
}

#[test]
fn lahiri_reproduces_its_definition() {
    let v = Ayanamsha::Lahiri.value(tt(1956, 3, 21)).unwrap();
    // 23° 15′ 0″ is the true value, with nutation.
    assert!((v.true_deg - 23.25).abs() * 3600.0 < 1e-3, "{}", v.true_deg);
}

#[test]
fn lahiri_rate_matches_report() {
    // The report: "about 50″.27" per year. IAU 2006 general precession
    // in longitude is ≈ 50.29″/yr near 1956; the ecliptic's own motion
    // makes the rate of a fixed point differ slightly. Accept 50.2–50.35.
    let a = Ayanamsha::Lahiri.value(tt(1906, 3, 21)).unwrap().mean_deg;
    let b = Ayanamsha::Lahiri.value(tt(2006, 3, 21)).unwrap().mean_deg;
    let rate = (b - a) * 3600.0 / 100.0;
    assert!((50.2..50.35).contains(&rate), "{rate}");
}

#[test]
fn lahiri_today_and_near_zero_epoch() {
    // Around 2000 the Lahiri ayanamsha is ≈ 23.85° (23.25° + 44 yr × 50.3″).
    let v = Ayanamsha::Lahiri.value(tt(2000, 1, 1)).unwrap();
    let expect = 23.25 + 43.78 * 50.29 / 3600.0;
    assert!((v.mean_deg - expect).abs() < 0.01, "{}", v.mean_deg);
    // True − mean is the nutation in longitude: at most ~19″.
    assert!((v.true_deg - v.mean_deg).abs() < 19.0 / 3600.0);
    // Going back ~1670 years reaches zero (around AD 285).
    let z = Ayanamsha::Lahiri.value(tt(285, 1, 1)).unwrap().mean_deg;
    assert!(z.abs() < 0.5, "{z}");
    // And it goes negative before that, continuously.
    let n = Ayanamsha::Lahiri.value(tt(0, 1, 1)).unwrap().mean_deg;
    assert!((-4.5..-3.5).contains(&n), "{n}");
}

#[test]
fn named_ayanamshas_reproduce_their_definitions() {
    let b1950 = Time::from_jd(TimeScale::TT, B1950_JD_TT, 0.0).unwrap();
    let v = Ayanamsha::FaganBradley.value(b1950).unwrap().mean_deg;
    assert!((v - FAGAN_BRADLEY_VALUE_DEG).abs() < 1e-12, "{v}");
    let y = Ayanamsha::Yukteshwar
        .value(tt(1894, 3, 9))
        .unwrap()
        .mean_deg;
    assert!((y - YUKTESHWAR_VALUE_DEG).abs() < 1e-12, "{y}");
    // Raman's example: 1918 → 21° 15′ 57″ (to the second he rounds to).
    let r = Ayanamsha::Raman.value(tt(1918, 1, 1)).unwrap().mean_deg;
    let r_expect = 21.0 + 15.0 / 60.0 + 57.0 / 3600.0;
    assert!(
        (r - r_expect).abs() * 3600.0 < 1.0,
        "{}",
        (r - r_expect) * 3600.0
    );
    let k = Ayanamsha::Krishnamurti
        .value(tt(1900, 4, 15))
        .unwrap()
        .mean_deg;
    assert!((k - 22.375).abs() < 1e-12, "{k}");
    // Ordering around 2000 known from their definitions: Fagan–Bradley
    // is about 0.88° larger than Lahiri; Raman ≈ 22.41° (1603 × 50⅓″); KP a few
    // arcminutes below Lahiri; all within 1.5° of each other.
    let t = tt(2000, 1, 1);
    let l = Ayanamsha::Lahiri.value(t).unwrap().mean_deg;
    let f = Ayanamsha::FaganBradley.value(t).unwrap().mean_deg;
    assert!((f - l - 0.88).abs() < 0.02, "{}", f - l);
    let r = Ayanamsha::Raman.value(t).unwrap().mean_deg;
    assert!((r - 22.4125).abs() < 0.001, "{r}");
    let k = Ayanamsha::Krishnamurti.value(t).unwrap().mean_deg;
    assert!((l - k) > 0.0 && (l - k) < 0.2, "{}", l - k);
    let y = Ayanamsha::Yukteshwar.value(t).unwrap().mean_deg;
    assert!((y - l).abs() < 1.5, "{y}");
}

#[test]
fn star_ayanamshas_put_their_star_at_its_longitude() {
    let t = tt(2026, 12, 14);
    let tc = t.tt_centuries();
    let m = frames::frame_matrix(Frame::MeanEclipticOfDate, tc);
    for a in [
        Ayanamsha::TrueChitra,
        Ayanamsha::TrueRevati,
        Ayanamsha::TruePushya,
        Ayanamsha::TrueMula,
        Ayanamsha::Aldebaran15Tau,
        Ayanamsha::GalacticCenter0Sag,
    ] {
        let (star, lon) = a.anchor_star().unwrap();
        let v = a.value(t).unwrap();
        let (p, _) = star.barycentric_position(t.tdb_seconds());
        let (sl, _, _) = frames::to_spherical(frames::apply(&m, p));
        let sid = (sl - v.mean_deg).rem_euclid(360.0);
        assert!(wrap180(sid - lon).abs() < 1e-9, "{}", a.name());
        // All lie within 4.5° of Lahiri today (≈ 24.2°): True Revati
        // is the lowest (≈ 20.4°), the Galactic Centre the highest.
        let l = Ayanamsha::Lahiri.value(t).unwrap().mean_deg;
        assert!((v.mean_deg - l).abs() < 4.5, "{}: {}", a.name(), v.mean_deg);
    }
    // True Chitra is within two arcminutes of Lahiri (both put Spica
    // near 180°).
    let c = Ayanamsha::TrueChitra.value(t).unwrap().mean_deg;
    let l = Ayanamsha::Lahiri.value(t).unwrap().mean_deg;
    assert!((c - l).abs() * 60.0 < 2.0, "{}", (c - l) * 60.0);
}

#[test]
fn linear_and_polar_star_ayanamshas() {
    let t = tt(1918, 1, 1);
    let r = Ayanamsha::Raman.value(t).unwrap().mean_deg;
    let l = Ayanamsha::Linear {
        zero_year: 397.0,
        arcsec_per_year: 50.0 + 1.0 / 3.0,
    }
    .value(t)
    .unwrap()
    .mean_deg;
    assert!((r - l).abs() < 1e-12);
    // Spica (latitude −2.05°, λ ≈ 204°): polar and ecliptic longitude
    // differ by ≈ β·tan ε·cos λ ≈ 0.8°, so the two ayanamshas differ by
    // about that much.
    let spica = crate::stars::named("Spica").unwrap().star;
    let t = tt(2026, 12, 14);
    let p = Ayanamsha::PolarStar {
        star: spica,
        polar_longitude_deg: 180.0,
    }
    .value(t)
    .unwrap()
    .mean_deg;
    let c = Ayanamsha::TrueChitra.value(t).unwrap().mean_deg;
    assert!(((c - p) - 0.8).abs() < 0.1, "{p} {c}");
    // A star on the ecliptic (latitude 0) has polar = ecliptic
    // longitude: build one at λ = 100°, β = 0 on the J2000 ecliptic.
    let eps = 23.439_291_1f64.to_radians();
    let lam = 100f64.to_radians();
    let ra = (lam.sin() * eps.cos())
        .atan2(lam.cos())
        .to_degrees()
        .rem_euclid(360.0);
    let dec = (eps.sin() * lam.sin()).asin().to_degrees();
    let star = crate::stars::Star {
        ra_deg: ra,
        dec_deg: dec,
        epoch_jd: crate::time::J2000,
        pm_ra_mas_yr: 0.0,
        pm_dec_mas_yr: 0.0,
        parallax_mas: 0.0,
        radial_velocity_km_s: 0.0,
    };
    let j2000 = Time::from_jd(TimeScale::TT, crate::time::J2000, 0.0).unwrap();
    let a = Ayanamsha::PolarStar {
        star,
        polar_longitude_deg: 100.0,
    }
    .value(j2000)
    .unwrap()
    .mean_deg;
    assert!(a.abs() < 1e-4, "{a}");
}

#[test]
fn babylonian_surya_siddhanta_and_galactic_equator() {
    let t = tt(2000, 1, 1);
    let h = Ayanamsha::BabylonianHuber.value(t).unwrap().mean_deg;
    let b = Ayanamsha::BabylonianBritton.value(t).unwrap().mean_deg;
    // Huber: 4° 28′ in −100 (N. Kollerstrom, Culture and Cosmos 1, 1997),
    // and his line λ_Bab − λ_trop = 3.08° − 1.3828° × centuries in the
    // centuries of his texts. Britton's constant is 0.12° larger.
    for year in [-300, -200, -100, 0] {
        let v = Ayanamsha::BabylonianHuber
            .value(tt(year, 1, 1))
            .unwrap()
            .mean_deg;
        let line = 0.013_828 * f64::from(year) - 3.08;
        assert!((v - line).abs() < 0.005, "{year}: {v} {line}");
    }
    assert!((h - b - 0.12).abs() < 1e-4);
    // One fixed zodiac: within 20′ of Aldebaran at 15° Taurus, then and now.
    for year in [-100, 2000] {
        let at = |a: Ayanamsha| a.value(tt(year, 1, 1)).unwrap().mean_deg;
        let d = at(Ayanamsha::BabylonianHuber) - at(Ayanamsha::Aldebaran15Tau);
        assert!(d.abs() < 1.0 / 3.0, "{year}: {d}");
    }
    // Wilhelm: the Galactic Centre's right ascension is that of the
    // ecliptic point 246° 40′.
    let wilhelm = Ayanamsha::GalacticCenterMidMula.value(t).unwrap().mean_deg;
    let lon = (wilhelm + 246.0 + 40.0 / 60.0).to_radians();
    let cos_obliquity = (84_381.406f64 / 3600.0).to_radians().cos();
    let ra = (lon.sin() * cos_obliquity)
        .atan2(lon.cos())
        .to_degrees()
        .rem_euclid(360.0);
    assert!((ra - 266.4168).abs() < 0.002, "{ra}");
    // Sūrya Siddhānta: zero at Kali 3600 (AD 499), ≈ 22.5° in 2000,
    // never beyond ±27°.
    let ss = Ayanamsha::SuryaSiddhantaLibration;
    let v = ss.value(t).unwrap().mean_deg;
    assert!((v - 22.5).abs() < 0.1, "{v}");
    let zero = Time::from_jd(TimeScale::TT, 588_465.5 + 3600.0 * 365.258_756, 0.0).unwrap();
    assert!(ss.value(zero).unwrap().mean_deg.abs() < 1e-6);
    for y in [-3000, -1300, 0, 499, 1500, 3000] {
        let v = ss.value(tt(y, 1, 1)).unwrap().mean_deg;
        assert!(v.abs() <= 27.0 + 1e-9);
    }
    // Galactic equator: the north galactic pole is at ecliptic (J2000)
    // λ ≈ 180.02°, β ≈ +29.8°, so the node is at λ ≈ 270.02°: the
    // ayanamsha is ≈ 30.02° in 2000 and grows at the precession rate.
    let g = Ayanamsha::GalacticEquator0Sag.value(t).unwrap().mean_deg;
    assert!((g - 30.02).abs() < 0.02, "{g}");
    let g2 = Ayanamsha::GalacticEquator0Sag
        .value(tt(2100, 1, 1))
        .unwrap()
        .mean_deg;
    assert!(((g2 - g) * 36.0 - 50.3).abs() < 1.5, "{}", (g2 - g) * 36.0);
}

#[test]
fn ayanamshas_from_their_sources() {
    let at = |a: Ayanamsha, jd: f64| {
        a.value(Time::from_jd(TimeScale::TT, jd, 0.0).unwrap())
            .unwrap()
    };
    let arcsec = |d: f64| d * 3600.0;
    // Lahiri, Panchanga Darpan: 22°26′45.50″ at 1900 Jan 1 Greenwich
    // noon; plus his 52.2″ it is the official value of 1956 March 21
    // (the Indian Astronomical Ephemeris' mean value) within 1″.
    let l = at(Ayanamsha::Lahiri1940, 2_415_021.0).mean_deg;
    assert!((arcsec(l) - (22.0 * 3600.0 + 26.0 * 60.0 + 45.50)).abs() < 1e-6);
    let l56 = at(Ayanamsha::Lahiri1940, 2_435_553.5).mean_deg + 52.2 / 3600.0;
    let iae = at(Ayanamsha::LahiriIae, 2_435_553.5).mean_deg;
    assert!(arcsec(l56 - iae).abs() < 1.0, "{}", arcsec(l56 - iae));
    // Senthilathiban's worked example: 2019 April 15, 12:00 UT (TT − UT
    // = 69.2 s): mean 24°02′56.57″, true (IAU 2000A) 24°02′39.84″.
    let k = at(
        Ayanamsha::KrishnamurtiSenthilathiban,
        2_458_589.0 + 69.2 / 86_400.0,
    );
    let target = |d: f64, m: f64, s: f64| d * 3600.0 + m * 60.0 + s;
    assert!((arcsec(k.mean_deg) - target(24.0, 2.0, 56.57)).abs() < 0.01);
    assert!((arcsec(k.true_deg) - target(24.0, 2.0, 39.84)).abs() < 0.05);
    // And zero at his equinox of AD 291 (JD 1827424.6729).
    assert!(
        at(Ayanamsha::KrishnamurtiSenthilathiban, 1_827_424.672_916_67)
            .mean_deg
            .abs()
            < 1e-4
    );
    // VP285: zero at its epoch. Lahiri's 2019 ephemeris prints 24°07′21″
    // (mean, 2019 Jan 1) with older precession over the 1734 years:
    // 22″ less than this modern-precession reading of its definition.
    assert!(at(Ayanamsha::LahiriVp285, 1_825_234.5).mean_deg.abs() < 1e-9);
    let vp = at(Ayanamsha::LahiriVp285, 2_458_484.5).mean_deg;
    assert!((arcsec(vp) - target(24.0, 7.0, 21.0) - 22.0).abs() < 2.0);
    // Fiorenza: the galactic equator crosses the solstice (ayanamsha
    // exactly 25°) in "July 1998": here within 1998.
    let f98 = at(Ayanamsha::GalacticEquatorFiorenza, 2_450_814.5).mean_deg;
    let f99 = at(Ayanamsha::GalacticEquatorFiorenza, 2_451_179.5).mean_deg;
    assert!(f98 < 25.0 && f99 > 25.0, "{f98} {f99}");
    // Gil Brand: the Galactic Centre at 244°22′37″; "practically
    // identical" to Raman's ayanamsha (within 0.1° in 2020).
    let g = at(Ayanamsha::GalacticCenterGilBrand, 2_458_849.5).mean_deg;
    let r = at(Ayanamsha::Raman, 2_458_849.5).mean_deg;
    assert!((g - r).abs() < 0.1, "{g} {r}");
    let gc0 = at(Ayanamsha::GalacticCenter0Sag, 2_458_849.5).mean_deg;
    let d = arcsec(gc0 - g) - (4.0 * 3600.0 + 22.0 * 60.0 + 37.0);
    assert!(d.abs() < 1e-6, "{d}");
}

#[test]
fn epoch_ayanamshas_are_zero_at_their_epoch() {
    let j2000 = Time::from_jd(TimeScale::TT, crate::time::J2000, 0.0).unwrap();
    assert!(Ayanamsha::J2000.value(j2000).unwrap().mean_deg.abs() < 1e-12);
    let j1900 = Time::from_jd(TimeScale::TT, 2_415_020.0, 0.0).unwrap();
    assert!(Ayanamsha::J1900.value(j1900).unwrap().mean_deg.abs() < 1e-12);
    // J1900 at J2000: a century of general precession ≈ 1.397°.
    let v = Ayanamsha::J1900.value(j2000).unwrap().mean_deg;
    assert!((v - 1.397).abs() < 0.002, "{v}");
    for a in Ayanamsha::ALL {
        assert!(a.value(j2000).is_ok(), "{}", a.name());
    }
}

#[test]
fn custom_reproduces_its_epoch_and_rejects_nan() {
    let c = Ayanamsha::Custom {
        epoch_jd_tt: 2_451_545.0,
        value_deg: 24.0,
    };
    let v = c
        .value(tt(2000, 1, 1).add_seconds(43_200.0).unwrap())
        .unwrap();
    assert!((v.mean_deg - 24.0).abs() < 1e-12);
    let bad = Ayanamsha::Custom {
        epoch_jd_tt: f64::NAN,
        value_deg: 24.0,
    };
    assert!(bad.value(tt(2000, 1, 1)).is_err());
}

#[test]
fn mean_sun_and_galactic_equator_variants() {
    let at = |a: Ayanamsha, t: Time| a.value(t).unwrap().mean_deg;
    let now = tt(2000, 1, 1);
    // Mercier ("On the originality of Indian mathematical astronomy", note
    // 61): on 499 March 21 the mean Sun reached the equinox at about 6 p.m.
    // in central India, six hours (0.25°) after Āryabhaṭa's noon.
    let noon = Time::from_jd(TimeScale::UT1, 1_903_397.0 - 75.77 / 360.0, 0.0).unwrap();
    let mean_sun = at(Ayanamsha::AryabhataMeanSun, noon);
    assert!((mean_sun + 0.25).abs() < 0.03, "{mean_sun}");
    // The Sūrya Siddhānta's year ends about half an hour after that noon.
    let d = at(Ayanamsha::SuryaSiddhantaMeanSun, now) - at(Ayanamsha::AryabhataMeanSun, now);
    assert!((d - 0.021).abs() < 0.002, "{d}");
    // Mid-Mula is 6° 40′ into Sagittarius.
    let d = at(Ayanamsha::GalacticEquator0Sag, now) - at(Ayanamsha::GalacticEquatorMidMula, now);
    assert!((d - 20.0 / 3.0).abs() < 1e-9, "{d}");
    // The pole of 2017 is a right angle from Sagittarius A*, within its
    // printed digits.
    let unit = |ra: f64, dec: f64| {
        let ((sa, ca), (sd, cd)) = (ra.to_radians().sin_cos(), dec.to_radians().sin_cos());
        [cd * ca, cd * sa, sd]
    };
    let pole = unit(GALACTIC_POLE_2017.0, GALACTIC_POLE_2017.1);
    let centre = unit(
        crate::stars::SGR_A_STAR.ra_deg,
        crate::stars::SGR_A_STAR.dec_deg,
    );
    let cosine: f64 = pole.iter().zip(centre).map(|(a, b)| a * b).sum();
    assert!(cosine.asin().to_degrees().abs() < 0.002, "{cosine}");
    let d = at(Ayanamsha::GalacticEquatorModern0Sag, now) - at(Ayanamsha::GalacticEquator0Sag, now);
    assert!(d.abs() < 0.2, "{d}");
    assert_eq!("Lahiri ICRC".parse(), Ok(Ayanamsha::Lahiri));
    // 23 years of precession (about 50″ a year) after the one of 499.
    let d = at(Ayanamsha::Aryabhata, now) - at(Ayanamsha::Aryabhata522, now);
    assert!((d - 23.0 * 49.9 / 3600.0).abs() < 0.002, "{d}");
}
