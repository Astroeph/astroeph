//! Eclipses vs the NASA GSFC catalogue (F. Espenak), 2021–2030: every solar
//! and lunar eclipse is found, with the same type, greatest eclipse within
//! 3 s (the table is rounded to 1 s) and magnitude within 0.003 (rounded to
//! 0.001).

use astroeph::eclipses::{LunarEclipseKind, ShadowEnlargement, SolarEclipseKind};
use astroeph::{Engine, Place, Time};

fn utc_jd_tt(date: &str, time: &str) -> f64 {
    let months = [
        "Jan", "Feb", "Mar", "Apr", "May", "Jun", "Jul", "Aug", "Sep", "Oct", "Nov", "Dec",
    ];
    let d: Vec<&str> = date.split(' ').collect();
    let t: Vec<i64> = time.split(':').map(|x| x.parse().unwrap()).collect();
    let (y, m, day): (i64, i64, i64) = (
        d[0].parse().unwrap(),
        months.iter().position(|x| *x == d[1]).unwrap() as i64 + 1,
        d[2].parse().unwrap(),
    );
    // Gregorian date → JD (Meeus ch. 7); the table's clock is TD = TT.
    let (yy, mm) = if m <= 2 { (y - 1, m + 12) } else { (y, m) };
    let a = yy.div_euclid(100);
    let b = 2 - a + a.div_euclid(4);
    let jd0 = (365.25 * (yy + 4716) as f64).floor()
        + (30.6001 * (mm + 1) as f64).floor()
        + day as f64
        + b as f64
        - 1524.5;
    jd0 + (t[0] * 3600 + t[1] * 60 + t[2]) as f64 / 86400.0
}

fn jd(t: Time) -> f64 {
    let (a, b) = t.tt_jd();
    a + b
}

#[test]
fn eclipses_match_nasa_catalogue() {
    let path = crate::data_file();
    let eph = Engine::load_file(&path).expect("open kernel");
    let a = Time::from_utc(2021, 1, 1, 0, 0, 0.0).unwrap();
    let b = Time::from_utc(2031, 1, 1, 0, 0, 0.0).unwrap();
    let solar = eph.solar_eclipses(a, b).unwrap();
    let lunar = eph.lunar_eclipses(a, b, ShadowEnlargement::Danjon).unwrap();
    let rows: Vec<Vec<&str>> = include_str!("../data/nasa_eclipses_2021_2030.csv")
        .lines()
        .filter(|l| !l.starts_with('#'))
        .map(|l| l.split(',').collect())
        .collect();
    assert_eq!(solar.len(), rows.iter().filter(|r| r[0] == "solar").count());
    assert_eq!(lunar.len(), rows.iter().filter(|r| r[0] == "lunar").count());
    let (mut wt, mut wm) = (0.0f64, 0.0f64);
    for r in &rows {
        let t = utc_jd_tt(r[1], r[2]);
        let mag: f64 = r[4].parse().unwrap();
        let (dt, dm, same) = if r[0] == "solar" {
            let e = solar
                .iter()
                .min_by(|x, y| {
                    (jd(x.greatest.time) - t)
                        .abs()
                        .total_cmp(&(jd(y.greatest.time) - t).abs())
                })
                .unwrap();
            let kind = match e.kind {
                SolarEclipseKind::Partial => "Partial",
                SolarEclipseKind::Total => "Total",
                SolarEclipseKind::Annular => "Annular",
                SolarEclipseKind::Hybrid => "Hybrid",
            };
            (
                (jd(e.greatest.time) - t) * 86400.0,
                e.magnitude - mag,
                kind == r[3],
            )
        } else {
            let e = lunar
                .iter()
                .min_by(|x, y| {
                    (jd(x.greatest.time) - t)
                        .abs()
                        .total_cmp(&(jd(y.greatest.time) - t).abs())
                })
                .unwrap();
            let kind = match e.kind {
                LunarEclipseKind::Penumbral => "Penumbral",
                LunarEclipseKind::Partial => "Partial",
                LunarEclipseKind::Total => "Total",
            };
            (
                (jd(e.greatest.time) - t) * 86400.0,
                e.umbral_magnitude - mag,
                kind == r[3],
            )
        };
        assert!(same, "{r:?}: type differs");
        assert!(dt.abs() < 3.0, "{r:?}: time off by {dt} s");
        assert!(dm.abs() < 0.003, "{r:?}: magnitude off by {dm}");
        wt = wt.max(dt.abs());
        wm = wm.max(dm.abs());
    }
    eprintln!(
        "{} eclipses: time ≤ {wt:.2} s, magnitude ≤ {wm:.4}",
        rows.len()
    );

    // Local circumstances: near the 2024 Apr 8 central line totality lasts
    // about the catalogue's 4m28s.
    let o = Place::new(26.375, -103.125, 0.0).unwrap();
    let e = eph
        .solar_eclipses_at(
            &o,
            Time::from_utc(2024, 4, 8, 12, 0, 0.0).unwrap(),
            Time::from_utc(2024, 4, 9, 0, 0, 0.0).unwrap(),
        )
        .unwrap();
    assert_eq!(e.len(), 1);
    assert_eq!(e[0].kind, SolarEclipseKind::Total);
    let astroeph::eclipses::EclipsePhase { begin: c2, end: c3 } = e[0].central.unwrap();
    let dur = c3.time.tdb_seconds() - c2.time.tdb_seconds();
    assert!((dur - 268.0).abs() < 10.0, "totality {dur} s");
    assert!(e[0].sun_altitude_deg > 60.0);
}

/// Grazing partial eclipses near the poles, from NASA's Five Millennium
/// Canon (Espenak & Meeus 2006): magnitudes 0.001–0.003, where the penumbra
/// only just touches the Earth. Stretching the polar axis to turn the Earth
/// into a sphere also widens the shadow's reach there by up to ~11 km; with
/// that ignored these were missed.
#[cfg(feature = "embedded")]
#[test]
fn grazing_polar_partials_are_found() {
    let eph = Engine::load_built_in().unwrap();
    // (date, TD of greatest eclipse, canon magnitude)
    for (date, time, mag) in [
        ("1859 Feb 03", "01:22:42", 0.0077),
        ("1935 Jan 05", "05:35:46", 0.0013),
        ("2098 Oct 24", "10:36:11", 0.0056),
    ] {
        let x = utc_jd_tt(date, time);
        let t0 = Time::from_jd(astroeph::TimeScale::TT, x - 1.0, 0.0).unwrap();
        let t1 = Time::from_jd(astroeph::TimeScale::TT, x + 1.0, 0.0).unwrap();
        let found = eph.solar_eclipses(t0, t1).unwrap();
        assert_eq!(found.len(), 1, "{date}: {found:?}");
        let e = &found[0];
        assert_eq!(e.kind, SolarEclipseKind::Partial, "{date}");
        assert!(
            (e.magnitude - mag).abs() < 0.002,
            "{date}: magnitude {}",
            e.magnitude
        );
        assert!((jd(e.greatest.time) - x).abs() * 86400.0 < 30.0, "{date}");
    }
}

/// 2024 April 8 at St John's, Newfoundland: the maximum there, 19:46 UT, was
/// an hour and a half after the greatest eclipse in Mexico, 18:17 UT. The
/// local maximum is what counts.
#[test]
fn local_eclipse_after_the_greatest() {
    let eph = Engine::load_file(crate::data_file()).expect("open kernel");
    let place = Place::new(47.56, -52.71, 0.0).unwrap();
    let at = |h, m| Time::from_utc(2024, 4, 8, h, m, 0.0).unwrap();
    let found = eph
        .solar_eclipses_at(&place, at(18, 30), at(23, 0))
        .unwrap();
    assert_eq!(found.len(), 1);
    let maximum = found[0].maximum.time.to_utc().unwrap();
    assert_eq!((maximum.hour, maximum.minute), (19, 45), "{maximum:?}");
    assert!(found[0].saros == 139 && found[0].magnitude > 0.98);
    let before = eph.solar_eclipses_at(&place, at(0, 0), at(18, 30)).unwrap();
    assert!(before.is_empty(), "{before:?}");
}

#[test]
fn a_span_that_ends_before_it_starts_is_an_error() {
    let eph = Engine::load_file(crate::data_file()).expect("open kernel");
    let place = Place::new(47.56, -52.71, 0.0).unwrap();
    let a = Time::from_utc(2024, 4, 9, 0, 0, 0.0).unwrap();
    let b = Time::from_utc(2024, 4, 8, 0, 0, 0.0).unwrap();
    let rule = ShadowEnlargement::Danjon;
    let want = eph.moon_phases(a, b).unwrap_err();
    assert_eq!(eph.solar_eclipses(a, b).unwrap_err(), want);
    assert_eq!(eph.solar_eclipses_at(&place, a, b).unwrap_err(), want);
    assert_eq!(eph.lunar_eclipses(a, b, rule).unwrap_err(), want);
    assert_eq!(eph.lunar_eclipses_at(&place, a, b, rule).unwrap_err(), want);
    let mars = astroeph::occultations::OccultationTarget::Body(astroeph::Body::Mars);
    assert_eq!(eph.occultations_at(mars, &place, a, b).unwrap_err(), want);
}
