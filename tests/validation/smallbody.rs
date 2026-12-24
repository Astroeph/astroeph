//! Asteroids and comets integrated from JPL SBDB elements vs JPL Horizons
//! geometric geocentric positions, ±5 years around the element epoch.
//! Ceres, Vesta, Eros: < 0.05″. Bennu (Yarkovsky force not modelled):
//! < 0.5″. Comet 67P (integrated without its non-gravitational forces):
//! < 0.1″ within 30 days of the epoch only. Comet 2P/Encke with them:
//! < 0.01″ over ±1.6 years.

use astroeph::smallbody::OrbitalElements;
use astroeph::{Correction, Engine, Time, TimeScale};

#[test]
fn small_bodies_match_horizons() {
    let path = crate::data_file();
    let eph = Engine::load_file(&path).expect("open kernel");
    let text = include_str!("../data/horizons_smallbody.csv");
    let lines: Vec<Vec<&str>> = text
        .lines()
        .filter(|l| !l.starts_with('#'))
        .map(|l| l.split(',').collect())
        .collect();
    let mut checked = 0;
    for el in lines.iter().filter(|l| l[0] == "elements") {
        let p: Vec<f64> = el[2..].iter().map(|x| x.parse().unwrap()).collect();
        let e = OrbitalElements {
            epoch_jd: p[0],
            q_au: p[1],
            eccentricity: p[2],
            i_deg: p[3],
            node_deg: p[4],
            peri_deg: p[5],
            tp_jd: p[6],
        };
        let rows: Vec<Vec<f64>> = lines
            .iter()
            .filter(|l| l[0] == "vector" && l[1] == el[1])
            .map(|l| l[2..].iter().map(|x| x.parse().unwrap()).collect())
            .collect();
        let t0 = Time::from_jd(TimeScale::TDB, rows[0][0] - 1.0, 0.0).unwrap();
        let t1 = Time::from_jd(TimeScale::TDB, rows[rows.len() - 1][0] + 1.0, 0.0).unwrap();
        let track = eph.integrate_orbit(&e, t0, t1).unwrap();
        for r in &rows {
            let days = r[0] - p[0];
            let tol = match el[1] {
                "101955" => 0.5,
                "67P" if days.abs() <= 30.0 => 0.1,
                "67P" => continue,
                _ => 0.05,
            };
            let t = Time::from_jd(TimeScale::TDB, r[0], 0.0).unwrap();
            let s = eph
                .observe_small_body(&track, t, Correction::None)
                .unwrap()
                .position;
            let d = ((s[0] - r[1]).powi(2) + (s[1] - r[2]).powi(2) + (s[2] - r[3]).powi(2)).sqrt();
            let dist = (r[1] * r[1] + r[2] * r[2] + r[3] * r[3]).sqrt();
            let arcsec = d / dist * 206_264.806;
            if std::env::var("AEPH_VERBOSE").is_ok() {
                eprintln!("{} at {days:+} d: {arcsec:.4}″", el[1]);
            }
            assert!(arcsec < tol, "{} at {days:+} d: {arcsec}″", el[1]);
            checked += 1;
        }
    }
    assert_eq!(checked, 34);
}

#[test]
fn kepler_orbit_reproduces_two_body_motion() {
    use astroeph::smallbody::OrbitalElements;
    use astroeph::{Body, Engine, Time, TimeScale};
    let path = crate::data_file();
    let eph = Engine::load_file(&path).expect("open kernel");
    // An eccentric orbit (q = 0.6 AU, e = 0.7) and a distant one.
    for (q, e) in [(0.6, 0.7), (40.0, 0.05)] {
        let el = OrbitalElements {
            epoch_jd: 2_460_000.5,
            q_au: q,
            eccentricity: e,
            i_deg: 12.0,
            node_deg: 80.0,
            peri_deg: 150.0,
            tp_jd: 2_460_100.5,
        };
        let a = Time::from_jd(TimeScale::TDB, 2_460_000.5, 0.0).unwrap();
        let b = Time::from_jd(TimeScale::TDB, 2_460_400.5, 0.0).unwrap();
        let orb = eph.kepler_orbit(&el, a, b).unwrap();
        for k in 0..400 {
            let jd = 2_460_000.5 + k as f64 + 0.37;
            let t = Time::from_jd(TimeScale::TDB, jd, 0.0).unwrap();
            let p = orb.barycentric_state(t.tdb_seconds()).unwrap().position;
            let sun = eph
                .state(Body::Sun, Body::SolarSystemBarycenter, t)
                .unwrap()
                .position;
            let h = OrbitalElements { epoch_jd: jd, ..el }
                .heliocentric_state()
                .unwrap()
                .position;
            let d = (0..3)
                .map(|i| (p[i] - sun[i] - h[i]).powi(2))
                .sum::<f64>()
                .sqrt();
            assert!(d < 1.0, "q {q}: {d} km at {jd}");
        }
    }
}

/// Comet 2P/Encke with its non-gravitational parameters, vs JPL Horizons
/// (solution of 2026-12-14, the one the SBDB API returned that day):
/// EPOCH 2460735.5, EC .8470772508470065, QR .3392162533932691,
/// TP 2460240.062027121, OM 334.0134874694313, W 187.280633868134,
/// IN 11.34265472394262, A1 8.232727646828E-11, A2 3.286104183644E-12,
/// A3 0. Geometric geocentric ICRF vectors (km), retrieved 2026-12-15.
#[test]
fn comet_encke_with_nongravitational_forces() {
    use astroeph::smallbody::{NonGravitational, OrbitalElements};
    let path = crate::data_file();
    let eph = Engine::load_file(&path).expect("open kernel");
    let el = OrbitalElements {
        epoch_jd: 2_460_735.5,
        q_au: 0.339_216_253_393_269_1,
        eccentricity: 0.847_077_250_847_006_5,
        i_deg: 11.342_654_723_942_62,
        node_deg: 334.013_487_469_431_3,
        peri_deg: 187.280_633_868_134,
        tp_jd: 2_460_240.062_027_121,
    };
    let ng = NonGravitational {
        a1: 8.232_727_646_828E-11,
        a2: 3.286_104_183_644E-12,
        a3: 0.0,
    };
    let rows: [(f64, [f64; 3]); 7] = [
        (
            2_460_235.5,
            [
                -1.723_958_679_680_992E8,
                -2.073_703_047_016_513E7,
                -4.629_098_064_571_634E6,
            ],
        ),
        (
            2_460_335.5,
            [
                2.185_731_244_611_637E8,
                -3.034_154_855_472_633E8,
                -1.624_661_584_886_988E8,
            ],
        ),
        (
            2_460_535.5,
            [
                2.937_631_379_531_114E8,
                -1.678_383_979_986_801E8,
                -8.969_543_610_515_833E7,
            ],
        ),
        (
            2_460_735.5,
            [
                6.882_136_593_565_571E8,
                -2.700_423_319_450_225E8,
                -1.121_560_423_933_286E8,
            ],
        ),
        (
            2_460_935.5,
            [
                4.339_173_825_110_254E8,
                -1.345_856_712_718_386E8,
                -3.233_004_173_571_662E7,
            ],
        ),
        (
            2_461_135.5,
            [
                6.546_620_328_818_529E8,
                -1.156_247_185_370_167E7,
                3.713_060_644_103_668E7,
            ],
        ),
        (
            2_461_335.5,
            [
                1.409_046_118_644_64E8,
                -5.550_119_626_136_869E4,
                4.328_040_987_768_628E7,
            ],
        ),
    ];
    let t0 = Time::from_jd(TimeScale::TDB, 2_460_230.5, 0.0).unwrap();
    let t1 = Time::from_jd(TimeScale::TDB, 2_461_340.5, 0.0).unwrap();
    let sep = |track: &astroeph::smallbody::SmallBody, jd: f64, h: [f64; 3]| {
        let t = Time::from_jd(TimeScale::TDB, jd, 0.0).unwrap();
        let s = eph
            .observe_small_body(track, t, Correction::None)
            .unwrap()
            .position;
        let d = ((s[0] - h[0]).powi(2) + (s[1] - h[1]).powi(2) + (s[2] - h[2]).powi(2)).sqrt();
        d / (h[0] * h[0] + h[1] * h[1] + h[2] * h[2]).sqrt() * 206_264.806
    };
    let with = eph.integrate_orbit_with(&el, Some(ng), t0, t1).unwrap();
    let without = eph.integrate_orbit(&el, t0, t1).unwrap();
    for (jd, h) in rows {
        let a = sep(&with, jd, h);
        assert!(a < 0.01, "{jd}: {a}″");
    }
    // Near perihelion (2023-10-22) the force matters: 0.1″ without it,
    // 0.001″ with it.
    let (jd, h) = rows[0];
    let (no, yes) = (sep(&without, jd, h), sep(&with, jd, h));
    // The force moves the comet by ~0.1″ there, whatever the data file.
    let t = Time::from_jd(TimeScale::TDB, jd, 0.0).unwrap();
    let pos = |tr| {
        eph.observe_small_body(tr, t, Correction::None)
            .unwrap()
            .position
    };
    let effect = sep(&without, jd, pos(&with));
    assert!(
        (0.05..0.2).contains(&effect),
        "force moves Encke by {effect}″"
    );
    eprintln!("Encke without the force {no:.4}″, with it {yes:.4}″");
    assert!(no > 10.0 * yes, "{no}″ vs {yes}″");
}

/// Ceres' magnitude from its own integrated orbit against JPL Horizons
/// APmag (2026, geocentric; H = 3.34, G = 0.12).
#[test]
fn ceres_magnitude_matches_horizons() {
    use astroeph::smallbody::{OrbitalElements, SmallBodyMagnitude};
    use astroeph::{Engine, Time};
    let path = crate::data_file();
    let eph = Engine::load_file(&path).expect("open kernel");
    let el = OrbitalElements {
        epoch_jd: 2461200.5,
        q_au: 2.545159361382861,
        eccentricity: 0.07969229514816586,
        i_deg: 10.58802780183462,
        node_deg: 80.24862682043221,
        peri_deg: 73.29421453021587,
        tp_jd: 2_461_599.841_466_614,
    };
    let t0 = Time::from_utc(2025, 12, 30, 0, 0, 0.0).unwrap();
    let t1 = Time::from_utc(2026, 10, 22, 0, 0, 0.0).unwrap();
    let track = eph.integrate_orbit(&el, t0, t1).unwrap();
    let model = SmallBodyMagnitude::HG { h: 3.34, g: 0.12 };
    for ((y, m, d), want) in [
        ((2026, 1, 1), 8.893),
        ((2026, 3, 15), 9.120),
        ((2026, 5, 27), 8.739),
        ((2026, 8, 8), 9.002),
        ((2026, 10, 20), 8.429),
    ] {
        let t = Time::from_utc(y, m, d, 0, 0, 0.0).unwrap();
        let v = eph
            .small_body_magnitude(&track, t, model)
            .unwrap()
            .magnitude;
        assert!((v - want).abs() < 0.002, "{y}-{m}-{d}: {v} vs {want}");
    }
}
