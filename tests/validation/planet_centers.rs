//! Planet centres from JPL satellite kernels (here jup348.bsp, sat459.bsp
//! from NAIF `generic_kernels/spk/satellites/`) loaded with a planetary
//! kernel: `Body::Jupiter` is then their centre 599, not the built-in one.
//! Compared with JPL Horizons geometric geocentric
//! vectors (ICRF, km) at JD 2460000.5 TDB, retrieved 2026-12-15:
//!
//! * 599 Jupiter: 8.423233451314566E+08, 1.522291087709851E+08, 4.776135789631635E+07
//! * 5 Jupiter barycentre: 8.423233069538708E+08, 1.522290527928932E+08, 4.776133088684063E+07
//! * 699 Saturn: 1.376430488707087E+09, −7.618594897877833E+08, −3.692701635442060E+08
//!
//! Two tests need `AEPH_SAT_KERNELS` (paths of jup348.bsp, sat459.bsp and
//! plu060.bsp, separated by `:`) and, for these limits, NASA's `.bsp` in
//! `AEPH_DE440`: run with `cargo test -- --ignored`.
//!
//! Without a satellite kernel the centres come from built-in series
//! (`ephemeris::centers`), tested here against JPL Horizons.

use astroeph::*;

fn dist(a: [f64; 3], b: [f64; 3]) -> f64 {
    ((a[0] - b[0]).powi(2) + (a[1] - b[1]).powi(2) + (a[2] - b[2]).powi(2)).sqrt()
}

#[test]
#[ignore = "needs NASA's satellite files in AEPH_SAT_KERNELS"]
fn jupiter_and_saturn_centres() {
    let de = crate::data_file();
    let sats = std::env::var("AEPH_SAT_KERNELS").expect("set AEPH_SAT_KERNELS");
    let t = Time::from_jd(TimeScale::TDB, 2_460_000.5, 0.0).unwrap();
    let planets = Engine::load_file(&de).unwrap();
    let bary = planets
        .state(Body::Naif(5), Body::Earth, t)
        .unwrap()
        .position;
    let h5 = [
        8.423233069538708E+08,
        1.522290527928932E+08,
        4.776133088684063E+07,
    ];
    assert!(dist(bary, h5) < 1.0, "{}", dist(bary, h5));
    let built_in = planets
        .state(Body::Jupiter, Body::Earth, t)
        .unwrap()
        .position;
    let mut paths = vec![de.clone()];
    paths.extend(sats.split(':').map(String::from));
    let eph = Engine::load_files(&paths).unwrap();
    let jup = eph.state(Body::Jupiter, Body::Earth, t).unwrap().position;
    let h599 = [
        8.423233451314566E+08,
        1.522291087709851E+08,
        4.776135789631635E+07,
    ];
    // Different satellite solutions (jup348 here, Horizons' own) agree to
    // well under a kilometre; the centre is ~73 km from the barycentre.
    assert!(dist(jup, h599) < 2.0, "{}", dist(jup, h599));
    assert!(dist(jup, bary) > 50.0);
    assert!(dist(jup, built_in) < 2.0);
    let sat = eph.state(Body::Saturn, Body::Earth, t).unwrap().position;
    let h699 = [
        1.376430488707087E+09,
        -7.618594897877833E+08,
        -3.69270163544206E+08,
    ];
    assert!(dist(sat, h699) < 2.0, "{}", dist(sat, h699));
}

/// The built-in series against Horizons' satellite ephemerides: Jupiter in
/// 1600–2600, Saturn in 1750–2250 and Pluto in 1800–2200.
#[test]
fn built_in_centres_match_horizons() {
    let eph = Engine::load_file(crate::data_file()).unwrap();
    let mut worst = [0.0f64; 3];
    for line in include_str!("../data/horizons_planet_centers.csv")
        .lines()
        .filter(|l| !l.starts_with('#'))
    {
        let f: Vec<f64> = line.split(',').map(|x| x.parse().unwrap()).collect();
        let (planet, barycentre) = (f[0] as i32, f[1] as i32);
        let t = Time::from_jd(TimeScale::TDB, f[2], 0.0).unwrap();
        let got = match eph.state(Body::Naif(planet), Body::Naif(barycentre), t) {
            Ok(s) => s.position,
            Err(Error::NoCoverage { .. }) => continue, // the file's range
            Err(e) => panic!("{e}"),
        };
        let i = [599, 699, 999].iter().position(|&p| p == planet).unwrap();
        worst[i] = worst[i].max(dist(got, [f[3], f[4], f[5]]));
    }
    eprintln!("Jupiter, Saturn, Pluto: worst {worst:.3?} km");
    for (w, limit) in worst.into_iter().zip([0.26, 0.28, 0.5]) {
        assert!(w > 0.0 && w < limit, "{worst:?}");
    }
}

/// The built-in series against the files they were fitted to, at random
/// times over all their years.
#[test]
#[ignore = "needs NASA's satellite files in AEPH_SAT_KERNELS"]
fn built_in_centres_match_the_satellite_files() {
    let eph = Engine::load_file(crate::data_file()).unwrap();
    let sats = std::env::var("AEPH_SAT_KERNELS").expect("set AEPH_SAT_KERNELS");
    let sats = Engine::load_files(sats.split(':')).unwrap();
    for (planet, barycentre, limit) in [(599, 5, 0.17), (699, 6, 0.12), (999, 9, 0.5)] {
        let segments: Vec<_> = sats.segments();
        let own = || segments.iter().filter(|s| s.target == planet);
        let (from, to) = own().fold((f64::MAX, f64::MIN), |(a, b), s| {
            (a.min(s.start_tdb_seconds), b.max(s.end_tdb_seconds))
        });
        let ours = eph.coverage(Body::Naif(barycentre)).unwrap();
        let from = from.max(ours.start.tdb_seconds());
        let to = to.min(ours.end.tdb_seconds());
        let (mut x, mut worst) = (1u64, 0.0f64);
        for _ in 0..100_000 {
            x = x.wrapping_mul(6_364_136_223_846_793_005).wrapping_add(1);
            let et = from + (to - from) * ((x >> 11) as f64 / (1u64 << 53) as f64);
            let a = eph.state_by_id(planet, barycentre, et).unwrap();
            let b = sats.state_by_id(planet, barycentre, et).unwrap();
            worst = worst.max(dist(a.position, b.position));
            assert!(dist(a.velocity, b.velocity) < 1e-5);
        }
        eprintln!("{planet}: worst {worst:.3} km");
        assert!(worst < limit, "{planet}: {worst} km");
    }
}

/// Orbits, and the pull on asteroids, stay those of the barycentres.
#[test]
fn orbits_do_not_wobble_with_the_moons() {
    let eph = Engine::load_file(crate::data_file()).unwrap();
    let t = Time::from_utc(2026, 1, 1, 0, 0, 0.0).unwrap();
    let aphelion = |days: f64| {
        eph.orbital_elements(
            Body::Pluto,
            t.add_seconds(days * 86_400.0).unwrap(),
            Frame::EclipticJ2000,
        )
        .unwrap()
        .aphelion_distance_au
        .unwrap()
    };
    let first = aphelion(0.0);
    for i in 1..30 {
        assert!((aphelion(f64::from(i) * 0.3) - first).abs() < 0.01);
    }
}
