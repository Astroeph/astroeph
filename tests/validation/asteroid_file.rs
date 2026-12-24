//! The optional asteroid file (path in `AEPH_ASTEROIDS`) against JPL
//! Horizons vectors: `tests/data/horizons_more_asteroids.csv`.

use astroeph::events::Zodiac;
use astroeph::*;

/// The built-in planets and the asteroid file.
fn engine() -> Engine {
    let path = std::env::var("AEPH_ASTEROIDS").expect("set AEPH_ASTEROIDS");
    let mut eph = Engine::load_built_in().unwrap();
    eph.add_file(path).unwrap();
    eph
}

#[test]
#[ignore = "needs the asteroid file in AEPH_ASTEROIDS"]
fn asteroid_file_matches_horizons() {
    let eph = engine();
    let mut rows = 0;
    for line in include_str!("../data/horizons_more_asteroids.csv")
        .lines()
        .filter(|l| !l.starts_with('#'))
    {
        let f: Vec<f64> = line.split(',').map(|x| x.parse().unwrap()).collect();
        let body = Body::Naif(20_000_000 + f[0] as i32);
        let t = Time::from_jd(TimeScale::TDB, f[1].floor(), f[1].fract()).unwrap();
        // From the Sun: the built-in planets do not reach all the dates.
        let p = eph.state(body, Body::Sun, t).unwrap();
        let d: [f64; 3] = core::array::from_fn(|i| p.position[i] - f[2 + i]);
        let off = d.iter().map(|x| x * x).sum::<f64>().sqrt();
        let arcsec = (off / p.distance_km()).to_degrees() * 3600.0;
        assert!(
            arcsec < 0.001,
            "{body} {}: {arcsec:.4}\", {off:.1} km",
            f[1]
        );
        rows += 1;
    }
    assert!(rows > 100, "{rows}");
}

#[test]
#[ignore = "needs the asteroid file in AEPH_ASTEROIDS"]
fn every_named_asteroid_works_like_a_planet() {
    let eph = engine();
    let plain = Engine::load_built_in().unwrap();
    let t = Time::from_utc(2026, 12, 19, 0, 0, 0.0).unwrap();
    for b in Body::ASTEROIDS.into_iter().chain(Body::named_asteroids()) {
        let p = eph.position(b, t, Zodiac::Tropical).unwrap();
        assert!((0.0..360.0).contains(&p.longitude_deg), "{b}");
        assert!(eph.appearance(b, t).unwrap().magnitude.is_some(), "{b}");
        assert!(!eph.constellation(b, t).unwrap().name.is_empty(), "{b}");
        let c = eph.coverage(b).unwrap();
        let y = |t: Time| 2000.0 + t.tdb_seconds() / 31_557_600.0;
        assert!(y(c.start) < 1600.1 && y(c.end) > 2499.9, "{b}");
    }
    // The planets, and the asteroids that are built in, stay as they were.
    for b in Body::ALL.into_iter().chain(Body::ASTEROIDS) {
        let of = |e: &Engine| e.state(b, Body::Earth, t).unwrap().position;
        let off: [f64; 3] = core::array::from_fn(|i| of(&eph)[i] - of(&plain)[i]);
        assert!(off.iter().all(|x| x.abs() < 1e-3), "{b}: {off:?} km");
    }
}

/// Asteroids passing close to the Earth cross many degrees a day (Bacchus in
/// March 1996 more than 400, near the ecliptic pole): every sign they enter
/// is found.
#[test]
#[ignore = "needs the asteroid file in AEPH_ASTEROIDS"]
fn ingresses_of_asteroids_passing_the_earth() {
    let eph = engine();
    let bacchus = Body::Naif(20_002_063);
    let x0 = Time::from_utc(1996, 3, 10, 0, 0, 0.0)
        .unwrap()
        .tdb_seconds();
    let at = |x: f64| {
        let t = Time::from_tdb_seconds(x).unwrap();
        eph.longitude(bacchus, t, Zodiac::Tropical).unwrap()
    };
    let days = 40.0;
    let (step, n) = (60.0, (days * 1440.0) as usize);
    let signs: Vec<u32> = (0..=n)
        .map(|i| (at(x0 + i as f64 * step) / 30.0) as u32)
        .collect();
    let changes: Vec<u32> = signs
        .windows(2)
        .filter(|w| w[0] != w[1])
        .map(|w| w[1])
        .collect();
    let (a, b) = (x0, x0 + n as f64 * step);
    let found: Vec<u32> = eph
        .ingresses(
            bacchus,
            30.0,
            Time::from_tdb_seconds(a).unwrap(),
            Time::from_tdb_seconds(b).unwrap(),
            Zodiac::Tropical,
        )
        .unwrap()
        .iter()
        .map(|i| i.index)
        .collect();
    assert!(changes.len() >= 6, "{changes:?}");
    assert_eq!(found, changes);
}
