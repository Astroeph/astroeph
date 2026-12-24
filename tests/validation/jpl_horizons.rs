//! Compares exact-mode positions against reference vectors from NASA JPL
//! Horizons (`tests/data/horizons_vectors.csv`, geocentric, ICRF, TDB).
//!
//! Dates outside the tested file are skipped. With an `.aeph` file the
//! tolerances grow by its compression budget (0.3 mas in direction; the
//! stored position tolerance, up to ~6 km for Pluto, in distance).
//!
//! Horizons uses DE441, we read DE440. The tolerances below are set by the
//! (measured) difference between those two ephemerides, not by our reader,
//! which adds only floating-point rounding.

use astroeph::{Body, Correction, Engine, Time, TimeScale};

fn kernel() -> Engine {
    Engine::load_file(crate::data_file()).expect("kernel opens")
}

fn is_aeph() -> bool {
    crate::data_file().ends_with(".aeph")
}

fn body(naif: i32) -> Body {
    match naif {
        10 => Body::Sun,
        301 => Body::Moon,
        399 => Body::Earth,
        0 => Body::SolarSystemBarycenter,
        id => Body::Naif(id),
    }
}

/// Angle between two vectors, in milliarcseconds.
fn angle_mas(a: [f64; 3], b: [f64; 3]) -> f64 {
    let cross = [
        a[1] * b[2] - a[2] * b[1],
        a[2] * b[0] - a[0] * b[2],
        a[0] * b[1] - a[1] * b[0],
    ];
    let c = (cross[0].powi(2) + cross[1].powi(2) + cross[2].powi(2)).sqrt();
    let d = a[0] * b[0] + a[1] * b[1] + a[2] * b[2];
    c.atan2(d).to_degrees() * 3.6e6
}

#[test]
fn matches_jpl_horizons() {
    let eph = kernel();
    let data = include_str!("../data/horizons_vectors.csv");
    let (mut checked, mut worst_mas, mut worst_km) = (0, 0.0f64, 0.0f64);
    for line in data
        .lines()
        .filter(|l| !l.starts_with('#') && !l.is_empty())
    {
        let f: Vec<&str> = line.split(',').collect();
        let target: i32 = f[0].parse().unwrap();
        let center: i32 = f[1].parse().unwrap();
        let corr = match f[2] {
            "NONE" => Correction::None,
            "LT" => Correction::LightTime,
            "LT+S" => Correction::LightTimeAberration,
            other => panic!("unknown correction {other}"),
        };
        let jd: f64 = f[3].parse().unwrap();
        let v: Vec<f64> = f[4..10].iter().map(|x| x.trim().parse().unwrap()).collect();
        let t = Time::from_jd(TimeScale::TDB, jd, 0.0).unwrap();
        let got = match eph.observe(body(target), body(center), t, corr) {
            Ok(s) => s,
            Err(astroeph::Error::NoCoverage { .. }) => continue, // file's range
            Err(e) => panic!("{e}"),
        };
        let want_p = [v[0], v[1], v[2]];
        let dist_err = (got.distance_km() - (v[0] * v[0] + v[1] * v[1] + v[2] * v[2]).sqrt()).abs();
        let mas = angle_mas(got.position, want_p);
        // Measured DE440 (ours) vs DE441 (Horizons): Sun and planets agree to
        // < 0.03 mas and < 6 m over 1600–2650. The Moon differs along its
        // orbit because DE440 and DE441 model lunar tides differently: 0.3 mas
        // at J2000 growing to ~240 mas at 1600 (distance still within 25 m).
        let years = (jd - 2451545.0) / 365.25;
        let tol_mas = if target == 301 {
            1.0 + 0.002 * years * years
        } else {
            0.05
        };
        let tol_km = if target == 301 { 0.03 } else { 0.01 };
        let (tol_mas, tol_km) = if is_aeph() {
            (
                tol_mas + 0.06,
                if target == 301 { tol_km + 0.001 } else { 2.0 },
            )
        } else {
            (tol_mas, tol_km)
        };
        if std::env::var("AEPH_VERBOSE").is_ok() {
            eprintln!(
                "{target:>4} {} JD {jd:>11}: {mas:10.4} mas {dist_err:12.6} km",
                f[2]
            );
            continue;
        }
        assert!(
            mas < tol_mas,
            "{target} from {center} {} at JD {jd}: {mas:.3} mas",
            f[2]
        );
        assert!(
            dist_err < tol_km,
            "{target} from {center} {} at JD {jd}: distance off by {dist_err:.4} km",
            f[2]
        );
        if target != 301 {
            worst_mas = worst_mas.max(mas);
            worst_km = worst_km.max(dist_err);
        }
        checked += 1;
    }
    eprintln!(
        "checked {checked} Horizons vectors; Sun and planets worst {worst_mas:.4} mas, {worst_km:.4} km"
    );
    assert!(
        checked >= 50,
        "only {checked} vectors were in the kernel's range"
    );
}

#[test]
fn utc_example_from_docs() {
    let eph = kernel();
    let t = Time::from_utc(2026, 12, 12, 6, 0, 0.0).unwrap();
    let moon = eph.state(Body::Moon, Body::Earth, t).unwrap();
    let d = moon.distance_km();
    assert!((356_000.0..407_000.0).contains(&d), "{d}");
}
