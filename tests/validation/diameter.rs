//! Apparent diameters (Sun, Moon, Jupiter, Pluto) and Sun/Moon magnitudes vs
//! JPL Horizons.
//!
//! Diameters agree to 0.05 %. Magnitudes: Horizons uses V☉ = −26.74 at 1 AU
//! where we use Willmer (2018) −26.76, so the Sun differs by 0.02; for the
//! Moon Horizons uses its own phase law, and Allen's (1973) agrees within
//! 0.15 mag away from very small phases.

use astroeph::{Body, Engine, Time, TimeScale};

#[test]
fn diameters_and_magnitudes_match_horizons() {
    let path = crate::data_file();
    let eph = Engine::load_file(&path).expect("open kernel");
    let mut n = 0;
    for line in include_str!("../data/horizons_sun_moon.csv")
        .lines()
        .filter(|l| !l.starts_with('#'))
    {
        let f: Vec<f64> = line.split(',').map(|x| x.parse().unwrap()).collect();
        let body = match f[0] as i32 {
            10 => Body::Sun,
            301 => Body::Moon,
            999 => Body::Pluto,
            _ => Body::Jupiter,
        };
        let v = eph
            .appearance(body, Time::from_jd(TimeScale::TT, f[1], 0.0).unwrap())
            .unwrap();
        let rel = (v.angular_diameter_arcsec - f[3]).abs() / f[3];
        assert!(rel < 5e-4, "{line}: {} ({rel})", v.angular_diameter_arcsec);
        match body {
            Body::Sun => assert!((v.magnitude.unwrap() - f[2]).abs() < 0.03, "{line}"),
            Body::Moon => assert!(
                (v.magnitude.unwrap() - f[2]).abs() < 0.15,
                "{line}: {:?}",
                v.magnitude
            ),
            _ => {}
        }
        n += 1;
    }
    assert_eq!(n, 24);
}
