//! Planet magnitudes, illumination, elongation and phase angle vs JPL
//! Horizons, 65 dates 1956–2026 per planet. Magnitudes within 0.003
//! (Horizons rounds to 0.001) except Mars, where the rotational and seasonal
//! terms L(λe), L(Ls) are not modelled (within 0.1).

use astroeph::{Body, Engine, Time, TimeScale};

#[test]
fn visibility_matches_horizons() {
    let path = crate::data_file();
    let eph = Engine::load_file(&path).expect("open kernel");
    let mut n = 0;
    for line in include_str!("../data/horizons_visibility.csv")
        .lines()
        .filter(|l| !l.starts_with('#'))
    {
        let f: Vec<&str> = line.split(',').collect();
        let body = match f[0] {
            "Mercury" => Body::Mercury,
            "Venus" => Body::Venus,
            "Mars" => Body::Mars,
            "Jupiter" => Body::Jupiter,
            "Saturn" => Body::Saturn,
            "Uranus" => Body::Uranus,
            _ => Body::Neptune,
        };
        let jd: f64 = f[1].parse().unwrap();
        let v = eph
            .appearance(body, Time::from_jd(TimeScale::TT, jd, 0.0).unwrap())
            .unwrap();
        let (illu, elong, phase): (f64, f64, f64) = (
            f[3].parse().unwrap(),
            f[4].parse().unwrap(),
            f[5].parse().unwrap(),
        );
        assert!(
            (v.illuminated_fraction * 100.0 - illu).abs() < 0.02,
            "{line}"
        );
        assert!((v.elongation_deg - elong).abs() < 0.001, "{line}");
        assert!((v.phase_angle_deg - phase).abs() < 0.02, "{line}");
        if let (Ok(mag), Some(ours)) = (f[2].parse::<f64>(), v.magnitude) {
            let tol = if body == Body::Mars { 0.1 } else { 0.003 };
            assert!((ours - mag).abs() < tol, "{line}: {ours}");
        }
        n += 1;
    }
    assert_eq!(n, 455);
}
