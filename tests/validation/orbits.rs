//! Osculating elements vs JPL Horizons (planet system barycentres around
//! the Sun with GM_Sun + GM_planet; the Moon around the Earth with GM_Earth + GM_Moon),
//! on JPL's ecliptic of J2000 (obliquity 84381.448″).

use astroeph::orbits::{NodeMethod, elements_from_state, gm_km3_s2};
use astroeph::{Body, Engine, Frame, State, Time, TimeScale};

fn eclipj2000(v: [f64; 3]) -> [f64; 3] {
    let eps = (84_381.448f64 / 3600.0).to_radians();
    let (s, c) = eps.sin_cos();
    [v[0], c * v[1] + s * v[2], -s * v[1] + c * v[2]]
}

fn adiff(a: f64, b: f64) -> f64 {
    ((a - b + 540.0).rem_euclid(360.0) - 180.0).abs()
}

#[test]
fn osculating_elements_match_horizons() {
    let path = crate::data_file();
    let eph = Engine::load_file(&path).expect("open kernel");
    // An .aeph file reproduces JPL to ~0.05 mas, not exactly; osculating
    // elements amplify the small velocity differences (most for the outer
    // planets), so allow more there.
    let k = if path.ends_with(".aeph") { 400.0 } else { 1.0 };
    let mut n = 0;
    for line in include_str!("../data/horizons_elements.csv")
        .lines()
        .filter(|l| !l.starts_with('#'))
    {
        let f: Vec<f64> = line.split(',').map(|x| x.parse().unwrap()).collect();
        let id = f[0] as i32;
        let t = Time::from_jd(TimeScale::TDB, f[1], 0.0).unwrap();
        let (s, mu) = if id == 301 {
            (
                eph.state(Body::Moon, Body::Earth, t).unwrap(),
                gm_km3_s2(Body::Earth).unwrap() + gm_km3_s2(Body::Moon).unwrap(),
            )
        } else {
            let body = [
                Body::Mercury,
                Body::Venus,
                Body::EarthMoonBarycenter,
                Body::Mars,
                Body::Jupiter,
                Body::Saturn,
                Body::Uranus,
                Body::Neptune,
                Body::Pluto,
            ][id as usize - 1];
            // Horizons' are of the barycentres of the planets' systems.
            let center = if (4..=9).contains(&id) {
                Body::Naif(id)
            } else {
                body
            };
            (
                // By body, not NAIF ID: an .aeph file stores Mercury and Venus
                // as 199/299 (identical to barycenters 1/2: no moons).
                eph.state(center, Body::Sun, t).unwrap(),
                gm_km3_s2(Body::Sun).unwrap() + gm_km3_s2(body).unwrap(),
            )
        };
        let s = State {
            position: eclipj2000(s.position),
            velocity: eclipj2000(s.velocity),
        };
        let el = elements_from_state(&s, mu, t.tdb_seconds()).unwrap();
        // The engine's own elements are of the same point.
        if (4..=9).contains(&id) {
            let e = eph
                .orbital_elements(Body::Naif(100 * id + 99), t, Frame::EclipticJ2000)
                .unwrap();
            assert!((e.eccentricity - el.eccentricity).abs() < 1e-10, "{line}");
        }
        assert!(
            (el.eccentricity - f[2]).abs() < 1e-9 * k,
            "{line}: e {}",
            el.eccentricity
        );
        assert!(
            ((el.perihelion_distance_au - f[3]) / f[3]).abs() < 1e-9 * k,
            "{line}: q"
        );
        assert!((el.inclination_deg - f[4]).abs() < 1e-7 * k, "{line}: i");
        assert!(
            // The node is ill-defined for a nearly flat orbit (the
            // Earth–Moon barycentre on the J2000 ecliptic): with .aeph
            // data, scale by sin i, as ω is scaled by e below.
            adiff(el.node_deg, f[5])
                * if k > 1.0 {
                    f[4].to_radians().sin()
                } else {
                    1.0
                }
                < 1e-6 * k,
            "{line}: node {}",
            el.node_deg
        );
        // ω is ill-defined for nearly circular orbits: scale by e.
        assert!(
            adiff(el.arg_perihelion_deg, f[6]) * f[2] < 1e-6 * k,
            "{line}: ω {}",
            el.arg_perihelion_deg
        );
        assert!(
            (el.perihelion_time_jd_tdb - f[7]).abs() * f[2] < 1e-5 * k,
            "{line}: Tp {}",
            el.perihelion_time_jd_tdb
        );
        assert!(
            ((el.semi_major_axis_au - f[8]) / f[8]).abs() < 1e-9 * k,
            "{line}: a"
        );
        n += 1;
    }
    assert_eq!(n, 29);
}

#[test]
fn nodes_and_apsides_are_consistent() {
    let path = crate::data_file();
    let eph = Engine::load_file(&path).expect("open kernel");
    let t = Time::from_jd(TimeScale::TT, 2_461_000.5, 0.0).unwrap();
    for body in [
        Body::Mercury,
        Body::Mars,
        Body::Jupiter,
        Body::Neptune,
        Body::Moon,
    ] {
        for method in [NodeMethod::Osculating, NodeMethod::Mean] {
            let Ok(na) = eph.nodes_and_apsides(body, t, method) else {
                assert!(body == Body::Moon && method == NodeMethod::Mean);
                continue;
            };
            // Nodes lie in the reference plane, opposite each other as seen
            // from the centre; perihelion distance q, aphelion Q.
            let plane = if method == NodeMethod::Osculating {
                Frame::TrueEclipticOfDate
            } else {
                Frame::EclipticJ2000
            };
            let rot = |v: [f64; 3]| {
                State {
                    position: v,
                    velocity: [0.0; 3],
                }
                .to_frame(plane, t)
                .spherical()
            };
            let astroeph::coords::Spherical {
                longitude_deg: la,
                latitude_deg: ba,
                ..
            } = rot(na.ascending_node.from_center);
            let astroeph::coords::Spherical {
                longitude_deg: ld,
                latitude_deg: bd,
                ..
            } = rot(na.descending_node.from_center);
            assert!(
                ba.abs() < 2e-5 && bd.abs() < 2e-5,
                "{body:?} {method:?} {ba} {bd}"
            );
            assert!((adiff(la, ld) - 180.0).abs() < 1e-6);
            assert!(
                adiff(la, na.elements.node_deg) < 2e-5,
                "{body:?} {method:?}"
            );
            let q = na
                .perihelion
                .from_center
                .iter()
                .map(|x| x * x)
                .sum::<f64>()
                .sqrt();
            let qq = na.elements.perihelion_distance_au * astroeph::AU_KM;
            assert!(((q - qq) / qq).abs() < 1e-12);
        }
    }
    // Osculating and mean perihelia of Mars agree within a degree.
    let o = eph
        .nodes_and_apsides(Body::Mars, t, NodeMethod::Osculating)
        .unwrap();
    let m = eph
        .nodes_and_apsides(Body::Mars, t, NodeMethod::Mean)
        .unwrap();
    let dir = |v: [f64; 3]| {
        let n = v.iter().map(|x| x * x).sum::<f64>().sqrt();
        [v[0] / n, v[1] / n, v[2] / n]
    };
    let (a, b) = (dir(o.perihelion.from_center), dir(m.perihelion.from_center));
    let ang = (a[0] * b[0] + a[1] * b[1] + a[2] * b[2])
        .acos()
        .to_degrees();
    assert!(ang < 1.0, "{ang}");
}

/// The mean orbits of the outer planets follow the real ones to a fraction
/// of a degree over 296 years. Without Table 2b, Uranus and Neptune do not.
#[test]
fn mean_anomalies_follow_the_ephemeris() {
    let eph = Engine::load_file(crate::data_file()).expect("open kernel");
    for (body, id, limit) in [
        (Body::Jupiter, 5, 0.2),
        (Body::Saturn, 6, 0.4),
        (Body::Uranus, 7, 0.6),
        (Body::Neptune, 8, 0.2),
    ] {
        let mut worst = 0.0f64;
        for k in 0..100 {
            let t = Time::from_jd(TimeScale::TT, 2_397_000.5 + f64::from(k) * 1_080.0, 0.0);
            let t = t.unwrap();
            let el = eph.nodes_and_apsides(body, t, NodeMethod::Mean).unwrap();
            let el = el.elements;
            let mean = el.perihelion_longitude_deg + el.true_anomaly_deg;
            let real = eph.state(Body::Naif(id), Body::Sun, t).unwrap();
            let real = real.to_frame(Frame::EclipticJ2000, t).spherical();
            worst = worst.max(adiff(mean, real.longitude_deg));
        }
        println!("{body:?}: {worst:.3}");
        assert!(worst < limit, "{body:?}: {worst}");
    }
}
