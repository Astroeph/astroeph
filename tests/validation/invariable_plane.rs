//! The invariable plane constants (Souami & Souchay 2012) against the total
//! angular momentum of the Sun and planets computed from DE440 itself, and
//! the invariable-plane sidereal projection.

use astroeph::sidereal::{self, Ayanamsha};
use astroeph::{Body, Correction, Engine, Time, frames};

#[test]
fn invariable_plane_is_normal_to_total_angular_momentum() {
    let path = crate::data_file();
    let eph = Engine::load_file(&path).expect("open kernel");
    let t = Time::from_utc(2000, 1, 1, 12, 0, 0.0).unwrap();
    // DE440 GM values (km³/s²) of the Sun and the planetary systems
    // (Jupiter, Saturn and Pluto: their barycentres).
    let gm = [
        (Body::Sun, 132_712_440_041.279_42),
        (Body::Mercury, 22_031.868_551),
        (Body::Venus, 324_858.592),
        (Body::EarthMoonBarycenter, 403_503.235_502),
        (Body::Mars, 42_828.375_816),
        (Body::Naif(5), 126_712_764.1),
        (Body::Naif(6), 37_940_584.841_8),
        (Body::Uranus, 5_794_556.4),
        (Body::Neptune, 6_836_527.100_58),
        (Body::Naif(9), 975.5),
    ];
    let mut l = [0.0f64; 3];
    for (b, m) in gm {
        let s = eph.state(b, Body::SolarSystemBarycenter, t).unwrap();
        let (r, v) = (s.position, s.velocity);
        l[0] += m * (r[1] * v[2] - r[2] * v[1]);
        l[1] += m * (r[2] * v[0] - r[0] * v[2]);
        l[2] += m * (r[0] * v[1] - r[1] * v[0]);
    }
    let n = (l[0] * l[0] + l[1] * l[1] + l[2] * l[2]).sqrt();
    let pole = frames::apply(&sidereal::invariable_plane_matrix(), l.map(|x| x / n));
    // The plane's pole must be the angular-momentum direction (z axis).
    let off = (pole[0].hypot(pole[1])).atan2(pole[2]).to_degrees() * 3600.0;
    eprintln!("invariable pole vs DE440 angular momentum: {off:.2}″");
    assert!(off < 1.0, "pole off by {off}″");
}

#[test]
fn jupiter_stays_near_the_invariable_plane() {
    let path = crate::data_file();
    let eph = Engine::load_file(&path).expect("open kernel");
    let epoch = Ayanamsha::Lahiri.epoch().unwrap();
    let mut max_lat = 0.0f64;
    for y in 0..12 {
        let t = Time::from_utc(2000 + y, 3, 1, 0, 0, 0.0).unwrap();
        let s = eph
            .observe(Body::Jupiter, Body::Sun, t, Correction::None)
            .unwrap();
        let lat = sidereal::sidereal_position_invariable_plane(&s, Ayanamsha::Lahiri, epoch)
            .unwrap()
            .latitude_deg;
        max_lat = max_lat.max(lat.abs());
    }
    // Jupiter's orbit: 0.32° to the invariable plane, 1.30° to the ecliptic.
    assert!(max_lat < 0.36 && max_lat > 0.2, "{max_lat}");
    // Near the ecliptic the projection agrees with the fixed-ecliptic one
    // to within the planes' small tilt (a few tenths of a degree).
    let t = Time::from_utc(2024, 6, 1, 0, 0, 0.0).unwrap();
    let s = eph
        .observe(Body::Mars, Body::Earth, t, Correction::Apparent)
        .unwrap();
    let a = sidereal::sidereal_position_invariable_plane(&s, Ayanamsha::Lahiri, epoch).unwrap();
    let b = sidereal::sidereal_position_fixed_ecliptic(&s, Ayanamsha::Lahiri, epoch).unwrap();
    let d = ((a.longitude_deg - b.longitude_deg + 180.0).rem_euclid(360.0) - 180.0).abs();
    assert!(d < 0.2, "{d}");
}
