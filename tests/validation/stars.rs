//! Star apparent places vs J. Meeus, *Astronomical Algorithms* 2nd ed.
//! (1998), example 23.a (θ Persei, 2028 Nov 13.19 TD: α = 2h46m14.390s,
//! δ = +49°21′07.45″). Meeus omits light deflection and uses IAU 1980
//! nutation, so agreement to ~0.1″ is expected. Also checks that the True
//! Chitra ayanamsha puts Spica at 180°.

use astroeph::stars::{Star, named};
use astroeph::{Engine, Frame, FrameRotation, Time, TimeScale, Zodiac};

#[test]
fn star_places() {
    let path = crate::data_file();
    let eph = Engine::load_file(&path).expect("open kernel");
    let dec0: f64 = 49.0 + 13.0 / 60.0 + 42.48 / 3600.0;
    let star = Star {
        ra_deg: (2.0 + 44.0 / 60.0 + 11.986 / 3600.0) * 15.0,
        dec_deg: dec0,
        epoch_jd: 2_451_545.0,
        pm_ra_mas_yr: 0.03425 * 15.0 * 1000.0 * dec0.to_radians().cos(),
        pm_dec_mas_yr: -89.5,
        parallax_mas: 0.0,
        radial_velocity_km_s: 0.0,
    };
    let t = Time::from_jd(TimeScale::TT, 2_462_088.69, 0.0).unwrap();
    let s =
        FrameRotation::new(Frame::TrueEquatorOfDate, t).apply(&eph.observe_star(&star, t).unwrap());
    let astroeph::coords::Spherical {
        longitude_deg: ra,
        latitude_deg: dec,
        ..
    } = s.spherical();
    let d_ra = (ra / 15.0 * 3600.0 - (2.0 * 3600.0 + 46.0 * 60.0 + 14.390))
        * 15.0
        * dec.to_radians().cos();
    let d_dec = dec * 3600.0 - (49.0 * 3600.0 + 21.0 * 60.0 + 7.45);
    assert!(d_ra.abs() < 0.1 && d_dec.abs() < 0.1, "{d_ra}″ {d_dec}″");

    let spica = named("Spica").unwrap().star;
    let t = Time::from_utc(2026, 12, 12, 9, 0, 0.0).unwrap();
    let a = eph.star_ayanamsha(&spica, 180.0, t).unwrap();
    let lon = eph.star_longitude(&spica, t, Zodiac::Sidereal(a)).unwrap();
    assert!((lon - 180.0).abs() < 1e-8, "{lon}");
}

#[test]
fn a_star_with_a_value_that_is_no_number_is_an_error() {
    let eph = Engine::load_file(crate::data_file()).expect("open kernel");
    let good = named("Spica").unwrap().star;
    assert!(eph.observe_star(&good, Time::J2000).is_ok());
    let change: [fn(&mut Star, f64); 7] = [
        |s, v| s.ra_deg = v,
        |s, v| s.dec_deg = v,
        |s, v| s.pm_ra_mas_yr = v,
        |s, v| s.pm_dec_mas_yr = v,
        |s, v| s.parallax_mas = v,
        |s, v| s.radial_velocity_km_s = v,
        |s, v| s.epoch_jd = v,
    ];
    for f in change {
        for v in [f64::NAN, f64::INFINITY] {
            let mut star = good;
            f(&mut star, v);
            let e = eph.observe_star(&star, Time::J2000);
            assert_eq!(e, Err(astroeph::Error::NotFinite));
        }
    }
    // Finite, but not a place.
    for v in [1e-300, 1e308] {
        let star = Star {
            parallax_mas: 1e-300,
            radial_velocity_km_s: v,
            ..good
        };
        assert!(eph.observe_star(&star, Time::J2000).is_err());
    }
}
