//! Equation of time vs Meeus example 28.a (1992 Oct 13, 0h TD: +13m42.6s)
//! and its known yearly extremes.

use astroeph::{Calendar, Engine, Time, TimeScale};

#[test]
fn equation_of_time_matches_meeus() {
    let path = crate::data_file();
    let eph = Engine::load_file(&path).expect("open kernel");
    let t =
        Time::from_calendar(TimeScale::TT, 1992, 10, 13, 0, 0, 0.0, Calendar::Gregorian).unwrap();
    let e = eph.equation_of_time(t).unwrap();
    assert!((e - 822.6).abs() < 1.0, "{e}");
    // Extremes in 2026: about −14m10s (mid-February), +16m25s (early November).
    let mut lo = f64::MAX;
    let mut hi = f64::MIN;
    for d in 0..365 {
        let t = Time::from_jd(TimeScale::TT, 2_461_041.5 + d as f64, 0.0).unwrap();
        let e = eph.equation_of_time(t).unwrap();
        lo = lo.min(e);
        hi = hi.max(e);
    }
    assert!((lo + 850.0).abs() < 15.0, "{lo}");
    assert!((hi - 985.0).abs() < 15.0, "{hi}");
    // Local apparent time = local mean time + E.
    let lat = eph.local_apparent_time(t, 85.324).unwrap();
    let lmt = eph.local_mean_time(t, 85.324).unwrap();
    assert!(((lat - lmt) * 3600.0 - e).abs() < 1e-6);
}
