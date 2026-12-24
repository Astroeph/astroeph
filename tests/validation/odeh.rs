//! Odeh's crescent criterion against his own Table VI (Experimental
//! Astronomy 18 (2004) 39–64): place, JD of the best time, and his
//! topocentric ARCV, |DAZ|, ARCL (°, 0.1), W (″) and V.

use astroeph::visibility::OdehZone;
use astroeph::{Engine, Place, Time, TimeScale};

#[test]
fn odeh_table_vi_rows() {
    let path = crate::data_file();
    let eph = Engine::load_file(&path).expect("open kernel");
    // (record, east long, lat, elevation m, JD, ARCV, DAZ, ARCL, W″, V)
    let rows = [
        (
            598,
            -9.5,
            51.7,
            50.0,
            2_452_762.360,
            10.2,
            9.6,
            14.0,
            26.0,
            5.65,
        ),
        (
            547,
            35.5,
            30.4,
            1735.0,
            2_452_496.206,
            10.5,
            6.7,
            12.4,
            23.0,
            5.67,
        ),
        (
            657,
            51.0,
            32.8,
            2100.0,
            2_453_116.155,
            11.1,
            3.1,
            11.5,
            18.0,
            5.75,
        ),
        (
            491,
            39.7,
            -4.0,
            0.0,
            2_452_200.148,
            11.1,
            0.7,
            11.1,
            18.0,
            5.83,
        ),
    ];
    for (rec, lon, lat, ele, jd, arcv, daz, arcl, w, v) in rows {
        let obs = Place::new(lat, lon, ele).unwrap();
        let t = Time::from_jd(TimeScale::UT1, jd, 0.0).unwrap();
        let o = eph.odeh_crescent(&obs, t).unwrap();
        let tag = format!("record {rec}: {o:?}");
        // Table values are rounded to 0.1° (and the JD to 0.001 d ≈ 0.4′ of
        // altitude change).
        assert!((o.arcv_deg - arcv).abs() < 0.12, "{tag}");
        assert!((o.daz_deg.abs() - daz).abs() < 0.12, "{tag}");
        assert!((o.arcl_deg - arcl).abs() < 0.12, "{tag}");
        assert!((o.width_arcmin * 60.0 - w).abs() < 1.5, "{tag}");
        assert!((o.v - v).abs() < 0.12, "{tag}");
    }
    // Zone thresholds (Eq. 2).
    assert_eq!(OdehZone::from_v(5.65), OdehZone::A);
    assert_eq!(OdehZone::from_v(5.649), OdehZone::B);
    assert_eq!(OdehZone::from_v(2.0), OdehZone::B);
    assert_eq!(OdehZone::from_v(-0.96), OdehZone::C);
    assert_eq!(OdehZone::from_v(-0.97), OdehZone::D);
}
