//! ΔT models belong to one engine each.

mod common;

use astroeph::riseset::EventKind;
use astroeph::*;

#[test]
fn a_fixed_delta_t() {
    let m = DeltaTModel::fixed(70.6).unwrap();
    let t = Time::from_jd(TimeScale::TT, 2_460_000.5, 0.0).unwrap();
    let d = m.at(t);
    assert_eq!(
        (d.seconds, d.uncertainty_seconds, d.source),
        (70.6, 0.0, DeltaTSource::User)
    );
    let (a, b) = t.ut1_jd_with(&m);
    assert!(((a - 2_460_000.5) + b + 70.6 / 86_400.0).abs() < 1e-12);
    let u = Time::from_ut1_jd_with(2_460_000.5, 0.0, &m).unwrap();
    let (x, y) = u.tt_jd();
    assert!(((x - 2_460_000.5) + y - 70.6 / 86_400.0).abs() < 1e-12);
    assert!(DeltaTModel::fixed(f64::NAN).is_err());
    assert!(DeltaTModel::fixed(1e7).is_err());
}

#[test]
fn another_tidal_acceleration() {
    // −0.91072 (ṅ + 26) u², u in centuries from 1955.
    let m = DeltaTModel::with_tidal_acceleration(-25.858).unwrap();
    let now = Time::from_jd(TimeScale::TT, 2_460_000.5, 0.0).unwrap();
    let old = Time::from_calendar(TimeScale::TT, -1000, 1, 1, 0, 0, 0.0, Calendar::Julian).unwrap();
    let change = m.at(old).seconds - old.delta_t().seconds;
    assert!(
        (change + 0.91072 * 0.142 * 29.55 * 29.55).abs() < 0.1,
        "{change}"
    );
    assert_eq!(m.at(now), now.delta_t());
    assert!(DeltaTModel::with_tidal_acceleration(f64::NAN).is_err());
    assert!(DeltaTModel::with_tidal_acceleration(5.0).is_err());
}

#[test]
fn each_engine_has_its_own() {
    let plain = Engine::load_file(common::data_file()).unwrap();
    let mut other = Engine::load_file(common::data_file()).unwrap();
    let ktm = Place::new(27.7172, 85.324, 1400.0).unwrap();
    let t = Time::from_utc(2020, 6, 1, 6, 0, 0.0).unwrap();
    let look = |e: &Engine| {
        let rise = e
            .next_rise_set(Body::Sun, &ktm, t, EventKind::Rise, &Default::default())
            .unwrap()
            .unwrap();
        let houses = e
            .houses_at(&ktm, t, HouseSystem::Placidus, Zodiac::Tropical)
            .unwrap();
        let moon = e.altitude_azimuth(Body::Moon, &ktm, t).unwrap();
        (rise.time.tdb_seconds(), houses, moon)
    };
    let before = look(&plain);
    let hour = t.delta_t().seconds + 3600.0;
    other.set_delta_t_model(DeltaTModel::fixed(hour).unwrap());
    assert_eq!(other.delta_t(t).seconds, hour);
    // The Earth is an hour behind: the Sun rises about an hour later.
    let (rise, houses, moon) = look(&other);
    assert!(
        (rise - before.0 - 3600.0).abs() < 15.0,
        "{}",
        rise - before.0
    );
    let turn = coords::angle_difference(before.1.angles.armc_deg, houses.angles.armc_deg);
    assert!((turn - 15.041).abs() < 0.001, "{turn}");
    assert_ne!(moon, before.2);
    // The first engine is unchanged, and so is the second once reset.
    assert_eq!(look(&plain), before);
    other.set_delta_t_model(DeltaTModel::BUILT_IN);
    assert_eq!(look(&other), before);
}

#[test]
fn a_failed_file_leaves_the_engine_as_it_was() {
    let mut e = Engine::load_file(common::data_file()).unwrap();
    let t = Time::J2000;
    let before = e.state(Body::Mars, Body::Sun, t).unwrap();
    assert!(e.add_bytes(vec![0u8; 4096]).is_err());
    assert!(e.add_file("no-such-file.aeph").is_err());
    assert_eq!(e.state(Body::Mars, Body::Sun, t).unwrap(), before);
}
