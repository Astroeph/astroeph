//! The one-call helpers (`position`, eclipse details at a moment, local
//! clock time, cusp speeds, angle helpers) against the validated functions
//! they are built on and against known events.

#[cfg(any(feature = "embedded", feature = "embedded-long"))]
use astroeph::eclipses::{LunarEclipseKind, ShadowEnlargement, SolarEclipseKind};
use astroeph::*;

#[test]
fn local_clock_time() {
    // Nepal is 5 h 45 min ahead of UTC.
    let t = Time::from_local(2026, 12, 16, 2, 30, 15.25, 5.75).unwrap();
    assert_eq!(t, Time::from_utc(2026, 12, 15, 20, 45, 15.25).unwrap());
    let d = t.to_local(5.75).unwrap();
    assert_eq!((d.year, d.month, d.day), (2026, 12, 16));
    assert_eq!((d.hour, d.minute), (2, 30));
    assert!((d.second - 15.25).abs() < 1e-6);
    // West of Greenwich, across a year end.
    let t = Time::from_local(2025, 12, 31, 20, 0, 0.0, -5.0).unwrap();
    assert_eq!(t, Time::from_utc(2026, 1, 1, 1, 0, 0.0).unwrap());
    // The leap second of 2016-12-31 23:59:60 UTC, read in Nepal.
    let t = Time::from_local(2017, 1, 1, 5, 44, 60.5, 5.75).unwrap();
    assert_eq!(t, Time::from_utc(2016, 12, 31, 23, 59, 60.5).unwrap());
    let d = t.to_local(5.75).unwrap();
    assert_eq!((d.day, d.hour, d.minute), (1, 5, 44));
    assert!((d.second - 60.5).abs() < 1e-6);
    // Second 60 without a leap second, and bad offsets.
    assert!(Time::from_local(2018, 1, 1, 5, 44, 60.0, 5.75).is_err());
    assert!(Time::from_local(2018, 1, 1, 5, 44, 0.0, f64::NAN).is_err());
    assert!(Time::from_local(2018, 1, 1, 5, 44, 0.0, 25.0).is_err());
    // Before 1961: the clock follows UT1. Also across the 1961 start.
    let t = Time::from_local(1950, 3, 1, 4, 0, 30.0, 5.5).unwrap();
    let ut = Time::from_calendar(
        TimeScale::UT1,
        1950,
        2,
        28,
        22,
        30,
        30.0,
        Calendar::Gregorian,
    );
    assert_eq!(t, ut.unwrap());
    for (y, h) in [(1950, 4), (1961, 3), (1961, 9), (-500, 23)] {
        let t = Time::from_local(y, 1, 1, h, 59, 30.0, 5.75).unwrap();
        let d = t.to_local(5.75).unwrap();
        assert_eq!((d.year, d.month, d.day), (y, 1, 1));
        assert_eq!((d.hour, d.minute), (h, 59));
        assert!((d.second - 30.0).abs() < 1e-4, "{y}: {}", d.second);
    }
}

#[test]
fn angle_helpers() {
    use astroeph::coords::{angle_difference, midpoint, normalize_degrees};
    assert_eq!(normalize_degrees(-10.0), 350.0);
    assert_eq!(normalize_degrees(720.0), 0.0);
    assert_eq!(normalize_degrees(-1e-20), 0.0);
    assert_eq!(angle_difference(5.0, 355.0), 10.0);
    assert_eq!(angle_difference(355.0, 5.0), -10.0);
    assert_eq!(angle_difference(180.0, 0.0), -180.0);
    assert_eq!(midpoint(350.0, 20.0), 5.0);
    assert_eq!(midpoint(20.0, 350.0), 5.0);
    assert_eq!(midpoint(0.0, 180.0), 270.0);
}

#[test]
fn body_names() {
    assert_eq!(Body::Mars.name(), "Mars");
    assert_eq!(Body::Naif(499).to_string(), "Mars");
    assert_eq!(Body::Naif(2_002_060).to_string(), "Chiron");
    assert_eq!(Body::Naif(2_000_433).to_string(), "Eros");
    assert_eq!(Body::Naif(2_000_434).to_string(), "NAIF 2000434");
    assert_eq!(VERSION, env!("CARGO_PKG_VERSION"));
}

#[test]
fn cusp_speeds_match_later_charts() {
    use astroeph::coords::angle_difference;
    let t = Time::from_utc(2026, 12, 15, 6, 0, 0.0).unwrap();
    let later = t.add_seconds(1.0).unwrap();
    let eph = Engine::load_file(crate::data_file()).unwrap();
    let ktm = Place::new(27.7172, 85.324, 0.0).unwrap();
    for s in HouseSystem::ALL {
        let v = eph.house_speeds_at(&ktm, t, s, Zodiac::Tropical).unwrap();
        let a = eph.houses_at(&ktm, t, s, Zodiac::Tropical).unwrap();
        let b = eph.houses_at(&ktm, later, s, Zodiac::Tropical).unwrap();
        for i in 0..12 {
            let d = angle_difference(b.cusps_deg[i], a.cusps_deg[i]) * 86_400.0;
            assert!(
                (d - v.cusps_deg_day[i]).abs() < 0.05,
                "{} cusp {}",
                s.name(),
                i + 1
            );
        }
        // The sky turns 360.9856° per day.
        assert!((v.angles.armc_deg_day - 360.9856).abs() < 1e-3);
    }
}

#[cfg(any(feature = "embedded", feature = "embedded-long"))]
#[test]
fn position_matches_its_parts() {
    let eph = Engine::load_built_in().unwrap();
    let ktm = Place::new(27.7172, 85.324, 1400.0).unwrap();
    let bodies = [
        Body::Sun,
        Body::Moon,
        Body::Mercury,
        Body::Venus,
        Body::Mars,
        Body::Jupiter,
        Body::Saturn,
        Body::Uranus,
        Body::Neptune,
        Body::Pluto,
    ];
    for k in 0..40 {
        let t = Time::from_utc(1900 + 6 * k, 3, 1 + (k as u32) % 28, 5, 0, 0.0)
            .or_else(|_| Time::from_jd(TimeScale::TT, 2_415_020.5 + 2000.0 * f64::from(k), 0.0))
            .unwrap();
        for z in [Zodiac::Tropical, Zodiac::Sidereal(Ayanamsha::Lahiri)] {
            let lon = eph.longitudes(&bodies, t, z).unwrap();
            let here = eph.positions_at(&bodies, &ktm, t, z).unwrap();
            for (i, p) in eph.positions(&bodies, t, z).unwrap().iter().enumerate() {
                let s = eph
                    .observe(bodies[i], Body::Earth, t, Correction::Apparent)
                    .unwrap()
                    .to_frame(Frame::TrueEclipticOfDate, t);
                assert_eq!(p.longitude_deg, lon[i]);
                assert_eq!(p.latitude_deg, s.spherical().latitude_deg);
                assert_eq!(p.distance_au, s.distance_au());
                assert_eq!(p.retrograde, p.longitude_speed_deg_day < 0.0);
                // Right ascension and declination, in either zodiac.
                let e = eph
                    .observe(bodies[i], Body::Earth, t, Correction::Apparent)
                    .unwrap()
                    .to_frame(Frame::TrueEquatorOfDate, t)
                    .ra_dec();
                let ra = coords::angle_difference(p.right_ascension_deg, e.right_ascension_deg);
                assert!(ra.abs() < 1e-9 && (p.declination_deg - e.declination_deg).abs() < 1e-9);
                // Speeds against a difference over half an hour. Not within
                // 1° of the Sun: light passing behind its disc is bent so
                // unevenly that even half an hour is too long.
                if i > 0 && coords::angle_difference(lon[i], lon[0]).abs() < 1.0 {
                    continue;
                }
                let at = |h: f64| {
                    let t = t.add_seconds(h).unwrap();
                    let s = eph
                        .observe(bodies[i], Body::Earth, t, Correction::Apparent)
                        .unwrap()
                        .to_frame(Frame::TrueEclipticOfDate, t);
                    let lon = eph.longitude(bodies[i], t, z).unwrap();
                    (lon, s.spherical().latitude_deg, s.distance_au())
                };
                let (a, b) = (at(-900.0), at(900.0));
                let dl = coords::angle_difference(b.0, a.0) * 48.0;
                assert!(
                    (p.longitude_speed_deg_day - dl).abs() < 1e-4,
                    "{}",
                    bodies[i]
                );
                assert!((p.latitude_speed_deg_day - (b.1 - a.1) * 48.0).abs() < 1e-4);
                assert!((p.distance_speed_au_day - (b.2 - a.2) * 48.0).abs() < 1e-7);
                // From the surface the Moon shifts by about 1° at most.
                let shift = coords::angle_difference(here[i].longitude_deg, p.longitude_deg);
                assert!(shift.abs() < 1.1);
            }
        }
    }
    let t = Time::from_utc(2026, 1, 1, 0, 0, 0.0).unwrap();
    assert!(eph.position(Body::Earth, t, Zodiac::Tropical).is_err());
}

#[cfg(any(feature = "embedded", feature = "embedded-long"))]
#[test]
fn retrograde_flips_at_stations() {
    let eph = Engine::load_built_in().unwrap();
    let a = Time::from_utc(2025, 1, 1, 0, 0, 0.0).unwrap();
    let b = Time::from_utc(2027, 1, 1, 0, 0, 0.0).unwrap();
    let z = Zodiac::Tropical;
    let stations = eph.stations(Body::Mercury, a, b, z).unwrap();
    assert!(stations.len() >= 12);
    for s in stations {
        let at = |h: f64| {
            let t = s.at.time.add_seconds(h * 3600.0).unwrap();
            eph.position(Body::Mercury, t, z).unwrap().retrograde
        };
        assert_eq!((at(-1.0), at(1.0)), (!s.retrograde, s.retrograde));
    }
}

#[cfg(any(feature = "embedded", feature = "embedded-long"))]
#[test]
fn eclipse_details_follow_the_eclipse() {
    let eph = Engine::load_built_in().unwrap();
    // Total solar eclipse of 2024 April 8 from Dallas.
    let dallas = Place::new(32.7767, -96.797, 130.0).unwrap();
    let a = Time::from_utc(2024, 4, 1, 0, 0, 0.0).unwrap();
    let b = Time::from_utc(2024, 4, 20, 0, 0, 0.0).unwrap();
    let e = eph.solar_eclipses_at(&dallas, a, b).unwrap()[0];
    let d = eph
        .solar_eclipse_details_at(&dallas, e.maximum.time)
        .unwrap();
    assert_eq!(d.kind, Some(SolarEclipseKind::Total));
    assert!((d.magnitude - e.magnitude).abs() < 1e-9);
    assert_eq!(d.obscuration, 1.0);
    assert!(d.diameter_ratio > 1.0);
    assert!((d.sun_altitude_deg - e.sun_altitude_deg).abs() < 1e-9);
    let astroeph::eclipses::EclipsePhase { begin: c2, end: c3 } = e.central.unwrap();
    for (c, before, after) in [
        (e.partial.begin, None, Some(SolarEclipseKind::Partial)),
        (
            c2,
            Some(SolarEclipseKind::Partial),
            Some(SolarEclipseKind::Total),
        ),
        (
            c3,
            Some(SolarEclipseKind::Total),
            Some(SolarEclipseKind::Partial),
        ),
        (e.partial.end, Some(SolarEclipseKind::Partial), None),
    ] {
        let kind = |dt: f64| {
            let t = c.time.add_seconds(dt).unwrap();
            eph.solar_eclipse_details_at(&dallas, t).unwrap().kind
        };
        assert_eq!((kind(-1.0), kind(1.0)), (before, after));
    }
    let none = eph.solar_eclipse_details_at(&dallas, a).unwrap();
    assert_eq!(
        (none.kind, none.magnitude, none.obscuration),
        (None, 0.0, 0.0)
    );

    // Total lunar eclipse of 2025 September 7.
    let rule = ShadowEnlargement::Danjon;
    let a = Time::from_utc(2025, 9, 1, 0, 0, 0.0).unwrap();
    let b = Time::from_utc(2025, 9, 15, 0, 0, 0.0).unwrap();
    let e = eph.lunar_eclipses(a, b, rule).unwrap()[0];
    let d = eph.lunar_eclipse_details(e.greatest.time, rule).unwrap();
    assert_eq!(d.kind, Some(LunarEclipseKind::Total));
    assert!((d.umbral_magnitude - e.umbral_magnitude).abs() < 1e-9);
    assert!((d.penumbral_magnitude - e.penumbral_magnitude).abs() < 1e-9);
    for (c, before, after) in [
        (e.penumbral.begin, None, Some(LunarEclipseKind::Penumbral)),
        (
            e.partial.unwrap().begin,
            Some(LunarEclipseKind::Penumbral),
            Some(LunarEclipseKind::Partial),
        ),
        (
            e.total.unwrap().begin,
            Some(LunarEclipseKind::Partial),
            Some(LunarEclipseKind::Total),
        ),
        (e.penumbral.end, Some(LunarEclipseKind::Penumbral), None),
    ] {
        let kind = |dt: f64| {
            let t = c.time.add_seconds(dt).unwrap();
            eph.lunar_eclipse_details(t, rule).unwrap().kind
        };
        assert_eq!((kind(-1.0), kind(1.0)), (before, after));
    }
}

#[test]
fn sidereal_houses_are_shifted_tropical_ones() {
    let eph = Engine::load_file(crate::data_file()).unwrap();
    let ktm = Place::new(27.7172, 85.324, 1400.0).unwrap();
    let t = Time::from_utc(2026, 12, 15, 6, 0, 0.0).unwrap();
    let shift = Ayanamsha::Lahiri.value(t).unwrap().true_deg;
    let st = eph.sidereal_time(t, ktm.longitude_deg).unwrap();
    for s in HouseSystem::ALL.into_iter().chain([HouseSystem::Sunshine]) {
        let a = eph.houses_at(&ktm, t, s, Zodiac::Tropical).unwrap();
        let b = eph
            .houses_at(&ktm, t, s, Zodiac::Sidereal(Ayanamsha::Lahiri))
            .unwrap();
        let moved = |x: f64, y: f64| (coords::angle_difference(x, y) - shift).abs() < 1e-9;
        assert!(moved(a.angles.ascendant_deg, b.angles.ascendant_deg));
        if !matches!(s, HouseSystem::WholeSign | HouseSystem::EqualAries) {
            assert!(
                (0..12).all(|i| moved(a.cusps_deg[i], b.cusps_deg[i])),
                "{s:?}"
            );
        }
        if s != HouseSystem::Sunshine {
            let c = houses::houses_from_armc(st.armc_deg, 27.7172, st.obliquity_deg, s);
            assert_eq!(a, c.unwrap());
        }
    }
    // Without the Sun it cannot be computed.
    assert!(houses::houses_from_armc(10.0, 27.7, 23.4, HouseSystem::Sunshine).is_err());
}

#[cfg(any(feature = "embedded", feature = "embedded-long"))]
#[test]
fn saros_numbers_match_nasa() {
    // Series of NASA's Five Millennium Canons (F. Espenak, J. Meeus).
    let eph = Engine::load_built_in().unwrap();
    let find = |y: i32, m: u32, d: u32| {
        let a = Time::from_calendar(TimeScale::TT, y, m, d, 0, 0, 0.0, Calendar::Gregorian);
        let a = a.unwrap();
        (a, a.add_seconds(86_400.0).unwrap())
    };
    for (y, m, d, saros) in [
        (1919, 5, 29, 136),
        (1999, 8, 11, 145),
        (2017, 8, 21, 145),
        (2024, 4, 8, 139),
        (2024, 10, 2, 144),
    ] {
        let (a, b) = find(y, m, d);
        assert_eq!(eph.solar_eclipses(a, b).unwrap()[0].saros, saros, "{y}");
    }
    for (y, m, d, saros) in [(2018, 7, 27, 129), (2024, 3, 25, 113), (2025, 9, 7, 128)] {
        let (a, b) = find(y, m, d);
        let e = eph.lunar_eclipses(a, b, ShadowEnlargement::Danjon).unwrap();
        assert_eq!(e[0].saros, saros, "{y}");
    }
}
