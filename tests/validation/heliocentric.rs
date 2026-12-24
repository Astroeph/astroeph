//! Heliocentric longitude crossings: the Earth reaches heliocentric 180°
//! within minutes of the March equinox (the geocentric apparent Sun at 0°;
//! they differ by aberration, ≈ 20.5″ ≈ 8 min of solar motion, and light
//! time); Mercury (period 88 days) passes heliocentric 0° four times a
//! year.

use astroeph::events::{Season, Zodiac};
use astroeph::*;

#[test]
fn earth_and_mercury_heliocentric_crossings() {
    let path = crate::data_file();
    let eph = Engine::load_file(&path).expect("open kernel");
    let a = Time::from_utc(2026, 1, 1, 0, 0, 0.0).unwrap();
    let b = Time::from_utc(2027, 1, 1, 0, 0, 0.0).unwrap();
    let earth = eph
        .heliocentric_longitude_crossings(Body::Earth, 180.0, a, b, Zodiac::Tropical)
        .unwrap();
    assert_eq!(earth.len(), 1);
    let eq = eph
        .seasons(a, b)
        .unwrap()
        .into_iter()
        .find(|e| e.season == Season::MarchEquinox)
        .unwrap()
        .at;
    let dt = (earth[0].time.tdb_seconds() - eq.time.tdb_seconds()) / 60.0;
    assert!((5.0..12.0).contains(&dt.abs()), "{dt} min");
    let merc = eph
        .heliocentric_longitude_crossings(Body::Mercury, 0.0, a, b, Zodiac::Tropical)
        .unwrap();
    assert!((4..=5).contains(&merc.len()), "{}", merc.len());
    for e in &merc {
        let l = eph
            .heliocentric_longitude(Body::Mercury, e.time, Zodiac::Tropical)
            .unwrap();
        assert!(l.min(360.0 - l) < 1e-6, "{l}");
    }
    assert!(
        eph.heliocentric_longitude(Body::Moon, a, Zodiac::Tropical)
            .is_err()
    );
}

#[test]
fn gauquelin_sector_of_the_sun() {
    use astroeph::riseset::{EventKind, RiseSetOptions};
    let path = crate::data_file();
    let eph = Engine::load_file(&path).expect("open kernel");
    let ktm = Place::new(27.7172, 85.324, 0.0).unwrap();
    let a = Time::from_utc(2026, 6, 1, 0, 0, 0.0).unwrap();
    let b = Time::from_utc(2026, 6, 2, 0, 0, 0.0).unwrap();
    let opts = RiseSetOptions {
        refraction: riseset::Refraction::None,
        limb: riseset::Limb::Center,
        horizon_altitude_deg: 0.0,
    };
    let ev = eph.rise_set(Body::Sun, &ktm, a, b, &opts).unwrap();
    for e in ev {
        let s = eph.gauquelin_sector(Body::Sun, &ktm, e.time).unwrap();
        let want: f64 = match e.kind {
            EventKind::Rise => 1.0,
            EventKind::UpperTransit => 10.0,
            EventKind::Set => 19.0,
            EventKind::LowerTransit => 28.0,
        };
        // Rising may come out as 36.99… (just before) or 1.0.
        let d = (s - want).abs().min((s - want - 36.0).abs());
        assert!(d < 1e-3, "{:?}: {s}", e.kind);
    }
}

#[test]
fn house_positions_match_cusps_for_ecliptic_points() {
    use astroeph::houses::HouseSystem;
    let path = crate::data_file();
    let eph = Engine::load_file(&path).expect("open kernel");
    let ktm = Place::new(27.7172, 85.324, 0.0).unwrap();
    // The Sun is on the ecliptic (latitude < 1″). Whenever its mundane house
    // position crosses a whole number k, it must stand on cusp k of that
    // system (to the small effect of topocentric parallax, ≤ 9″).
    let t0 = Time::from_utc(2026, 3, 10, 0, 0, 0.0).unwrap();
    for sys in [
        HouseSystem::Placidus,
        HouseSystem::Regiomontanus,
        HouseSystem::Campanus,
    ] {
        let pos = |m: f64| {
            let t = t0.add_seconds(m * 60.0).unwrap();
            eph.house_position(Body::Sun, &ktm, t, sys).unwrap()
        };
        let mut found = 0;
        let mut prev = pos(0.0);
        let mut m = 0.0;
        while m < 1440.0 {
            let next = pos(m + 4.0);
            // Houses decrease with time (12 → 11 → 10 …); a whole number lies
            // between prev and next unless wrapping 1 → 12.
            if prev.floor() != next.floor() && (prev - next).abs() < 6.0 {
                let k = prev.floor().max(next.floor());
                let (mut a, mut b) = (m, m + 4.0);
                for _ in 0..30 {
                    let c = 0.5 * (a + b);
                    if (pos(c) >= k) == (prev >= k) {
                        a = c;
                    } else {
                        b = c;
                    }
                }
                let t = t0.add_seconds(a * 60.0).unwrap();
                let lon = eph
                    .longitude(Body::Sun, t, events::Zodiac::Tropical)
                    .unwrap();
                let cusp = eph
                    .houses_at(&ktm, t, sys, events::Zodiac::Tropical)
                    .unwrap()
                    .cusps_deg[k as usize - 1];
                let d = ((lon - cusp + 180.0).rem_euclid(360.0) - 180.0).abs();
                assert!(d < 0.005, "{sys:?} cusp {k}: Sun {lon} cusp {cusp}");
                found += 1;
            }
            prev = next;
            m += 4.0;
        }
        assert!(found >= 11, "{sys:?}: {found} cusp crossings");
    }
}
