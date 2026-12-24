//! Rise, set, transit and civil twilight vs JPL Horizons.
//!
//! `tests/data/horizons_riseset.csv` holds event times computed earlier with
//! DE440, and the airless apparent elevation and hour angle Horizons gives
//! for the body at exactly those instants. The test recomputes the events
//! and checks that (1) each one is found again at the same time and (2) at
//! that time Horizons puts the body on the target altitude (rise/set) or on
//! the meridian (transits).

use astroeph::{Body, Engine, EventKind, Place, RiseSetOptions, Time, TimeScale, Twilight};

#[test]
fn rise_set_transit_match_horizons() {
    let path = crate::data_file();
    let eph = Engine::load_file(&path).expect("open kernel");
    let text = include_str!("../data/horizons_riseset.csv");
    let (mut worst_alt, mut worst_ha, mut worst_dt, mut n) = (0.0f64, 0.0f64, 0.0f64, 0);
    for line in text
        .lines()
        .filter(|l| !l.starts_with('#') && !l.is_empty())
    {
        let f: Vec<&str> = line.split(',').collect();
        let (lat, lon, h): (f64, f64, f64) = (
            f[1].parse().unwrap(),
            f[2].parse().unwrap(),
            f[3].parse().unwrap(),
        );
        let (body, opts) = match f[4] {
            "sun" => (Body::Sun, RiseSetOptions::default()),
            "civil" => (Body::Sun, RiseSetOptions::twilight(Twilight::Civil)),
            "moon" => (Body::Moon, RiseSetOptions::default()),
            "mars" => (Body::Mars, RiseSetOptions::default()),
            other => panic!("unknown tag {other}"),
        };
        let kind = match f[5] {
            "Rise" => EventKind::Rise,
            "Set" => EventKind::Set,
            "UpperTransit" => EventKind::UpperTransit,
            "LowerTransit" => EventKind::LowerTransit,
            other => panic!("unknown event {other}"),
        };
        let jd: f64 = f[6].parse().unwrap();
        let hz_alt: f64 = f[7].parse().unwrap();
        let hz_ha_deg: f64 = f[8].parse::<f64>().unwrap() * 15.0;
        let obs = Place::new(lat, lon, h).unwrap();
        let t = Time::from_jd(TimeScale::TT, jd, 0.0).unwrap();
        // Find the event again in a window around it.
        let ev = eph
            .rise_set(
                body,
                &obs,
                t.add_seconds(-3600.0).unwrap(),
                t.add_seconds(3600.0).unwrap(),
                &opts,
            )
            .unwrap();
        let e = ev
            .iter()
            .filter(|e| e.kind == kind)
            .min_by(|a, b| {
                let da = (a.time.tdb_seconds() - t.tdb_seconds()).abs();
                let db = (b.time.tdb_seconds() - t.tdb_seconds()).abs();
                da.total_cmp(&db)
            })
            .unwrap_or_else(|| panic!("{line}: event not found again"));
        let dt = (e.time.tdb_seconds() - t.tdb_seconds()).abs();
        worst_dt = worst_dt.max(dt);
        assert!(dt < 0.05, "{line}: moved by {dt} s");
        match kind {
            EventKind::Rise | EventKind::Set => {
                // Our altitude at the event is the target; Horizons agrees.
                let d = (e.horizontal.altitude_deg - hz_alt).abs() * 3600.0;
                worst_alt = worst_alt.max(d);
                assert!(d < 1.0, "{line}: altitude differs by {d}″");
            }
            _ => {
                let target = if kind == EventKind::UpperTransit {
                    0.0
                } else {
                    180.0
                };
                let d = ((hz_ha_deg - target + 540.0).rem_euclid(360.0) - 180.0).abs() * 3600.0;
                worst_ha = worst_ha.max(d);
                // ~1.4″ is UT1/polar-motion detail (Horizons uses daily EOP).
                assert!(d < 3.0, "{line}: hour angle differs by {d}″");
            }
        }
        n += 1;
    }
    eprintln!(
        "{n} events: altitude ≤ {worst_alt:.3}″, hour angle ≤ {worst_ha:.3}″, re-found within {worst_dt:.4} s"
    );
    assert!(n > 150);
}

/// The one-event search finds the same event as the full search, for the
/// Sun, Moon and Mars, all four kinds, from the equator to near the polar
/// circles (where it must fall back to the full search) and in twilight.
#[cfg(any(feature = "embedded", feature = "embedded-long"))]
#[test]
fn next_event_matches_full_search() {
    let eph = Engine::load_built_in().expect("embedded data");
    let kinds = [
        EventKind::Rise,
        EventKind::Set,
        EventKind::UpperTransit,
        EventKind::LowerTransit,
    ];
    let mut worst = 0.0f64;
    let mut n = 0;
    for i in 0..600u32 {
        // Spread over latitudes −68°..68°, longitudes and 1900–2100.
        let lat = -68.0 + f64::from(i * 37 % 137);
        let lon = -180.0 + f64::from(i * 53 % 360);
        let obs = Place::new(lat, lon, f64::from(i % 3) * 400.0).unwrap();
        let after =
            Time::from_jd(TimeScale::UT1, 2_415_020.5 + f64::from(i) * 121.73, 0.0).unwrap();
        let (body, opts) = match i % 4 {
            0 => (Body::Sun, RiseSetOptions::default()),
            1 => (Body::Moon, RiseSetOptions::default()),
            2 => (Body::Mars, RiseSetOptions::default()),
            _ => (Body::Sun, RiseSetOptions::twilight(Twilight::Civil)),
        };
        for kind in kinds {
            let fast = eph.next_rise_set(body, &obs, after, kind, &opts).unwrap();
            // Full search over growing windows up to 400 days.
            let mut full = None;
            let mut start = after;
            for _ in 0..200 {
                let end = start.add_seconds(2.0 * 86_400.0).unwrap();
                full = eph
                    .rise_set(body, &obs, start, end, &opts)
                    .unwrap()
                    .into_iter()
                    .find(|e| e.kind == kind);
                if full.is_some() {
                    break;
                }
                start = end;
            }
            match (fast, full) {
                (Some(a), Some(b)) => {
                    let dt = (a.time.tdb_seconds() - b.time.tdb_seconds()).abs();
                    assert!(
                        dt < 0.05,
                        "{body:?} {kind:?} lat {lat} at {i}: {dt} s apart"
                    );
                    assert!(a.time.tdb_seconds() >= after.tdb_seconds());
                    worst = worst.max(dt);
                    n += 1;
                }
                (None, None) => {}
                (a, b) => panic!("{body:?} {kind:?} lat {lat} at {i}: {a:?} vs {b:?}"),
            }
        }
    }
    eprintln!("next event vs full search: {n} events, worst {worst:.4} s");
    assert!(n > 2000);
}
