//! Event search vs JPL Horizons and Meeus.
//!
//! * 2026 Moon phases and seasons: at the instants we find, Horizons'
//!   apparent longitudes (Moon − Sun, or Sun) are on the target.
//! * Meeus, *Astronomical Algorithms* (1998), examples 49.a (new Moon of
//!   1977 Feb 18, JDE 2443192.65118) and 27.a (June solstice 1962,
//!   JDE 2437837.39245, from Meeus's approximate method, good to about a
//!   minute).
//!

use astroeph::{Body, Engine, MoonPhase, Season, Time, TimeScale, Zodiac};

fn jd(t: Time) -> f64 {
    let (a, b) = t.tt_jd();
    a + b
}

#[test]
fn phases_and_seasons_match_horizons_and_meeus() {
    let path = crate::data_file();
    let eph = Engine::load_file(&path).expect("open kernel");
    let y0 = Time::from_utc(2026, 1, 1, 0, 0, 0.0).unwrap();
    let y1 = Time::from_utc(2027, 1, 1, 0, 0, 0.0).unwrap();
    let mut found: Vec<(String, f64)> = Vec::new();
    for e in eph.moon_phases(y0, y1).unwrap() {
        found.push((format!("{:?}", e.phase), jd(e.at.time)));
    }
    for e in eph.seasons(y0, y1).unwrap() {
        found.push((format!("{:?}", e.season), jd(e.at.time)));
    }
    let mut n = 0;
    for line in include_str!("../data/horizons_events.csv")
        .lines()
        .filter(|l| !l.starts_with('#'))
    {
        let f: Vec<&str> = line.split(',').collect();
        let (name, t): (&str, f64) = (f[1], f[2].parse().unwrap());
        let (sun, moon): (f64, f64) = (f[3].parse().unwrap(), f[4].parse().unwrap());
        // The same event is found again at the same instant.
        let (_, ours) = found
            .iter()
            .find(|(k, j)| k == name && (j - t).abs() < 1e-3)
            .unwrap_or_else(|| panic!("{line}: not found"));
        assert!((ours - t).abs() * 86400.0 < 0.01, "{line}: moved");
        let wrap = |x: f64| (x + 540.0).rem_euclid(360.0) - 180.0;
        let (miss, rate) = match name {
            "New" => (wrap(moon - sun), 0.508),
            "FirstQuarter" => (wrap(moon - sun - 90.0), 0.508),
            "Full" => (wrap(moon - sun - 180.0), 0.508),
            "LastQuarter" => (wrap(moon - sun - 270.0), 0.508),
            "MarchEquinox" => (wrap(sun), 0.0411),
            "JuneSolstice" => (wrap(sun - 90.0), 0.0411),
            "SeptemberEquinox" => (wrap(sun - 180.0), 0.0411),
            _ => (wrap(sun - 270.0), 0.0411),
        };
        let seconds = (miss * 3600.0).abs() / rate;
        // Phases: < 0.05 s. Seasons: Horizons' ecliptic-of-date longitude
        // uses the older IAU 1976/1980 equinox, ≈ 0.05″ from IAU 2006 (≈ 1.2 s
        // of solar motion); allow 2 s.
        let limit = if rate > 0.1 { 0.05 } else { 2.0 };
        assert!(seconds < limit, "{line}: {seconds} s");
        n += 1;
    }
    assert_eq!(n, 54);

    // Meeus examples.
    let tt = |j: f64| Time::from_jd(TimeScale::TT, j, 0.0).unwrap();
    let nm = eph.moon_phases(tt(2443192.0), tt(2443193.5)).unwrap();
    assert_eq!(nm.len(), 1);
    assert_eq!(nm[0].phase, MoonPhase::New);
    assert!((jd(nm[0].at.time) - 2443192.65118).abs() * 86400.0 < 10.0);
    let js = eph.seasons(tt(2437837.0), tt(2437838.0)).unwrap();
    assert_eq!(js[0].season, Season::JuneSolstice);
    assert!((jd(js[0].at.time) - 2437837.39245).abs() * 86400.0 < 60.0);

    // Mercury has three retrograde periods in 2026: six stations, alternating.
    let st = eph
        .stations(Body::Mercury, y0, y1, Zodiac::Tropical)
        .unwrap();
    assert_eq!(st.len(), 6);
    assert!(st.windows(2).all(|w| w[0].retrograde != w[1].retrograde));
}

const DAY: f64 = 86_400.0;

fn tdb(x: f64) -> Time {
    Time::from_tdb_seconds(x).unwrap()
}

/// An ingress names the division the body is in just afterwards, and just
/// before it is in the neighbouring one, moving forward or back.
#[test]
fn ingresses_name_the_division_entered() {
    let eph = Engine::load_file(crate::data_file()).expect("open kernel");
    let a = Time::from_utc(2000, 1, 1, 0, 0, 0.0).unwrap();
    let b = Time::from_utc(2025, 6, 1, 0, 0, 0.0).unwrap();
    let mut back = 0;
    for body in [
        Body::Sun,
        Body::Mercury,
        Body::Venus,
        Body::Mars,
        Body::Saturn,
        Body::Pluto,
        Body::MeanNode,
        Body::TrueNode,
    ] {
        for (zodiac, div) in [
            (Zodiac::Tropical, 30.0),
            (Zodiac::Sidereal(astroeph::Ayanamsha::Lahiri), 360.0 / 27.0),
        ] {
            let n = (360.0_f64 / div).round() as u32;
            for i in eph.ingresses(body, div, a, b, zodiac).unwrap() {
                let x = i.at.time.tdb_seconds();
                let at = |d: f64| {
                    let lon = eph.longitude(body, tdb(x + d), zodiac).unwrap();
                    (lon / div).floor() as u32
                };
                assert_eq!(at(1.0), i.index, "{body:?} {i:?}");
                let from = if i.direct { n - 1 } else { 1 };
                assert_eq!(at(-1.0), (i.index + from) % n, "{body:?} {i:?}");
                back += u32::from(!i.direct);
            }
        }
    }
    assert!(back > 100, "{back}");
    // 2025 March 30: Mercury moves back from Aries into Pisces.
    let last = eph
        .ingresses(
            Body::Mercury,
            30.0,
            Time::from_utc(2025, 3, 29, 0, 0, 0.0).unwrap(),
            Time::from_utc(2025, 3, 31, 0, 0, 0.0).unwrap(),
            Zodiac::Tropical,
        )
        .unwrap();
    assert_eq!(last.len(), 1);
    assert!(last[0].index == 11 && !last[0].direct, "{last:?}");
}

/// A planet passes a longitude just short of its station twice within
/// hours: both passages are found, wherever the samples fall.
#[test]
fn both_crossings_beside_a_station() {
    let eph = Engine::load_file(crate::data_file()).expect("open kernel");
    let a = Time::from_utc(1990, 1, 1, 0, 0, 0.0).unwrap();
    let b = Time::from_utc(2005, 1, 1, 0, 0, 0.0).unwrap();
    let mut n = 0;
    for body in [Body::Mercury, Body::Venus, Body::Mars, Body::Saturn] {
        for s in eph.stations(body, a, b, Zodiac::Tropical).unwrap() {
            let x = s.at.time.tdb_seconds();
            for hours in [1.0, 4.0, 9.0] {
                let t = tdb(x + hours * 3600.0);
                let target = eph.longitude(body, t, Zodiac::Tropical).unwrap();
                // From the station in the first step to it in the last.
                for before in [0.6, 1.25, 3.9] {
                    let (from, to) = (tdb(x - before * DAY), tdb(x + (4.5 - before) * DAY));
                    let found = eph
                        .longitude_crossings(body, target, from, to, Zodiac::Tropical)
                        .unwrap();
                    assert_eq!(found.len(), 2, "{body:?} {s:?} {hours} h, {before} d");
                    let second = found[1].time.tdb_seconds() - x;
                    assert!((second - hours * 3600.0).abs() < 2.0, "{second}");
                    n += 1;
                }
            }
        }
    }
    assert!(n > 1000, "{n}");
}

/// The osculating node wavers: it can turn back and on again within hours.
#[test]
fn every_station_of_the_true_node() {
    let eph = Engine::load_file(crate::data_file()).expect("open kernel");
    let a = Time::from_utc(2026, 1, 1, 0, 0, 0.0).unwrap();
    let b = Time::from_utc(2027, 1, 1, 0, 0, 0.0).unwrap();
    let found = eph
        .stations(Body::TrueNode, a, b, Zodiac::Tropical)
        .unwrap();
    // The changes of direction between samples 15 minutes apart.
    let (x0, x1) = (a.tdb_seconds(), b.tdb_seconds());
    let lon = |x: f64| {
        eph.longitude(Body::TrueNode, tdb(x), Zodiac::Tropical)
            .unwrap()
    };
    let step = 900.0;
    let lons: Vec<f64> = (0..=((x1 - x0) / step) as usize)
        .map(|i| lon(x0 + i as f64 * step))
        .collect();
    let forward: Vec<bool> = lons
        .windows(2)
        .map(|w| (w[1] - w[0] + 540.0).rem_euclid(360.0) > 180.0)
        .collect();
    let turns = forward.windows(2).filter(|w| w[0] != w[1]).count();
    assert_eq!(found.len(), turns);
    assert!(found.windows(2).all(|w| w[0].retrograde != w[1].retrograde));
}

/// `all_aspects` gives the events of `aspects` for each pair and side, to
/// the bit, in time order.
#[test]
fn all_aspects_are_those_of_each_pair() {
    let eph = Engine::load_file(crate::data_file()).expect("open kernel");
    let a = Time::from_utc(2024, 1, 1, 0, 0, 0.0).unwrap();
    let b = Time::from_utc(2026, 1, 1, 0, 0, 0.0).unwrap();
    let bodies = [
        Body::Moon,
        Body::Sun,
        Body::Mercury,
        Body::Saturn,
        Body::Neptune,
        Body::TrueNode,
    ];
    let angles = [0.0, 60.0, 135.0, 180.0];
    let mut each = Vec::new();
    for (i, &first) in bodies.iter().enumerate() {
        for &second in &bodies[i + 1..] {
            for angle in angles {
                let mut targets = vec![angle];
                if angle > 0.0 && angle < 180.0 {
                    targets.push(360.0 - angle);
                }
                for target in targets {
                    for at in eph.aspects(first, second, target, a, b).unwrap() {
                        each.push((at.time.tdb_seconds(), first, second, angle));
                    }
                }
            }
        }
    }
    each.sort_by(|p, q| p.0.total_cmp(&q.0));
    let all: Vec<_> = eph
        .all_aspects(&bodies, &angles, a, b)
        .unwrap()
        .iter()
        .map(|e| (e.at.time.tdb_seconds(), e.first, e.second, e.angle_deg))
        .collect();
    assert!(all.len() > 800, "{}", all.len());
    assert_eq!(all, each);
    let error = |bodies: &[Body], angles: &[f64]| eph.all_aspects(bodies, angles, a, b).is_err();
    assert!(error(&bodies, &[200.0]) && error(&bodies, &[f64::NAN]) && error(&bodies, &[-1.0]));
    assert!(eph.all_aspects(&bodies, &[90.0], b, a).is_err());
    assert!(!error(&[], &angles) && !error(&bodies[..1], &angles) && !error(&bodies, &[]));
}

/// A span that the data hold gives its events, even if it ends (or starts)
/// where they do.
#[test]
fn spans_up_to_the_end_of_the_data() {
    let eph = Engine::load_file(crate::data_file()).expect("open kernel");
    let held = |x: f64| {
        eph.longitudes(&[Body::Moon, Body::Venus], tdb(x), Zodiac::Tropical)
            .is_ok()
    };
    let place = astroeph::Place::new(27.7172, 85.324, 1400.0).unwrap();
    let venus = astroeph::occultations::OccultationTarget::Body(Body::Venus);
    let seen = astroeph::heliacal::HeliacalTarget::Body(Body::Venus);
    let coverage = eph.coverage(Body::Moon).unwrap();
    for (edge, side) in [(coverage.start, -1.0), (coverage.end, 1.0)] {
        // Where they end, from a time inside and one outside.
        let mut inside = edge.tdb_seconds() - side * 30.0 * DAY;
        let mut outside = edge.tdb_seconds() + side * 30.0 * DAY;
        assert!(held(inside) && !held(outside));
        while (outside - inside).abs() > 0.01 {
            let middle = 0.5 * (inside + outside);
            if held(middle) {
                inside = middle;
            } else {
                outside = middle;
            }
        }
        for days in [0.0, 0.01, 0.4, 1.0, 1.9] {
            let near = inside - side * days * DAY;
            let far = near - side * 40.0 * DAY;
            let (a, b) = (tdb(near.min(far)), tdb(near.max(far)));
            // In 40 days every phase comes once or twice.
            let phases = eph.moon_phases(a, b).unwrap();
            assert!((5..=6).contains(&phases.len()), "{days}: {phases:?}");
            let new = eph.aspects(Body::Moon, Body::Sun, 0.0, a, b).unwrap();
            let of = |p: &&astroeph::MoonPhaseEvent| p.phase == MoonPhase::New;
            let ours: Vec<_> = phases.iter().filter(of).map(|p| p.at.time).collect();
            assert_eq!(ours.len(), new.len());
            for (p, q) in ours.iter().zip(&new) {
                assert!((p.tdb_seconds() - q.time.tdb_seconds()).abs() < 0.01);
            }
            let rule = astroeph::eclipses::ShadowEnlargement::Danjon;
            eph.solar_eclipses(a, b).unwrap();
            eph.solar_eclipses_at(&place, a, b).unwrap();
            eph.lunar_eclipses(a, b, rule).unwrap();
            eph.lunar_eclipses_at(&place, a, b, rule).unwrap();
            eph.transits(Body::Venus, a, b).unwrap();
            eph.occultations(venus, a, b).unwrap();
            eph.occultations_at(venus, &place, a, b).unwrap();
            eph.heliacal_events(seen, &place, a, b, 5.0).unwrap();
        }
        // But not one that they do not hold: a day more, because the light of
        // the Sun can be some minutes younger than that of Venus.
        let (a, b) = (inside - side * 40.0 * DAY, outside + side * DAY);
        let (a, b) = (tdb(a.min(b)), tdb(a.max(b)));
        let missing =
            |r: astroeph::Result<usize>| matches!(r, Err(astroeph::Error::NoCoverage { .. }));
        assert!(missing(eph.moon_phases(a, b).map(|v| v.len())));
        assert!(missing(eph.solar_eclipses(a, b).map(|v| v.len())));
        assert!(missing(eph.occultations(venus, a, b).map(|v| v.len())));
        assert!(missing(
            eph.heliacal_events(seen, &place, a, b, 5.0)
                .map(|v| v.len())
        ));
    }
}
