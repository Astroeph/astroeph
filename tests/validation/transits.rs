//! Transits of Mercury and Venus vs NASA GSFC's catalogues (F. Espenak),
//! 1601–2598, from the Earth's centre; and the transit of Venus of 2012 June
//! 5–6 vs the same author's tables for cities.

use astroeph::*;

const MONTHS: [&str; 12] = [
    "Jan", "Feb", "Mar", "Apr", "May", "Jun", "Jul", "Aug", "Sep", "Oct", "Nov", "Dec",
];
const DAY: f64 = 86_400.0;

fn tt(y: i32, m: u32, d: u32) -> Time {
    Time::from_calendar(TimeScale::TT, y, m, d, 0, 0, 0.0, Calendar::Gregorian).unwrap()
}

/// `"8:53"` in seconds; `None` for `"-"`.
fn clock(s: &str) -> Option<f64> {
    let (h, m) = s.split_once(':')?;
    Some(h.parse::<f64>().ok()? * 3600.0 + m.parse::<f64>().ok()? * 60.0)
}

#[test]
fn transits_match_nasa_catalogues() {
    let eph = Engine::load_file(crate::data_file()).expect("open kernel");
    for (planet, last) in [(Body::Mercury, 2300), (Body::Venus, 2598)] {
        let data = eph.coverage(planet).unwrap();
        let covered = |y: i32| {
            tt(y, 1, 1).tdb_seconds() > data.start.tdb_seconds() + 5.0 * DAY
                && tt(y + 1, 1, 1).tdb_seconds() < data.end.tdb_seconds() - 5.0 * DAY
        };
        let years: Vec<i32> = (1601..=last).filter(|&y| covered(y)).collect();
        let rows: Vec<Vec<&str>> = include_str!("../data/nasa_transits.csv")
            .lines()
            .map(|l| l.split(',').collect())
            .filter(|r: &Vec<&str>| r[0] == format!("{planet:?}"))
            .filter(|r| years.contains(&r[1].parse().unwrap()))
            .collect();
        let (y0, y1) = (years[0], years[years.len() - 1]);
        let ours = eph
            .transits(planet, tt(y0, 1, 1), tt(y1 + 1, 1, 1))
            .unwrap();
        assert!(ours.len() >= if planet == Body::Mercury { 39 } else { 4 });
        assert_eq!(ours.len(), rows.len(), "{planet:?} {y0}-{y1}");
        for (t, r) in ours.iter().zip(&rows) {
            let (y, d) = (r[1].parse().unwrap(), r[3].parse().unwrap());
            let m = MONTHS.iter().position(|m| *m == r[2]).unwrap() as u32 + 1;
            // NASA's times are UT, with the ΔT of Espenak & Meeus.
            let dt = deltat::espenak_meeus(f64::from(y) + (f64::from(m) - 0.5) / 12.0);
            let day = tt(y, m, d).tdb_seconds() + dt;
            // Their time minus ours, seconds, on the nearest day.
            let late = |e: EventTime, s: f64| {
                let x = day + s - e.time.tdb_seconds();
                x - (x / DAY).round() * DAY
            };
            let g = late(t.greatest, clock(r[6]).unwrap());
            assert!(
                (day + g - t.greatest.time.tdb_seconds()).abs() < 1.5 * DAY,
                "{r:?}"
            );
            assert!(g.abs() < 62.0, "{r:?}: greatest {g:.0} s");
            assert!(
                (t.separation_arcsec - r[9].parse::<f64>().unwrap()).abs() < 0.11,
                "{r:?}: {}",
                t.separation_arcsec
            );
            assert_eq!(t.interior.is_some(), r[5] != "-", "{r:?}");
            // Contacts from the greatest transit: both times are rounded to
            // the minute.
            for (outer, inner, (i, k)) in [
                (t.exterior.begin, t.interior.map(|p| p.begin), (4, 5)),
                (t.exterior.end, t.interior.map(|p| p.end), (8, 7)),
            ] {
                let a = late(outer, clock(r[i]).unwrap()) - g;
                let b = inner.map_or(a, |p| late(p, clock(r[k]).unwrap()) - g);
                if r[i] == r[k] {
                    // Two rows (1891, 2282) print one minute for both
                    // contacts, the middle of the two.
                    assert!((0.5 * (a + b)).abs() < 62.0, "{r:?}: {a:.0} {b:.0} s");
                } else {
                    assert!(a.abs().max(b.abs()) < 62.0, "{r:?}: {a:.0} {b:.0} s");
                }
            }
        }
    }
}

/// F. Espenak, *2012 Transit of Venus*, NASA GSFC, Tables 2 and 3
/// (eclipse.gsfc.nasa.gov/OH/tran/TOV2012-Tab02.pdf, -Tab03.pdf, retrieved
/// 2026-12-19): contacts I, II, greatest, III, IV and the Sun's altitude.
/// Times here are the tables' local times turned to UT, from 22:00 June 5.
#[test]
fn transit_of_venus_2012_seen_from_cities() {
    type Row = (&'static str, f64, f64, &'static [(f64, f64, f64, f64)]);
    const CITIES: [Row; 5] = [
        (
            "Honolulu",
            21.307,
            -157.858,
            &[
                (0., 10., 7., 85.),
                (0., 27., 46., 89.),
                (3., 26., 20., 49.),
                (6., 26., 38., 9.),
                (6., 44., 38., 5.),
            ],
        ),
        (
            "Anchorage",
            61.218,
            -149.9,
            &[
                (0., 6., 30., 51.),
                (0., 24., 4., 51.),
                (3., 26., 53., 38.),
                (6., 30., 46., 16.),
                (6., 48., 32., 14.),
            ],
        ),
        (
            "Inuvik",
            68.36,
            -133.72,
            &[
                (0., 5., 35., 43.),
                (0., 23., 9., 42.),
                (3., 27., 0., 29.),
                (6., 31., 52., 12.),
                (6., 49., 38., 11.),
            ],
        ),
        (
            "Resolute",
            74.697,
            -94.83,
            &[
                (0., 4., 35., 30.),
                (0., 22., 11., 29.),
                (3., 27., 23., 17.),
                (6., 33., 23., 9.),
                (6., 51., 8., 8.),
            ],
        ),
        (
            "Miami",
            25.762,
            -80.192,
            &[(0., 4., 31., 26.), (0., 22., 13., 22.)],
        ),
    ];
    let eph = Engine::load_file(crate::data_file()).expect("open kernel");
    let a = Time::from_utc(2012, 6, 1, 0, 0, 0.0).unwrap();
    let b = Time::from_utc(2012, 6, 10, 0, 0, 0.0).unwrap();
    let from = Time::from_utc(2012, 6, 5, 22, 0, 0.0)
        .unwrap()
        .tdb_seconds();
    for (city, lat, lon, table) in CITIES {
        let place = Place::new(lat, lon, 0.0).unwrap();
        let found = eph.transits_at(Body::Venus, &place, a, b).unwrap();
        let [l] = found[..] else {
            panic!("{city}: {found:?}")
        };
        assert!(l.visible);
        let inside = l.transit.interior.unwrap();
        let ours = [
            l.transit.exterior.begin,
            inside.begin,
            l.transit.greatest,
            inside.end,
            l.transit.exterior.end,
        ];
        for (t, &(h, m, s, alt)) in ours.iter().zip(table) {
            let dt = t.time.tdb_seconds() - from - (h * 3600.0 + m * 60.0 + s);
            assert!(dt.abs() < 2.0, "{city} {h}:{m}: {dt:.1} s");
            let sun = eph.altitude_azimuth(Body::Sun, &place, t.time).unwrap();
            assert!((sun.altitude_deg - alt).abs() < 0.9, "{city}: {sun:?}");
        }
    }
    // Night at Lisbon from beginning to end.
    let lisbon = Place::new(38.72, -9.14, 0.0).unwrap();
    let l = eph.transits_at(Body::Venus, &lisbon, a, b).unwrap()[0];
    assert!(!l.visible && l.sun_altitude_deg < 0.0, "{l:?}");
}

#[test]
fn other_bodies_and_empty_spans() {
    let eph = Engine::load_file(crate::data_file()).expect("open kernel");
    let (a, b) = (tt(2013, 1, 1), tt(2015, 1, 1));
    assert!(eph.transits(Body::Mercury, a, b).unwrap().is_empty());
    assert!(eph.transits(Body::Venus, a, a).unwrap().is_empty());
    assert!(eph.transits(Body::Venus, b, a).is_err());
    for body in [Body::Mars, Body::Moon, Body::Earth, Body::Sun] {
        assert!(eph.transits(body, a, b).is_err(), "{body:?}");
    }
    // By its NAIF number too.
    let naif = eph.transits(Body::Naif(199), a, tt(2017, 1, 1)).unwrap();
    assert_eq!((naif.len(), naif[0].planet), (1, Body::Mercury));
}
