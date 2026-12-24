//! Moon apogee and node passage vs Meeus (1998) examples 50.a and 51.a
//! (his series are good to a few minutes), and self-consistency of
//! perigee/apogee and latitude extremes.

use astroeph::{Body, Engine, Time, TimeScale};

fn eph() -> Option<Engine> {
    let path = crate::data_file();
    Some(Engine::load_file(path).expect("open kernel"))
}

#[test]
fn apogee_matches_meeus_50a() {
    let Some(eph) = eph() else { return };
    // Example 50.a: apogee 1988 Oct 7 at JDE 2447442.3543.
    let a = Time::from_jd(TimeScale::TT, 2_447_441.0, 0.0).unwrap();
    let b = Time::from_jd(TimeScale::TT, 2_447_444.0, 0.0).unwrap();
    let ex = eph
        .closest_and_farthest(Body::Moon, Body::Earth, a, b)
        .unwrap();
    assert_eq!(ex.len(), 1);
    assert!(ex[0].farthest);
    let (j1, j2) = ex[0].at.time.tt_jd();
    assert!(
        ((j1 + j2) - 2_447_442.354_3).abs() * 1440.0 < 10.0,
        "{}",
        j1 + j2
    );
    // Meeus: parallax 3240.679″ → 405 968 km (equatorial radius 6378.14 km).
    assert!(
        (ex[0].distance_km - 405_968.0).abs() < 30.0,
        "{}",
        ex[0].distance_km
    );
}

#[test]
fn node_passage_matches_meeus_51a() {
    let Some(eph) = eph() else { return };
    // Example 51.a: passage through the ascending node, JDE 2446938.76803.
    let a = Time::from_jd(TimeScale::TT, 2_446_937.0, 0.0).unwrap();
    let b = Time::from_jd(TimeScale::TT, 2_446_940.0, 0.0).unwrap();
    let ev = eph.node_crossings(Body::Moon, a, b).unwrap();
    assert_eq!(ev.len(), 1);
    assert!(ev[0].north);
    assert!(ev[0].latitude_deg.abs() < 1e-6);
    let (j1, j2) = ev[0].at.time.tt_jd();
    assert!(
        ((j1 + j2) - 2_446_938.768_03).abs() * 1440.0 < 10.0,
        "{}",
        j1 + j2
    );
}

#[test]
fn extremes_over_a_year() {
    let Some(eph) = eph() else { return };
    let a = Time::from_jd(TimeScale::TT, 2_461_041.5, 0.0).unwrap();
    let b = Time::from_jd(TimeScale::TT, 2_461_406.5, 0.0).unwrap();
    let ex = eph
        .closest_and_farthest(Body::Moon, Body::Earth, a, b)
        .unwrap();
    // 365 / 27.55 ≈ 13.2 anomalistic months: 26–27 extremes, alternating.
    assert!((26..=27).contains(&ex.len()), "{}", ex.len());
    for w in ex.windows(2) {
        assert_ne!(w[0].farthest, w[1].farthest);
    }
    for e in &ex {
        let d = |s: f64| {
            eph.state(Body::Moon, Body::Earth, e.at.time.add_seconds(s).unwrap())
                .unwrap()
                .distance_km()
        };
        if e.farthest {
            assert!(d(-600.0) < e.distance_km && d(600.0) < e.distance_km);
            assert!((404_000.0..406_800.0).contains(&e.distance_km));
        } else {
            assert!(d(-600.0) > e.distance_km && d(600.0) > e.distance_km);
            assert!((356_300.0..370_500.0).contains(&e.distance_km));
        }
    }
    // Earth's perihelion early January, aphelion early July.
    let ex = eph
        .closest_and_farthest(Body::Earth, Body::Sun, a, b)
        .unwrap();
    assert_eq!(ex.len(), 2, "{ex:?}");
    let nodes = eph.node_crossings(Body::Moon, a, b).unwrap();
    // 365 / 27.21 draconic months ≈ 13.4 → 26–27 node passages.
    assert!((26..=27).contains(&nodes.len()));
    let lat = eph.latitude_extremes(Body::Moon, a, b).unwrap();
    assert!((26..=27).contains(&lat.len()));
    for l in &lat {
        assert!(
            (4.9..5.4).contains(&l.latitude_deg.abs()),
            "{}",
            l.latitude_deg
        );
        assert_eq!(l.north, l.latitude_deg > 0.0);
    }
}
