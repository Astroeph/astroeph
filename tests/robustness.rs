//! Production robustness: every public entry point is called with hostile
//! and extreme inputs (NaN, ±∞, huge and tiny dates, the poles, dates
//! outside the file, empty or reversed windows). Nothing may panic; every
//! call must return `Ok` or `Err`. Pure-geometry functions run always; the
//! ones needing an ephemeris use the file in `data/`, or `AEPH_DE440`.

mod common;
use astroeph::eclipses::ShadowEnlargement;
use astroeph::houses::{self, HouseSystem};
use astroeph::orbits::{self, NodeMethod};
use astroeph::visibility::CrescentSession;
use astroeph::*;
use common::data_file;
use std::panic::{AssertUnwindSafe, catch_unwind};

const SYSTEMS: [HouseSystem; 21] = HouseSystem::ALL;

const BAD: [f64; 9] = [
    f64::NAN,
    f64::INFINITY,
    f64::NEG_INFINITY,
    1e300,
    -1e300,
    0.0,
    -0.0,
    f64::MIN_POSITIVE,
    1e-300,
];

/// Runs `f`, failing the test if it panics.
fn no_panic<R>(what: &str, f: impl FnOnce() -> R) {
    if catch_unwind(AssertUnwindSafe(f)).is_err() {
        panic!("panicked: {what}");
    }
}

#[test]
fn pure_functions_never_panic() {
    let mut vals: Vec<f64> = BAD.to_vec();
    vals.extend([
        90.0,
        -90.0,
        89.999_999,
        -89.999_999,
        66.56,
        180.0,
        360.0,
        720.0,
        -45.0,
    ]);
    for &a in &vals {
        for &b in &vals {
            no_panic("houses_from_armc", || {
                for s in SYSTEMS {
                    let _ = houses::houses_from_armc(a, b, 23.44, s);
                    let _ = houses::houses_from_armc(a, 45.0, b, s);
                }
            });
            no_panic("angles_from_armc", || houses::angles_from_armc(a, b, 23.44));
            no_panic("coords", || {
                let _ = coords::equatorial_to_horizontal(a, b, a, b);
                let _ = coords::horizontal_to_equatorial(a, b, b, a);
                let _ = coords::ecliptic_to_equatorial(a, b, 23.44);
                let _ = coords::equatorial_to_ecliptic(a, b, a);
            });
            no_panic("Time::from_jd", || {
                for sc in [TimeScale::TT, TimeScale::TDB, TimeScale::UT1] {
                    if let Ok(t) = Time::from_jd(sc, a, b) {
                        let _ = t.to_utc();
                        let _ = t.add_seconds(a);
                        let _ = t.delta_t();
                        let _ = t.ut1_jd();
                    }
                }
            });
            no_panic("Place::new", || Place::new(a, b, a));
            no_panic("Ayanamsha", || {
                let c = Ayanamsha::Custom {
                    epoch_jd_tt: a,
                    value_deg: b,
                };
                if let Ok(t) = Time::from_jd(TimeScale::TT, 2_451_545.0, 0.0) {
                    let _ = c.value(t);
                }
            });
            no_panic("refraction", || {
                let _ = riseset::refraction_apparent_to_true(a, b, a);
                let _ = riseset::refraction_true_to_apparent(a, b, b);
            });
            no_panic("elements_from_state", || {
                let s = State {
                    position: [a, b, a],
                    velocity: [b, a, 1.0],
                };
                let _ = orbits::elements_from_state(&s, a.abs(), b);
            });
        }
    }
    no_panic("calendar", || {
        for y in [i32::MIN, -20_000, -4713, 0, 1582, 9999, 100_000, i32::MAX] {
            for (m, d) in [
                (0, 0),
                (2, 29),
                (2, 30),
                (13, 1),
                (12, 31),
                (u32::MAX, u32::MAX),
            ] {
                for cal in [Calendar::Julian, Calendar::Gregorian] {
                    let _ = time::date_to_jd(y, m, d, cal);
                    let _ = Time::from_calendar(TimeScale::TT, y, m, d, 25, 61, 61.0, cal);
                    let _ = Time::from_calendar(TimeScale::UT1, y, m, d, 0, 0, f64::NAN, cal);
                    let _ = Time::from_utc(y, m, d, 23, 59, 60.5);
                }
            }
        }
        for &x in &BAD {
            let _ = time::jd_to_date(x, x, Calendar::Gregorian);
            let _ = Time::from_tdb_seconds(x);
        }
    });
    for a in Ayanamsha::ALL {
        for jd in [-1e7, 0.0, 625_000.0, 2_451_545.0, 7_000_000.0] {
            no_panic(a.name(), || {
                if let Ok(t) = Time::from_jd(TimeScale::TT, jd, 0.0) {
                    let _ = a.value(t);
                }
            });
        }
    }
    no_panic("garbage files", || {
        for bytes in [
            vec![],
            vec![0u8; 7],
            vec![0xFF; 1024],
            b"DAF/SPK ".repeat(200),
        ] {
            let _ = Engine::load_bytes(bytes);
        }
    });
}

#[test]
fn engine_functions_never_panic() {
    let path = data_file();
    let eph = Engine::load_file(&path).expect("open kernel");
    let tt = |jd: f64| Time::from_jd(TimeScale::TT, jd, 0.0).unwrap();
    // Inside, at the edges of, and far outside the file.
    let times: Vec<Time> = [
        2_451_545.0,
        2_396_758.5,
        2_506_331.5,
        1_000_000.0,
        5_000_000.0,
        2_460_000.123_456_789,
    ]
    .iter()
    .map(|&j| tt(j))
    .collect();
    let places = [
        Place::new(27.7172, 85.324, 1400.0).unwrap(),
        Place::new(89.999, 0.0, 0.0).unwrap(),
        Place::new(-89.999, 179.999, 9000.0).unwrap(),
        Place::new(69.65, 18.96, 0.0).unwrap(),
    ];
    let bodies = Body::ALL
        .iter()
        .copied()
        .chain(Body::ASTEROIDS)
        .chain(Body::HYPOTHETICAL)
        .chain([
            Body::TrueNode,
            Body::MeanNode,
            Body::Lilith,
            Body::TrueLilith,
            Body::InterpolatedLilith,
        ])
        .chain([Body::Naif(-999), Body::Naif(2_000_001), Body::Naif(301)]);
    for body in bodies {
        for &t in &times {
            no_panic("observe", || {
                for c in [
                    Correction::None,
                    Correction::LightTime,
                    Correction::LightTimeAberration,
                    Correction::Apparent,
                ] {
                    for o in Body::ALL {
                        let _ = eph.observe(body, o, t, c);
                    }
                    for p in &places {
                        let _ = eph.observe_at(body, p, t, c);
                    }
                }
                let _ = eph.state(body, Body::Earth, t);
                let _ = eph.appearance(body, t);
                let _ = eph.orbital_elements(body, t, Frame::EclipticJ2000);
                let _ = eph.nodes_and_apsides(body, t, NodeMethod::Mean);
                let _ = eph.nodes_and_apsides(body, t, NodeMethod::Osculating);
                for z in [Zodiac::Tropical, Zodiac::Sidereal(Ayanamsha::Lahiri)] {
                    let _ = eph.longitude(body, t, z);
                    let _ = eph.position(body, t, z);
                    for p in &places {
                        let _ = eph.position_at(body, p, t, z);
                    }
                }
                for p in &places {
                    let _ = eph.altitude_azimuth(body, p, t);
                }
            });
        }
    }
    let windows = [
        (tt(2_461_000.5), tt(2_461_010.5)),
        (tt(2_461_010.5), tt(2_461_000.5)), // reversed
        (tt(2_461_000.5), tt(2_461_000.5)), // empty
        (tt(2_506_320.5), tt(2_506_340.5)), // runs off the end of the file
    ];
    for &(a, b) in &windows {
        no_panic("events", || {
            let _ = eph.moon_phases(a, b);
            let _ = eph.seasons(a, b);
            let _ = eph.ingresses(Body::Moon, 30.0, a, b, events::Zodiac::Tropical);
            let _ = eph.ingresses(Body::Moon, 0.0, a, b, events::Zodiac::Tropical);
            let _ = eph.ingresses(Body::Moon, f64::NAN, a, b, events::Zodiac::Tropical);
            let _ = eph.stations(Body::Mercury, a, b, events::Zodiac::Tropical);
            let _ = eph.aspects(Body::Sun, Body::Moon, f64::INFINITY, a, b);
            let _ = eph.longitude_crossings(Body::Sun, f64::NAN, a, b, events::Zodiac::Tropical);
            let _ = eph.closest_and_farthest(Body::Moon, Body::Earth, a, b);
            let _ = eph.node_crossings(Body::Moon, a, b);
            let _ = eph.latitude_extremes(Body::Moon, a, b);
            let _ = eph.solar_eclipses(a, b);
            let _ = eph.lunar_eclipses(a, b, ShadowEnlargement::Danjon);
            for p in &places {
                let _ = eph.rise_set(Body::Sun, p, a, b, &RiseSetOptions::default());
                let _ = eph.rise_set(
                    Body::Moon,
                    p,
                    a,
                    b,
                    &RiseSetOptions::twilight(Twilight::Astronomical),
                );
                let _ = eph.solar_eclipses_at(p, a, b);
                let _ = eph.crescent_visibility(p, a, CrescentSession::Evening);
                let _ = eph.crescent_visibility(p, a, CrescentSession::Morning);
                let _ = eph.lunar_eclipses_at(p, a, b, eclipses::ShadowEnlargement::Danjon);
                let regulus = stars::named("Regulus").unwrap().star;
                for target in [
                    occultations::OccultationTarget::Body(Body::Venus),
                    occultations::OccultationTarget::Body(Body::Moon),
                    occultations::OccultationTarget::Star(regulus),
                ] {
                    let _ = eph.occultations_at(target, p, a, b);
                }
                let _ = eph.transits_at(Body::Mercury, p, a, b);
                let _ = eph.transits_at(Body::Moon, p, a, b);
                for av in [-1.0, 0.0, 10.0, 31.0, f64::NAN] {
                    let _ = eph.heliacal_events(
                        heliacal::HeliacalTarget::Body(Body::Venus),
                        p,
                        a,
                        b,
                        av,
                    );
                    let _ =
                        eph.heliacal_events(heliacal::HeliacalTarget::Star(regulus), p, a, b, av);
                }
                let _ = eph.star_rise_set(&regulus, p, a, b, &RiseSetOptions::default());
                let _ = eph.gauquelin_sector(Body::Mars, p, a);
                let _ = eph.house_position(Body::Mars, p, a, HouseSystem::Regiomontanus);
                let _ = eph.house_position(Body::Moon, p, a, HouseSystem::Placidus);
                let _ = eph.odeh_crescent(p, a);
                let _ = eph.crescent_visibility_odeh(p, a, CrescentSession::Evening);
                for h in hypothetical::Hypothetical::ALL {
                    let _ = eph.hypothetical_position(h, a);
                    let _ = eph.hypothetical_heliocentric_position(h, a);
                }
                let s0 = eph.observe(Body::Mars, Body::Earth, a, Correction::Apparent);
                if let Ok(s0) = s0 {
                    let _ = sidereal::sidereal_position_invariable_plane(&s0, Ayanamsha::Lahiri, a);
                }
                for sky in [
                    vislimit::SkyConditions::default(),
                    vislimit::SkyConditions {
                        extinction_v_mag: f64::NAN,
                        ..Default::default()
                    },
                ] {
                    for (alt, az) in [(0.0, 0.0), (45.0, 400.0), (91.0, 0.0), (f64::NAN, 1.0)] {
                        let _ = eph.sky_brightness(p, a, alt, az, &sky);
                        let _ = eph.faintest_visible(p, a, alt, az, &sky);
                    }
                    for tgt in [
                        vislimit::VisualTarget::Body(Body::Venus),
                        vislimit::VisualTarget::Body(Body::Moon),
                        vislimit::VisualTarget::Star {
                            star: regulus,
                            magnitude: f64::NAN,
                        },
                        vislimit::VisualTarget::Star {
                            star: regulus,
                            magnitude: 1.4,
                        },
                    ] {
                        let _ = eph.naked_eye_check(&tgt, p, a, &sky);
                        if let Ok(b2) = a.add_seconds(3.0 * 86_400.0) {
                            let _ = eph.heliacal_events_by_brightness(tgt, p, a, b2, &sky);
                        }
                    }
                }
                let _ = eph.houses_at(p, a, HouseSystem::Sunshine, Zodiac::Tropical);
            }
        });
    }
    for &t in &times {
        no_panic("chart", || {
            let _ = eph.longitudes(
                &[Body::Moon, Body::Sun],
                t,
                events::Zodiac::Sidereal(Ayanamsha::Lahiri),
            );
            let _ = eph.equation_of_time(t);
            let _ = eph.local_apparent_time(t, f64::NAN);
            for p in [
                LunarPoint::MeanNode,
                LunarPoint::TrueNode,
                LunarPoint::MeanApogee,
                LunarPoint::OsculatingApogee,
            ] {
                let _ = eph.lunar_point(p, t, Frame::TrueEclipticOfDate);
            }
            for s in SYSTEMS {
                for lat in [-90.0, -66.6, 0.0, 66.6, 89.9, 90.0, f64::NAN] {
                    let place = Place {
                        latitude_deg: lat,
                        ..Place::new(0.0, 85.3, 0.0).unwrap()
                    };
                    let sidereal = Zodiac::Sidereal(Ayanamsha::TrueChitra);
                    let _ = eph.houses_at(&place, t, s, Zodiac::Tropical);
                    let _ = eph.house_speeds_at(&place, t, s, sidereal);
                }
            }
            let spica = stars::named("Spica").unwrap().star;
            let _ = eph.star_longitude(&spica, t, events::Zodiac::Tropical);
            let _ = eph.star_ayanamsha(&spica, f64::NAN, t);
            for a in [
                Ayanamsha::PolarStar {
                    star: spica,
                    polar_longitude_deg: f64::NAN,
                },
                Ayanamsha::Linear {
                    zero_year: f64::NAN,
                    arcsec_per_year: f64::INFINITY,
                },
                Ayanamsha::GalacticCenter0Cap,
            ] {
                let _ = a.value(t);
            }
            let _ = eph.solar_eclipse_center(t);
            let _ = eph.solar_eclipse_limits(t);
            let _ = eph.occultation_center(occultations::OccultationTarget::Body(Body::Venus), t);
            let _ = eph.occultation_center(occultations::OccultationTarget::Star(spica), t);
            for e in [t, Ayanamsha::Lahiri.epoch().unwrap()] {
                let _ = sidereal::sidereal_position_fixed_ecliptic(
                    &State {
                        position: [1e8, 2e8, -3e7],
                        velocity: [0.0; 3],
                    },
                    Ayanamsha::Lahiri,
                    e,
                );
            }
            for b in [Body::Mercury, Body::Earth, Body::Moon, Body::Sun] {
                let _ = eph.heliocentric_longitude(b, t, events::Zodiac::Tropical);
            }
            for b in [Body::Mercury, Body::Moon, Body::Pluto, Body::Sun] {
                let _ = eph.orbital_elements(b, t, Frame::EclipticJ2000);
                let _ = eph.nodes_and_apsides(b, t, orbits::NodeMethod::Mean);
                let _ = eph.nodes_and_apsides(b, t, orbits::NodeMethod::Osculating);
            }
        });
    }
}

#[test]
fn corrupted_type21_kernels_never_panic() {
    // Flip bytes all over the Horizons Ceres kernel (type 21) and evaluate.
    let good = std::fs::read(concat!(
        env!("CARGO_MANIFEST_DIR"),
        "/tests/data/ceres_2024-2027ce.bsp"
    ))
    .unwrap();
    let mut seed = 0x9E37_79B9_7F4A_7C15_u64;
    let mut next = || {
        seed ^= seed << 13;
        seed ^= seed >> 7;
        seed ^= seed << 17;
        seed
    };
    for round in 0..400 {
        let mut bytes = good.clone();
        let flips = 1 + (next() % 64) as usize;
        for _ in 0..flips {
            // Mostly inside the data (records, epochs, trailer).
            let at = if round % 4 == 0 {
                (next() as usize) % bytes.len()
            } else {
                bytes.len() - 1 - (next() as usize) % (bytes.len() - 64 * 1024).max(1)
            };
            bytes[at] = next() as u8;
        }
        no_panic("corrupted type 21", || {
            if let Ok(e) = Engine::load_bytes(bytes) {
                for k in 0..50 {
                    let et = 7.6e8 + k as f64 * 2.5e6;
                    let _ = e.state_by_id(20_000_001, 10, et);
                }
            }
        });
    }
}

#[test]
fn pure_helpers_never_panic() {
    for q in [
        "",
        " ",
        "HIP",
        "HIP -1",
        "HIP 99999999999",
        "HR 0",
        "9",
        "9 ",
        "alpha",
        "alpha9999 CMa",
        "ü ö",
        "pi5 Ori x",
    ] {
        let _ = stars::find(q);
    }
    for m in [
        smallbody::SmallBodyMagnitude::HG { h: 3.3, g: 0.12 },
        smallbody::SmallBodyMagnitude::HG {
            h: f64::NAN,
            g: 2.0,
        },
        smallbody::SmallBodyMagnitude::Comet {
            m1: 16.0,
            k1: f64::INFINITY,
        },
    ] {
        for (r, d, a) in [
            (1.0, 1.0, 0.0),
            (0.0, 1.0, 10.0),
            (1.0, 1.0, 180.0),
            (f64::NAN, 1.0, 1.0),
            (1e300, 1e300, 90.0),
        ] {
            let _ = m.magnitude(r, d, a);
        }
    }
    for (k, rho, zs, z) in [
        (0.2, 0.0, 0.0, 0.0),
        (0.2, 180.0, 1.5, 1.6),
        (f64::NAN, 1.0, 1.0, 1.0),
    ] {
        let _ = vislimit::daylight_nl(k, rho, zs, z);
    }
    for &x in BAD.iter().chain([1.0, -500.0, 359.999_999_999].iter()) {
        no_panic("format", || {
            for d in [0, 2, 9, 10] {
                let _ = format::Dms::from_degrees(x, d);
            }
            let _ = format::zodiac_sign(x);
        });
        no_panic("sunshine", || {
            for lat in [0.0, 52.0, 66.5, 89.9, x] {
                let _ = houses::sunshine_houses_from_armc(100.0, lat, 23.44, x);
                let _ = houses::sunshine_houses_from_armc(x, lat, 23.44, 20.0);
            }
        });
    }
    // q (MC → Asc) extremes for the Pullen systems via extreme latitudes.
    for armc in [0.0, 89.9, 90.0, 180.0, 270.0] {
        for lat in [-89.99, -66.0, 0.0, 66.0, 89.99] {
            no_panic("pullen/apc/horizontal", || {
                for s in [
                    HouseSystem::PullenSd,
                    HouseSystem::PullenSr,
                    HouseSystem::Apc,
                    HouseSystem::Horizontal,
                ] {
                    let _ = houses::houses_from_armc(armc, lat, 23.44, s);
                }
            });
        }
    }
}

#[cfg(any(feature = "embedded", feature = "embedded-long"))]
#[test]
fn embedded_engine_covers_its_span() {
    let eph = Engine::load_built_in().expect("embedded data");
    // The file name promises whole years (`1850-2149ce`): every body must
    // answer, fully corrected, from the first minute of the first year to
    // the last minute of the last.
    let (y0, y1) = if cfg!(feature = "embedded-long") {
        (1600, 2599)
    } else {
        (1850, 2149)
    };
    let first = Time::from_calendar(TimeScale::TDB, y0, 1, 1, 0, 0, 0.0, Calendar::Gregorian);
    let last = Time::from_calendar(TimeScale::TDB, y1, 12, 31, 23, 59, 0.0, Calendar::Gregorian);
    for t in [first.unwrap(), last.unwrap()] {
        for body in [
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
        ] {
            eph.observe(body, Body::Earth, t, Correction::Apparent)
                .unwrap_or_else(|e| panic!("{body:?} at {:?}: {e}", t.tdb_jd()));
        }
    }
    let t = Time::from_utc(2026, 12, 14, 6, 0, 0.0).unwrap();
    let m = eph
        .observe(Body::Moon, Body::Earth, t, Correction::Apparent)
        .unwrap();
    assert!((356_000.0..407_000.0).contains(&m.distance_km()));
}

#[cfg(any(feature = "embedded", feature = "embedded-long"))]
mod built_in {
    use astroeph::*;

    fn setup() -> (Engine, Time, Time) {
        let t = Time::from_utc(2026, 1, 1, 0, 0, 0.0).unwrap();
        let year = t.add_seconds(365.0 * 86_400.0).unwrap();
        (Engine::load_built_in().unwrap(), t, year)
    }

    #[test]
    fn tiny_search_steps_are_errors() {
        let (eph, t, _) = setup();
        let end = t.add_seconds(1.0).unwrap();
        for d in [1e-12, 1e-5, 7.0, 0.0, -30.0, f64::NAN] {
            let r = eph.ingresses(Body::Moon, d, t, end, Zodiac::Tropical);
            assert!(r.is_err(), "{d}");
        }
        assert!(search::crossings(Ok, 1e10, 1e10 + 1.0, 1e-9, 1e-3, |_, _| true).is_err());
    }

    #[test]
    fn a_numbered_body_is_the_named_one() {
        let (eph, t, _) = setup();
        let z = Zodiac::Tropical;
        let end = t.add_seconds(40.0 * 86_400.0).unwrap();
        let (moon, n301) = (Body::Moon, Body::Naif(301));
        assert_eq!(eph.position(n301, t, z), eph.position(moon, t, z));
        assert_eq!(eph.appearance(n301, t), eph.appearance(moon, t));
        assert_eq!(
            eph.ingresses(n301, 30.0, t, end, z),
            eph.ingresses(moon, 30.0, t, end, z)
        );
        assert_eq!(Body::Naif(2_000_001).name(), "Ceres");
        for b in [Body::Earth, Body::Naif(399)] {
            assert!(eph.position(b, t, z).is_err() && eph.longitude(b, t, z).is_err());
        }
    }

    /// Orbits that cannot be followed fail soon, instead of trying millions
    /// of steps or giving positions that are not numbers; sungrazing comets
    /// work.
    #[test]
    fn hopeless_orbits_fail_soon() {
        let (eph, t, _) = setup();
        let run = |q_au, eccentricity, days: f64| {
            let el = smallbody::OrbitalElements {
                epoch_jd: 2_461_000.5,
                q_au,
                eccentricity,
                i_deg: 10.0,
                node_deg: 80.0,
                peri_deg: 70.0,
                tp_jd: 2_461_100.5,
            };
            let clock = std::time::Instant::now();
            let track = eph.integrate_orbit(&el, t, t.add_seconds(days * 86_400.0).unwrap());
            (track, clock.elapsed().as_secs_f64())
        };
        for (q, e, days) in [
            (0.01, 0.0, 3_650.0),
            (1e-6, 1.0, 150.0),
            (1e-8, 1.0, 150.0),
            (1e-9, 0.5, 1.0),
        ] {
            let (track, seconds) = run(q, e, days);
            // An error, or a real answer.
            if let Ok(track) = track {
                println!("q = {q}: {} steps", track.len());
                for k in 0..=100 {
                    let et = t.tdb_seconds() + days * 864.0 * f64::from(k);
                    let s = track.barycentric_state(et).unwrap();
                    assert!(s.distance_au().is_finite(), "q = {q}");
                }
            }
            println!("q = {q}: {seconds} s");
            // About a second at most; more only in a debug build.
            assert!(seconds < 20.0, "q = {q}: {seconds} s");
        }
        for (q, e) in [(0.005, 1.0), (0.005, 0.9999), (1e-4, 1.0), (0.1, 0.96)] {
            let (track, _) = run(q, e, 200.0);
            let track = track.unwrap();
            let s = track.barycentric_state(track.end_tdb_seconds()).unwrap();
            assert!(s.distance_au().is_finite() && track.len() < 20_000);
        }
    }

    #[test]
    fn orbit_over_a_single_instant() {
        let (eph, t, end) = setup();
        let el = smallbody::OrbitalElements {
            epoch_jd: 2_461_000.5,
            q_au: 2.5,
            eccentricity: 0.08,
            i_deg: 10.0,
            node_deg: 80.0,
            peri_deg: 70.0,
            tp_jd: 2_461_100.5,
        };
        for s in [eph.integrate_orbit(&el, t, t), eph.kepler_orbit(&el, t, t)] {
            s.unwrap().barycentric_state(t.tdb_seconds()).unwrap();
        }
        let grazing = smallbody::OrbitalElements { q_au: 0.001, ..el };
        let far = t.add_seconds(9_000.0 * 365.25 * 86_400.0).unwrap();
        assert!(eph.kepler_orbit(&grazing, t, end).is_ok());
        assert!(eph.kepler_orbit(&grazing, t, far).is_err());
    }

    #[test]
    fn searches_reach_the_end_of_the_data() {
        let (eph, _, _) = setup();
        let end = eph.coverage(Body::Earth).unwrap().end;
        let start = end.add_seconds(-90.0 * 86_400.0).unwrap();
        let z = Zodiac::Tropical;
        eph.stations(Body::Mercury, start, end, z).unwrap();
        eph.latitude_extremes(Body::Moon, start, end).unwrap();
        // The error names the time asked for.
        let e = eph.position(Body::InterpolatedLilith, start, z);
        assert!(
            matches!(e, Err(Error::NoCoverage { tdb_seconds, .. })
                if (tdb_seconds - start.tdb_seconds()).abs() < 100.0),
            "{e:?}"
        );
    }

    #[test]
    fn mercury_and_polar_houses() {
        let (eph, t, end) = setup();
        let ktm = Place::new(27.7172, 85.324, 1400.0).unwrap();
        let mercury = vislimit::VisualTarget::Body(Body::Mercury);
        let sky = vislimit::SkyConditions::default();
        let found = eph.heliacal_events_by_brightness(mercury, &ktm, t, end, &sky);
        assert!(!found.unwrap().is_empty());
        let long = t.add_seconds(101.0 * 365.25 * 86_400.0).unwrap();
        assert!(
            eph.rise_set(Body::Sun, &ktm, t, long, &Default::default())
                .is_err()
        );
        // Cusps out of zodiacal order: no placement rather than a wrong one.
        let disordered = (0..360)
            .filter_map(|a| {
                houses::houses_from_armc(f64::from(a), 70.0, 23.44, HouseSystem::Koch).ok()
            })
            .filter(|h| h.house_of(100.0).is_err())
            .count();
        assert!(disordered > 0);
    }
}

/// A small file that claims thousands of long page lists is refused without
/// making room for them (it took over 1 GB).
#[test]
fn a_small_file_cannot_ask_for_much_memory() {
    const STREAMS: usize = 4096;
    let mut f = vec![0u8; 300_000];
    let pages = (f.len() / 16) as u32;
    let mut put = |at: usize, bytes: &[u8]| f[at..at + bytes.len()].copy_from_slice(bytes);
    put(0, b"AEPHEM\r\n");
    put(8, &3u16.to_le_bytes());
    put(12, &(STREAMS as u32).to_le_bytes());
    for i in 0..STREAMS {
        let entry = 64 + i * 64;
        put(entry, &4i32.to_le_bytes());
        put(entry + 9, &[6, 5]); // model, degree
        for (at, v) in [(12, 1), (16, pages), (20, pages)] {
            put(entry + at, &v.to_le_bytes());
        }
        put(entry + 32, &86_400.0f64.to_le_bytes());
        put(entry + 40, &1.0f64.to_le_bytes());
    }
    let e = Engine::load_bytes(f).err();
    assert_eq!(
        e,
        Some(Error::InvalidKernel("stream table past end of file"))
    );
    // The most memory this process ever used, as Linux tells it.
    #[cfg(target_os = "linux")]
    {
        let status = std::fs::read_to_string("/proc/self/status").unwrap();
        let line = status.lines().find(|l| l.starts_with("VmHWM:")).unwrap();
        let kb: u64 = line.split_whitespace().nth(1).unwrap().parse().unwrap();
        assert!(kb < 700_000, "{kb} kB");
    }
}
