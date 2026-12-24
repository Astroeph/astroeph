//! The minor planets of the built-in data against JPL Horizons vectors
//! (`tests/data/horizons_asteroids.csv`: 60 dates each, 1600–2474; those in
//! the built-in span) and brightness, and whole charts with the lunar
//! points and the hypothetical planets in one call.

use astroeph::*;

#[test]
fn built_in_asteroids_match_horizons() {
    let eph = Engine::load_built_in().unwrap();
    let mut worst = [(0.0f64, 0.0f64); Body::ASTEROIDS.len()];
    let mut rows = 0;
    for line in include_str!("../data/horizons_asteroids.csv")
        .lines()
        .filter(|l| !l.starts_with('#'))
    {
        let f: Vec<&str> = line.split(',').collect();
        let k = Body::ASTEROIDS
            .iter()
            .position(|b| b.name() == f[0])
            .unwrap();
        let n = |i: usize| f[i].parse::<f64>().unwrap();
        let t = Time::from_jd(TimeScale::TDB, n(1).floor(), n(1).fract()).unwrap();
        let astroeph::TimeSpan {
            start: first,
            end: last,
        } = eph.coverage(Body::ASTEROIDS[k]).unwrap();
        if t < first || t > last {
            continue;
        }
        let p = eph.state(Body::ASTEROIDS[k], Body::Earth, t).unwrap();
        let d: [f64; 3] = core::array::from_fn(|i| p.position[i] - n(2 + i));
        let off = d.iter().map(|x| x * x).sum::<f64>().sqrt();
        // The whole offset taken as an angle: an upper bound.
        let mas = (off / p.distance_km()).to_degrees() * 3.6e6;
        worst[k] = (worst[k].0.max(mas), worst[k].1.max(off));
        rows += 1;
    }
    for (b, w) in Body::ASTEROIDS.iter().zip(worst) {
        println!("{b}: {:.3} mas, {:.3} km", w.0, w.1);
        assert!(w.0 < 0.4, "{b}: {} mas", w.0);
    }
    // 40 of the 60 dates for 1600–2499, 33 for 1850–2149 … per body.
    assert!(rows >= Body::ASTEROIDS.len() * 30, "{rows}");
}

#[test]
fn asteroid_brightness_matches_horizons() {
    let eph = Engine::load_built_in().unwrap();
    for line in include_str!("../data/horizons_asteroid_brightness.csv")
        .lines()
        .filter(|l| !l.starts_with('#'))
    {
        let f: Vec<&str> = line.split(',').collect();
        let n = |i: usize| f[i].parse::<f64>().unwrap();
        let body = *Body::ASTEROIDS.iter().find(|b| b.name() == f[0]).unwrap();
        let t = Time::from_jd(TimeScale::TT, n(1), 0.0).unwrap();
        let a = eph.appearance(body, t).unwrap();
        println!(
            "{line}  ours {:.3} {:.6}",
            a.magnitude.unwrap(),
            a.angular_diameter_arcsec
        );
        assert!((a.magnitude.unwrap() - n(2)).abs() < 0.01, "{line}");
        assert!((a.illuminated_fraction * 100.0 - n(3)).abs() < 0.01);
        assert!((a.phase_angle_deg - n(5)).abs() < 0.01);
    }
}

#[test]
fn hypothetical_planets_in_a_chart() {
    let eph = Engine::load_built_in().unwrap();
    let t = Time::from_utc(2026, 12, 16, 6, 0, 0.0).unwrap();
    let chart = eph
        .positions(&Body::HYPOTHETICAL, t, Zodiac::Tropical)
        .unwrap();
    for ((b, h), p) in Body::HYPOTHETICAL
        .iter()
        .zip(hypothetical::Hypothetical::ALL)
        .zip(chart)
    {
        let q = eph.hypothetical_position(h, t).unwrap();
        assert_eq!(b.name(), h.name());
        assert_eq!(p.longitude_deg, q.longitude_deg);
        assert_eq!(p.latitude_deg, q.latitude_deg);
        assert!((p.distance_au - q.distance_au).abs() < 1e-9);
        assert!(p.longitude_speed_deg_day.abs() < 0.05);
        assert!(eph.state(*b, Body::Earth, t).is_err());
    }
}

#[test]
fn interpolated_lilith_follows_the_real_apogees() {
    let eph = Engine::load_built_in().unwrap();
    let a = Time::from_utc(2000, 1, 1, 0, 0, 0.0).unwrap();
    let b = Time::from_utc(2010, 1, 1, 0, 0, 0.0).unwrap();
    let z = Zodiac::Tropical;
    // At an apogee the Moon is at the apogee. (Geometric against apparent
    // Moon: under 1″ of light-time and aberration.)
    let apogees: Vec<_> = eph
        .closest_and_farthest(Body::Moon, Body::Earth, a, b)
        .unwrap()
        .into_iter()
        .filter(|e| e.farthest)
        .collect();
    assert!(apogees.len() > 130);
    for e in &apogees {
        let l = eph
            .position(Body::InterpolatedLilith, e.at.time, z)
            .unwrap();
        let m = eph.position(Body::Moon, e.at.time, z).unwrap();
        let d = coords::angle_difference(l.longitude_deg, m.longitude_deg);
        assert!(d.abs() * 3600.0 < 5.0, "{}", d * 3600.0);
        assert!((l.latitude_deg - m.latitude_deg).abs() * 3600.0 < 5.0);
        assert!((l.distance_au * AU_KM - e.distance_km).abs() < 1.0);
    }
    // In between it moves smoothly (−0.13 to +0.24° per day) and stays near
    // the mean one.
    let (mut widest, mut last): (f64, Option<f64>) = (0.0, None);
    for k in 0..7000 {
        let t = a.add_seconds(f64::from(k) * 43_200.0).unwrap();
        let l = eph
            .longitudes(&[Body::InterpolatedLilith, Body::Lilith], t, z)
            .unwrap();
        widest = widest.max(coords::angle_difference(l[0], l[1]).abs());
        if let Some(p) = last {
            let step = coords::angle_difference(l[0], p);
            assert!((-0.08..0.14).contains(&step), "{k}: {step}");
        }
        last = Some(l[0]);
    }
    assert!((3.0..7.0).contains(&widest), "{widest}");
}

#[test]
fn whole_chart_in_one_call() {
    let eph = Engine::load_built_in().unwrap();
    let ktm = Place::new(27.7172, 85.324, 1400.0).unwrap();
    let t = Time::from_utc(2026, 12, 16, 6, 0, 0.0).unwrap();
    let points = [
        (Body::TrueNode, LunarPoint::TrueNode),
        (Body::MeanNode, LunarPoint::MeanNode),
        (Body::Lilith, LunarPoint::MeanApogee),
        (Body::TrueLilith, LunarPoint::OsculatingApogee),
    ];
    let mut bodies = vec![Body::Sun, Body::Moon, Body::Mars];
    bodies.extend(Body::ASTEROIDS);
    let first_point = bodies.len();
    bodies.extend(points.map(|p| p.0));
    let z = Zodiac::Sidereal(Ayanamsha::Lahiri);
    let ayan = Ayanamsha::Lahiri.value(t).unwrap().true_deg;
    let chart = eph.positions(&bodies, t, z).unwrap();
    let lons = eph.longitudes(&bodies, t, z).unwrap();
    let here = eph.positions_at(&bodies, &ktm, t, z).unwrap();
    for (p, l) in chart.iter().zip(&lons) {
        assert_eq!(p.longitude_deg, *l);
    }
    for (i, (b, point)) in points.iter().enumerate() {
        let p = eph
            .lunar_point(*point, t, Frame::TrueEclipticOfDate)
            .unwrap();
        let c = chart[first_point + i];
        assert!(
            coords::angle_difference(c.longitude_deg + ayan, p.longitude_deg).abs() < 1e-9,
            "{b}"
        );
        assert_eq!(c.latitude_deg, p.latitude_deg);
        assert_eq!(here[first_point + i], c);
        // A direction has no place in space.
        assert!(eph.state(*b, Body::Earth, t).is_err());
        assert!(
            eph.observe(Body::Mars, *b, t, Correction::Apparent)
                .is_err()
        );
        assert!(eph.altitude_azimuth(*b, &ktm, t).is_err());
        assert!(eph.coverage(*b).is_none());
    }
    // The mean node goes back 0.053° a day, mean Lilith forward 0.111°
    // (nutation changes both by under 0.001°).
    let (mean_node, lilith) = (chart[first_point + 1], chart[first_point + 2]);
    assert!((mean_node.longitude_speed_deg_day + 0.053).abs() < 0.002 && mean_node.retrograde);
    assert!((lilith.longitude_speed_deg_day - 0.111).abs() < 0.002);
}

#[test]
fn searches_take_asteroids_and_nodes() {
    let eph = Engine::load_built_in().unwrap();
    let a = Time::from_utc(2026, 1, 1, 0, 0, 0.0).unwrap();
    let b = Time::from_utc(2028, 1, 1, 0, 0, 0.0).unwrap();
    let z = Zodiac::Tropical;
    // Chiron turns retrograde and direct once a year each.
    let s = eph.stations(Body::Chiron, a, b, z).unwrap();
    assert_eq!(s.len(), 4);
    assert!(s.windows(2).all(|w| w[0].retrograde != w[1].retrograde));
    // The mean node enters a sign about every 18.6 / 12 = 1.55 years, and
    // always backwards.
    let i = eph.ingresses(Body::MeanNode, 30.0, a, b, z).unwrap();
    assert!((1..=2).contains(&i.len()) && i.iter().all(|e| !e.direct));
    // Each ingress is where `position` says it is.
    for e in eph.ingresses(Body::Ceres, 30.0, a, b, z).unwrap() {
        let l = eph.longitude(Body::Ceres, e.at.time, z).unwrap();
        let off = l.rem_euclid(30.0);
        assert!(off.min(30.0 - off) < 1e-6);
    }
    let ktm = Place::new(27.7172, 85.324, 1400.0).unwrap();
    let day = a.add_seconds(86_400.0).unwrap();
    let r = eph
        .rise_set(Body::Vesta, &ktm, a, day, &RiseSetOptions::default())
        .unwrap();
    assert!(r.len() >= 3);
    // Outside the asteroids' span the error says so; nothing is made up.
    let old = Time::from_jd(TimeScale::TT, 2_299_000.5, 0.0).unwrap(); // 1582
    assert!(matches!(
        eph.position(Body::Chiron, old, z),
        Err(Error::NoCoverage { .. })
    ));
}
