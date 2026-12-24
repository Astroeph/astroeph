//! Central line of the total solar eclipse of 2024 April 8 vs NASA GSFC
//! (F. Espenak, SEpath2001/SE2024Apr08Tpath.html, retrieved 2026-12-15):
//! UT, central-line latitude and longitude, Sun altitude, path width (km).
//! NASA used ΔT = 70.6 s; the times below are their UT + 70.6 s = TT, so
//! the geometry is the same, and our measured ΔT (≈ 69.2 s) rotates the
//! Earth by ≈ 0.006° more. Agreement: latitude ≤ 0.002°, longitude ≤ 0.02°
//! (≤ 2 km), Sun altitude ≤ 0.5°.
//!
//! Northern and southern limits of eleven eclipses vs the same kind of table,
//! and vs what observers on both sides of the limit see.

use astroeph::*;

#[test]
fn central_line_2024_april_8() {
    let path = crate::data_file();
    let eph = Engine::load_file(&path).expect("open kernel");
    // (h, m, lat °′ signed, lon °′ signed, Sun alt, width km)
    let rows: [(u32, u32, f64, f64, f64, f64); 6] = [
        (
            16,
            50,
            -(2.0 + 3.3 / 60.0),
            -(136.0 + 59.7 / 60.0),
            25.0,
            178.0,
        ),
        (
            17,
            20,
            8.0 + 20.5 / 60.0,
            -(120.0 + 35.6 / 60.0),
            49.0,
            201.0,
        ),
        (
            18,
            0,
            20.0 + 19.2 / 60.0,
            -(108.0 + 45.8 / 60.0),
            67.0,
            201.0,
        ),
        (
            18,
            18,
            25.0 + 29.1 / 60.0,
            -(103.0 + 56.8 / 60.0),
            70.0,
            197.0,
        ),
        (
            19,
            0,
            37.0 + 19.7 / 60.0,
            -(89.0 + 46.6 / 60.0),
            57.0,
            186.0,
        ),
        (
            19,
            20,
            42.0 + 47.8 / 60.0,
            -(78.0 + 59.2 / 60.0),
            46.0,
            179.0,
        ),
    ];
    for (h, m, lat, lon, alt, width) in rows {
        let tt = Time::from_calendar(TimeScale::TT, 2024, 4, 8, h, m, 0.0, Calendar::Gregorian)
            .and_then(|t| t.add_seconds(70.6))
            .unwrap();
        let p = eph.solar_eclipse_center(tt).unwrap().expect("central");
        let dlon = (p.longitude_deg - lon) * lat.to_radians().cos();
        eprintln!(
            "{h}:{m:02} lat {:.4} ({:+.4}) lon {:.4} ({:+.4}) alt {:.1} width {:.1} ({width})",
            p.latitude_deg,
            p.latitude_deg - lat,
            p.longitude_deg,
            p.longitude_deg - lon,
            p.sun_altitude_deg,
            p.path_width_km
        );
        assert!((p.latitude_deg - lat).abs() < 0.005, "{h}:{m} lat");
        assert!(dlon.abs() < 0.025, "{h}:{m} lon");
        assert!((p.sun_altitude_deg - alt).abs() < 1.0, "{h}:{m} alt");
        // NASA's umbra uses the smaller lunar radius k = 0.272281 (mean limb
        // valleys); ours the IAU 1737.4 km: our path is ~3 km wider.
        assert!((p.path_width_km - width - 3.0).abs() < 2.0, "{h}:{m} width");
        assert!(p.total);
    }
    // Long after the eclipse: no central line.
    let t = Time::from_utc(2024, 4, 8, 23, 0, 0.0).unwrap();
    assert!(eph.solar_eclipse_center(t).unwrap().is_none());
}

fn unit(latitude_deg: f64, longitude_deg: f64) -> [f64; 3] {
    let (b, l) = (latitude_deg.to_radians(), longitude_deg.to_radians());
    [b.cos() * l.cos(), b.cos() * l.sin(), b.sin()]
}

fn km_apart(a: [f64; 3], b: [f64; 3]) -> f64 {
    let d = [a[0] - b[0], a[1] - b[1], a[2] - b[2]];
    6371.0 * (d[0] * d[0] + d[1] * d[1] + d[2] * d[2]).sqrt()
}

#[test]
fn limits_match_nasa() {
    let mut eph = Engine::load_file(crate::data_file()).expect("open kernel");
    let (mut n, mut worst) = (0, 0.0f64);
    for line in include_str!("../data/nasa_eclipse_limits.csv").lines() {
        let v: Vec<f64> = line.split(',').filter_map(|x| x.parse().ok()).collect();
        let [y, mo, d, h, mi, dt, rest @ ..] = v.as_slice() else {
            continue;
        };
        eph.set_delta_t_model(DeltaTModel::fixed(*dt).unwrap());
        let t = Time::from_calendar(
            TimeScale::TT,
            *y as i32,
            *mo as u32,
            *d as u32,
            *h as u32,
            *mi as u32,
            0.0,
            Calendar::Gregorian,
        )
        .and_then(|t| t.add_seconds(*dt))
        .unwrap();
        let path = eph.solar_eclipse_limits(t).unwrap().expect(line);
        for (p, nasa) in [(path.north, &rest[..2]), (path.south, &rest[2..])] {
            let p = p.expect(line);
            // Low Sun: a small shift of the shadow is long on the ground.
            let slant = p.sun_altitude_deg.to_radians().sin();
            let km = slant
                * km_apart(
                    unit(p.latitude_deg, p.longitude_deg),
                    unit(nasa[0], nasa[1]),
                );
            worst = worst.max(km);
            // 1.5 km come from NASA's radii of the Sun (696,000 km) and the
            // Moon (0.272281 of the Earth's); ours are the IAU's.
            assert!(km < 4.0, "{line}: {km} km");
            n += 1;
        }
    }
    eprintln!("{n} limit points, worst {worst:.2} km across the shadow");
    assert!(n > 140, "{n}");
}

/// A step over the limit starts or ends totality for an observer there.
#[test]
fn limits_are_where_totality_ends() {
    let eph = Engine::load_file(crate::data_file()).expect("open kernel");
    let year = |y| Time::from_utc(y, 1, 1, 0, 0, 0.0).unwrap();
    let (mut n, mut single) = (0, 0);
    for e in eph.solar_eclipses(year(2003), year(2027)).unwrap() {
        let g = e.greatest.time;
        let mut seen = false;
        for minutes in (-120..=120).step_by(12) {
            let t = g.add_seconds(f64::from(minutes) * 60.0).unwrap();
            let Some(path) = eph.solar_eclipse_limits(t).unwrap() else {
                continue;
            };
            seen = true;
            let (Some(a), Some(b)) = (path.north, path.south) else {
                single += 1;
                continue;
            };
            let (ua, ub) = (
                unit(a.latitude_deg, a.longitude_deg),
                unit(b.latitude_deg, b.longitude_deg),
            );
            let width = km_apart(ua, ub);
            if width < 2.0 || a.sun_altitude_deg.min(b.sun_altitude_deg) < 1.0 {
                continue;
            }
            for (here, there) in [(ua, ub), (ub, ua)] {
                for (km, inside) in [(0.3, true), (-0.3, false)] {
                    let f = km / width;
                    let p: [f64; 3] = core::array::from_fn(|i| here[i] + f * (there[i] - here[i]));
                    let place = Place::new(
                        p[2].atan2(p[0].hypot(p[1])).to_degrees(),
                        p[1].atan2(p[0]).to_degrees(),
                        0.0,
                    )
                    .unwrap();
                    // The local maximum is up to some two hours from the
                    // greatest eclipse.
                    let (from, to) = (g.add_seconds(-10_800.0), g.add_seconds(10_800.0));
                    let seen = eph
                        .solar_eclipses_at(&place, from.unwrap(), to.unwrap())
                        .unwrap();
                    assert_eq!(seen[0].central.is_some(), inside, "{e:?} {minutes} {km}");
                    n += 1;
                }
            }
        }
        // Only a partial eclipse has no path (the 12-minute steps can step
        // over the short one of a non-central eclipse).
        if e.central || e.kind == eclipses::SolarEclipseKind::Partial {
            assert_eq!(seen, e.central, "{e:?}");
        }
    }
    eprintln!("{n} places, {single} moments with one limit");
    assert!(n > 500 && single > 0, "{n} {single}");
}

/// The annular eclipse of 2014 April 29: the shadow's axis misses the Earth,
/// so it has a northern limit only. NASA: 69°01.1′ S 124°57.7′ E at 6:02 UT.
#[test]
fn a_path_with_one_limit() {
    let eph = Engine::load_file(crate::data_file()).expect("open kernel");
    let t = Time::from_utc(2014, 4, 29, 6, 2, 0.0).unwrap();
    assert!(eph.solar_eclipse_center(t).unwrap().is_none());
    let path = eph.solar_eclipse_limits(t).unwrap().unwrap();
    let north = path.north.unwrap();
    assert!(path.south.is_none() && !path.total);
    assert!((north.latitude_deg + 69.018).abs() < 0.6, "{north:?}");
    assert!((north.longitude_deg - 124.96).abs() < 1.5, "{north:?}");
}
