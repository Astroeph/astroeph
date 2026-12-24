use super::cusps::*;
use super::*;

const EPS: f64 = 23.4392911;
const ALL: [HouseSystem; 21] = HouseSystem::ALL;

fn diff(a: f64, b: f64) -> f64 {
    ((a - b + 180.0).rem_euclid(360.0) - 180.0).abs()
}

/// Equatorial unit vector → (hour angle, declination), radians.
fn ra_dec_of_lon(lon_deg: f64, eps_deg: f64) -> (f64, f64) {
    let (l, e) = (lon_deg.to_radians(), eps_deg.to_radians());
    let ra = (l.sin() * e.cos()).atan2(l.cos());
    let dec = (e.sin() * l.sin()).asin();
    (ra, dec)
}

fn altitude(lon_deg: f64, armc_deg: f64, lat_deg: f64) -> f64 {
    let (ra, dec) = ra_dec_of_lon(lon_deg, EPS);
    let h = armc_deg.to_radians() - ra;
    let p = lat_deg.to_radians();
    (p.sin() * dec.sin() + p.cos() * dec.cos() * h.cos())
        .asin()
        .to_degrees()
}

#[test]
fn ascendant_is_on_eastern_horizon_and_mc_on_meridian() {
    for &(armc, lat) in &[
        (0.0, 0.0),
        (75.0, 27.7),
        (200.0, -33.9),
        (310.0, 51.5),
        (123.0, 65.0),
    ] {
        let a = angles_from_armc(armc, lat, EPS).unwrap();
        assert!(altitude(a.ascendant_deg, armc, lat).abs() < 1e-9);
        // East side: hour angle negative.
        let (ra, _) = ra_dec_of_lon(a.ascendant_deg, EPS);
        let h = ((armc.to_radians() - ra + PI).rem_euclid(TAU)) - PI;
        assert!(h < 0.0, "asc not east: {armc} {lat}");
        let (ra_mc, _) = ra_dec_of_lon(a.mc_deg, EPS);
        assert!(diff(ra_mc.to_degrees(), armc) < 1e-9);
        // Vertex on the prime vertical (azimuth 270), west.
        let (ra_v, dec_v) = ra_dec_of_lon(a.vertex_deg, EPS);
        let hv = armc.to_radians() - ra_v;
        let p = lat.to_radians();
        // Prime vertical: component along north–south is zero.
        let north = p.cos() * dec_v.sin() - p.sin() * dec_v.cos() * hv.cos();
        assert!(north.abs() < 1e-9);
        // On the equator at ARMC 0 the prime vertical is the celestial
        // equator and its crossings with the ecliptic are the zenith and
        // nadir: "west" is undefined there.
        if (armc, lat) != (0.0, 0.0) {
            assert!(hv.sin() > 0.0, "vertex not west: {armc} {lat}");
        }
    }
}

#[test]
fn meeus_style_example_equator_armc_zero() {
    // On the equator at ARMC = 0 the MC is 0° Aries and the Ascendant
    // 90° (0° Cancer); the vertex is 270°.
    let a = angles_from_armc(0.0, 0.0, EPS).unwrap();
    assert!(diff(a.mc_deg, 0.0) < 1e-12);
    assert!(diff(a.ascendant_deg, 90.0) < 1e-12);
    assert!(diff(a.east_point_deg, 90.0) < 1e-12);
}

#[test]
fn every_system_has_opposite_cusps_and_increasing_order() {
    for sys in ALL {
        for &(armc, lat) in &[(12.0, 0.0), (75.0, 27.7), (200.0, -33.9), (310.0, 51.5)] {
            let h = houses_from_armc(armc, lat, EPS, sys).unwrap();
            // APC: only the angles are opposite.
            let pairs: &[usize] = if sys == HouseSystem::Apc {
                &[0, 3]
            } else {
                &[0, 1, 2, 3, 4, 5]
            };
            for &i in pairs {
                assert!(
                    diff(h.cusps_deg[i] + 180.0, h.cusps_deg[i + 6]) < 1e-9,
                    "{sys:?}"
                );
            }
            let mut total = 0.0;
            for i in 0..12 {
                let step = (h.cusps_deg[(i + 1) % 12] - h.cusps_deg[i]).rem_euclid(360.0);
                assert!(
                    step > 0.0 && step < 180.0,
                    "{sys:?} {armc} {lat} step {step}"
                );
                total += step;
            }
            assert!((total - 360.0).abs() < 1e-9, "{sys:?}");
        }
    }
}

#[test]
fn quadrant_systems_keep_asc_and_mc() {
    use HouseSystem::*;
    for sys in [
        Porphyry,
        Placidus,
        Koch,
        Regiomontanus,
        Campanus,
        Alcabitius,
        Topocentric,
        Apc,
        PullenSd,
        PullenSr,
    ] {
        let h = houses_from_armc(75.0, 27.7, EPS, sys).unwrap();
        assert!(
            diff(h.cusps_deg[0], h.angles.ascendant_deg) < 1e-9,
            "{sys:?}"
        );
        assert!(diff(h.cusps_deg[9], h.angles.mc_deg) < 1e-9, "{sys:?}");
    }
}

#[test]
fn placidus_cusps_have_their_semi_arc_fraction() {
    let (armc, lat) = (75.0, 27.7);
    let h = houses_from_armc(armc, lat, EPS, HouseSystem::Placidus).unwrap();
    let phi = lat.to_radians();
    for (idx, f, above) in [
        (10, 1.0 / 3.0, true),
        (11, 2.0 / 3.0, true),
        (1, 1.0 / 3.0, false),
        (2, 2.0 / 3.0, false),
    ] {
        let (ra, dec) = ra_dec_of_lon(h.cusps_deg[idx], EPS);
        let sa = (-phi.tan() * dec.tan()).acos();
        let dra = (ra - armc.to_radians()).rem_euclid(TAU);
        let want = if above { f * sa } else { sa + f * (PI - sa) };
        assert!((dra - want).abs() < 1e-10, "cusp {} {dra} {want}", idx + 1);
    }
}

#[test]
fn regiomontanus_and_campanus_circles_contain_north_point() {
    let (armc, lat) = (200.0, 40.0);
    for sys in [HouseSystem::Regiomontanus, HouseSystem::Campanus] {
        let h = houses_from_armc(armc, lat, EPS, sys).unwrap();
        let s = Sphere::new(armc.to_radians(), lat.to_radians(), EPS.to_radians());
        for (k, idx) in [(1.0, 10), (2.0, 11), (4.0, 1), (5.0, 2)] {
            let ang = k * PI / 6.0;
            let w = if sys == HouseSystem::Regiomontanus {
                add(scale(s.u, ang.cos()), scale(s.e, ang.sin()))
            } else {
                add(scale(s.z, ang.cos()), scale(s.e, ang.sin()))
            };
            let normal = cross(s.n, w);
            let (ra, dec) = ra_dec_of_lon(h.cusps_deg[idx], EPS);
            let d = [dec.cos() * ra.cos(), dec.cos() * ra.sin(), dec.sin()];
            assert!(dot(normal, d).abs() < 1e-12, "{sys:?} cusp {}", idx + 1);
        }
    }
}

#[test]
fn regiomontanus_matches_pole_height_formula() {
    // Classical form: cusp = Ascendant at ARMC + H − 90° for a pole of
    // tan P = tan φ sin H (H = 30°, 60°, 120°, 150°).
    let (armc, lat) = (75.0, 27.7);
    let h = houses_from_armc(armc, lat, EPS, HouseSystem::Regiomontanus).unwrap();
    for (hh, idx) in [(30.0f64, 10), (60.0, 11), (120.0, 1), (150.0, 2)] {
        let pole = (lat.to_radians().tan() * hh.to_radians().sin())
            .atan()
            .to_degrees();
        let a = angles_from_armc(armc + hh - 90.0, pole, EPS).unwrap();
        assert!(diff(a.ascendant_deg, h.cusps_deg[idx]) < 1e-9, "H={hh}");
    }
}

#[test]
fn all_systems_agree_on_the_equator_where_they_should() {
    // At latitude 0, Placidus, Koch, Regiomontanus, Campanus, Topocentric,
    // Alcabitius and Meridian all reduce to equal steps in right
    // ascension from the meridian.
    use HouseSystem::*;
    let m = houses_from_armc(40.0, 0.0, EPS, Meridian).unwrap();
    for sys in [Placidus, Koch, Regiomontanus, Topocentric, Alcabitius] {
        let h = houses_from_armc(40.0, 0.0, EPS, sys).unwrap();
        for i in 0..12 {
            assert!(
                diff(h.cusps_deg[i], m.cusps_deg[i]) < 1e-9,
                "{sys:?} cusp {}",
                i + 1
            );
        }
    }
}

#[test]
fn topocentric_is_close_to_placidus() {
    // Polich and Page designed the system to agree with Placidus to
    // within about a degree at ordinary latitudes.
    for &lat in &[10.0, 27.7, 45.0, 55.0] {
        for armc in (0..360).step_by(30) {
            let p = houses_from_armc(armc as f64, lat, EPS, HouseSystem::Placidus).unwrap();
            let t = houses_from_armc(armc as f64, lat, EPS, HouseSystem::Topocentric).unwrap();
            for i in 0..12 {
                assert!(
                    diff(p.cusps_deg[i], t.cusps_deg[i]) < 1.5,
                    "lat {lat} armc {armc} cusp {}: {} vs {}",
                    i + 1,
                    p.cusps_deg[i],
                    t.cusps_deg[i]
                );
            }
        }
    }
}

#[test]
fn sripati_cusps_are_porphyry_midpoints() {
    let p = houses_from_armc(75.0, 27.7, EPS, HouseSystem::Porphyry).unwrap();
    let s = houses_from_armc(75.0, 27.7, EPS, HouseSystem::Sripati).unwrap();
    for i in 0..12 {
        let a = p.cusps_deg[(i + 11) % 12];
        let mid = a + (p.cusps_deg[i] - a).rem_euclid(360.0) / 2.0;
        assert!(diff(s.cusps_deg[i], mid) < 1e-9);
    }
}

#[test]
fn polar_latitudes_fail_cleanly_for_time_systems() {
    for sys in [HouseSystem::Placidus, HouseSystem::Koch] {
        let r = houses_from_armc(80.0, 70.0, EPS, sys);
        assert!(matches!(r, Err(Error::OutOfRange(_))), "{sys:?}: {r:?}");
    }
    // Geometric systems still work there.
    for sys in [
        HouseSystem::Regiomontanus,
        HouseSystem::Campanus,
        HouseSystem::Porphyry,
        HouseSystem::Equal,
    ] {
        assert!(houses_from_armc(80.0, 70.0, EPS, sys).is_ok(), "{sys:?}");
    }
    assert!(houses_from_armc(80.0, 90.0, EPS, HouseSystem::Equal).is_err());
    assert!(houses_from_armc(f64::NAN, 10.0, EPS, HouseSystem::Equal).is_err());
}

#[test]
fn whole_sign_and_sidereal_shift() {
    let h = houses_from_armc(75.0, 27.7, EPS, HouseSystem::WholeSign).unwrap();
    assert_eq!(h.cusps_deg[0] % 30.0, 0.0);
    assert!((h.angles.ascendant_deg - h.cusps_deg[0]).rem_euclid(360.0) < 30.0);
    // A sidereal shift moves equal cusps by exactly the offset.
    let e0 = houses_offset(75.0, 27.7, EPS, HouseSystem::Placidus, 0.0).unwrap();
    let e1 = houses_offset(75.0, 27.7, EPS, HouseSystem::Placidus, 24.1).unwrap();
    for i in 0..12 {
        assert!(diff(e0.cusps_deg[i] - 24.1, e1.cusps_deg[i]) < 1e-9);
    }
    let w = houses_offset(75.0, 27.7, EPS, HouseSystem::WholeSign, 24.1).unwrap();
    assert_eq!(w.cusps_deg[0] % 30.0, 0.0);
    assert!((w.angles.ascendant_deg - w.cusps_deg[0]).rem_euclid(360.0) < 30.0);
}

#[test]
fn armc_matches_meeus_example_12a() {
    // Meeus, Astronomical Algorithms, example 12.a: 1987 April 10, 0h UT,
    // apparent sidereal time at Greenwich 13h 10m 46.1351s. (Meeus uses
    // the IAU 1982/1980 models; IAU 2006/2000A differs by milliseconds.)
    let t = Time::from_jd(crate::TimeScale::UT1, 2_446_895.5, 0.0).unwrap();
    let st = crate::coords::sidereal_time(t, 0.0, &crate::DeltaTModel::BUILT_IN).unwrap();
    let (armc, eps) = (st.armc_deg, st.obliquity_deg);
    let want = (13.0 + 10.0 / 60.0 + 46.1351 / 3600.0) * 15.0;
    assert!(
        (armc - want).abs() * 240.0 < 0.01,
        "{} s",
        (armc - want) * 240.0
    );
    // Meeus example 22.a gives the true obliquity 23°26′36.850″ for
    // 1987 April 10, 0h TD (TT); at 0h UT it differs by < 0.001″.
    let want_eps = 23.0 + 26.0 / 60.0 + 36.850 / 3600.0;
    assert!(
        (eps - want_eps).abs() * 3600.0 < 0.05,
        "{}″",
        (eps - want_eps) * 3600.0
    );
}

#[test]
fn codes_never_change() {
    assert_eq!(HouseSystem::WholeSign.code(), 1);
    assert_eq!(HouseSystem::Placidus.code(), 7);
    assert_eq!(HouseSystem::PullenSr.code(), 21);
    assert_eq!(HouseSystem::Sunshine.code(), 22);
    assert_eq!(HouseSystem::from_code(0), None);
    assert_eq!(HouseSystem::from_code(23), None);
    for s in HouseSystem::ALL.into_iter().chain([HouseSystem::Sunshine]) {
        assert_eq!(HouseSystem::from_code(s.code()), Some(s));
        assert_eq!(s.name().parse(), Ok(s));
        assert_eq!(format!("{s:?}").parse(), Ok(s));
    }
    assert_eq!("whole sign".parse(), Ok(HouseSystem::WholeSign));
    assert!("".parse::<HouseSystem>().is_err());
}

#[test]
fn carter_krusinski_and_equal_aries() {
    let (armc, lat) = (123.4, 27.7);
    let h = houses_from_armc(armc, lat, EPS, HouseSystem::Carter).unwrap();
    // Right ascensions of the cusps step by exactly 30° from the
    // Ascendant's.
    let ra = |l: f64| ra_dec_of_lon(l, EPS).0.to_degrees();
    for i in 0..12 {
        let d = diff(ra(h.cusps_deg[(i + 1) % 12]), ra(h.cusps_deg[i]) + 30.0);
        assert!(d.abs() < 1e-9, "Carter {i}: {d}");
    }
    assert!(diff(h.cusps_deg[0], h.angles.ascendant_deg).abs() < 1e-9);
    let k = houses_from_armc(armc, lat, EPS, HouseSystem::Krusinski).unwrap();
    assert!(diff(k.cusps_deg[0], k.angles.ascendant_deg).abs() < 1e-9);
    assert!(diff(k.cusps_deg[9], k.angles.mc_deg).abs() < 1e-9);
    // Each cusp's hour circle passes through its point on the
    // Ascendant–zenith circle, so the RA of cusp k matches that point.
    let s = Sphere::new(armc.to_radians(), lat.to_radians(), EPS.to_radians());
    let asc = k.angles.ascendant_deg.to_radians();
    let (se, ce) = s.eps.sin_cos();
    let a = [asc.cos(), asc.sin() * ce, asc.sin() * se];
    let b = add(s.z, scale(a, -dot(s.z, a)));
    let b = scale(b, 1.0 / dot(b, b).sqrt());
    for i in [1usize, 2, 10, 11] {
        let th = -(i as f64) * PI / 6.0;
        let p = add(scale(a, th.cos()), scale(b, th.sin()));
        let ra_p = p[1].atan2(p[0]).to_degrees();
        assert!(diff(ra(k.cusps_deg[i]), ra_p).abs() < 1e-9, "Krusinski {i}");
    }
    let e = houses_from_armc(armc, lat, EPS, HouseSystem::EqualAries).unwrap();
    assert_eq!(e.cusps_deg[0], 0.0);
    assert_eq!(e.cusps_deg[3], 90.0);
}

#[test]
fn gauquelin_sectors_agree_with_placidus() {
    let (armc, lat) = (77.0, 48.85);
    let g = gauquelin_sectors(armc, lat, EPS).unwrap();
    let p = houses_from_armc(armc, lat, EPS, HouseSystem::Placidus).unwrap();
    // Every third sector boundary is a Placidus cusp, running backwards:
    // sector 1 = cusp 1, 4 = cusp 12, 7 = cusp 11, 10 = cusp 10,
    // 13 = cusp 9, 16 = cusp 8, 19 = cusp 7, …
    for j in 0..12 {
        let cusp = p.cusps_deg[(12 - j) % 12];
        assert!(
            diff(g[3 * j], cusp).abs() < 1e-8,
            "sector {} vs {}",
            3 * j + 1,
            cusp
        );
    }
    // Sectors decrease in longitude (clockwise numbering).
    for j in 0..36 {
        let step = norm360(g[j] - g[(j + 1) % 36]);
        assert!(step > 0.0 && step < 30.0, "{j}: {step}");
    }
    assert!(gauquelin_sectors(armc, 80.0, EPS).is_err());
}

#[test]
fn apc_and_sunshine() {
    // APC at ε 23.44°, φ 52°, ARMC 100°: cross-check against the values
    // of I. de Boer's published APC routine (ingmardeboer.nl).
    let want = [
        187.008, 209.905, 239.497, 279.189, 317.166, 344.753, 7.008, 28.734, 58.098, 99.189,
        138.465, 165.865,
    ];
    let h = houses_from_armc(100.0, 52.0, 23.44, HouseSystem::Apc).unwrap();
    for i in 0..12 {
        assert!(
            diff(h.cusps_deg[i], want[i]) < 1e-3,
            "APC {} {}",
            i + 1,
            h.cusps_deg[i]
        );
    }
    // Sunshine with the Sun on the Ascendant's parallel = APC.
    let dec = (23.44f64.to_radians().sin() * h.angles.ascendant_deg.to_radians().sin())
        .asin()
        .to_degrees();
    let s = sunshine_houses_from_armc(100.0, 52.0, 23.44, dec).unwrap();
    for i in 0..12 {
        assert!(diff(s.cusps_deg[i], h.cusps_deg[i]) < 1e-9);
    }
    // Sun at +20°: independent evaluation of Makransky's construction
    // by the closed formula (hour-angle reduction to the equator).
    let want = [
        187.008, 203.858, 230.898, 279.189, 325.137, 350.516, 7.008, 32.839, 62.387, 99.189,
        134.481, 161.981,
    ];
    let s = sunshine_houses_from_armc(100.0, 52.0, 23.44, 20.0).unwrap();
    for i in 0..12 {
        assert!(diff(s.cusps_deg[i], want[i]) < 1e-3, "Sunshine {}", i + 1);
    }
    // Circumpolar Sun: undefined.
    assert!(sunshine_houses_from_armc(100.0, 70.0, 23.44, 23.0).is_err());
}

#[test]
fn pullen_and_horizontal() {
    // Pullen SD with q = 60°: houses 10–12 = 22.5, 15, 22.5 and 7–9 =
    // 37.5, 45, 37.5 (Pullen's formulas).
    let (top, bottom) = pullen_sd(60.0);
    assert_eq!(top, [22.5, 15.0, 22.5]);
    assert_eq!(bottom, [37.5, 45.0, 37.5]);
    // Narrow quadrant: bisected, empty middle house; continuous at 30°.
    assert_eq!(pullen_sd(20.0).0, [10.0, 0.0, 10.0]);
    let (a, b) = (pullen_sd(30.0 - 1e-9), pullen_sd(30.0 + 1e-9));
    for i in 0..3 {
        assert!((a.0[i] - b.0[i]).abs() < 1e-6 && (a.1[i] - b.1[i]).abs() < 1e-6);
    }
    // Pullen SR: q = 90° gives 30° houses; ratios hold in general.
    let (t, b) = pullen_sr(90.0).unwrap();
    for v in t.iter().chain(b.iter()) {
        assert!((v - 30.0).abs() < 1e-9);
    }
    let (t, b) = pullen_sr(70.0).unwrap();
    let r = t[0] / t[1];
    assert!((t.iter().sum::<f64>() - 70.0).abs() < 1e-9);
    assert!((b.iter().sum::<f64>() - 110.0).abs() < 1e-9);
    assert!((b[1] / t[1] - r.powi(4)).abs() < 1e-9 && (b[0] / t[1] - r.powi(3)).abs() < 1e-9);
    // Horizontal: house 1 is the antivertex, house 10 the MC, and each
    // cusp lies at its azimuth (90° − 30°(k − 1)).
    for &(armc, lat) in &[(75.0, 27.7), (300.0, 51.5), (10.0, -33.9), (12.0, 0.0)] {
        let h = houses_from_armc(armc, lat, EPS, HouseSystem::Horizontal).unwrap();
        assert!(diff(h.cusps_deg[0], h.angles.vertex_deg + 180.0) < 1e-9);
        assert!(diff(h.cusps_deg[9], h.angles.mc_deg) < 1e-9);
        let s = Sphere::new(armc.to_radians(), lat.to_radians(), EPS.to_radians());
        for k in [1usize, 2, 10, 11] {
            if lat.abs() < 23.5 {
                continue;
            }
            let l = h.cusps_deg[k].to_radians();
            let (se, ce) = s.eps.sin_cos();
            let v = [l.cos(), l.sin() * ce, l.sin() * se];
            let az = dot(v, s.e).atan2(dot(v, s.n)).to_degrees();
            // South of the tropics the MC is north of the zenith.
            let want = if lat < 0.0 {
                90.0 + 30.0 * k as f64
            } else {
                90.0 - 30.0 * k as f64
            };
            assert!(
                diff(az, want) < 1e-6 || diff(az, want + 180.0) < 1e-6,
                "{armc} {lat} cusp {} az {az}",
                k + 1
            );
        }
    }
}

#[test]
fn house_of_places_longitudes() {
    let h = houses_from_armc(200.0, 27.7, EPS, HouseSystem::Placidus).unwrap();
    for i in 0..12 {
        let c = h.cusps_deg[i];
        let n = h.cusps_deg[(i + 1) % 12];
        let mid = c + norm360(n - c) / 2.0;
        let x = h.house_of(norm360(mid)).unwrap();
        assert!((x - (i as f64 + 1.5)).abs() < 1e-9, "{i}: {x}");
        assert!((h.house_of(c).unwrap() - (i as f64 + 1.0)).abs() < 1e-9);
    }
    assert!(h.house_of(f64::NAN).is_err());
}
