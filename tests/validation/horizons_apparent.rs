//! Apparent places of date (precession, nutation, light deflection,
//! aberration, Earth rotation, topocentric parallax) against NASA JPL
//! Horizons observer tables (`tests/data/horizons_apparent.csv`).
//!
//! What can be compared, and why only 1995–2026:
//! * Horizons computes "apparent" coordinates of date with the IAU 1976/1980
//!   precession–nutation corrected by measured IERS celestial-pole offsets.
//!   Where those measurements exist (1962 onward), its pole agrees with
//!   IAU 2006/2000A, which we implement, so **declination** must agree.
//! * Its RA origin is the IAU 1976 equinox, which Horizons documents as
//!   offset by about −53 mas from the IAU 2006/2000A equinox. That offset is
//!   the same for every body on a date, so we check that all bodies show the
//!   **same RA offset** (within a few mas), of about that size.
//! * Outside the measured era Horizons uses the uncorrected 1976/1980 models
//!   and its own ΔT extrapolation, which differ from IAU 2006/2000A and from
//!   our ΔT by up to arcseconds; those rows are not tested.
//! * For the topocentric site, Horizons applies measured polar motion; we
//!   apply the same IERS EOP C04 values (below).

use astroeph::{Body, Correction, Engine, Frame, Place, Time, TimeScale};

fn kernel() -> Engine {
    Engine::load_file(crate::data_file()).expect("kernel opens")
}

/// IERS EOP 14 C04 polar motion (xₚ, yₚ arcsec) at the tested dates (JD TT).
const POLAR_MOTION: [(f64, f64, f64); 6] = [
    (2_449_930.9, 0.279_595, 0.264_578),
    (2_451_545.0, 0.043_261, 0.377_991),
    (2_455_362.75, 0.010_295, 0.473_402),
    (2_458_928.5, 0.038_752, 0.385_028),
    (2_460_676.25, 0.144_115, 0.305_105),
    (2_461_192.6, 0.182_002, 0.407_673),
];

#[test]
fn apparent_places_match_horizons() {
    let eph = kernel();
    let ktm = Place::new(27.7172, 85.324, 1400.0).unwrap();
    // (jd, RA offset mas) per row, to compare offsets within each date.
    let mut offsets: Vec<(f64, f64)> = Vec::new();
    let mut checked = 0;
    let mut worst_dec: f64 = 0.0;
    for line in include_str!("../data/horizons_apparent.csv").lines() {
        if line.starts_with('#') || line.trim().is_empty() {
            continue;
        }
        let f: Vec<&str> = line.split(',').map(str::trim).collect();
        let jd: f64 = f[2].parse().unwrap();
        let Some(&(_, xp, yp)) = POLAR_MOTION.iter().find(|p| p.0 == jd) else {
            continue; // outside the IERS-measured era (see module docs)
        };
        let (ra, dec, delta_au): (f64, f64, f64) = (
            f[5].parse().unwrap(),
            f[6].parse().unwrap(),
            f[7].parse().unwrap(),
        );
        let body = match f[1] {
            "10" => Body::Sun,
            "301" => Body::Moon,
            "4" => Body::Mars,
            // 5 is the barycentre of Jupiter and its moons, 599 its centre.
            "5" => Body::Naif(5),
            "599" => Body::Jupiter,
            "699" => Body::Saturn,
            "999" => Body::Pluto,
            "299" => Body::Venus,
            other => panic!("unexpected target {other}"),
        };
        let t = Time::from_jd(TimeScale::TT, jd, 0.0).unwrap();
        let s = match f[0] {
            "geo" => eph
                .observe(body, Body::Earth, t, Correction::Apparent)
                .unwrap(),
            "ktm" => eph
                .observe_at(
                    body,
                    &ktm.with_polar_motion(xp, yp),
                    t,
                    Correction::Apparent,
                )
                .unwrap(),
            other => panic!("unexpected site {other}"),
        };
        let astroeph::coords::Spherical {
            longitude_deg: ra2,
            latitude_deg: dec2,
            distance_km: dist,
        } = s.to_frame(Frame::TrueEquatorOfDate, t).spherical();
        let ddec = (dec2 - dec) * 3.6e6;
        let dra = ((ra2 - ra + 540.0).rem_euclid(360.0) - 180.0) * 3.6e6;
        let ddist = dist - delta_au * astroeph::AU_KM;
        // A compact .aeph file adds its compression budget.
        let aeph = crate::data_file().ends_with(".aeph");
        let (tol_dec, tol_km) = if aeph { (1.6, 2.0) } else { (1.5, 0.02) };
        // Our series for the planets' centres.
        let tol_km = if f[1].ends_with("99") && f[1] != "299" {
            tol_km + 0.6
        } else {
            tol_km
        };
        assert!(ddec.abs() < tol_dec, "{line}: Dec off by {ddec:.2} mas");
        assert!(
            ddist.abs() < tol_km,
            "{line}: distance off by {ddist:.4} km"
        );
        worst_dec = worst_dec.max(ddec.abs());
        offsets.push((jd, dra));
        checked += 1;
    }
    assert_eq!(checked, 96);
    for &(jd, _, _) in &POLAR_MOTION {
        let v: Vec<f64> = offsets.iter().filter(|o| o.0 == jd).map(|o| o.1).collect();
        let mean = v.iter().sum::<f64>() / v.len() as f64;
        assert!(
            (35.0..65.0).contains(&mean),
            "JD {jd}: equinox offset {mean:.1} mas"
        );
        for x in &v {
            assert!(
                (x - mean).abs() < 4.0,
                "JD {jd}: RA offset {x:.2} vs mean {mean:.2} mas"
            );
        }
    }
    eprintln!("checked {checked} apparent places; worst Dec difference {worst_dec:.2} mas");
}

/// Uranus passing behind the Sun in June 2029 (0.0026° from its centre at
/// the closest). Horizons bends its light up to the edge of the Sun (0.263°)
/// and not behind it, and so do we. Geocentric apparent places from NASA JPL
/// Horizons (quantity 2, TT), retrieved 2026-12-23.
#[test]
fn a_planet_behind_the_sun_is_not_deflected() {
    // JD (TT), RA, Dec, distance from the Sun's centre, all in degrees.
    const URANUS: [(f64, f64, f64, f64); 8] = [
        (2_462_291.682_2, 72.968_248_801, 22.514_671_787, 0.4509),
        (2_462_291.842_2, 72.978_525_490, 22.515_810_292, 0.3072),
        (2_462_291.882_2, 72.981_117_169, 22.516_097_661, 0.2713),
        (2_462_291.897_2, 72.981_586_672, 22.516_147_065, 0.2574),
        (2_462_291.912_2, 72.982_537_439, 22.516_252_221, 0.2439),
        (2_462_292.082_2, 72.993_313_011, 22.517_443_537, 0.0912),
        (2_462_292.142_2, 72.997_116_243, 22.517_863_803, 0.0373),
        (2_462_292.182_2, 72.999_651_755, 22.518_143_922, 0.0026),
    ];
    let eph = kernel();
    for (jd, ra, dec, from_sun) in URANUS {
        let t = Time::from_jd(TimeScale::TT, jd, 0.0).unwrap();
        let p = eph
            .observe(Body::Uranus, Body::Earth, t, Correction::Apparent)
            .unwrap()
            .to_frame(Frame::TrueEquatorOfDate, t)
            .ra_dec();
        // The offsets of Horizons' equinox and pole (see above), the same for
        // every row: a deflection of 1.75″ and more would show.
        let d_ra = (p.right_ascension_deg - ra) * 3600.0 + 0.032;
        let d_dec = (p.declination_deg - dec) * 3600.0 + 0.014;
        assert!(
            d_ra.abs() < 0.003 && d_dec.abs() < 0.003,
            "{from_sun}°: {d_ra}″ {d_dec}″"
        );
        // Direct motion of 0.059° a day all the time.
        let p = eph
            .position(Body::Uranus, t, astroeph::Zodiac::Tropical)
            .unwrap();
        assert!(
            !p.retrograde && (p.longitude_speed_deg_day - 0.059).abs() < 0.0025,
            "{p:?}"
        );
    }
}

/// Jupiter and Saturn do not bend the light on its way to themselves: what
/// is left seen from there is the deflection by the Sun and the other one,
/// far under an arcsecond away from the Sun.
#[test]
fn an_observer_is_no_deflector() {
    let eph = kernel();
    for observer in [
        Body::Jupiter,
        Body::Saturn,
        Body::Naif(599),
        Body::Naif(5),
        Body::Naif(6),
    ] {
        for k in 0..400 {
            let t = Time::from_jd(TimeScale::TT, 2_458_849.5 + f64::from(k) * 9.0, 0.0).unwrap();
            let look = |corr| {
                let s = eph.observe(Body::Neptune, observer, t, corr).unwrap();
                let d = s.distance_km();
                s.position.map(|x| x / d)
            };
            let sun = eph
                .observe(Body::Sun, observer, t, Correction::LightTime)
                .unwrap();
            let (a, b) = (
                look(Correction::Apparent),
                look(Correction::LightTimeAberration),
            );
            let cos = (0..3).map(|i| a[i] * sun.position[i]).sum::<f64>() / sun.distance_km();
            if cos > 0.98 {
                continue; // within 11° of the Sun
            }
            let shift = (0..3).map(|i| (a[i] - b[i]).powi(2)).sum::<f64>().sqrt();
            let shift = shift.to_degrees() * 3600.0;
            assert!(shift < 0.02, "{observer:?} {k}: {shift}″");
        }
    }
}
