//! Heliacal phenomena around known conjunctions (consistency with the
//! geometry): Venus inferior conjunction 2025 March 23 and Mercury superior
//! conjunction; Sirius' heliacal rising at Cairo (early August in our era).

use astroeph::heliacal::{HeliacalKind, HeliacalTarget, arcus_visionis_ptolemy};
use astroeph::*;

#[test]
fn venus_around_inferior_conjunction_2025() {
    let path = crate::data_file();
    let eph = Engine::load_file(&path).expect("open kernel");
    let ktm = Place::new(27.7172, 85.324, 1400.0).unwrap();
    let a = Time::from_utc(2025, 2, 1, 0, 0, 0.0).unwrap();
    let b = Time::from_utc(2025, 5, 1, 0, 0, 0.0).unwrap();
    let av = arcus_visionis_ptolemy(Body::Venus).unwrap();
    let ev = eph
        .heliacal_events(HeliacalTarget::Body(Body::Venus), &ktm, a, b, av)
        .unwrap();
    let ic = Time::from_utc(2025, 3, 23, 1, 0, 0.0)
        .unwrap()
        .tdb_seconds();
    let days = |e: &heliacal::HeliacalEvent| (e.at.time.tdb_seconds() - ic) / 86_400.0;
    let last_evening: Vec<_> = ev
        .iter()
        .filter(|e| e.kind == HeliacalKind::EveningLast)
        .collect();
    let first_morning: Vec<_> = ev
        .iter()
        .filter(|e| e.kind == HeliacalKind::MorningFirst)
        .collect();
    assert_eq!(last_evening.len(), 1, "{ev:?}");
    assert_eq!(first_morning.len(), 1, "{ev:?}");
    // Venus passed 8° north of the Sun: from northern latitudes it stays
    // visible until about two days before conjunction in the evening and is
    // seen again in the morning about two days before it as well (with
    // Ptolemy's 5° the two periods just touch).
    let le = days(last_evening[0]);
    let fm = days(first_morning[0]);
    assert!((-6.0..6.0).contains(&le), "{le}");
    assert!((-6.0..6.0).contains(&fm), "{fm}");
    for e in &ev {
        assert!(e.sun_altitude_deg <= -av);
    }
}

#[test]
fn sirius_heliacal_rising_at_cairo() {
    let path = crate::data_file();
    let eph = Engine::load_file(&path).expect("open kernel");
    let cairo = Place::new(30.0444, 31.2357, 23.0).unwrap();
    let sirius = stars::named("Sirius").unwrap().star;
    let a = Time::from_utc(2026, 6, 1, 0, 0, 0.0).unwrap();
    let b = Time::from_utc(2026, 9, 30, 0, 0, 0.0).unwrap();
    let ev = eph
        .heliacal_events(HeliacalTarget::Star(sirius), &cairo, a, b, 9.0)
        .unwrap();
    let hr: Vec<_> = ev
        .iter()
        .filter(|e| e.kind == HeliacalKind::MorningFirst)
        .collect();
    assert_eq!(hr.len(), 1, "{ev:?}");
    let u = hr[0].at.time.to_utc().unwrap();
    // Late July to mid-August.
    assert!(
        (u.month == 7 && u.day >= 20) || (u.month == 8 && u.day <= 15),
        "{u:?}"
    );
}

/// Schaefer (1987, *JHA* 18, S19, Table 3): heliacal rising of Sirius
/// (V = −1.46) at latitude 30° N in 1950 with the standard sky (k = 0.20,
/// zenith limit 6.0 mag): 133.8 days after the vernal equinox. His 1987
/// program differs in details (twilight extension, threshold calibration),
/// so agreement within ±3 days is the target.
#[test]
fn sirius_heliacal_rising_schaefer_1987() {
    use astroeph::vislimit::{SkyConditions, VisualTarget};
    let path = crate::data_file();
    let eph = Engine::load_file(&path).expect("open kernel");
    let obs = Place::new(30.0, 31.0, 0.0).unwrap();
    let sirius = stars::named("Sirius").unwrap().star;
    // Acuity giving a 6.0 mag zenith limit for B = 118 nL, k = 0.2.
    let sky = SkyConditions {
        extinction_v_mag: 0.20,
        dark_sky_zenith_nl: 118.0,
        acuity: 10f64.powf((6.27 - 6.0) / 2.5),
        include_moon: false,
    };
    let tt = |m, d| {
        Time::from_calendar(TimeScale::TT, 1950, m, d, 0, 0, 0.0, Calendar::Gregorian).unwrap()
    };
    let (a, b) = (tt(6, 15), tt(9, 15));
    let ev = eph
        .heliacal_events_by_brightness(
            VisualTarget::Star {
                star: sirius,
                magnitude: -1.46,
            },
            &obs,
            a,
            b,
            &sky,
        )
        .unwrap();
    let hr: Vec<_> = ev
        .iter()
        .filter(|e| e.kind == HeliacalKind::MorningFirst)
        .collect();
    assert_eq!(hr.len(), 1, "{ev:?}");
    let eq = eph
        .seasons(tt(1, 1), a)
        .unwrap()
        .into_iter()
        .find(|e| e.season == events::Season::MarchEquinox)
        .unwrap()
        .at;
    let days = (hr[0].at.time.tdb_seconds() - eq.time.tdb_seconds()) / 86_400.0;
    eprintln!(
        "Sirius heliacal rising {days:.2} d after equinox (Schaefer 133.8), Sun {:.1}°",
        hr[0].sun_altitude_deg
    );
    assert!((days - 133.8).abs() < 3.0, "{days}");
}

/// Schaefer (1987) Table 3: heliacal setting of Izar (V = 2.40) at 40° N,
/// 1950, standard sky: 248.6 days after the vernal equinox (his Fig. 2
/// says 247.9).
#[test]
fn izar_heliacal_setting_schaefer_1987() {
    use astroeph::vislimit::{SkyConditions, VisualTarget};
    let path = crate::data_file();
    let eph = Engine::load_file(&path).expect("open kernel");
    let obs = Place::new(40.0, 0.0, 0.0).unwrap();
    // ε Boo, to 0.001°: ample for an event found to the day.
    let izar = stars::Star {
        ra_deg: 221.247,
        dec_deg: 27.074,
        epoch_jd: 2_451_545.0,
        pm_ra_mas_yr: 0.0,
        pm_dec_mas_yr: 0.0,
        parallax_mas: 0.0,
        radial_velocity_km_s: 0.0,
    };
    let sky = SkyConditions {
        extinction_v_mag: 0.20,
        dark_sky_zenith_nl: 118.0,
        acuity: 10f64.powf((6.27 - 6.0) / 2.5),
        include_moon: false,
    };
    let tt = |m, d| {
        Time::from_calendar(TimeScale::TT, 1950, m, d, 0, 0, 0.0, Calendar::Gregorian).unwrap()
    };
    let ev = eph
        .heliacal_events_by_brightness(
            VisualTarget::Star {
                star: izar,
                magnitude: 2.40,
            },
            &obs,
            tt(10, 1),
            tt(12, 31),
            &sky,
        )
        .unwrap();
    let hs: Vec<_> = ev
        .iter()
        .filter(|e| e.kind == HeliacalKind::EveningLast)
        .collect();
    assert_eq!(hs.len(), 1, "{ev:?}");
    let eq = eph
        .seasons(tt(1, 1), tt(6, 1))
        .unwrap()
        .into_iter()
        .find(|e| e.season == events::Season::MarchEquinox)
        .unwrap()
        .at;
    let days = (hs[0].at.time.tdb_seconds() - eq.time.tdb_seconds()) / 86_400.0;
    eprintln!(
        "Izar heliacal setting {days:.2} d (Schaefer 248.6 / 247.9), Sun {:.1}°",
        hs[0].sun_altitude_deg
    );
    assert!((days - 248.3).abs() < 3.0, "{days}");
}

/// Venus near greatest brilliancy (Sept. 2026, V ≈ −4.7) can be seen in a
/// clear blue sky; Jupiter never can.
#[test]
fn venus_in_daylight() {
    use astroeph::vislimit::{SkyConditions, VisualTarget};
    let path = crate::data_file();
    let eph = Engine::load_file(&path).expect("open kernel");
    let ktm = Place::new(27.7172, 85.324, 1300.0).unwrap();
    let sky = SkyConditions {
        extinction_v_mag: 0.20,
        ..Default::default()
    };
    let t0 = Time::from_utc(2026, 9, 20, 0, 0, 0.0).unwrap();
    let (mut venus, mut jupiter) = (0, 0);
    for i in 0..96 {
        let t = t0.add_seconds(i as f64 * 900.0).unwrap();
        if eph
            .altitude_azimuth(Body::Sun, &ktm, t)
            .unwrap()
            .altitude_deg
            < 10.0
        {
            continue;
        }
        let v = eph
            .naked_eye_check(&VisualTarget::Body(Body::Venus), &ktm, t, &sky)
            .unwrap();
        if v.altitude_deg > 10.0 && v.margin > 0.0 {
            venus += 1;
        }
        let j = eph
            .naked_eye_check(&VisualTarget::Body(Body::Jupiter), &ktm, t, &sky)
            .unwrap();
        if j.margin > 0.0 {
            jupiter += 1;
        }
    }
    assert!(
        venus >= 4,
        "Venus visible in daylight at {venus} quarter-hours"
    );
    assert_eq!(jupiter, 0);
}

/// Around a superior conjunction (Venus, 2026 January 6) the physical model
/// gives one first evening visibility and no morning event: an evening star
/// that is up after sunset must not count as seen "in the morning" of the
/// next day. Then, at the 2026 October 24 inferior conjunction, the four
/// events come in the right order and each at its own twilight.
#[test]
fn venus_physical_model_morning_and_evening_apart() {
    let path = crate::data_file();
    let eph = Engine::load_file(&path).expect("open kernel");
    let ktm = Place::new(27.7172, 85.324, 1400.0).unwrap();
    let a = Time::from_utc(2026, 1, 1, 0, 0, 0.0).unwrap();
    let b = Time::from_utc(2026, 12, 31, 0, 0, 0.0).unwrap();
    let sky = vislimit::SkyConditions::default();
    let ev = eph
        .heliacal_events_by_brightness(vislimit::VisualTarget::Body(Body::Venus), &ktm, a, b, &sky)
        .unwrap();
    let kinds: Vec<HeliacalKind> = ev.iter().map(|e| e.kind).collect();
    assert_eq!(
        kinds,
        [
            HeliacalKind::EveningFirst,
            HeliacalKind::EveningLast,
            HeliacalKind::MorningFirst
        ],
        "{ev:?}"
    );
    for e in &ev {
        // Local solar hour at Kathmandu (UT + 5.69 h): mornings before 07,
        // evenings after 16.
        let (jd1, jd2) = e.at.time.ut1_jd();
        let hour = ((jd1 + jd2 + 0.5 + 85.324 / 360.0).fract() * 24.0 + 24.0) % 24.0;
        let morning = matches!(
            e.kind,
            HeliacalKind::MorningFirst | HeliacalKind::MorningLast
        );
        assert!(
            if morning { hour < 7.0 } else { hour > 16.0 },
            "{:?} at local hour {hour:.2}",
            e.kind
        );
    }
}
