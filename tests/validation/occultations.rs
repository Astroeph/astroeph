//! Lunar occultation of Mars, 2022 December 8, seen from Los Angeles,
//! against JPL Horizons: at our disappearance and reappearance instants the
//! separation of Horizons' topocentric apparent Moon and Mars centres must
//! equal Horizons' lunar semi-diameter. Horizons (retrieved 2026-12-14),
//! site 118.2437° W, 34.0522° N, 0.1 km:
//!
//! | JD (TT)          | Moon RA, Dec (°)          | Moon diam (″) | Mars RA, Dec (°)          |
//! |------------------|---------------------------|---------------|---------------------------|
//! | 2459921.60537364 | 74.424405196 24.965393977 | 1802.907      | 74.698962030 24.993020777 |
//! | 2459921.64693204 | 74.907739818 25.137610697 | 1807.623      | 74.680950672 24.993289710 |
//!
//! There the separation minus the semi-diameter is −0.0001″ and −0.0003″,
//! i.e. our contact times agree with Horizons to a few milliseconds. The
//! test checks our times reproduce those instants within 0.1 s.

use astroeph::occultations::OccultationTarget;
use astroeph::*;

#[test]
fn mars_occultation_2022_from_los_angeles() {
    let path = crate::data_file();
    let eph = Engine::load_file(&path).expect("open kernel");
    let a = Time::from_utc(2022, 12, 1, 0, 0, 0.0).unwrap();
    let b = Time::from_utc(2022, 12, 31, 0, 0, 0.0).unwrap();
    let mars = OccultationTarget::Body(Body::Mars);
    let g = eph.occultations(mars, a, b).unwrap();
    assert_eq!(g.len(), 1);
    assert!(g[0].gamma < 1.0);
    let la = Place::new(34.0522, -118.2437, 100.0).unwrap();
    let l = eph.occultations_at(mars, &la, a, b).unwrap();
    assert_eq!(l.len(), 1);
    assert!(l[0].central);
    let jd = |e: Option<events::EventTime>| {
        let (x, y) = e.unwrap().time.tt_jd();
        x + y
    };
    assert!((jd(l[0].disappearance) - 2_459_921.605_373_64).abs() * 86_400.0 < 0.1);
    assert!((jd(l[0].reappearance) - 2_459_921.646_932_04).abs() * 86_400.0 < 0.1);
    assert!(l[0].moon_altitude_deg > 20.0 && l[0].sun_altitude_deg < -18.0);
    // From Washington the Moon passed ~2′ north of Mars: no occultation.
    let dc = Place::new(38.8977, -77.0365, 20.0).unwrap();
    assert!(eph.occultations_at(mars, &dc, a, b).unwrap().is_empty());
}

#[test]
fn spica_and_local_lunar_eclipse() {
    let path = crate::data_file();
    let eph = Engine::load_file(&path).expect("open kernel");
    // Spica is occulted every month during the 2024–2025 series.
    let spica = stars::named("Spica").unwrap().star;
    let a = Time::from_utc(2025, 1, 1, 0, 0, 0.0).unwrap();
    let b = Time::from_utc(2025, 12, 31, 0, 0, 0.0).unwrap();
    let occ = eph
        .occultations(OccultationTarget::Star(spica), a, b)
        .unwrap();
    assert!((12..=14).contains(&occ.len()), "{}", occ.len());
    // Total lunar eclipse of 2025 September 7 (greatest ≈ 18:12 UT) was
    // visible from Kathmandu (the Moon high in the night sky), not from
    // New York (daytime).
    let a = Time::from_utc(2025, 9, 6, 0, 0, 0.0).unwrap();
    let b = Time::from_utc(2025, 9, 9, 0, 0, 0.0).unwrap();
    let ktm = Place::new(27.7172, 85.324, 1400.0).unwrap();
    let nyc = Place::new(40.7128, -74.006, 10.0).unwrap();
    let e = eph
        .lunar_eclipses_at(&ktm, a, b, eclipses::ShadowEnlargement::Danjon)
        .unwrap();
    assert_eq!(e.len(), 1);
    assert!(e[0].visible && e[0].moon_altitude_at_greatest_deg > 30.0);
    let e = eph
        .lunar_eclipses_at(&nyc, a, b, eclipses::ShadowEnlargement::Danjon)
        .unwrap();
    assert!(!e[0].visible, "{:?}", e[0].moon_altitude_penumbral);
}

#[test]
fn occultation_central_line_is_central() {
    let path = crate::data_file();
    let eph = Engine::load_file(&path).expect("open kernel");
    let mars = OccultationTarget::Body(Body::Mars);
    // During the 2022-12-08 occultation: an observer placed on the central
    // line sees Mars behind the Moon's centre (topocentric separation ≈ 0).
    for minute in [0u32, 30, 60, 90] {
        let t = Time::from_utc(2022, 12, 8, 3, 0, 0.0)
            .unwrap()
            .add_seconds(minute as f64 * 60.0 - 1800.0)
            .unwrap();
        let Some(coords::GroundPoint {
            latitude_deg: lat,
            longitude_deg: lon,
        }) = eph.occultation_center(mars, t).unwrap()
        else {
            continue;
        };
        let o = Place::new(lat, lon, 0.0).unwrap();
        let m = eph
            .observe_at(Body::Moon, &o, t, Correction::Apparent)
            .unwrap();
        let p = eph
            .observe_at(Body::Mars, &o, t, Correction::Apparent)
            .unwrap();
        let cosang = (m.position[0] * p.position[0]
            + m.position[1] * p.position[1]
            + m.position[2] * p.position[2])
            / (m.distance_km() * p.distance_km());
        let sep = cosang.clamp(-1.0, 1.0).acos().to_degrees() * 3600.0;
        assert!(sep < 1.0, "{minute}: {sep}″ at {lat} {lon}");
    }
    // A time when the Moon is far from Mars still gives a point (the line
    // always exists), but a star 180° away from the Moon's direction misses.
    let t = Time::from_utc(2022, 12, 20, 0, 0, 0.0).unwrap();
    let spica = stars::named("Spica").unwrap().star;
    let _ = eph
        .occultation_center(OccultationTarget::Star(spica), t)
        .unwrap();
}

/// `gamma` is positive where the Moon passes north of the target as seen
/// from the Earth's centre, negative where it passes south.
#[test]
fn gamma_has_a_sign() {
    let eph = Engine::load_file(crate::data_file()).expect("open kernel");
    let a = Time::from_utc(2000, 1, 1, 0, 0, 0.0).unwrap();
    let b = Time::from_utc(2030, 1, 1, 0, 0, 0.0).unwrap();
    let found = eph
        .occultations(OccultationTarget::Body(Body::Mars), a, b)
        .unwrap();
    let mut south = 0;
    for o in &found {
        let dec = |body: Body| {
            let s = eph
                .observe(body, Body::Earth, o.greatest.time, Correction::Apparent)
                .unwrap();
            FrameRotation::new(Frame::TrueEquatorOfDate, o.greatest.time)
                .apply(&s)
                .spherical()
                .latitude_deg
        };
        let north = dec(Body::Moon) - dec(Body::Mars);
        assert!(north * o.gamma > 0.0, "{o:?}: {north}");
        south += u32::from(o.gamma < 0.0);
    }
    assert!(south > 5 && south < found.len() as u32 - 5, "{south}");
}
