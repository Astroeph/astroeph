//! Arbitrary bodies, times, places and options into the calls that use the
//! built-in data: every call must return Ok or Err, never panic or hang,
//! and no Ok position may hold a NaN.
#![no_main]
use astroeph::{
    Ayanamsha, Body, Engine, HouseSystem, Place, RiseSetOptions, Time, TimeScale, Zodiac,
};
use libfuzzer_sys::fuzz_target;
use std::sync::LazyLock;

static ENGINE: LazyLock<Engine> = LazyLock::new(|| Engine::load_built_in().unwrap());

const POINTS: [Body; 5] = [
    Body::TrueNode,
    Body::MeanNode,
    Body::Lilith,
    Body::TrueLilith,
    Body::InterpolatedLilith,
];

fuzz_target!(|data: &[u8]| {
    let f: Vec<f64> = data
        .chunks_exact(8)
        .map(|c| f64::from_le_bytes(c.try_into().unwrap()))
        .collect();
    let g = |i: usize| f.get(i).copied().unwrap_or(0.5);
    let pick = |i: usize, n: usize| (g(i).abs() as usize) % n;
    let eph = &*ENGINE;
    let bodies: Vec<Body> = Body::ALL
        .into_iter()
        .chain(Body::ASTEROIDS)
        .chain(Body::HYPOTHETICAL)
        .chain(POINTS)
        .chain([Body::Naif(g(13) as i32)])
        .collect();
    let body = bodies[pick(7, bodies.len())];
    let ayanamsha = Ayanamsha::ALL[pick(8, Ayanamsha::ALL.len())];
    let zodiac = if g(8) < 0.0 {
        Zodiac::Tropical
    } else {
        Zodiac::Sidereal(ayanamsha)
    };
    let Ok(t) = Time::from_jd(TimeScale::TT, g(0), g(1)) else {
        return;
    };
    // Windows of at most 60 days keep one run short.
    let Ok(end) = t.add_seconds((g(2) % 60.0) * 86_400.0) else {
        return;
    };
    let finite = |p: astroeph::Position| {
        assert!(
            p.longitude_deg.is_finite() && p.latitude_deg.is_finite() && p.distance_au.is_finite(),
            "{body}: {p:?}"
        );
        assert!((0.0..360.0).contains(&p.longitude_deg), "{body}: {p:?}");
    };
    if let Ok(p) = eph.position(body, t, zodiac) {
        finite(p);
    }
    let _ = eph.appearance(body, t);
    let _ = eph.ingresses(body, g(3), t, end, zodiac);
    let _ = eph.longitude_crossings(body, g(3), t, end, zodiac);
    let _ = eph.stations(body, t, end, zodiac);
    let _ = eph.node_crossings(body, t, end);
    let _ = eph.latitude_extremes(body, t, end);
    let _ = eph.moon_phases(t, end);
    let _ = eph.solar_eclipses(t, end);
    let Ok(place) = Place::new(g(4), g(5), g(6)) else {
        return;
    };
    if let Ok(p) = eph.position_at(body, &place, t, zodiac) {
        finite(p);
    }
    let system = HouseSystem::ALL[pick(9, HouseSystem::ALL.len())];
    if let Ok(h) = eph.houses_at(&place, t, system, zodiac) {
        assert!(h.cusps_deg.iter().all(|c| c.is_finite()), "{system:?}: {h:?}");
        let _ = h.house_of(g(10));
    }
    let options = RiseSetOptions {
        horizon_altitude_deg: g(11),
        ..RiseSetOptions::default()
    };
    let _ = eph.rise_set(body, &place, t, end, &options);
    let _ = eph.solar_eclipses_at(&place, t, end);
});
