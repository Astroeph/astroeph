//! Timing of the higher-level features, for any data file.
//!
//! Usage: `cargo run --release --example feature_bench -- path/to/file`

use std::time::Instant;

use astroeph::HouseSystem;
use astroeph::eclipses::ShadowEnlargement;
use astroeph::events::Zodiac;
use astroeph::hypothetical::Hypothetical;
use astroeph::sidereal::Ayanamsha;
use astroeph::visibility::CrescentSession;
use astroeph::{Body, Engine, Place, Time, stars};

const SUN_MOON: [Body; 2] = [Body::Moon, Body::Sun];
const LAHIRI: Zodiac = Zodiac::Sidereal(Ayanamsha::Lahiri);

fn per_call<F: FnMut(usize)>(n: usize, mut f: F) -> f64 {
    let t0 = Instant::now();
    for i in 0..n {
        f(i);
    }
    t0.elapsed().as_secs_f64() / n as f64
}

fn show(name: &str, secs: f64) {
    if secs < 1e-3 {
        println!("| {name} | {:.2} µs |", secs * 1e6);
    } else {
        println!("| {name} | {:.1} ms |", secs * 1e3);
    }
}

fn main() -> Result<(), Box<dyn std::error::Error>> {
    let path = std::env::args().nth(1).ok_or("give a data file path")?;
    let eph = Engine::load_file(&path)?;
    let ktm = Place::new(27.7172, 85.324, 1400.0)?;
    let t0 = Time::from_utc(2026, 1, 1, 0, 0, 0.0)?;
    let at = |i: usize| t0.add_seconds(i as f64 * 3_607.0).unwrap();
    let year = t0.add_seconds(365.25 * 86_400.0)?;
    // Warm the pages.
    let _ = eph.longitudes(&SUN_MOON, t0, LAHIRI)?;

    println!("| Feature | Time per call |\n|---|---|");
    show(
        "Placidus houses",
        per_call(20_000, |i| {
            let _ = eph.houses_at(&ktm, at(i), HouseSystem::Placidus, Zodiac::Tropical);
        }),
    );
    show(
        "Lahiri ayanamsha (true)",
        per_call(20_000, |i| {
            let _ = Ayanamsha::Lahiri.value(at(i));
        }),
    );
    show(
        "Sidereal Sun + Moon",
        per_call(2_000, |i| {
            let _ = eph.longitudes(&SUN_MOON, at(i), LAHIRI);
        }),
    );
    show(
        "Star lookup by name (1,935 stars)",
        per_call(20_000, |_| {
            let _ = stars::find("Vega");
        }),
    );
    show(
        "Hypothetical body (Hades), geocentric",
        per_call(20_000, |i| {
            let _ = eph.hypothetical_position(Hypothetical::Hades, at(i));
        }),
    );
    show(
        "Odeh crescent at an instant",
        per_call(2_000, |i| {
            let _ = eph.odeh_crescent(&ktm, at(i));
        }),
    );
    show(
        "Crescent visibility for an evening (Yallop + Odeh)",
        per_call(50, |i| {
            let _ = eph.crescent_visibility_odeh(&ktm, at(i * 24), CrescentSession::Evening);
        }),
    );
    show(
        "One year of Moon phases",
        per_call(5, |_| {
            let _ = eph.moon_phases(t0, year);
        }),
    );
    show(
        "One year of solar eclipse search",
        per_call(3, |_| {
            let _ = eph.solar_eclipses(t0, year);
        }),
    );
    let total = Time::from_utc(2027, 8, 2, 10, 7, 0.0)?;
    show(
        "Both limits of an eclipse path at a moment",
        per_call(20_000, |i| {
            let _ = eph.solar_eclipse_limits(total.add_seconds(i as f64 * 0.1).unwrap_or(total));
        }),
    );
    let ten_years = t0.add_seconds(10.0 * 365.25 * 86_400.0)?;
    show(
        "Ten years of transits of Mercury",
        per_call(20, |_| {
            let _ = eph.transits(Body::Mercury, t0, ten_years);
        }),
    );
    show(
        "Constellation of the Moon",
        per_call(20_000, |i| {
            let _ = eph.constellation(Body::Moon, t0.add_seconds(i as f64 * 60.0).unwrap_or(t0));
        }),
    );
    show(
        "One year of lunar eclipse search",
        per_call(3, |_| {
            let _ = eph.lunar_eclipses(t0, year, ShadowEnlargement::Danjon);
        }),
    );
    let t = Instant::now();
    #[cfg(any(feature = "embedded", feature = "embedded-long"))]
    {
        let e = Engine::load_built_in()?;
        let _ = e.longitudes(&SUN_MOON, t0, LAHIRI)?;
        show(
            "Cold start: embedded data + first Sun + Moon",
            t.elapsed().as_secs_f64(),
        );
    }
    let _ = t;
    Ok(())
}
