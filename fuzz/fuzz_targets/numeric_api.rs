//! Arbitrary numbers and strings into the pure (no data file) functions:
//! every call must return Ok or Err, never panic.
#![no_main]
use astroeph::houses::{self, HouseSystem};
use astroeph::sidereal::{self, Ayanamsha};
use astroeph::smallbody::SmallBodyMagnitude;
use astroeph::{Time, TimeScale, coords, format, stars, vislimit};
use libfuzzer_sys::fuzz_target;

fuzz_target!(|data: &[u8]| {
    let f: Vec<f64> = data
        .chunks_exact(8)
        .map(|c| f64::from_le_bytes(c.try_into().unwrap()))
        .collect();
    let g = |i: usize| f.get(i).copied().unwrap_or(0.5);
    if let Ok(s) = std::str::from_utf8(data) {
        let _ = stars::find(s);
    }
    if let Ok(t) = Time::from_jd(TimeScale::TT, g(0), g(1)) {
        for a in Ayanamsha::ALL {
            let _ = a.value(t);
        }
        let _ = Ayanamsha::Linear {
            zero_year: g(2),
            arcsec_per_year: g(3),
        }
        .value(t);
        let _ = Ayanamsha::Custom {
            epoch_jd_tt: g(2),
            value_deg: g(3),
        }
        .value(t);
        let _ = t.to_utc();
        let _ = format::weekday(t, g(6));
    }
    for sys in HouseSystem::ALL {
        let _ = houses::houses_from_armc(g(7), g(8), g(9), sys);
    }
    let _ = houses::sunshine_houses_from_armc(g(7), g(8), g(9), g(10));
    let _ = sidereal::polar_to_ecliptic(g(11), g(12), g(13));
    let _ = coords::equatorial_to_horizontal(g(0), g(1), g(2), g(3));
    let _ = coords::horizontal_to_equatorial(g(0), g(1), g(2), g(3));
    let _ = coords::ecliptic_to_equatorial(g(0), g(1), g(2));
    let _ = format::zodiac_sign(g(4));
    let _ = format::Dms::from_degrees(g(5), (g(6).abs() as u32) % 12);
    for m in [
        SmallBodyMagnitude::HG { h: g(0), g: g(1) },
        SmallBodyMagnitude::Comet { m1: g(0), k1: g(1) },
    ] {
        let _ = m.magnitude(g(2), g(3), g(4));
    }
    let _ = vislimit::moonlight_nl(g(0), g(1), g(2), g(3), g(4));
    let _ = vislimit::daylight_nl(g(0), g(1), g(2), g(3));
    let _ = vislimit::twilight_nl(g(0), g(1), g(2), g(3));
    let _ = vislimit::threshold_magnitude(g(5), g(6));
    let _ = Time::from_utc(
        g(0) as i32,
        g(1) as u32,
        g(2) as u32,
        g(3) as u32,
        g(4) as u32,
        g(5),
    );
});
