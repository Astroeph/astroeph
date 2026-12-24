//! Any byte string given as a data file (SPK or .aeph) must be rejected or
//! read without panicking, and every query on it must return Ok or Err.
#![no_main]
use astroeph::{Body, Correction, Engine, Time};
use libfuzzer_sys::fuzz_target;

fuzz_target!(|data: &[u8]| {
    let Ok(eph) = Engine::load_bytes(data.to_vec()) else {
        return;
    };
    let _ = eph.segments();
    for b in Body::ALL {
        if let Some(astroeph::TimeSpan { start: a, end: z }) = eph.coverage(b) {
            for f in [0.0, 0.37, 1.0] {
                let s = a.tdb_seconds() + f * (z.tdb_seconds() - a.tdb_seconds());
                if let Ok(t) = Time::from_tdb_seconds(s) {
                    let _ = eph.state(b, Body::SolarSystemBarycenter, t);
                    let _ = eph.observe(b, Body::Earth, t, Correction::Apparent);
                }
            }
        }
    }
});
