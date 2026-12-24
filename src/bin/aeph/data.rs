//! Opening the ephemeris data: `--data` files, `AEPH_DATA`, or the
//! built-in file.

use crate::Res;
use astroeph::{Body, Engine, Time};

pub fn open_data(paths: &[String]) -> Res<Engine> {
    let mut list: Vec<String> = paths.to_vec();
    if let (true, Ok(v)) = (list.is_empty(), std::env::var("AEPH_DATA")) {
        list = v
            .split(':')
            .filter(|s| !s.is_empty())
            .map(String::from)
            .collect();
    }
    if !list.is_empty() {
        let failed = |e| format!("opening {}: {e}", list.join(", "));
        let files = Engine::load_files(&list).map_err(failed)?;
        if files.coverage(Body::Moon).is_some() {
            return Ok(files);
        }
        // Files of asteroids alone: the planets come from the built-in data.
        let Ok(mut both) = embedded() else {
            return Ok(files);
        };
        for path in &list {
            both.add_file(path).map_err(failed)?;
        }
        return Ok(both);
    }
    embedded()
}

#[cfg(any(feature = "embedded", feature = "embedded-long"))]
pub fn embedded() -> Res<Engine> {
    Engine::load_built_in().map_err(|e| e.to_string())
}

#[cfg(not(any(feature = "embedded", feature = "embedded-long")))]
pub fn embedded() -> Res<Engine> {
    Err("no data: give --data FILE (.aeph or .bsp), set AEPH_DATA, \
         or build with --features embedded"
        .into())
}

/// Explains a failed query at `t` when `t` is outside the loaded data.
pub fn no_data(eph: &Engine, t: Time, err: &str) -> String {
    let year = |t: Time| t.tdb_seconds() / 31_557_600.0 + 2000.0;
    let Some(astroeph::TimeSpan { start: a, end: z }) = eph.coverage(Body::Moon) else {
        return err.to_string();
    };
    let x = t.tdb_seconds();
    if x >= a.tdb_seconds() && x <= z.tdb_seconds() {
        return err.to_string();
    }
    let hint = match astroeph::aeph::de441_file_for(t) {
        Some(f) => format!("; for this date use --data {f} (from the DE441 set)"),
        None => "; no JPL ephemeris reaches this date".to_string(),
    };
    format!(
        "the loaded data covers {:.0} to {:.0} (astronomical years){hint}",
        year(a),
        year(z)
    )
}
