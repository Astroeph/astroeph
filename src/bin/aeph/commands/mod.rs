//! One function per command (`aeph help` lists them), grouped by topic.

mod chart;
mod eclipses;
mod events;
mod orbits;
mod positions;
mod sky;

pub use chart::{cmd_ayanamsha, cmd_houses};
pub use eclipses::{cmd_eclipses, cmd_occult, cmd_transits};
pub use events::{
    cmd_apsides, cmd_aspects, cmd_ingress, cmd_nodes, cmd_phases, cmd_seasons, cmd_stations,
};
pub use orbits::cmd_orbit;
pub use positions::{cmd_pos, cmd_star};
pub use sky::{cmd_crescent, cmd_heliacal, cmd_rise};

use crate::Res;
use crate::args::{Item, Opts, PLANETS, item_name};
use crate::output::fmt_time;
use astroeph::{Engine, Place, Time};

pub fn need_place(o: &Opts, what: &str) -> Res<Place> {
    o.at.ok_or(format!(
        "{what} needs a place: --at LAT,LON (e.g. --at 27.7172,85.324)"
    ))
}

pub fn cmd_info(eph: &Engine, o: &Opts) -> Res<()> {
    let year = |t: Time| t.tdb_seconds() / 31_557_600.0 + 2000.0;
    out!(
        "data: {}",
        if o.data.is_empty() && std::env::var("AEPH_DATA").is_err() {
            "built-in".to_string()
        } else {
            "files".to_string()
        }
    );
    for b in PLANETS {
        match eph.coverage(b) {
            Some(astroeph::TimeSpan { start: a, end: z }) => out!(
                "  {:<9} {:>10.2} .. {:<10.2}  ({} .. {})",
                item_name(Item::Body(b)),
                year(a),
                year(z),
                fmt_time(a, 0.0),
                fmt_time(z, 0.0)
            ),
            None => out!("  {:<9} not in the data", item_name(Item::Body(b))),
        }
    }
    // Other bodies (asteroids, comets, moons, barycentres): use as naif:ID.
    let planets: Vec<i32> = vec![
        0, 1, 2, 3, 4, 5, 6, 7, 8, 9, 10, 199, 299, 301, 399, 499, 599, 699, 799, 899, 999,
    ];
    let mut extra: Vec<(i32, f64, f64)> = Vec::new();
    for s in eph.segments() {
        if planets.contains(&s.target) {
            continue;
        }
        match extra.iter_mut().find(|e| e.0 == s.target) {
            Some(e) => {
                e.1 = e.1.min(s.start_tdb_seconds);
                e.2 = e.2.max(s.end_tdb_seconds);
            }
            None => extra.push((s.target, s.start_tdb_seconds, s.end_tdb_seconds)),
        }
    }
    if !extra.is_empty() {
        extra.sort_by_key(|e| e.0);
        out!("other bodies (use -b NAME or naif:ID):");
        for (id, a, z) in extra {
            out!(
                "  naif:{id:<10} {:>10.2} .. {:<10.2} {}",
                a / 31_557_600.0 + 2000.0,
                z / 31_557_600.0 + 2000.0,
                match astroeph::Body::Naif(id).name() {
                    "unknown" => "",
                    name => name,
                }
            );
        }
    }
    Ok(())
}
