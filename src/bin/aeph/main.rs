//! `aeph`: the ephemeris from the command line.
//!
//! ```text
//! aeph [COMMAND] [OPTIONS]
//! aeph pos --date 2026-12-15T06:00 --tz +05:45 --sid lahiri
//! aeph houses --date 2026-12-15T06:00 --tz +05:45 --at 27.7172,85.324 --hsys placidus
//! aeph rise --at 27.7172,85.324 --body sun --days 3
//! aeph phases --days 60
//! aeph eclipses --days 3650
//! aeph star Sirius
//! aeph ayanamsha
//! aeph info
//! ```
//!
//! Run `aeph help` for every option. Data: `--data FILE` (repeatable), or the
//! `AEPH_DATA` environment variable (paths separated by `:`), or, when built
//! with `--features embedded` (or `embedded-long`), the built-in file.

use std::process::ExitCode;

/// Result of a command: errors are messages for the user.
type Res<T> = Result<T, String>;

/// `println!` that ends the program quietly when the reader goes away
/// (e.g. `aeph ayanamsha | head`) instead of panicking.
macro_rules! out {
    ($($a:tt)*) => {{
        use std::io::Write as _;
        if writeln!(std::io::stdout(), $($a)*).is_err() {
            std::process::exit(0);
        }
    }};
}

mod args;
mod commands;
mod data;
mod output;

use args::{HELP, parse_args};
use commands::{
    cmd_apsides, cmd_aspects, cmd_ayanamsha, cmd_crescent, cmd_eclipses, cmd_heliacal, cmd_houses,
    cmd_info, cmd_ingress, cmd_nodes, cmd_occult, cmd_orbit, cmd_phases, cmd_pos, cmd_rise,
    cmd_seasons, cmd_star, cmd_stations, cmd_transits,
};
use data::open_data;

fn main() -> ExitCode {
    match run() {
        Ok(()) => ExitCode::SUCCESS,
        Err(e) => {
            eprintln!("aeph: {e}");
            ExitCode::FAILURE
        }
    }
}

fn run() -> Res<()> {
    let o = parse_args(std::env::args().skip(1).collect())?;
    if o.cmd == "help" {
        out!("{}", HELP.trim_end());
        return Ok(());
    }
    if o.cmd == "ayanamsha" && o.data.is_empty() {
        // Needs no data file.
        return cmd_ayanamsha(&o);
    }
    let eph = open_data(&o.data)?;
    match o.cmd.as_str() {
        "pos" => cmd_pos(&eph, &o),
        "houses" => cmd_houses(&eph, &o),
        "rise" => cmd_rise(&eph, &o),
        "phases" => cmd_phases(&eph, &o),
        "seasons" => cmd_seasons(&eph, &o),
        "ingress" | "ingresses" => cmd_ingress(&eph, &o),
        "stations" | "retro" => cmd_stations(&eph, &o),
        "aspects" => cmd_aspects(&eph, &o),
        "apsides" => cmd_apsides(&eph, &o),
        "nodes" => cmd_nodes(&eph, &o),
        "eclipses" => cmd_eclipses(&eph, &o),
        "occult" | "occultations" => cmd_occult(&eph, &o),
        "transits" | "transit" => cmd_transits(&eph, &o),
        "heliacal" => cmd_heliacal(&eph, &o),
        "crescent" => cmd_crescent(&eph, &o),
        "orbit" | "orbits" => cmd_orbit(&eph, &o),
        "star" => cmd_star(&eph, &o),
        "ayanamsha" => cmd_ayanamsha(&o),
        "info" => cmd_info(&eph, &o),
        c => Err(format!("unknown command `{c}` (try `aeph help`)")),
    }
}
