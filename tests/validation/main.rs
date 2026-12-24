//! Validation against published reference data: JPL Horizons, NASA eclipse
//! tables, and the tables of the papers each module cites. One test program
//! (faster to build than one per file); one module per topic.
//!
//! The ephemeris is the `.aeph` file in `data/`, or the file named by
//! `AEPH_DE440` (NASA's `.bsp`, or another `.aeph`).

#[path = "../common/mod.rs"]
mod common;
use common::data_file;

#[cfg(any(feature = "embedded", feature = "embedded-long"))]
mod asteroid_file;
#[cfg(any(feature = "embedded", feature = "embedded-long"))]
mod asteroids;
mod crescent;
mod diameter;
mod eclipse_path;
mod eclipses;
mod events;
mod everyday;
mod heliacal;
mod heliocentric;
mod horizons_apparent;
mod horizons_riseset;
mod hypothetical;
mod invariable_plane;
mod jpl_horizons;
mod lunar_events;
mod occultations;
mod odeh;
mod orbits;
mod planet_centers;
mod smallbody;
mod solartime;
mod spk21;
mod stars;
mod transits;
mod visibility;
