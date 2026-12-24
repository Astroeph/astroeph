//! # AstroEph
//!
//! A clean-room, pure-Rust ephemeris engine: given a body and a time, it returns
//! where that body is, from NASA JPL Development Ephemerides (DE440, DE441).
//!
//! Two kinds of data file, opened the same way with [`Engine::load_file`]:
//!
//! * **JPL SPK kernels** (`.bsp`): exact JPL positions, read directly.
//! * **Compact `.aeph` files**: our compressed format, within
//!   0.06 milliarcsecond of the source as seen from the Earth, at about
//!   0.16 MB per century for the Sun, Moon and planets.
//!
//! On top of positions: light-time, gravitational light deflection and
//! aberration ([`Correction::Apparent`]); IAU 2006/2000A precession–nutation
//! to the true equator and ecliptic of date ([`Frame`]); places on the Earth
//! ([`Place`], [`Engine::observe_at`]); lunar nodes and apogee
//! ([`LunarPoint`]); and time scales with ΔT ([`Time`]).
//!
//! * No `unsafe` code (`#![forbid(unsafe_code)]`), no dependencies.
//! * Queries never change an [`Engine`] and it is `Send + Sync`: share it between threads with
//!   `Arc` and query concurrently. [`Engine::prepare`] unpacks data ahead of time.
//! * Public functions never panic on bad input; they return [`Error`].
//! * Works on `wasm32`: load files from bytes with [`Engine::load_bytes`].
//!
//! ```no_run
//! use astroeph::{Body, Correction, Engine, Frame, Place, Time};
//!
//! let eph = Engine::load_file("de440s.bsp")?; // or an `.aeph` file
//! let t = Time::from_utc(2026, 12, 12, 6, 0, 0.0)?;
//!
//! // Geometric position of the Moon relative to the Earth: ICRF, km, km/s.
//! let moon = eph.state(Body::Moon, Body::Earth, t)?;
//!
//! // Apparent tropical longitude of Mars (true ecliptic and equinox of date).
//! let mars = eph.observe(Body::Mars, Body::Earth, t, Correction::Apparent)?;
//! let p = mars.to_frame(Frame::TrueEclipticOfDate, t).spherical(); // p.longitude_deg, ...
//!
//! // The Moon from Kathmandu: apparent RA/Dec of date.
//! let ktm = Place::new(27.7172, 85.324, 1400.0)?;
//! let m = eph.observe_at(Body::Moon, &ktm, t, Correction::Apparent)?;
//! let p = m.to_frame(Frame::TrueEquatorOfDate, t).ra_dec(); // p.declination_deg, ...
//! # Ok::<(), astroeph::Error>(())
//! ```
//!
//! ## Units and conventions
//!
//! * Positions in **km**, velocities in **km/s**; [`State`]s are on **ICRF**
//!   axes unless converted with [`State::to_frame`].
//! * Angles returned in **degrees** unless a name says otherwise.
//! * Time arguments use [`Time`], which keeps Terrestrial Time (TT) as a split
//!   Julian Date for full precision and converts to TDB, UT1 and UTC.
//!
//! ## Sources
//!
//! Every algorithm cites its public source in its documentation; the full
//! bibliography is in `docs/SOURCES.md`. No code or data layout from Swiss
//! Ephemeris, SOFA or ERFA was used.
//!
//! ## Credits
//!
//! Planetary data: NASA JPL DE440/DE441 (Park et al., AJ 161:105, 2021).
//! Earth rotation, nutation and ΔT: IERS; Espenak & Meeus (2006). Stars:
//! FK5 (Astronomisches Rechen-Institut, Heidelberg) via VizieR (CDS,
//! Strasbourg); star names: IAU WGSN. Full acknowledgements are in the
//! `NOTICE` file, which should travel with any copy.

#![forbid(unsafe_code)]
#![warn(missing_docs)]

// Source layout: one folder per topic (see each folder's `mod.rs`). The
// public modules are re-exported here, so their paths stay flat:
// `astroeph::houses`, `astroeph::time`, ...
mod bodies;
mod ephemeris;
mod error;
mod generated;
mod naked_eye;
mod phenomena;
mod reference;
mod zodiac;

pub use bodies::{constellations, hypothetical, orbits, smallbody, stars};
pub use ephemeris::{aeph, cheb};
pub use naked_eye::{heliacal, visibility, vislimit};
pub use phenomena::{eclipses, events, occultations, riseset, search, transits};
pub use reference::{coords, deltat, frames, precnut, time};
pub use zodiac::{format, houses, lunar, sidereal};

pub use coords::SiderealTime;
pub use deltat::{DeltaT, DeltaTModel, DeltaTSource};
pub use ephemeris::apparent::Correction;
pub use ephemeris::body::Body;
pub use ephemeris::engine::{Engine, SegmentInfo};
pub use ephemeris::state::State;
pub use error::Error;
pub use events::{
    AspectEvent, DistanceExtremum, EventTime, Ingress, LatitudeEvent, MoonPhase, MoonPhaseEvent,
    Position, Season, SeasonEvent, Station, Zodiac,
};
pub use frames::{Frame, FrameRotation};
pub use houses::{Angles, HouseSpeeds, HouseSystem, Houses};
pub use lunar::{LunarPoint, PointPosition};
pub use reference::place::Place;
pub use riseset::{
    EventKind, Horizontal, Limb, Refraction, RiseSetEvent, RiseSetOptions, Twilight,
};
pub use sidereal::{Ayanamsha, AyanamshaValue};
pub use time::{Calendar, DateTime, Time, TimeScale, TimeSpan};

/// Version of this library, e.g. `"0.1.0"`.
pub const VERSION: &str = env!("CARGO_PKG_VERSION");

/// Speed of light in vacuum, km/s (exact by definition of the metre).
///
/// Source: SI Brochure, 9th ed. (BIPM 2019).
pub const SPEED_OF_LIGHT_KM_S: f64 = 299_792.458;

/// Astronomical unit in km (exact by definition).
///
/// Source: IAU 2012 Resolution B2.
pub const AU_KM: f64 = 149_597_870.700;

/// Result type used throughout the crate.
pub type Result<T> = core::result::Result<T, Error>;

/// Compiles the README's example with the tests.
#[cfg(doctest)]
#[doc = include_str!("../README.md")]
struct Readme;
