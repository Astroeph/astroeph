# AstroEph

[Website](https://astroeph.com) · [Docs](https://astroeph.com/docs) · [Accuracy](https://astroeph.com/accuracy) · [Compare libraries](https://astroeph.com/compare) · [Hosted API](https://astroeph.com/api)

**NASA JPL planetary positions in pure, safe Rust: exact, or compressed to
~0.16 MB per century.**

`astroeph` computes where the Sun, Moon and planets are, from the JPL
Development Ephemerides (DE440, DE441), with no C code, no `unsafe` and no
dependencies. It reads two kinds of data file through one API:

| File | Size | Accuracy vs JPL | Use |
|---|---|---|---|
| JPL SPK kernel (`.bsp`), read directly | 114 MB (DE440, 1550–2650) | exact (floating-point rounding) | servers, reference work |
| Compact `.aeph` file (our format) | **1.5 MB** (DE440, 1600–2599) | **≤ 0.06 mas** seen from the Earth; Moon 0.0002 mas | apps, browsers, embedded |

On top of positions: light-time, light deflection and aberration (apparent
places), IAU 2006/2000A precession–nutation to the true equator and ecliptic
of date, places on the Earth (topocentric), lunar nodes and apogee, and time
scales with ΔT.

* **Safe:** `#![forbid(unsafe_code)]`; damaged or hostile files return errors
  instead of crashing (thousands of randomly corrupted files in the tests).
* **Thread-safe:** queries never change an `Engine`, and it is `Send + Sync`.
* **Runs in the browser:** compiles to `wasm32-unknown-unknown`; load files
  from bytes.
* **Two licences:** free under the GNU AGPL v3, or commercial for closed-source
  products ([`COMMERCIAL.md`](COMMERCIAL.md)). Clean-room implementation.

## Documentation

| | |
|---|---|
| [`docs/GUIDE.md`](docs/GUIDE.md) | The complete guide: every feature with examples, and a map of the code |
| [`docs/SOURCES.md`](docs/SOURCES.md) | The published source of every formula and constant |
| [`docs/BENCHMARKS.md`](docs/BENCHMARKS.md) | Measured speed, size and accuracy |
| [`docs/TESTING.md`](docs/TESTING.md) | What is tested, results, logs and what is left |
| [`docs/DATA_LICENSES.md`](docs/DATA_LICENSES.md) and [`NOTICE`](NOTICE) | Data terms and credits |
| [`CHANGELOG.md`](CHANGELOG.md) | What changed |

## Quick start

Get a data file: a JPL kernel from NASA's NAIF server, e.g.
[`de440s.bsp`](https://naif.jpl.nasa.gov/pub/naif/generic_kernels/spk/planets/de440s.bsp)
(32 MB, 1849–2150), or one of our `.aeph` files. With feature `embedded` no
file is needed.

```rust,no_run
use astroeph::{Body, Correction, Engine, Frame, Place, Time, Zodiac};

let eph = Engine::load_file("de440s.bsp")?;   // or an .aeph file, or Engine::load_built_in()
let t = Time::from_utc(2026, 12, 12, 6, 0, 0.0)?;

// Where is Mars in the zodiac, and is it retrograde?
let mars = eph.position(Body::Mars, t, Zodiac::Tropical)?;
println!("{:.4}° {}", mars.longitude_deg, if mars.retrograde { "R" } else { "" });

// Geometric: Moon relative to Earth, same instant. km, km/s, ICRF axes.
let moon = eph.state(Body::Moon, Body::Earth, t)?;
println!("Moon is {:.0} km away", moon.distance_km());

// Apparent tropical longitude of Mars (true ecliptic and equinox of date).
let mars = eph.observe(Body::Mars, Body::Earth, t, Correction::Apparent)?;
let p = mars.to_frame(Frame::TrueEclipticOfDate, t).spherical(); // p.longitude_deg, ...

// The Moon seen from Kathmandu: apparent RA/Dec of date.
let ktm = Place::new(27.7172, 85.324, 1400.0)?;
let m = eph.observe_at(Body::Moon, &ktm, t, Correction::Apparent)?;
let p = m.to_frame(Frame::TrueEquatorOfDate, t).ra_dec(); // p.declination_deg, ...
# Ok::<(), astroeph::Error>(())
```

## Command line

`aeph` prints positions, houses, events, eclipses, occultations
and visibility, like a desk ephemeris (`docs/GUIDE.md` §4.20 lists every
command):

```sh
cargo install --path . --features embedded      # installs `aeph`; built-in data 1850–2149
aeph --date 2026-12-15T06:00 --tz +05:45 --sid lahiri          # all planets, Rahu, Ketu
aeph --at 27.7172,85.324 --sid lahiri --fields lon,sign,house,alt,mag
aeph --helio -b earth,mars,cupido        aeph --bary -b sun     # other centres
aeph -b naif:20000001 --data ceres.bsp   # any body in a NASA file (`aeph info` lists IDs)
aeph -b elements --mean-elements 2460600.5,2.7666,0.0796,10.588,80.25,73.29,145.0
aeph houses --at 27.7172,85.324 --hsys placidus --date 2026-12-15T06:00 --tz +05:45
aeph ingress --sid lahiri    aeph ingress --helio              aeph stations
aeph aspects -b sun,moon,mars --angles 0,90,180                 aeph seasons
aeph apsides                 aeph apsides --helio              aeph nodes
aeph eclipses --at 40.4168,-3.7038       aeph eclipses --path  # local; central line
aeph occult --at 27.7172,85.324          aeph occult --star Regulus
aeph transits                            aeph pos --fields lon,const
aeph heliacal -b venus --at 27.7172,85.324                     aeph crescent --at 21.42,39.83
aeph orbit -b mars           aeph orbit --mean                 aeph star Sirius
aeph rise --at 27.7172,85.324 --body moon --tz +05:45 --days 3
aeph ayanamsha               aeph info                         aeph help
aeph -b mars -n 30 -s 1d --csv > mars.csv                       # a table
aeph --date -3000-03-21 --julian --data ../astroeph-data/de441_3001bce-2002bce.aeph
aeph --jd 2451545.0 --ts tt                                     # dates in TT or TDB
```

Without `--features embedded`, give a data file with `--data FILE` (repeat
for several) or `AEPH_DATA=file1:file2`. Times are UT unless `--tz` is
given; years are astronomical (0 = 1 BCE). `aeph help` lists every option.

## What's included

| Area | Features |
|---|---|
| Data | Pure-Rust SPK reader (types 1, 2, 3, 21); compact `.aeph` reader; several files at once (`Engine::load_files`); optional built-in data for 1850–2149 or 1600–2599 |
| Bodies | Sun, Moon, Mercury–Pluto, Earth, Earth–Moon and Solar System barycenters; 19 minor planets (Chiron, Ceres, Pallas, Juno, Vesta, Pholus, Eris, Sedna, Haumea, Makemake, Quaoar, Orcus, Nessus, Chariklo, Eros, Psyche, Hygiea, Astraea and the asteroid Lilith); the Uranian planets and Transpluto; any NAIF ID (SPK) |
| Corrections | Geometric; light-time; light-time + aberration; **apparent** (+ deflection by Sun, Jupiter, Saturn) |
| Frames | ICRF; J2000 ecliptic; mean/true equator and mean/true ecliptic **of date** (IAU 2006 precession, IAU 2000A_R06 nutation), with correct velocities in moving frames |
| Place | Geocentric or topocentric (WGS 84, Earth rotation via ERA/GAST, optional polar motion) |
| Lunar points | Mean and true (osculating) node; mean, osculating and interpolated apogee (Lilith) |
| Houses | Ascendant, MC, Vertex, East point, with speeds; 22 systems, from Whole Sign, Equal and Placidus to Krusinski, APC, Pullen and Sunshine; Gauquelin sectors |
| Rise / set | Rise, set, upper and lower transit for any body and place; civil, nautical, astronomical twilight; upper limb / centre / lower limb; standard, Bennett (pressure, temperature) or no refraction; any horizon altitude; altitude and azimuth |
| Events | Sign and any equal-division ingresses (direct and retrograde), stations, aspects and conjunctions, Moon phases, equinoxes and solstices, returns; every time with its ± from ΔT |
| Eclipses | Solar (partial, total, annular, hybrid; γ, magnitude, contacts, central-line begin/end) and lunar (penumbral, partial, total; P1–P4, U1–U4, magnitudes; Danjon or Chauvenet shadow) eclipses; local solar-eclipse circumstances for any place (C1–C4, magnitude, obscuration, Sun altitude); saros numbers; central line and the limits of the path; lunar occultations; transits of Mercury and Venus, worldwide and local |
| Stars | Apparent places of any star from catalogue astrometry (proper motion, parallax, radial velocity; deflection, aberration); 1,935 built-in stars (the FK5 to magnitude 6, and 332 with IAU names) by name, Bayer or Flamsteed designation, or HD number; star-anchored ayanamshas; the constellation of any body or place |
| More asteroids | 456 more by name (Apollo, Sappho, Karma, Ixion …) with one optional 5.1 MB file for 1600–2499; [the list](docs/ASTEROIDS.md) |
| Asteroids, comets | Any object from osculating elements (elliptic, parabolic, hyperbolic): integrated through Sun, planets, Moon and Pluto with the Sun's relativistic term; geocentric or topocentric, any correction |
| Visibility | Phase angle, illuminated fraction, elongation and V magnitude of Mercury–Neptune (Mallama & Hilton 2018, the Astronomical Almanac's formulas; Saturn with and without rings); new- and old-crescent visibility by Yallop's q-test (categories A–F) and Odeh's criterion; heliacal risings and settings; naked-eye limit |
| Sidereal | 42 named ayanamshas, or a custom one; mean and true values; sidereal positions and house cusps |
| Time | Split Julian Dates; TT, TDB, UT1, UTC (leap seconds), TAI; Julian/Gregorian calendars, −13200 to +17191 |
| ΔT | IERS measurements 1962–2026, Espenak–Meeus before, forecast after; **every value with an uncertainty** |

## Accuracy (measured)

| Check | Result |
|---|---|
| SPK mode vs JPL Horizons vectors (186, 1600–2650) | Sun and planets ≤ 0.023 mas, ≤ 5 m (Horizons uses DE441, we DE440) |
| Built-in `.aeph` vs DE440, 20,000 random dates | worst geocentric direction 0.05 mas (Venus); Moon 0.0001 mas, under 1 mm |
| Rise/set/transit/twilight vs JPL Horizons, 181 events (Sun, Moon, Mars; 4 sites incl. Tromsø; 3 dates) | at our event times Horizons' altitude differs ≤ 0.51″ (≈ 0.04 s) and hour angle ≤ 1.4″ (≈ 0.1 s) |
| Moon phases 2026 (50) vs JPL Horizons longitudes | ≤ 0.005″ (≈ 0.01 s); seasons ≤ 1.1 s (Horizons' older equinox convention); Meeus 49.a new Moon within 2.1 s |
| All 44 eclipses 2021–2030 vs the NASA GSFC catalogue | same types (incl. the 2023 hybrid); greatest eclipse ≤ 1.5 s; magnitude ≤ 0.0013 (table rounding is 1 s, 0.001) |
| Northern and southern limits of eclipse paths vs NASA GSFC tables (11 eclipses, 2003–2027) | median 0.1–2.4 km with NASA's radii of the Sun and Moon; ours are about 1.5 km further out (further in for annular eclipses) with the IAU's radii. Against our own observer-based contacts, every path 1601–2597: ≤ 20 m |
| Asteroids from JPL SBDB elements vs Horizons, ±5 years | Ceres, Vesta, Eros ≤ 0.011″; Bennu ≤ 0.21″ (Yarkovsky not modelled); comet 67P exact at epoch, drifting to 11″ in 5 years (outgassing not modelled) |
| Planet magnitudes, illumination, elongation, phase vs JPL Horizons (455 cases, 1956–2026) | magnitudes ≤ 0.002 (Mars ≤ 0.09: rotation/season terms not modelled); elongation ≤ 0.0001° |
| Crescent visibility vs Yallop (1997) Table 4, 7 sightings, categories A–F | q within 0.001; ARCL, ARCV, DAZ within 0.1° |
| Star apparent place vs Meeus example 23.a | ≤ 0.05″ (Meeus omits deflection) |
| `.aeph` DE441 set vs DE441, **every day** of 13,200 BC – AD 17,191 at a random time (11.1 million days × 10 bodies) | geometric, seen from Earth: worst 0.06 mas (Venus); Moon 0.0002 mas; Sun 0.01 mas. Apparent (every 30th day): worst 0.05 mas (Venus) |
| `.aeph` DE441 set vs JPL Horizons, 9000 BC – AD 9000 | ≤ 0.14 mas |
| `.aeph` vs JPL Horizons vectors | Sun and planets ≤ 0.10 mas |
| Apparent RA/Dec of date vs Horizons, geocentric and topocentric, 1995–2026 (60 places) | Dec ≤ 0.92 mas; RA differs by Horizons' documented equinox offset (≈ 50 mas, same for all bodies) |

## Size

`.aeph` files, Sun + Moon + 8 planets + Pluto:

| Source | Span | Files | Size | Per century | Worst error vs source (seen from Earth) |
|---|---|---|---|---|---|
| DE440 | 1850–2149 (feature `embedded`), with 19 minor planets | 1 | 0.44 MB | 148 KB | 0.05 mas |
| DE440 | 1600–2599 (feature `embedded-long`), with the same | 1 | 1.49 MB | 149 KB | 0.05 mas |
| **DE441** | **13,200 BC – AD 17,191** | **32 (one per millennium)** | **48.1 MB** | **158 KB** | **0.06 mas** (Moon 0.0002, Sun 0.01) |

Open the whole set with `Engine::load_files(&paths)`. It was checked against the
full DE441 kernels on every day of the range (11.1 million days). The set
ends where whole segments fit: the Sun's data stops 88 days before DE441's
last day (AD 17,191) and the Earth's first day is missing at the start;
there the files return `NoCoverage`, never a wrong position.

## Speed (one desktop core, `examples/quick_bench.rs`)

| Query | SPK, in memory | `.aeph` |
|---|---|---|
| Moon, geometric | 0.24 µs | 0.30 µs |
| Mars, apparent | 1.7 µs | 1.6 µs |
| Moon, topocentric apparent | 2.0 µs | 1.9 µs |
| 10-body apparent chart, true ecliptic of date | 9.8 µs | 9.4 µs |

At any date, with or without built-in data. `.aeph` times are with the
needed pages already decoded (they stay in memory, up to 64 MB). The first
query in a page decodes it: a program's first 10-body chart takes about
10 ms, or 0.1 ms after `Engine::prepare`. See [`docs/BENCHMARKS.md`](docs/BENCHMARKS.md).

## Honest limits

* Nobody can be more accurate than JPL itself. SPK mode reproduces JPL's
  numbers to floating-point rounding; `.aeph` adds at most 0.06 mas.
* DE440/DE441 and `.aeph` files give the **barycenters** of Mars–Pluto with
  their moons. For Jupiter, Saturn and Pluto we add the planet's own offset
  (up to 0.1″) from a series within 0.1 mas of JPL Horizons over the centuries
  around now; thousands of years away its direction is uncertain. Uranus and
  Neptune stay at the barycenter, at most 0.004″ from their centres.
* The 0.06 mas over 30,000 years is for directions on fixed (ICRF) axes.
  Longitudes, houses and rise/set times also need the direction of the
  Earth's axis, from the IAU 2006 precession, which was made for the centuries
  around J2000. Compared with long-term poles derived from DE441, it shifts
  tropical longitudes by under 0.001° from AD 1 to 4000, 0.005° in 3000 BC
  and AD 6000, 0.02° in 10,000 BC and AD 8000, 0.07° in 13,000 BC, 0.27° in
  AD 13,000 and 1.4° in AD 17,000 (table in
  [`docs/TESTING.md`](docs/TESTING.md)).
* Behind the disc of the Sun, Jupiter or Saturn, where it cannot be seen, a
  planet or star is given without that body's light deflection, as JPL
  Horizons does. Its place steps by up to 1.75″ at the Sun's edge.
* Anything given in UT1/UTC depends on ΔT. For future dates ΔT is a forecast;
  `Time::delta_t` reports its uncertainty. The Moon moves about 0.55″ per
  second of ΔT error, and topocentric positions also shift with UT1.
* Topocentric positions ignore polar motion unless you supply it (up to
  ~15 m at the observer; ≤ 8 mas for the Moon).
* Atmospheric refraction is not applied (positions are "airless").
* Solar eclipses use the IAU mean lunar radius for every contact. NASA's
  eclipse canons use a smaller radius for total phases (k = 0.272281, for
  the lunar valleys), so their central magnitudes are ~0.0009 lower and a
  few borderline eclipses (about 1 in 300) are classed hybrid by NASA and
  total by us, or annular by NASA and hybrid by us.
* At the very ends of the ephemeris data, an eclipse, transit or local
  occultation that they hold only in part gives `NoCoverage`, and heliacal
  events that the first or last two days cannot decide are left out.
* Inside the polar circles Placidus and Koch can have no cusps. Some Placidus
  cusps have more than one solution there, and the search can fail although
  one exists.
* Velocities from `.aeph` are less exact than positions. Speeds in a chart
  and Rahu/Ketu as the *true* node (within 0.001″ of NASA's file over the
  30,000 years) are unaffected, but quantities built from a slow planet's
  velocity alone differ a little from the `.bsp` values: its osculating
  nodes and perihelion by up to 0.03°, retrograde stations by up to 2 s and
  latitude extremes by up to 6 s (flat turning points). Use a JPL `.bsp`
  file where these matter.

## Sources

Clean-room implementation from public documents only: NAIF DAF/SPK Required
Reading, IERS Conventions (2010) and its tables, USNO Circular 179, Espenak &
Meeus (2006), Meeus' *Astronomical Algorithms*, and others listed with what
each is used for in [`docs/SOURCES.md`](docs/SOURCES.md). No code or data layout from
Swiss Ephemeris, SOFA or ERFA was used.

## Testing

```sh
cargo test                                          # no data files needed
AEPH_DE440=path/to/de440.bsp cargo test --release   # + JPL Horizons validation
AEPH_DE440=path/to/file.aeph cargo test --release   # same, against an .aeph file
```

## Credits

Planetary data: NASA JPL DE440/DE441 (Park et al. 2021). Earth rotation,
nutation and ΔT: IERS; Espenak & Meeus (2006). Stars: FK5
(Astronomisches Rechen-Institut) via VizieR (CDS, Strasbourg); star names: IAU WGSN.
Full credits, with the acknowledgements these providers ask for, are in
[`NOTICE`](NOTICE); please keep that file when redistributing.

## License

Written by [Laxman Adhikari](https://github.com/prolaxu).

Copyright (c) 2026 Laxman Adhikari. Licensed under the
[GNU Affero General Public License, version 3 only](LICENSE). Closed-source
products need a commercial licence: [`COMMERCIAL.md`](COMMERCIAL.md).
Bundled data keep their own terms: [`docs/DATA_LICENSES.md`](docs/DATA_LICENSES.md).
