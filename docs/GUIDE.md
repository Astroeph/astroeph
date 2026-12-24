# AstroEph — the complete guide

This file explains **every part of the code** in plain words: what each
part does, why it is there, how it works, and how to call it. Read it from
top to bottom once; later, use it as a reference (like a manual).

* Part 1 – What this project is
* Part 2 – Words you need to know
* Part 3 – The map: which file does what
* Part 4 – The manual: every feature, with examples
* Part 5 – How we make sure it is correct
* Part 6 – Feature list: done, and still to do
* Part 7 – What changed, and what is next

---

## Part 1 – What this project is

**An ephemeris** is a program (or a book) that tells you **where the Sun,
Moon and planets are at any moment**. Astrologers use it to draw a chart;
calendar makers use it to find sunrise, Moon phases and
eclipses; astronomers use it to point telescopes.

NASA's Jet Propulsion Laboratory (JPL) computes the most accurate planet
positions in the world and publishes them as data files called **DE440**
and **DE441**. Our library:

1. **Reads NASA's files directly** (`.bsp` files) → exact NASA positions.
2. **Or reads our own compressed files** (`.aeph`) → 60× smaller, still
   accurate to 0.00006 arcseconds (far below anything a person can see).
3. **Adds everything needed on top**: the corrections that turn "where the
   planet really is" into "where you see it in the sky", houses,
   ayanamshas, sunrise and sunset, eclipses, stars,
   asteroids, and more.

It is written in **pure Rust**: no C code, no `unsafe`, no outside
libraries. It runs on servers, phones and in the web browser (WASM).

It is a **clean-room** library: no code or data layout from Swiss Ephemeris,
SOFA or ERFA was used. Every formula comes from a published book or paper
(listed in `SOURCES.md`), and every result is checked against NASA JPL
Horizons or a published example.

---

## Part 2 – Words you need to know

| Word | Meaning |
|---|---|
| **Body** | Sun, Moon, Mercury … Pluto, Earth (`Body` in the code). |
| **Position / State** | Where a body is (x, y, z in km) and how fast it moves (km/s). A `State` holds both. |
| **Geocentric** | Seen from the centre of the Earth. |
| **Topocentric** | Seen from one place on the Earth's surface (your city). The Moon differs by up to 1° between the two. |
| **Heliocentric** | Seen from the centre of the Sun. |
| **Light-time** | Light from Mars takes minutes to reach us, so we see Mars where it *was*. |
| **Aberration** | Because the Earth moves, every star and planet looks shifted by up to 20″. |
| **Deflection** | The Sun's gravity bends light a little. |
| **Apparent position** | Position with all three corrections above: what you actually see. |
| **Frame** | Which "grid" the coordinates are measured on: the equator or the ecliptic, of the year 2000 or "of date" (today). |
| **Ecliptic** | The Sun's yearly path; zodiac longitudes are measured along it. |
| **Equator (celestial)** | The Earth's equator projected on the sky; right ascension (RA) and declination (Dec) are measured on it. |
| **Precession** | The Earth's axis slowly turns (one circle in ~26 000 years), so "0° Aries" slides along the stars by ~50″ per year. |
| **Nutation** | A small wobble of the axis (up to 17″, 18.6-year period). |
| **Tropical zodiac** | Longitudes counted from the equinox (Western astrology). |
| **Sidereal zodiac** | Longitudes counted from a point fixed to the stars (Vedic astrology). |
| **Ayanamsha** | The gap between the two zodiacs (~24° today). Different traditions use different values: Lahiri, KP, Raman… |
| **Time scales** | UTC = clock time; UT1 = time by the Earth's rotation; TT = smooth "physics" time; TDB ≈ TT (used by NASA files). |
| **ΔT (Delta T)** | TT − UT1 (≈ 69 s today). It is measured for the past, only estimated for the future, so we give it an *uncertainty*. |
| **Julian Date (JD)** | Day count used by astronomers (JD 2451545.0 = 1 Jan 2000, 12:00). |
| **mas** | milli-arcsecond = 1/1000 of an arcsecond = 1/3 600 000 of a degree. |
| **Node** | Where an orbit crosses the ecliptic (Rahu = Moon's ascending node, Ketu = descending). |
| **Apsides** | Closest and farthest points of an orbit (perigee/apogee for the Moon, perihelion/aphelion for planets). |
| **Osculating** | The orbit a body *would* follow if all other pulls stopped at this instant. "Mean" = the averaged orbit. |

---

## Part 3 – The map: which file does what

The code is grouped by topic: one folder per topic, and each folder's
`mod.rs` says in a few lines what is inside. Code that *uses* the library
never sees the folders: every module is reached directly, as
`astroeph::houses`, `astroeph::time`, and so on.

```
src/
  lib.rs              Front door: crate docs, the module list, the main types.
  error.rs            Every error the library can return (it never crashes).

  ephemeris/          Reading NASA's data and answering "where is this body?"
    engine.rs         The Engine: opens files, gives positions.
    apparent.rs       Light-time, deflection and aberration.
    body.rs           The Body list (Sun, Moon, planets) and NASA ID numbers.
    state.rs          The State type (position + velocity) and conversions.
    spk.rs            Reader for NASA's .bsp files.
    cheb.rs           Chebyshev polynomial maths (how NASA stores positions).
    aeph/             Our compressed .aeph format: reader (mod.rs), range
                      decoder.

  reference/          Reference systems: time and space.
    time.rs           Dates, Julian dates, UTC/UT1/TT/TDB, leap seconds.
    deltat.rs         ΔT (TT − UT1) with its uncertainty.
    frames.rs         Turning coordinates between frames (equator, ecliptic…).
    precnut.rs        Precession and nutation (IAU 2006/2000A), sidereal time.
    coords.rs         Coordinate conversions; equation of time, local times.
    place.rs          A place on Earth (latitude, longitude, height).

  zodiac/             The zodiac and the chart.
    sidereal/         Ayanamshas (42 named, plus star-based and custom);
                      sidereal positions on other planes.
    houses/           Ascendant, MC and house cusps: the systems
                      (system.rs), their geometry (cusps.rs), Gauquelin.
    lunar.rs          Moon's mean/true node (Rahu/Ketu) and apogee (Lilith).
    format.rs         Degrees-minutes-seconds, zodiac sign, weekday.

  phenomena/          Events in time.
    search.rs         The root finder used to find the exact time of events.
    position.rs       Longitude, speed, retrograde: the everyday functions.
    events.rs         Ingresses, stations, aspects, Moon phases, seasons,
                      returns, apogee/perigee, node passages.
    riseset.rs        Rise, set, transit, twilight, refraction, altitude.
    eclipses/         Solar and lunar eclipses, local circumstances, paths.
    occultations.rs   The Moon covering a planet or a star.
    transits.rs       Mercury and Venus in front of the Sun.

  bodies/             Bodies beyond the ephemeris file.
    stars.rs          Fixed stars, star lookup by name or catalogue number.
    smallbody.rs      Asteroids and comets (orbit integration, NASA files).
    orbits.rs         Orbital elements; planetary nodes and apsides.
    hypothetical.rs   Transpluto and the Uranian points.

  naked_eye/          What the eye can see.
    visibility.rs     Phase, magnitude, diameter; Yallop and Odeh crescent.
    vislimit.rs       Sky brightness, extinction, limiting magnitude.
    heliacal.rs       First and last visibility (heliacal rising/setting).

  generated/          Data tables made by the scripts in tools/ (do not edit):
                      ΔT, nutation series, 1,935 stars.

  bin/
    aeph/             The `aeph` command-line tool: main.rs, args.rs (options),
                      data.rs, commands/ (one function per command),
                      output.rs (formatting).

tests/
  validation/         Checks against NASA JPL Horizons, NASA's eclipse
                      catalogue and published papers: one file per topic.
  robustness.rs       Hostile inputs (NaN, poles, broken files): never crash.
  cli.rs              Runs the real `aeph` tool.
  data/               The reference numbers the checks compare with.

docs/                 This guide, the .aeph format, sources, benchmarks,
                      data licences, and the plan.
examples/             Small runnable programs (benchmarks, ayanamsha table).
tools/                Scripts that generate src/generated/, and the
                      bit-for-bit WebAssembly check.
fuzz/                 Random-input testing (cargo fuzz).
data/                 The built-in .aeph files (the DE441 set is kept here
                      too, but not in git).
```

**How a request flows** (example: "apparent longitude of Mars now"):

```
Time::from_utc(...)        reference/time.rs     UTC → TT/TDB, using ΔT
  → Engine::observe(Mars)  ephemeris/apparent.rs read the file (spk.rs or
                                                 aeph/), light-time,
                                                 deflection, aberration
  → State::to_frame(...)   reference/frames.rs   precession and nutation
                           + precnut.rs
  → .spherical()           ephemeris/state.rs    x,y,z → longitude,
                                                 latitude, distance
```

Everything else (houses, events, eclipses…) is built on these
four steps.

---

## Part 4 – The manual

All examples assume:

```rust
use astroeph::*;
let eph = Engine::load_file("de440s.bsp")?;          // or an .aeph file
let t = Time::from_utc(2026, 12, 14, 6, 0, 0.0)?; // 14 Dec 2026, 06:00 UTC
let ktm = Place::new(27.7172, 85.324, 1400.0)?; // Kathmandu: lat, lon, metres
```

Angles are in **degrees**, distances in **km**, unless the name says
otherwise. Every function returns `Result<…>`: on bad input you get an
`Error`, never a crash.

### 4.1 Opening data files — `engine.rs`, `spk.rs`, `aeph/`

| Function | What it does |
|---|---|
| `Engine::load_file(path)` | Opens a `.bsp` (NASA) or `.aeph` (ours) file. |
| `Engine::load_files(&paths)` | Opens several files at once (e.g. 32 DE441 millennium files). |
| `Engine::load_bytes(bytes)` | Same, from memory (for the browser). |
| `Engine::load_built_in()` | no file needed. Uses the 0.4 MB `.aeph` (years 1850–2149, error ≤ 0.05 mas) built into the library. Turn it on with `features = ["embedded"]` in `Cargo.toml`. Best choice for a phone or web app. With `features = ["embedded-long"]` instead, the built-in data cover **1600–2599** (1.4 MB). |
| `aeph::de441_file_for(t)` | Name of the DE441 millennium file that holds the date `t`, e.g. `de441_2000-2999ce.aeph` (`None` outside 13201 BCE – AD 17190). Open just that file instead of all 32. |
| `aeph::file_name(label, first, last)` | The naming rule for `.aeph` files: civil years, last year included (`de440_1850-2149ce.aeph`, `de441_1001bce-2bce.aeph`). |
| `eph.add_file(path)?`, `eph.add_bytes(bytes)?` | Adds another file to an engine. If the file is bad, you get an error and the engine stays as it was. |
| `eph.coverage(Body::Moon)` | First and last date the body can be computed for (`.start`, `.end`), with everything it is given relative to. |
| `eph.prepare(start, end)?` | Unpacks the Sun, Moon, planets and nutation for up to 500 years ahead of time, so that the first chart is as fast as the rest. About 5 ms per year; it can run in a background thread. Asteroids are not included. |
| `eph.segments()` | What is inside the file. |

*How it works:* NASA stores each planet's path as short pieces of
Chebyshev polynomials (a smooth curve formula for a few days each).
`spk.rs` finds the right piece and `cheb.rs` evaluates it. Our `.aeph`
format stores the same curves compressed.

*Planet centres:* NASA's planet files give the balance point
(**barycentre**) of each planet with its moons for Mars–Pluto, not the planet
itself. Jupiter is up to 220 km from it (0.08″ seen from the Earth), Saturn
312 km (0.05″) and Pluto 2,132 km (0.10″). `Body::Jupiter`, `Saturn` and
`Pluto` are the planets' true centres with any data file: `centers.rs` adds
the offset from short series fitted to NASA's satellite files, within 0.5 km
(0.06 mas) of them in 1800–2150 and 0.09 mas of JPL Horizons for Jupiter in
1600–2600. Thousands of years away the offset's direction becomes uncertain.
For Uranus and Neptune the difference is under 0.004″ and is left out. For the
barycentre itself use its number: `Body::Naif(5)` for Jupiter, 6 Saturn, 9
Pluto. Orbital elements, nodes and apsides are those of the barycentre, whose
orbit is smooth.

*Moons:* open a NASA satellite file too (from NAIF
`generic_kernels/spk/satellites/`) and read them with
`eph.state_by_id(501, 399, et)` (501 = Io, 399 = Earth). If it has the
planet's centre, that is used.

### 4.2 Time — `time.rs`, `deltat.rs`

| Function | What it does |
|---|---|
| `Time::from_utc(y, m, d, h, min, s)` | Clock time (from 1961). |
| `Time::from_local(y, m, d, h, min, s, 5.75)` | Local clock time with its offset from UTC in hours (Nepal: 5.75). Also works before 1961. |
| `t.to_local(5.75)` | Back to a local date and time. |
| `Time::from_calendar(scale, y, m, d, h, min, s, Calendar::Gregorian)` | Any date in any time scale, also ancient (Julian calendar). |
| `Time::from_jd(TimeScale::TT, jd, 0.0)` | From a Julian date. |
| `t.to_utc()` | Back to a calendar date. |
| `t.delta_t()` | ΔT and its uncertainty (seconds). |
| `t.add_seconds(x)` | Move in time. |

*Why split Julian dates?* A JD like 2461388.75 has too many digits for one
number to keep millisecond precision, so we keep two numbers (day + fraction).

### 4.3 Positions — `position.rs`, `body.rs`

**Start here: `position` is all most programs need.**

```rust
let mars = eph.position(Body::Mars, t, Zodiac::Tropical)?;
mars.longitude_deg;       mars.longitude_speed_deg_day;
mars.latitude_deg;        mars.distance_au;
mars.right_ascension_deg; mars.declination_deg;
mars.retrograde;                                   // true or false

// A whole chart, sidereal, seen from Kathmandu:
let bodies = [Body::Sun, Body::Moon, Body::Mars, Body::Chiron, Body::TrueNode, Body::Lilith];
let chart = eph.positions_at(&bodies, &ktm, t, Zodiac::Sidereal(Ayanamsha::Lahiri))?;
```

| Function | Use it for |
|---|---|
| `position`, `positions` | One body, or many at once (faster), seen from the Earth's centre |
| `position_at`, `positions_at` | The same seen from a place (matters for the Moon: up to 1°) |
| `longitude`, `longitudes` | Only the longitude, about 3 times less work |

| Bodies | Names |
|---|---|
| Sun, Moon, planets | `Body::Sun` … `Body::Pluto` |
| Minor planets (`Body::ASTEROIDS`) | `Chiron`, `Ceres`, `Pallas`, `Juno`, `Vesta`, `Pholus`, `Eris`, `Sedna`, `Haumea`, `Makemake`, `Quaoar`, `Orcus`, `Nessus`, `Chariklo`, `Eros`, `Psyche`, `Hygiea`, `Astraea`, `AsteroidLilith` (number 1181; `Lilith` is the Moon's apogee): built in for 1850–2149 (1600–2499 with `embedded-long`) |
| 456 more asteroids (`Body::named_asteroids()`) | By name: `"Apollo".parse::<Body>()?`, `"Sappho"`, `"Karma"`, `"Ixion"` …; need the optional asteroid file (§4.13) |
| Rahu and Ketu | `TrueNode`, `MeanNode`; Ketu is Rahu + 180° |
| Black Moon Lilith | `Lilith` (mean), `TrueLilith` (osculating), `InterpolatedLilith` |
| Uranian planets (`Body::HYPOTHETICAL`) | `Cupido` … `Poseidon`, `Transpluto` |
| Any other body in a NASA file | `Body::Naif(id)` |

**Names and numbers.** `Body::Mars.name()` is `"Mars"`, and
`"mars".parse::<Body>()?` goes back (capitals, spaces and punctuation do not
matter). To store a body or pass it to another language use its number:
`Body::Mars.code()` is 499 (NASA's number) and `Body::from_code(499)` goes
back. `HouseSystem` and `Ayanamsha` have the same four functions, and every
`Error` has a `code()`. These numbers never change between versions.

**For experts: x, y, z in km** (`engine.rs`, `state.rs`, `frames.rs`)

| Function | What it gives |
|---|---|
| `eph.state(Body::Moon, Body::Earth, t)` | Geometric position (no corrections). |
| `eph.observe(Body::Mars, Body::Earth, t, Correction::Apparent)` | What you see from Earth's centre. |
| `eph.observe_at(Body::Moon, &ktm, t, Correction::Apparent)` | What you see from Kathmandu. |
| `state.to_frame(Frame::TrueEclipticOfDate, t).spherical()` | Tropical longitude, latitude, distance. |
| `state.to_frame(Frame::TrueEquatorOfDate, t).ra_dec()` | Right ascension, declination. |
| `state.spherical_rates()` | Speeds (degrees per day, distance in km/s): the true rate of the position, with every correction. |

`Correction` choices: `None` (geometric), `LightTime`,
`LightTimeAberration`, `Apparent` (everything, the usual choice).

### 4.4 Rahu, Ketu, Lilith — `lunar.rs`

Normally use them as bodies in `position` (4.3). For another frame:
`eph.lunar_point(LunarPoint::TrueNode, t, Frame::EclipticJ2000)`. Points:
`MeanNode`, `TrueNode`, `MeanApogee`, `OsculatingApogee`,
`InterpolatedApogee`.

*Mean Lilith* lies on the Moon's orbit, which is tilted by 5°, so it has a
latitude of up to 5°.

*Interpolated Lilith* joins the places where the Moon really was farthest
from the Earth, so it stays within about 5° of the mean one, while the
osculating one swings up to 30°. It needs data for six months on each side.

### 4.5 Houses — `houses/`

```rust
let h = eph.houses_at(&ktm, t, HouseSystem::Placidus, Zodiac::Tropical)?;
h.cusps_deg[0];      // house 1 (= Ascendant for most systems)
h.angles.ascendant_deg; h.angles.mc_deg; h.angles.vertex_deg; h.angles.east_point_deg;
let hs = eph.houses_at(&ktm, t, HouseSystem::WholeSign, Zodiac::Sidereal(Ayanamsha::Lahiri))?;
```

Systems (21 + Sunshine): Whole Sign, Equal, Equal (MC), Equal (0° Aries),
Vehlow, Porphyry, Sripati, Placidus, Koch, Regiomontanus, Campanus,
Alcabitius, Meridian, Morinus, Topocentric, Carter (poli-equatorial),
Krusiński, Horizontal (azimuthal), APC, Pullen SD, Pullen SR — and
Sunshine (Makransky, `HouseSystem::Sunshine`).

For the geometry alone, from a sidereal time you already have:
`houses::houses_from_armc(armc, lat, obliquity, system)`.
`eph.sidereal_time(t, lon)` gives the first and third numbers.

```rust
eph.house_speeds_at(&ktm, t, HouseSystem::Placidus, Zodiac::Tropical)?;   // degrees per day
h.house_of(planet_longitude)?;   // e.g. 4.37 = 37 % of the way through house 4
let sectors = houses::gauquelin_sectors(armc, lat, eps)?;   // 36 Gauquelin sectors
eph.gauquelin_sector(Body::Mars, &ktm, t)?;   // a planet's own sector, e.g. 9.4
eph.house_position(Body::Mars, &ktm, t, HouseSystem::Placidus)?;  // with its latitude, e.g. 11.62
```

*How it works:* every cusp is where the ecliptic crosses some circle in the
sky; each system defines the circles differently (explained at the top of
`houses/mod.rs`). Placidus and Koch cannot exist near the poles; they return an
error there instead of a wrong number.

### 4.6 Ayanamsha and sidereal positions — `sidereal/`

```rust
let a = Ayanamsha::Lahiri.value(t)?;   // a.mean_deg, a.true_deg
let p = sidereal::sidereal_position(&state, t, Ayanamsha::Lahiri)?; // p.longitude_deg, ...
```

| Ayanamsha | Definition (published source) |
|---|---|
| `Lahiri` | 23°15′00″ on 21 March 1956 (Indian Calendar Reform Committee 1955), the *true* value with nutation, as in India's official calendar |
| `FaganBradley` | 24°02′31.36″ at 1950.0 (Fagan & Bradley) |
| `Yukteshwar` | 20°54′36″ in 1894 (*The Holy Science*) |
| `Raman` | (year − 397) × 50⅓″ (B. V. Raman) |
| `Krishnamurti` (KP) | 22°22′30″ on 15 April 1900 + 50.2388475″/yr (Balachandran's KP formula) |
| `TrueChitra` | Spica at 180° |
| `TrueRevati` | ζ Piscium at 359°50′ (Sūrya Siddhānta) |
| `TruePushya` | δ Cancri at 106° (P. V. R. Narasimha Rao) |
| `TrueMula` | λ Scorpii at 240° (K. Chandra Hari) |
| `Aldebaran15Tau` | Aldebaran at 15° Taurus (C. Fagan) |
| `GalacticCenter0Sag` | Centre of the Galaxy (Sgr A*) at 0° Sagittarius |
| `GalacticCenterMidMula` | Galactic Centre at 246°40′, the middle of Mula, measured from the celestial pole (E. Wilhelm's "Dhruva") |
| `GalacticCenter0Cap` | Galactic Centre at 0° Capricorn (D. Cochrane) |
| `GalacticEquator0Sag` | Where the plane of the Galaxy crosses the ecliptic, at 0° Sagittarius (pure geometry) |
| `BabylonianHuber`, `BabylonianBritton` | The Babylonian zodiac as reconstructed by historians P. Huber (1958: −4°27.8′ in −100) and J. Britton (2010: −4°35.0′) |
| `BabylonianKugler` | Kugler's Babylonian zodiac (1907): the equinox 4°36′ east of Babylonian 0° Aries in the year −120 |
| `LahiriIae` | Lahiri **exactly as India's official *Indian Astronomical Ephemeris* computes it** (their formula). Within 1″ of `Lahiri` in modern times |
| `DeLuce` | R. DeLuce (1963): 26°24′47″ in 1900, plus 50¼″ a year (zero at the start of the Christian era) |
| `SuryaSiddhantaChitra`, `SuryaSiddhantaRevati` | the *Sūrya Siddhānta*'s own star positions: Chitra (Spica) at polar longitude 180°, Revati (ζ Piscium) at 359°50′ |
| `ChandraHari` | K. Chandra Hari (IJHS 1997): zero at the equinox of AD 238 (his Mula-at-240° zodiac is `TrueMula`) |
| `TrueSheoran` | S. Sheoran (2017): δ Cancri fixed at 103°29′32.9375″ of the nakshatra zodiac |
| `Hipparchus` | the sidereal zero point in Hipparchus' star positions, 9°23′ from his equinox of −127 (R. Mercier) |
| `Aryabhata` | zero at noon, 21 March 499, Ujjain (Āryabhaṭīya; Mercier) |
| `BabylonianKugler2`, `BabylonianKugler3` | Kugler's other two readings (−5°9′ in −100; −4°20.5′ in −102). All three are from his 1907 book; programs that use other readings of his can differ by 1° or more |
| `DjwhalKhul` | the equinox enters Aquarius in 2117 (P. Lindsay's reading of the Djwhal Khul letter) |
| `SuryaSiddhantaLibration` | The Sūrya Siddhānta's swinging ayanamsha: ±27° over 7200 years |
| `J2000`, `J1900`, `B1950` | Zero at that epoch (positions "of a fixed equinox") |
| `Star { star, longitude_deg }` | Any star you choose, at any longitude |
| `PolarStar { star, polar_longitude_deg }` | Any star at a *polar* longitude (*dhruvaka*, the way the Sūrya Siddhānta measures its junction stars) |
| `AryabhataMeanSun`, `SuryaSiddhantaMeanSun` | zero where the real mean Sun stood when Āryabhaṭa's (499 March 21, noon) or the *Sūrya Siddhānta*'s mean Sun was at 0° |
| `Aryabhata522` | zero at the equinox of AD 522 (Śaka 444), the zero year of the *Grahalāghava* |
| `GalacticEquatorMidMula` | the galactic equator's crossing at 246°40′, the middle of Mula |
| `GalacticEquatorModern0Sag` | the crossing at 0° Sagittarius, with the galactic pole as measured in 2017 (Karim & Mamajek) |
| `Linear { zero_year, arcsec_per_year }` | Any "zero in year X, grows Y″ a year" formula |
| `Custom { epoch_jd_tt, value_deg }` | Any value you choose |

`Ayanamsha::ALL` lists the 42 named ones; `a.name()` gives each name.
`cargo run --example ayanamshas 2026 12 14` prints them all for a date.

*Star-based ones* use the star's mean place of date (its own motion and
precession, without the ±20″ yearly aberration wobble), so the value
moves smoothly. For the exact apparent version at one instant use
`eph.star_ayanamsha(&star, longitude, t)`.

*Mean vs true:* "true" adds nutation; subtract the **true** value from
apparent tropical longitudes.

*Fixed-ecliptic mode:* `sidereal::sidereal_position_fixed_ecliptic(&state,
Ayanamsha::Lahiri, Ayanamsha::Lahiri.epoch().unwrap())` measures longitude
on the ecliptic of the ayanamsha's own epoch (1956 for Lahiri) instead of
today's slowly tilting ecliptic.

*Invariable-plane mode:* `sidereal::sidereal_position_invariable_plane(&state,
Ayanamsha::Lahiri, epoch)` measures along the solar system's own plane (the
plane of its total angular momentum, which never moves). Constants from
Souami & Souchay (2012); checked against the angular momentum of the
planets in NASA's data (0.04″).

### 4.7 Sunrise, sunset, twilight — `riseset.rs`

```rust
let ev = eph.rise_set(Body::Sun, &ktm, start, end, &RiseSetOptions::default())?;
for e in ev { /* e.kind: Rise, Set, UpperTransit, LowerTransit; e.time */ }
let hz = eph.altitude_azimuth(Body::Moon, &ktm, t)?;   // altitude and azimuth now
// Just one event: the next sunrise after t (or None if it never rises).
let rise = eph.next_rise_set(Body::Sun, &ktm, t, EventKind::Rise, &RiseSetOptions::default())?;
let dawn = RiseSetOptions::twilight(Twilight::Civil);
```

Options: upper limb / centre / lower limb (Hindu sunrise often uses the
centre), refraction standard / Bennett (with pressure and temperature) /
none, any horizon height.

the same for stars: `eph.star_rise_set(&star, &ktm, start, end, &opts)`
and `eph.star_altitude_azimuth(&star, &ktm, t)`.

### 4.8 Events — `events.rs`

| Function | Finds |
|---|---|
| `eph.ingresses(Body::Mars, 30.0, start, end, Zodiac::Tropical)` | Sign changes (30°) or any equal division |
| `eph.stations(Body::Mercury, start, end, zodiac)` | Retrograde / direct stations |
| `eph.aspects(a, b, angle, start, end)` | Aspects and conjunctions |
| `eph.all_aspects(&bodies, &[0.0, 90.0, 180.0], start, end)` | All aspects between several bodies, in time order; much faster than one pair at a time |
| `eph.moon_phases(start, end)` | New, first quarter, full, last quarter (`.phase`, `.at`) |
| `eph.seasons(start, end)` | Equinoxes and solstices (`.season`, `.at`) |
| `eph.longitude_crossings(body, lon, start, end, zodiac)` | Solar/lunar returns |
| `eph.closest_and_farthest(Body::Moon, Body::Earth, start, end)` | Perigee and apogee (or perihelion/aphelion with `Body::Sun`) |
| `eph.node_crossings(Body::Moon, start, end)` | When the Moon crosses the ecliptic |
| `eph.latitude_extremes(Body::Moon, start, end)` | Greatest north/south latitude |

Every event time comes with `ut_uncertainty_s` (from ΔT): how unsure the
clock time is.

*How it works:* the quantity (e.g. "Moon − Sun longitude") is sampled on a
grid; where it passes the target, Brent's method (`search.rs`) narrows
the time down to 1 millisecond.

### 4.9 Eclipses — `eclipses/`

| Function | Gives |
|---|---|
| `eph.solar_eclipses(start, end)` | Type (partial/total/annular/hybrid), greatest eclipse, magnitude, contacts |
| `eph.lunar_eclipses(start, end, ShadowEnlargement::Danjon)` | Type, magnitudes, P1–P4, U1–U4 |
| `eph.solar_eclipses_at(&ktm, start, end)` | What one place sees: C1–C4, magnitude, obscuration, Sun's altitude |
| `eph.lunar_eclipses_at(&ktm, start, end, ShadowEnlargement::Danjon)` | is a lunar eclipse visible from this place? Moon's altitude at each phase, moonrise/moonset during it |
| `eph.solar_eclipse_details_at(&ktm, t)` | At one moment: how much of the Sun is covered, and its altitude and azimuth |
| `eclipse.saros` | Number of the saros series of any eclipse found |
| `eph.lunar_eclipse_details(t, ShadowEnlargement::Danjon)` | At one moment: how deep the Moon is in the shadow |

Where is the eclipse? `eph.solar_eclipse_center(t)` gives the
latitude, longitude, Sun altitude and path width of the central line at
any instant (checked against NASA for 8 April 2024: within 2 km).
`eph.solar_eclipse_limits(t)` gives the edges of the path at that instant:
between its `north` and `south` points the eclipse is total or annular. To
draw the path on a map, call both every minute or so, from a few minutes
before `central_begin` to a few minutes after `central_end`. An edge that
misses the Earth is `None`: one limit starts before the central line and the
other after it, and an eclipse whose central line misses the Earth can still
have one. Real mountains and valleys on the Moon's edge shift the limits by up
to a few kilometres, so do not stand right on them.

### 4.10 Occultations — `occultations.rs`

The Moon passing in front of a planet or a star.

```rust
use astroeph::occultations::OccultationTarget;
let spica = stars::named("Spica").unwrap().star;
let all = eph.occultations(OccultationTarget::Star(spica), start, end)?;   // anywhere on Earth
let here = eph.occultations_at(OccultationTarget::Body(Body::Mars), &ktm, start, end)?;
// here[i].disappearance, .reappearance, .moon_altitude_deg, .sun_altitude_deg
```

Checked: the Moon covering Mars on 8 Dec 2022, seen from Los Angeles —
our disappearance and reappearance match JPL Horizons to milliseconds.

`eph.occultation_center(target, t)` gives the place on Earth where
the target is exactly behind the Moon's centre at that instant.

#### Transits of Mercury and Venus — `transits.rs`

The planet crossing the Sun's disc: Mercury 13 or 14 times a century, Venus
twice in about 120 years (next on 11 December 2117).

```rust
let all = eph.transits(Body::Mercury, start, end)?;              // from the Earth's centre
// all[i].greatest, .exterior (contacts I and IV), .interior (II and III),
// .separation_arcsec
let here = eph.transits_at(Body::Venus, &ktm, start, end)?;      // from one place
// here[i].transit, .sun_altitude_begin_deg, .visible
```

Checked against NASA's catalogues and, for 2012, its times for cities
(within 2 s).

### 4.11 Heliacal rising and setting — `heliacal.rs`

The first and last days a planet or star can be seen at dawn or dusk.

```rust
use astroeph::heliacal::{HeliacalTarget, arcus_visionis_ptolemy};
let av = arcus_visionis_ptolemy(Body::Venus).unwrap();       // 5° (Ptolemy)
let ev = eph.heliacal_events(HeliacalTarget::Body(Body::Venus), &ktm, start, end, av)?;
// MorningFirst (heliacal rising), MorningLast, EveningFirst, EveningLast (heliacal setting)
```

*How it works:* a body is visible if the Sun is at least the *arcus
visionis* (AV) below the horizon when the body rises (morning) or sets
(evening). Ptolemy's values are built in for the planets; for a star
give your own (about 10°–12° for bright stars).

**The physical way (`vislimit.rs`):** instead of a fixed angle, compute
how bright the sky is (night sky, twilight, moonlight) and how faint a star
the eye can see there (Schaefer's model), and check the planet or star
against it, minute by minute.

```rust
use astroeph::vislimit::{SkyConditions, VisualTarget};
let sky = SkyConditions::default();          // k = 0.25, average eyes, with Moon
let ev = eph.heliacal_events_by_brightness(VisualTarget::Body(Body::Venus), &ktm, start, end, &sky)?;
eph.faintest_visible(&ktm, t, 30.0, 270.0, &sky)?;   // faintest star visible there
eph.naked_eye_check(&VisualTarget::Body(Body::Jupiter), &ktm, t, &sky)?.margin; // > 0: visible
```

**daylight** is modelled too (sunlight scattered by the same law), so
`naked_eye_check` tells you whether Venus can be seen in a blue sky (it can,
near its brightest; Jupiter can't).

Checked: Krisciunas & Schaefer's moonlight table (within 1 %), Schaefer's
6.05 mag example, his heliacal rising of Sirius (133.9 vs 133.8 days after
the equinox) and setting of Izar (250.5 vs 248.6).

### 4.12 Fixed stars — `stars.rs`

```rust
let spica = stars::named("Spica").unwrap();
let lon = eph.star_longitude(&spica.star, t, Zodiac::Tropical)?;
```

332 stars with official IAU names are built in (`stars::NAMED_STARS`),
including Spica (Chitra), Revati, Pushya and every other star an ayanamsha
needs. Positions are from the FK5 catalogue and good to about 0.2″ today
(close double stars such as Castor up to 3″, α Centauri up to 7″). Another
64 that the FK5 leaves out (Meissa, Rotanev, Mira, Alnitak, Ashlesha, most of
the Pleiades, ...) are from the Boss catalogue of 1910: about 1″ today (a few
double stars up to 4″), and 1″ to 2″ more per century. They have no HD number. `catalogue` tells which
a star has.

The other FK5 stars to magnitude 6 (1,603) are built in too:
`stars::all()` goes through all 1,935, `stars::nth(i)` gives one. They have
no IAU name (`name` is empty); `bayer` is their Bayer or Flamsteed
designation ("zeta Tuc", "61 Cyg"), or else the HD number ("HD 2696").

Find any star with one function:

```rust
let found = stars::find("Sirius").unwrap();   // found.star, found.magnitude
stars::find("alpha CMa"); stars::find("alf CMa"); stars::find("α CMa");
stars::find("HIP 32349"); stars::find("HD 48915"); stars::find("61 Cyg");
```

HIP numbers work for the stars with an IAU name, Flamsteed numbers for those
without a Bayer letter. Any other star works if you give its catalogue data (`Star { ra_deg, dec_deg, … }`).

#### Constellations — `constellations.rs`

Which of the 88 constellations something is in, by their official boundaries:

```rust
eph.constellation(Body::Mars, t)?.name;                // "Leo"
eph.constellation_at(Body::Moon, &ktm, t)?;            // the Moon from a place
constellations::find(ra_deg, dec_deg)?.abbreviation;   // a catalogue place (J2000): "Ori"
```

These are not the zodiac signs: they have different sizes, and the Sun also
passes through Ophiuchus (30 November – 18 December).

### 4.13 Asteroids and comets — `smallbody.rs`

```rust
let el = smallbody::OrbitalElements { epoch_jd, q_au, eccentricity, i_deg, node_deg, peri_deg, tp_jd };
let ceres = eph.integrate_orbit(&el, start, end)?;
let pos = eph.observe_small_body(&ceres, t, Correction::Apparent)?;
```

*Data file:* for orbits integrated over many years, a NASA `.bsp` file is
best. With an `.aeph` file the result can drift by up to ~0.1″ over 5 years
(Eros 0.08″), because the planets in `.aeph` are ~0.2 km off in the
barycentric frame; seen from the Earth that shift cancels, so it does not
affect planet positions.

*How it works:* starts from the orbit's elements (as published by NASA's
Small-Body Database) and computes the path step by step under the pull of
the Sun, all planets and the Moon (numerical integration).

`eph.kepler_orbit(&el, start, end)` — a simple Sun-only orbit, for
hypothetical bodies (e.g. Transpluto or Uranian points) from published
elements.

**comets** — `eph.integrate_orbit_with(&el, Some(NonGravitational { a1, a2, a3 }), start, end)`
adds the push of the comet's gas jets (numbers from NASA's Small-Body
Database). Comet Encke: within 0.01″ of NASA over 3 years.

**brightness** — `eph.small_body_magnitude(&ceres, t, SmallBodyMagnitude::HG { h: 3.34, g: 0.12 })`
(asteroids, the IAU H–G system) or `SmallBodyMagnitude::Comet { m1, k1 }`
(comets, NASA's convention). Matches NASA's Ceres and Encke magnitudes to
0.002 mag.

**the asteroid file** — the 19 asteroids of `Body::ASTEROIDS` are built in.
456 more come in one optional file (5.1 MB): the largest ones, and those often
asked for in astrology (Sappho, Karma, Apollo, Toro, Hidalgo, Nemesis …).
Add it to any engine, then use them like planets: positions, signs,
aspects, rising and setting, stations, brightness, constellations.

```rust
let mut eph = Engine::load_built_in()?;
eph.add_file("asteroids_1600-2499ce.aeph")?;
let karma: Body = "Karma".parse()?;
let p = eph.position(karma, t, Zodiac::Tropical)?;
```

Against JPL Horizons, 21 of them at 8 dates from 1612 to 2242: within 0.001″
seen from the Sun.

Asteroids that come close to the Earth (Apollo, Icarus, Toro, Adonis …) are
known less well far from today: a pass near a planet makes a small
uncertainty grow. Before about 1900 take their positions as approximate.
NASA's own files of some of them also jump by up to 230 km at such a pass.
For some days around it the position can differ from NASA's by up to 4″ seen
from the Earth (Midas, Adonis).
`docs/ASTEROIDS.md` lists all of them.

**NASA asteroid files** — download a `.bsp` for any asteroid or comet
from JPL Horizons and open it with the planets:
`Engine::load_files(&["de440s.bsp", "ceres.bsp"])`; then use
`Body::Naif(20000001)` everywhere (positions, rise/set, events). Ceres:
within 1.3 m of NASA.

### 4.14 Hypothetical bodies — `hypothetical.rs`

```rust
use astroeph::hypothetical::Hypothetical;
let hades = eph.hypothetical_position(Hypothetical::Hades, t)?;   // geocentric, tropical
hades.longitude_deg; hades.latitude_deg; hades.distance_au;
eph.hypothetical_heliocentric_position(Hypothetical::Transpluto, t)?;                  // heliocentric
```

* **Transpluto (Isis):** É. Sevin's own orbit (1946, French Academy of
  Sciences); reproduces his published positions.
* **Cupido, Hades, Zeus, Kronos, Apollon, Admetos, Vulkanus, Poseidon**
  (Hamburg School / Uranian astrology): their motion follows the Hamburg
  School's own yearly ephemeris for 1880–1990 (*Rules for Planetary
  Pictures*, 1959). Six bodies match it within 1.5′ (the table's rounding),
  Hades within 3.3′ and Cupido within 4.6′. Positions printed in 1875 and
  1937 from the same ephemerides agree within 0.05°, except one 1937 set
  taken from an older edition.

### 4.15 Appearance and visibility — `visibility.rs`

```rust
let v = eph.appearance(Body::Venus, t)?;
v.phase_angle_deg; v.illuminated_fraction; v.elongation_deg; v.magnitude;
v.angular_diameter_arcsec;
let c = eph.crescent_visibility(&ktm, day_start, visibility::CrescentSession::Evening)?; // Option: Yallop q and category A–F
```

works for the Sun and Moon too (magnitude and diameter), and gives the
apparent diameter of every body.

**Odeh's criterion** (2004), the other widely used new-Moon rule:
`eph.crescent_visibility_odeh(&ktm, day_start, CrescentSession::Evening)?`
gives V and zone A (naked eye) / B (optical aid, maybe naked eye) / C
(optical aid only) / D (not visible). Checked against rows of Odeh's own
observation table.

### 4.16 Formatting — `format.rs`

```rust
format::Dms::from_degrees(23.5, 2)?;        // 23°30′00.00″
let z = format::zodiac_sign(sidereal_lon)?;
z.sign; z.degrees_in_sign;
format::weekday(t, 5.75)?;                  // 0 = Sunday, in Nepal time
```

### 4.17 Heliocentric events and ΔT

```rust
eph.heliocentric_longitude(Body::Mars, t, Zodiac::Tropical)?;
eph.heliocentric_longitude_crossings(Body::Mars, 0.0, start, end, Zodiac::Tropical)?;

eph.set_delta_t_model(DeltaTModel::fixed(69.2)?);   // your own ΔT, for this engine only
eph.set_delta_t_model(DeltaTModel::with_tidal_acceleration(-25.858)?);
eph.set_delta_t_model(DeltaTModel::BUILT_IN);       // back to normal
```

The engine then uses that ΔT for houses, rising and setting, eclipses and
everything else that depends on the Earth's rotation. `Time` itself always
converts with the built-in ΔT; `Time::from_ut1_jd_with` and
`t.ut1_jd_with` take a model.

### 4.18 Coordinates and solar time — `coords.rs`

| Function | Gives |
|---|---|
| `coords::equatorial_to_horizontal(ra, dec, lat, lst)` | Azimuth, altitude |
| `coords::horizontal_to_equatorial(az, alt, lat, lst)` | RA, Dec (the reverse) |
| `coords::ecliptic_to_equatorial(lon, lat, eps)` / `equatorial_to_ecliptic` | Between zodiac and RA/Dec |
| `coords::normalize_degrees(x)` / `angle_difference(a, b)` / `midpoint(a, b)` | Angle helpers that handle the jump from 360° to 0° |
| `eph.equation_of_time(t)` | Sundial time − clock (mean) time, seconds (−14 to +16 min) |
| `eph.sidereal_time(t, lon)` | Local sidereal time as an angle (ARMC) and the obliquity, degrees |
| `eph.local_mean_time(t, lon)` | LMT, hours |
| `eph.local_apparent_time(t, lon)` | LAT (sundial time), hours |

### 4.19 Orbits, planetary nodes and apsides — `orbits.rs`

```rust
let el = eph.orbital_elements(Body::Mars, t, Frame::EclipticJ2000)?;
el.semi_major_axis_au; el.eccentricity; el.inclination_deg; el.node_deg;
el.period_days; el.perihelion_distance_au; el.aphelion_distance_au;
let na = eph.nodes_and_apsides(Body::Jupiter, t, orbits::NodeMethod::Osculating)?;
na.ascending_node.geocentric;  // a point in space; turn it into a longitude
                               // with State { position, velocity: [0.0;3] }.to_frame(...)
```

`NodeMethod::Mean` uses NASA JPL's published mean orbits (Mercury–Neptune);
`Osculating` uses the orbit at that instant.

---

### 4.20 The command-line tool — `src/bin/aeph/`

`aeph` is the library from a terminal, with no Rust code to write. Install it
once with `cargo install --path . --features embedded` (the built-in data
covers 1850–2149, so no file is needed), then:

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
aeph heliacal -b venus --at 27.7172,85.324                     aeph crescent --at 21.42,39.83
aeph orbit -b mars           aeph orbit --mean                 aeph star Sirius
aeph rise --at 27.7172,85.324 --body moon --tz +05:45 --days 3
aeph ayanamsha               aeph info                         aeph help
aeph -b mars -n 30 -s 1d --csv > mars.csv                       # a table
aeph --date -3000-03-21 --julian --data ../astroeph-data/de441_3001bce-2002bce.aeph
aeph --jd 2451545.0 --ts tt                                     # dates in TT or TDB
```

| Command | What it prints |
|---|---|
| `aeph` or `aeph pos` | Positions of the bodies (`-b`): planets, Rahu, Ketu, mean node, Lilith, the eight Uranian points and Transpluto, any body in a loaded NASA file (`naif:ID`), or an asteroid or comet from its orbital elements (`--elements`, `--mean-elements`). Seen from the Earth's centre, from a place (`--at`), from the Sun (`--helio`) or from the barycentre (`--bary`). Columns with `--fields`: `lon lat dist speed sign ra dec alt az house sector mag phase elong diam`. `R` marks retrograde. |
| `aeph star NAME` | One of the 1,935 built-in stars, by name, designation ("zeta Tuc", "61 Cyg") or HD number. |
| `aeph orbit` | Osculating (or `--mean`) orbital elements, with the nodes and apsides and where they lie in the zodiac. |
| `aeph houses` | The 12 cusps, Ascendant, MC, Vertex and ARMC (`--hsys`, `--sid`). |
| `aeph ayanamsha` | All 42 ayanamshas at the date (needs no data file). |
| `aeph phases` / `seasons` | Moon phases / equinoxes and solstices. |
| `aeph ingress` | Sign ingresses, in any zodiac; `--helio` for heliocentric ones. |
| `aeph stations` | Retrograde and direct stations, with the longitude. |
| `aeph aspects` | Exact aspects between the `-b` bodies (`--angles`, default 0 60 90 120 180). |
| `aeph apsides` / `nodes` | Perigee and apogee (`--helio`: perihelion and aphelion) / node crossings and greatest latitudes. |
| `aeph eclipses` | Solar and lunar eclipses; with `--at`, as seen from there (contacts, magnitude, obscuration); `--path` adds the central line and the limits of the path. |
| `aeph transits` | Mercury and Venus in front of the Sun; with `--at`, as seen there. |
| `aeph occult` | The Moon covering planets or a star (`--star`); with `--at`, disappearance and reappearance there. |
| `aeph rise` | Rise, set and transits of a body (`--body`, default Sun). |
| `aeph heliacal` | First and last visibility of planets or a star: physical sky-brightness model by default, or an arcus visionis (`--av DEG`, `--av ptolemy`). |
| `aeph crescent` | Young-Moon (or `--morning`: old-Moon) visibility by Yallop and by Odeh. |
| `aeph info` | Which years the loaded data covers, and the other bodies in it (NAIF IDs). |

Every command takes `--date` (or `--jd`, with `--ts ut|tt|tdb`), `--tz`,
`--csv` (for spreadsheets) and `--dec` (decimal degrees); `-n` and `-s`
repeat a command as a table; searches run for `--days`. Event times carry
their ± from ΔT. A date outside the loaded data names the DE441 file to
use.

## Part 5 – How we make sure it is correct

* **`cargo test --features embedded`** runs the quick checks with no
  NASA file: maths, definitions, round trips, hostile inputs
  (`tests/robustness.rs`) and the command-line tool (`tests/cli.rs`).
* **With a NASA file:**
  `AEPH_DE440=/path/de440s.bsp cargo test --release` also runs the
  comparisons in `tests/validation/` (one file per topic) with real
  reference numbers saved in `tests/data/`:

| Check | Agreement |
|---|---|
| Planet positions vs JPL Horizons | ≤ 0.03 mas |
| Sunrise/sunset vs Horizons (181 events) | ≤ 0.1 s |
| Moon phases vs Horizons | ≤ 0.01 s |
| All 44 eclipses 2021–2030 vs NASA | ≤ 1.5 s |
| Planet magnitudes vs Horizons | ≤ 0.002 mag (Mars 0.09) |
| Sun/Moon/Jupiter/Pluto diameters vs Horizons | ≤ 0.05 % |
| Orbital elements (all planets, Moon) vs Horizons | 1 part in 10⁹ |
| Equation of time vs Meeus example 28.a | < 1 s |
| Moon apogee and node passage vs Meeus 50.a, 51.a | < 10 min (Meeus' own accuracy) |
| Moon covering Mars, 8 Dec 2022, vs Horizons | < 0.1 s |
| Jupiter and Saturn centres vs Horizons | < 2 km |
| Venus heliacal phenomena 2025, Sirius rising at Cairo | as expected |
| 300 hostile inputs (NaN, poles, broken files) to every function | never crashes |
| Eclipse central line 8 Apr 2024 vs NASA | ≤ 0.002° lat, ≤ 0.02° lon |
| Limits of eclipse paths, 1601–2597, vs what an observer there sees | ≤ 20 m |
| Comet Encke with gas-jet forces vs Horizons | ≤ 0.01″ |
| Ceres from a NASA type-21 file vs Horizons | ≤ 1.3 m |
| APC houses vs de Boer's published routine | ≤ 0.001° |

---

## Part 6 – Feature list

| Feature | Status |
|---|---|
| Planets, Moon, Sun, all corrections, all frames | ✅ done |
| Houses: 21 systems + Sunshine, house position, Gauquelin sectors (also of a planet) | ✅ done (Treindl's Sunshine variant: no published source found) |
| Ayanamshas | ✅ 42 named + any star (ecliptic or polar) + any formula + any value. More are added as their authors' definitions are found |
| Sidereal on the fixed ecliptic of the ayanamsha's epoch | ✅ done |
| User-set ΔT | ✅ done |
| Rise/set/twilight (planets and stars), events, Moon phases | ✅ done |
| Apogee/perigee, node passages | ✅ done |
| Eclipses: solar, lunar, local solar, local lunar, central line and limits on the map | ✅ done |
| Occultations (Moon over planets and stars), path on the map | ✅ done |
| Heliocentric crossings, planet seen from another planet | ✅ done |
| Heliacal rising/setting | ✅ arcus visionis (Ptolemy) **and** Schaefer's physical model (sky brightness, extinction, moonlight, limiting magnitude) |
| Fixed stars | ✅ 1,935 (332 with IAU names), lookup by name/HIP/HD/Bayer/Flamsteed, + any star from its catalogue data |
| Sidereal on the solar system's invariable plane | ✅ done |
| Asteroid and comet magnitudes | ✅ H–G and comet formulas, match NASA |
| Visibility in daylight | ✅ done |
| Asteroids, comets | ✅ from elements (integrated, with comet gas forces, or Kepler) and from NASA asteroid files (SPK types 1, 21) |
| Hypothetical bodies | ✅ Transpluto (Sevin 1946) and the 8 Uranian points (Witte/Sieggrün, following the 1959 Hamburg School ephemeris: 1′–5′) |
| Planet magnitude, phase, diameter | ✅ done |
| Orbital elements, planetary nodes and apsides | ✅ done |
| Equation of time, LMT/LAT, coordinate conversions | ✅ done |
| Planet centres | ✅ Jupiter, Saturn and Pluto with any data file (≤ 0.1 mas) |
| Planetary moons | ✅ with NASA satellite files |
| Works with no data file | ✅ built-in data: 0.4 MB for 1850–2149 or 1.5 MB for 1600–2599. Other years: NASA files or our 1.6 MB-per-millennium `.aeph` files |
| Command-line tool | ✅ `aeph` (section 4.20) |
| C / Python / JavaScript / Flutter bindings | ➖ not part of this library (separate projects that use it) |

**What sets it apart:** small data files, NASA accuracy (measured),
uncertainty on every event time, runs in the browser.

---

## Part 7 – What changed, and where things come from

* Every change, feature by feature: [`CHANGELOG.md`](../CHANGELOG.md).
* Where every formula and number comes from: [`SOURCES.md`](SOURCES.md);
  credits: [`NOTICE`](../NOTICE).
