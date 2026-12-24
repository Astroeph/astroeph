# Changelog

## 0.1.0 (unreleased)

First release.

- `Engine::prepare` unpacks the data of up to 500 years ahead of time, for
  example in a background thread: the first chart then takes 0.06 ms instead
  of 5–15 ms.
- `Engine::all_aspects` finds the aspects of several bodies and angles at
  once; `aeph aspects` is about 12 times faster.
- Retrograde ingresses name the sign entered (they named the one left).
- `solar_eclipses_at` goes by the maximum at the place, not on the Earth.
- Both passages of a longitude close to a station are found, every station of
  the true node, and every ingress of asteroids passing close to the Earth.
- Searches work up to the ends of the ephemeris data.
- `gamma` of an occultation is negative when the axis passes south.
- Eclipse, local occultation and heliacal searches with start after end are
  an error.
- `format::weekday` works before 1961; angles never print as 60″, 30° of a
  sign or 360°.
- `aeph`: eclipses and occultations are listed if the Sun or Moon is up
  during any part; `--sid` applies to speeds; `--hsys sunshine`; empty house
  cells instead of an error inside the polar circles.
- Apparent places seen from Jupiter or Saturn no longer include the planet's
  own light deflection (up to 1.6°), and a body behind the disc of the Sun is
  no longer deflected by up to 169″, which could make it look retrograde for
  some minutes.
- Mean elements of Jupiter to Neptune use the extra terms of JPL's Table 2b
  (up to 1.4° in the mean anomaly), and are an error outside 3000 BC –
  AD 3000.
- `Engine::coverage` is the span in which a body can really be computed.
- With all 32 DE441 files loaded, a chart takes 9–12 µs instead of 13–42 µs,
  with the same numbers to the last bit.
- UTC is right on the ten days before 1972 that ended with a step (it was up
  to 0.11 s off).
- Of the two numbers of an asteroid, the one in the file loaded last is used.
- Damaged files, values that are not numbers, dates too far away and hopeless
  orbits give an error soon, instead of NaN, 1 GB of memory or 45 s of work.
  Unreadable SPK segments are named in the error.
- The limits of the precession model far from today are documented.

- 456 more asteroids by name (Apollo, Sappho, Karma, Nemesis, Ixion,
  Gonggong …) in an optional data file for 1600-2499, loaded beside the
  built-in planets with `Engine::add_file`. `"Apollo".parse::<Body>()`,
  `Body::named_asteroids`, and their brightness in `Engine::appearance`.
  The list is in `docs/ASTEROIDS.md`. On the command line:
  `aeph pos --data asteroids_1600-2499ce.aeph -b apollo,karma`.
- `Body::Naif` finds an asteroid in a file under either of JPL's two numbers
  for it (20001862 or 2001862).
- `Engine::transits` and `transits_at` find the transits of Mercury and Venus
  across the Sun, with all four contacts: the 94 of Mercury in NASA's
  catalogue (1601-2300) and all of Venus there that the Earth's centre sees
  (2000 BC - AD 4000), least distances within 0.06″ and 0.5″.
- `Engine::constellation`, `constellation_at` and `constellations::find` tell
  the constellation of a body or place by the official boundaries of 1930.
  `aeph transits`, and the column `const` of `aeph pos`.
- Data files open their pages about a quarter faster, with the same numbers to
  the last bit, and eclipse searches look only at the new and full Moons near
  a node of the Moon's orbit. 100 years of solar eclipses take 27 % less time
  the first time, and again 28 % less once the pages are in memory.
- `Engine::solar_eclipse_limits` gives the northern and southern limit of the
  path of a total or annular eclipse at a moment, to draw it on a map. They
  agree within 20 m with what an observer there sees, and with NASA's path
  tables. `aeph eclipses --path` prints them too.
- `Body::Jupiter`, `Body::Saturn` and `Body::Pluto` are the planets' true
  centres with every data file, not the barycentres of the planets with their
  moons: up to 0.08″, 0.05″ and 0.10″ different, and within 0.0001″ of JPL
  Horizons. `Body::Naif(5)`, `Naif(6)` and `Naif(9)` are the barycentres.
  Orbital elements, nodes and apsides stay those of the barycentres, now also
  when a satellite file is loaded.
- 1,935 built-in stars (was 332): every star of the FK5 to magnitude 6, and
  the stars with an IAU name. `stars::all`, `stars::nth` and `stars::COUNT`
  give them all; `stars::NAMED_STARS` is still the 332 with a name. `find`
  also takes Greek letters ("α CMa") and, for stars without a Bayer letter,
  Flamsteed numbers ("61 Cyg"). `find` and `named` both return a `NamedStar`;
  `StarMatch` is gone. Mebsuta's designation is now "epsilon Gem".
- 13 more minor planets in the built-in data and `Body::ASTEROIDS` (now 19):
  Eris, Sedna, Haumea, Makemake, Quaoar, Orcus, Nessus, Chariklo, Eros,
  Psyche, Hygiea, Astraea and Lilith (1181), within 0.25 mas of JPL Horizons
  (+41 KB for 1850–2149, +116 KB for the long file). The asteroid Lilith is
  `Body::AsteroidLilith`; `Body::Lilith` is still the Moon's apogee.
- `.aeph` files are a quarter to a half of their former size and 4 times as
  exact (the Moon: 1,000 times): 0.4 MB for 1850–2149 with the asteroids
  (was 1.6), 1.5 MB for 1600–2599 (was 5.3), 48 MB for DE441's 30,000 years
  (was 97). Worst error seen from the Earth over every day of the 30,000
  years: 0.06 mas (was 0.26), the Moon 0.0002 mas (was 0.19). Rahu and Ketu
  as the true node now follow NASA's file within 0.2 mas in 1850–2149 (was
  0.1″). This is format version 3; files of the earlier, unpublished
  versions no longer open.
- Nutation is as fast at any date: the IAU 2000A series is remembered as
  polynomials, within 0.01 µas of it, instead of a table in the data files.
- Decoded pages of all open files share one memory limit of 64 MB.
- `precnut::equinox_complementary_terms` is new.
- Engines with the built-in data share it: a second `Engine::load_built_in`
  takes under a microsecond and unpacks nothing again.
- `Time::to_utc` no longer fails, rarely, for a moment within a rounding
  error of midnight UTC.

- Five more ayanamshas (42 named): `Aryabhata522`, `AryabhataMeanSun`,
  `SuryaSiddhantaMeanSun`, `GalacticEquatorMidMula` and
  `GalacticEquatorModern0Sag`.
- Four ayanamshas corrected from their sources: `BabylonianHuber` and
  `BabylonianBritton` follow real precession instead of a straight line
  (+0.16° today); `GalacticCenterMidMula` is measured equatorially, as its
  author does (−0.14°); `Hipparchus` is the sidereal zero point, not
  Hipparchus' equinox (−9.4°).
- The built-in stars now come from the FK5 catalogue instead of Hipparcos,
  whose licence forbids commercial use: 332 stars with IAU names, 64 of them
  (Meissa, Rotanev, Mira, Alnitak, ...) from the Boss catalogue of 1910;
  `catalogue` tells which. Older spellings (Agena, Etamin, ...) work too. Star-based
  ayanamshas move by less than 1″. `stars::CATALOG`, `CatalogStar`,
  `by_hip`, `BRIGHT_STARS` and `HIPPARCOS_EPOCH_JD` are gone, as is lookup by
  HR number; any other star can still be given as a `Star`.
- `Lahiri` takes 23°15′00″ (1956) as the true value, as India's official
  calendar does: 16″ smaller than before, and within 1″ of `LahiriIae`.
- Mean Lilith is reduced from the Moon's tilted orbit to the ecliptic: up to
  7′ in longitude, and it now has its latitude (up to 5°).
- `positions` is about 4 times faster (10 µs for ten bodies), and the
  velocities from `observe` and `observe_at` include the changes of
  aberration and light bending (up to 0.4″ a day, more for a place).
- Hardened before the language wrappers: searches with tiny steps, damaged
  `.aeph` files and one-instant or very long orbits return errors instead of
  hanging or crashing; `Body::Naif(301)` behaves as `Body::Moon` (and so on)
  everywhere; divisions must cut the circle into equal parts; `house_of` is
  an error where cusps are out of order (polar regions); rise/set searches
  take at most 100 years; `coverage` knows the Earth in `.aeph` files;
  heliacal searches by brightness work for Mercury.
- A damaged shared page in an `.aeph` file is always an error; before, a
  body depending on it could be returned wrong.
- Ready for other languages: fixed `code()` numbers for bodies, house
  systems, ayanamshas and errors, with `from_code`; names can be parsed.
- ΔT settings belong to one `Engine` (`set_delta_t_model`, `DeltaTModel`)
  instead of the whole program.
- One way to get houses: `houses_at` and `house_speeds_at`, for every system
  and zodiac; `houses_from_armc` for the geometry alone.
- Every field names its unit (`ascendant_deg`, `longitude_speed_deg_day`),
  and results are structs with named fields instead of tuples.
- `add_file` and `add_bytes` change the engine in place; a file that cannot
  be read leaves it as it was.
- Clearer function names throughout (`longitude`, `rise_set`, `aspects`,
  `solar_eclipses_at`, ...): `_at` is "seen from this place", `next_` is
  "only the next one". `Engine::load_file`, `load_files`, `load_bytes` and
  `load_built_in` open data, `add_file` and `add_bytes` add more; each
  detects the file type. A place on Earth is a `Place`.
- `Engine::position`, `positions`, `position_at`, `positions_at`: longitude,
  latitude, distance, speeds and retrograde in one call.
- `Engine::solar_eclipse_details_at` and `lunar_eclipse_details`: an eclipse
  at any chosen moment.
- Chiron, Ceres, Pallas, Juno, Vesta and Pholus (`Body::ASTEROIDS`) in the
  built-in data, from JPL Horizons orbits, within 0.2 mas of them:
  1850-2149 (+215 KB), or 1600-2499 in the long file. `appearance` gives
  their brightness. They can be added to any `.aeph`
  file; the planets' data are unchanged.
- The hypothetical planets (`Body::Cupido` ... `Transpluto`) and
  `Body::InterpolatedLilith` in `position`.
- Right ascension and declination, with speeds, in `Position`.
- `Engine::houses_at` and `house_speeds_at`: a `Place`, any house system
  (Sunshine included) and either zodiac.
- Saros series numbers of eclipses (all 23,962 of NASA's canons agree).
- `DeltaTModel::with_tidal_acceleration`.
- `Body::TrueNode`, `MeanNode`, `Lilith` and `TrueLilith`: a whole chart
  from one `positions` call; longitude searches take them too.
- `Time::from_local` and `to_local` (zone offset in hours; before 1961 too),
  `Engine::house_speeds_at`, `Body::name`, `coords::normalize_degrees`,
  `angle_difference` and `midpoint`, `VERSION`.
- Licence: GNU AGPL v3 (only), or a commercial licence for closed-source
  products (`COMMERCIAL.md`).
- Speed: light-time takes two evaluations instead of three, and the bodies
  that bend light are placed once per chart.
- Accuracy: light-time no longer suffers from the coarseness of the time far
  from J2000 (61 µs at ±12,000 years), which moved the Moon by up to 1.8 m
  (1 mas). Checked against plain iteration on 400,000 positions over the
  30,000 years: within 0.00004 mas.
- Speed, same results: the 1320-term nutation series is evaluated about
  twice as fast (terms grouped by size, the 39 time-dependent terms kept
  apart, four running sums); sidereal time now shares its sines and
  cosines with the nutation; Placidus cusps are solved by secant steps;
  rise/set searches compute the Earth's orientation once per instant.
  Placidus houses 12 → 6.2 µs, true ayanamsha 6.7 → 3.6 µs, one day of
  rise/set/transits 259 → 108 µs. Every result matches the previous
  version to 1e-12° (cusps) or exactly (rise/set events).
- Fix: grazing solar eclipses near the poles were missed. Turning the
  Earth into a sphere by stretching its polar axis also widens the
  shadow's reach towards the poles, by up to ~11 km for the penumbra; that
  is now included (also moving polar first and last contacts by seconds).
  Hybrid eclipses are now classified by the umbra at both ends of the
  central path, not at the Earth's centre's distance at greatest eclipse.
  Regression test: three canon eclipses of magnitude 0.001–0.008.
- Validation: every eclipse of NASA's Five Millennium Canons (Espenak &
  Meeus; 11,898 solar and 12,064 lunar, 2000 BCE–3000 CE) checked against
  ours on the DE441 `.aeph` set. Lunar: all found. Solar: all but two of
  magnitude 0.0000 and 0.0003 found (and one extra of 0.0001). Greatest
  eclipse agrees within 2.2 s (solar) and 3.9 s (lunar) for 1000–2000 CE;
  older and later differences (up to 6 minutes at 2000 BCE) come from the
  canon's VSOP87/ELP-2000/82 ephemeris, not DE441. Magnitudes of central
  eclipses run 0.0009 above the canon's, which uses a smaller lunar radius
  for umbral contacts (k = 0.272281; we use the IAU mean radius); that
  alone changes the type of 35 borderline total/annular/hybrid eclipses.
- Fix: light-time could fail with `NoConvergence` far from J2000 (about 1
  call in 70,000 for Mercury in the 30,000-year test, with NASA's files as
  well as `.aeph`). There the time step of a double is up to 61 µs, so the
  iteration may flip between two values ~10⁻⁸ s apart; the accepted flip
  now scales with that step (position effect: a few metres). Regression
  test added.
- Validation: every feature run across the 30,000 years on both the
  `.aeph` set and NASA's DE441 (1.6 million instants for the instant
  features, 1,520 one-year windows for every search): no panics, no
  non-finite values, no event found by one data source and not the other;
  event times agree to ≤ 0.01 s (eclipses, phases, ingresses, rise/set),
  ≤ 0.4 s for perigee/apogee, ≤ 20 s for stations (flat turning points).
- Validation: the DE441 `.aeph` set checked against NASA's DE441 on every
  day of its 30,000 years at a random time (11.1 million days × 10 bodies,
  apparent places every 30th day): worst 0.26 mas geometric (was quoted as
  0.23 from 200,000 points), 0.41 mas apparent (Moon), Moon distance
  0.31 m. The files stop 88 days before DE441's end (Sun) and one day after
  its start (Earth); there they return `NoCoverage`.
- Speed, same results bit for bit: Chebyshev series for the three axes are
  evaluated side by side, light-time and light-bending steps compute
  positions only, and each thread keeps its recent `.aeph` pages without a
  lock. A 10-body apparent chart from the built-in data: 39 → 27 µs; from
  SPK in memory: 24 µs.
- `Engine::next_rise_set`: the next rise, set or transit only, in
  about 18 µs for the Sun (predicted from the hour angle, refined by
  Newton steps; falls back to the full search near the polar limits).
  Checked against the full search on 2,400 events (≤ 0.014 s apart).
- Uranian points: their motion now follows the Hamburg School's own
  yearly ephemeris for 1880–1990 (*Rules for Planetary Pictures*, 1959):
  six bodies within 1.5′, Hades 3.3′, Cupido 4.6′ (previously up to 1.7°
  apart from it). Positions printed in 1875 and 1937 now agree within
  0.05°, apart from one older 1937 set.
- Five more ayanamshas from their authors' own texts, each tested against
  the numbers printed there (37 named): Lahiri 1940 (*Panchanga Darpan*),
  Lahiri VP285 (his *Indian Ephemeris*), KP Senthilathiban (2019),
  Fiorenza's galactic equator and Gil Brand's Galactic Centre.
- Speed: rise/set/transit searches compute exact positions every 3 hours
  and scan an interpolation between them, then refine each event on the
  exact model (11× faster, the same 40,787 events at 8 sites from the
  equator to Antarctica within 0.02 s). New and full Moons are predicted
  from the previous one and refined by secant steps; eclipse searches skip
  syzygies that cannot be eclipses and find greatest eclipse and every
  contact by secant steps (Moon phases 2.2×, eclipse searches 3.6× faster;
  300 years of results identical within 0.0013 s). Every shortcut falls
  back to the previous bracketing search if it does not settle.
- Speed: the 1320-term nutation series now builds each term from
  precomputed sines and cosines of the 14 fundamental arguments' multiples
  (30 → 6 µs, identical results to < 0.0001 nas); a state between two
  bodies evaluates only the segments above their common centre (Moon
  geometric 0.47 → 0.26 µs, same results bit for bit). Charts, houses,
  ayanamshas, topocentric positions and every event search are
  2–4× faster (`docs/BENCHMARKS.md`).
- `aeph` now reaches the whole library: heliocentric and barycentric
  positions; asteroids and comets (from a NASA file as `naif:ID`, or from
  orbital elements); the Uranian points and Transpluto; chosen columns
  (`--fields`: RA/Dec, altitude/azimuth, house position,
  Gauquelin sector, magnitude, phase, elongation, diameter); dates in
  TT/TDB (`--ts`). New commands: `seasons`, `ingress`, `stations`,
  `aspects`, `apsides`, `nodes`, `occult`, `heliacal`, `crescent`,
  `orbit`; `eclipses --at` (local circumstances) and `--path` (central
  line); `info` lists every body in the loaded files.
- Fix (physical heliacal model): a morning sighting now needs the body to
  rise after the previous sunset, an evening one to set before the next
  sunrise. Before, an evening star up after sunset also counted as seen
  "in the morning" (Venus 2026 gave a false first morning visibility in
  February). Docs: for outer planets and stars `MorningLast` is the
  acronychal rising (an evening event) and `EveningFirst` the cosmic
  setting (a morning event); the two were named the other way round.

- Fix: the built-in files now cover their whole last year. Before, both
  stopped on 8 January of it (`1850-2149ce` ended 2149-01-08,
  `1600-2599ce` 2599-01-08); rebuilt from DE440 and rechecked in degrees
  against NASA's `de440.bsp` over the full range (planets ≤ 0.000000059°).
  The embedded test now demands every body at both ends.
- Source layout by topic: `src/ephemeris/`, `reference/`, `zodiac/`,
  `phenomena/`, `bodies/`, `naked_eye/` and `generated/` (machine-made
  tables). Public paths are unchanged (`astroeph::houses`, …). The
  `aeph` tool is split into `src/bin/aeph/` (args, data, commands, output);
  the validation tests are one program, `tests/validation/`, one file per
  topic; guides moved to `docs/`.
- Pure-Rust SPK (DAF) reader for segment types 2 and 3; file or in-memory storage.
- Compact `.aeph` format (full DE441 13,200 BC – AD 17,191
  set: 32 files, 92.2 MB, ≤ 0.23 mas).
- `Engine::load_file` / `load_bytes` / `load_files` for either file kind.
- `Engine`: geometric states; light-time, aberration and apparent
  (`Correction::Apparent`, with light deflection) observations; topocentric
  observations (`Place`, `Engine::observe_at`).
- IAU 2006 precession and IAU 2000A_R06 nutation; `Frame` and
  `FrameRotation` for mean/true equator and ecliptic of date; ERA, GMST, GAST.
- Lunar mean/true node and mean/osculating apogee (`Engine::lunar_point`).
- Houses: Ascendant, MC, Vertex, East point and 14 house systems
  (`houses::houses`, `houses::houses_from_armc`), tested against each
  system's defining geometry and Meeus examples 12.a and 22.a.
- Rise, set, transits and twilight (`Engine::rise_set`,
  `Engine::altitude_azimuth`), refraction formulas, Brent root finder
  (`search`); checked against JPL Horizons (181 events, ≤ 0.1 s).
- Event search (`events`): ingresses, stations, separations/aspects,
  Moon phases, seasons, longitude returns, each with a UT uncertainty
  from ΔT.
  Checked against JPL Horizons (phases ≤ 0.01 s) and Meeus.
- Visibility (`visibility`): planet phase, illumination, elongation and
  magnitudes (Mallama & Hilton 2018; matches Horizons to 0.002 mag);
  Yallop crescent visibility (reproduces his Table 4).
- Fixed stars (`stars`): apparent places from catalogue astrometry, 18
  bright stars, star-anchored ayanamshas (True Chitra).
- Asteroids and comets (`smallbody`): orbital elements → numerical
  integration; Ceres/Vesta/Eros within 0.011″ of JPL Horizons over ±5 years.
- Eclipses (`eclipses`): solar and lunar, global circumstances and
  contacts, local solar circumstances; matches all 44 NASA catalogue
  eclipses 2021–2030 within 1.5 s and 0.0013 magnitude.
- Houses: 17 systems (adds Carter, Krusiński, Equal from 0° Aries),
  `Houses::house_of` (house position of a longitude), Gauquelin sectors.
- Ayanamshas: 16 named (Lahiri, Fagan–Bradley, Yukteshwar, Raman, KP, True
  Chitra/Revati/Pushya/Mula, Aldebaran 15 Tau, Galactic Centre 0 Sag,
  mid-Mula and 0 Cap, J2000, J1900, B1950) plus `Star`, `PolarStar`,
  `Linear` and `Custom`.
- `coords`: coordinate conversions, equation of time, local mean and
  apparent time. `orbits`: osculating and mean elements, planetary nodes
  and apsides. `events`: distance extrema, node passages, latitude extremes.
- Sun and Moon magnitudes; apparent diameters of all bodies.
- Local lunar eclipse visibility (`Engine::lunar_eclipses_at`).
- Occultations of planets and stars by the Moon, global and local
  (`occultations`); matches JPL Horizons contacts to < 0.1 s.
- Heliacal phenomena by arcus visionis (`heliacal`); rise/set of stars.
- Stars by IAU name (`stars::NAMED_STARS`).
- Planet centres and moons via NAIF satellite kernels (checked < 2 km).
- `Engine::kepler_orbit` for hypothetical bodies.
- Feature `embedded`: `Engine::load_built_in()` with built-in DE440 data
  1850–2149 (0.9 MB, ≤ 0.17 mas); no data file needed.
- Houses: Horizontal, APC, Pullen SD and SR (21 systems), Sunshine
  (`sunshine_houses_from_armc`),
  `Engine::gauquelin_sector` and `Engine::house_position` (mundane, with
  the body's latitude) for a body.
- Ayanamshas: Babylonian (Huber, Britton), Sūrya Siddhānta libration,
  galactic equator at 0° Sag (20 named); `sidereal_position_fixed_ecliptic`;
  `Ayanamsha::epoch`.
- Comets: non-gravitational forces (`NonGravitational`,
  `Engine::integrate_orbit_with`); Encke within 0.01″ of Horizons.
- SPK types 1 and 21 (JPL small-body files); Ceres within 1.3 m of Horizons.
- `Engine::solar_eclipse_center` (central line and path width;
  NASA 2024-04-08 within 2 km), `Engine::occultation_center`.
- `Engine::heliocentric_longitude` and `heliocentric_longitude_crossings`.
- `DeltaTModel::fixed`; `format` module (DMS, zodiac sign,
  weekday).
- `vislimit`: Schaefer's naked-eye model (sky brightness from night sky,
  twilight and moonlight; extinction; limiting magnitude) and
  `Engine::heliacal_events_by_brightness`; Sirius 1950 within 0.1 day of
  Schaefer (1987).
- Daylight sky brightness in `vislimit` (Venus visible in a blue sky).
- Feature `embedded-long`: built-in DE440 data for 1600–2599 (3.0 MB).
- `SmallBodyMagnitude` (H–G, comet M1/k1) and
  `Engine::small_body_magnitude`; match JPL Horizons to 0.002 mag.
- `sidereal_position_invariable_plane` (Souami & Souchay 2012).
- `stars::find` by name, HIP, HD or Bayer designation.
- Ayanamshas `BabylonianKugler` (Kugler 1907) and `LahiriIae` (the
  *Indian Astronomical Ephemeris* polynomial; 16″ below `Lahiri`).
- Ayanamshas `DeLuce`, `SuryaSiddhantaChitra`, `SuryaSiddhantaRevati`;
  `SURYA_SIDDHANTA_JUNCTION_STARS` (28 yogatārās) and `polar_to_ecliptic`.
- Ayanamshas `ChandraHari`, `TrueSheoran`, `Hipparchus`, `Aryabhata`,
  `BabylonianKugler2`, `BabylonianKugler3`, `DjwhalKhul` (32 named).
- `hypothetical`: Transpluto (Sevin 1946) and the eight Witte/Sieggrün
  bodies (`Engine::hypothetical_position`, `hypothetical_heliocentric_position`).
- CI: Windows line-ending fix (`.gitattributes`), Rust 1.85 (MSRV) job,
  docs and `embedded-long` lint checks, NASA file cached, full OS matrix on
  pull requests, `main` and manual runs (Linux only on other pushes).
  Tests: the orbit and small-body tests now also pass with `.aeph` data
  (tolerances measured, see README "Honest limits").
- Command-line tool `aeph` (`src/bin/aeph/`): positions (tropical or any
  ayanamsha, geocentric or topocentric, ecliptic or RA/Dec), houses,
  rise/set, Moon phases, eclipses, stars, ayanamsha table, data
  coverage; tables with `-n`/`-s`, CSV output, local time zones, any date
  the loaded data covers. No dependencies (hand-written argument parser).
- `.aeph` files are named by the civil years they hold, last year
  included, with no minus sign: `de440_1850-2149ce.aeph`,
  `de441_1001bce-2bce.aeph` (`aeph::file_name`);
  `aeph::de441_file_for(t)` gives the DE441 millennium file for a date.
- Removed the Colab notebook.
- Credits: `NOTICE` file with the acknowledgements NASA JPL, IERS, ESA,
  CDS/VizieR, Yale and the IAU ask for; copyright line set to the author.
- The DE441 `.aeph` set re-checked against the full DE441 kernels at 200,000
  points: worst 0.23 mas (Neptune), not 0.21 as first measured at 500 dates
  per file.
- Fuzzing (`fuzz/`), x86-64/wasm32 bit-identity hashes, refreshed benchmarks.
- Odeh (2004) crescent criterion: `Engine::odeh_crescent`,
  `Engine::crescent_visibility_odeh`, `OdehZone`.
- Fix: light-time iteration could fail where the light-time point lands on
  an ephemeris record boundary with a few-cm discontinuity (now accepted
  below 10 ns).
- Ayanamshas: Lahiri (from the 1955 Calendar Reform Committee report) and
  custom; mean and true values; `sidereal::sidereal_position`,
  `houses::houses_sidereal`.
- More ayanamshas: Fagan–Bradley, Yukteshwar, Raman, Krishnamurti (KP),
  True Chitra, True Revati, True Pushya, True Mula, Aldebaran 15° Taurus,
  Galactic Centre 0° Sagittarius, J2000, J1900, B1950, any star
  (`Ayanamsha::Star`); `Ayanamsha::ALL`, `Ayanamsha::name`.
- Apparent diameters of all bodies; Sun and Moon magnitudes.
- `coords`: horizon/equator/ecliptic conversions, equation of time, local
  mean and apparent time.
- `orbits`: osculating and mean orbital elements, planetary nodes and
  apsides (matches JPL Horizons elements to 1e-9).
- Events: perigee/apogee and perihelion/aphelion passages, node passages,
  latitude extremes.
- Time scales TT, TDB, UT1, UTC, TAI; split Julian Dates; calendars.
- ΔT from IERS measurements (1962–2026), Espenak–Meeus model, forecast, with uncertainty.
- Validated against JPL Horizons (DE441): Sun and planets < 0.03 mas (SPK),
  < 0.11 mas (`.aeph`); apparent declination of date < 1 mas.
