# Testing and validation

What has been tested, how, with what result, and what is still open. Read this
first when picking the work up on another machine.

Last updated: 2026-12-19.

## 1. At a glance

| Layer | Size | Runs where | Status |
|---|---|---|---|
| Unit tests (`src/`) | 130 tests | every `cargo test`, CI | pass |
| Validation tests (`tests/validation/`) | 69 tests (two ignored: they need NASA's satellite files), against NASA/JPL, books and papers | every `cargo test`, CI | pass |
| Engine settings (`tests/engine_settings.rs`) | 4 tests: ΔT per engine, a bad file leaves the engine as it was | every `cargo test`, CI | pass |
| CLI tests (`tests/cli.rs`) | 5 tests | every `cargo test`, CI | pass |
| Robustness tests (`tests/robustness.rs`) | 10 tests: bad input, edges, built-in data | every `cargo test`, CI | pass |
| Fuzzing (`fuzz/`) | 4 targets: file parser, `.aeph` decoder, numbers, whole API | CI (2 min each) and by hand | 2 bugs found and fixed, then no crash |
| Determinism (`tools/wasm_determinism`) | native vs WebAssembly, bit for bit | by hand | identical |
| Large validation runs (section 3) | 11 million days, 30,000 years, 24,000 eclipses | by hand, one-off programs | pass, 2 bugs found and fixed |

Line coverage has not been measured (no `cargo llvm-cov` installed yet). See
section 6.

## 2. Tests in the repository

Run them all:

```sh
cargo fmt --check
cargo clippy --all-targets --features embedded -- -D warnings
cargo test --release --features embedded
# the same against NASA's own file (stricter limits):
AEPH_DE440=/path/to/de440s.bsp cargo test --release --features embedded
```

| File | What it checks against |
|---|---|
| `jpl_horizons.rs`, `horizons_apparent.rs`, `planet_centers.rs` | JPL Horizons vectors and apparent RA/Dec, 1600–2650 |
| `horizons_riseset.rs`, `solartime.rs` | Horizons rise/set/transit/twilight, 181 events, 4 sites incl. Tromsø |
| `events.rs`, `lunar_events.rs` | Horizons Moon phases, seasons, perigee/apogee, nodes |
| `eclipses.rs`, `eclipse_path.rs` | NASA GSFC eclipse catalogue 2021–2030 (44 eclipses), limits of 12 eclipse paths, grazing polar partials from the Five Millennium Canon |
| `occultations.rs` | published occultation circumstances |
| `asteroid_file.rs` | the optional asteroid file against Horizons vectors of 21 asteroids, 1612–2242, and every asteroid in it once; needs the file: `AEPH_ASTEROIDS=FILE cargo test --release --features embedded-long -- --ignored asteroid_file` |
| `transits.rs` | NASA GSFC catalogues of the transits of Mercury and Venus 1601–2598 (110), and its times of the 2012 transit of Venus for five cities |
| `crescent.rs`, `odeh.rs`, `visibility.rs`, `heliacal.rs` | Yallop 1997 Table 4, Odeh 2004, Horizons magnitudes (455 cases), heliacal examples |
| `stars.rs` | Meeus example 23.a |
| `smallbody.rs`, `orbits.rs`, `spk21.rs` | JPL SBDB elements vs Horizons (Ceres, Vesta, Eros, Bennu, 67P) |
| `hypothetical.rs` | Witte's 1959 table (23 years × 8 Uranian points), Transpluto |
| `heliocentric.rs`, `invariable_plane.rs`, `diameter.rs`, `tests/engine_settings.rs` | published values and internal identities |
| `asteroids.rs`, `everyday.rs` | Horizons vectors and brightness of the 19 built-in minor planets, NASA saros numbers, `position` and `houses_at` against their parts |

Every source is listed in `docs/SOURCES.md`.

## 3. Large validation runs (2026-12-16)

These programs are in `tools/validation/`, outside the test suite because
they take minutes and need NASA's 3.3 GB DE441 files (§7). From the
repository root:

```sh
cargo run --release --manifest-path tools/validation/Cargo.toml --bin every_day
```

and the same with `every_feature`, `self_consistency` and `eclipse_canon`.
Raw logs are in `docs/test-logs/2026-12-16/`; the eclipse canon was run on
the earlier data files (`2026-12-15/`).

### 3.1 Every day, our data vs NASA — `every-day-de441.txt`

- Our 32 DE441 `.aeph` files vs NASA's two DE441 `.bsp` files.
- Every day from 13,200 BC to AD 17,191 at a random time: 11,100,032 days × 10
  bodies; full apparent position every 30th day (370,001 days). 56 s on 20 cores.

| Body | Worst, seen from Earth | Apparent |
|---|---|---|
| Sun | 0.013 mas | 0.012 mas |
| Moon | 0.0002 mas (distance under 1 cm) | 0.0001 mas |
| Mercury | 0.040 mas | 0.035 mas |
| Venus | **0.061 mas** (AD 15,205) | 0.054 mas |
| Mars | 0.053 mas | 0.043 mas |
| Jupiter … Pluto | 0.045–0.053 mas | 0.042–0.054 mas |

Only difference in coverage: our files stop 88 days early at the far end (Sun)
and miss the Earth on the very first day. Those dates return a `NoCoverage`
error, never a wrong value. Documented in the README.

### 3.2 Every feature, 30,000 years — `all-features-30000-years.txt`

- About 37 features on `.aeph` and on NASA's files, compared with each other.
- Instant features every 7 days (1.59 million instants); year-long searches every
  20 years (1,520 windows).
- **0 panics, 0 NaN, 0 cases where only one side errors, 0 events found by only
  one side.**
- "Both error" counts are expected: Placidus-type houses inside the polar
  circles, and house position / Gauquelin sector for bodies that never rise.

| Result | Largest .aeph–NASA difference |
|---|---|
| Sidereal longitudes | 1.4e-8° |
| Houses, ayanamshas | 0 (they don't use planet data) |
| Lunar nodes and Lilith | 2.2e-7° |
| Eclipses, phases, seasons, rise/set, occultations | ≤ 0.006 s |
| Perigee/apogee, sign ingresses | ≤ 0.001 s, ≤ 0.1 s |
| Retrograde stations, latitude extremes | ≤ 2 s, ≤ 6 s |
| Planets' osculating nodes and apsides | ≤ 0.03° |

The last two depend on slow planets' velocities, which `.aeph` stores less
exactly than positions. Documented in the README.

### 3.3 Physics self-consistency — `physics-consistency.txt`

Checks that answers agree with each other (no NASA comparison needed). 133 s.

| Check | Worst | Checks |
|---|---|---|
| Moon phase: elongation at the found time | 5.5e-8° | 150,342 |
| Season: Sun longitude at the found time | 4.3e-9° | 12,156 |
| Ingress: longitude at the found time | 6.4e-8° | 102,367 |
| Rise/set: altitude at the found time | 3.8e-5° | 119,495 |
| Transit: hour angle at the found time | 4.1e-5° | 119,473 |
| Eclipse to nearest syzygy | 0.013 d | 14,542 |
| Calendar round trips | 0 errors | — |
| Thread safety: shared engine vs single thread | 0 differ | 154,969 |

### 3.4 NASA Five Millennium Eclipse Canon — `nasa-eclipse-canon.txt`

- 11,898 solar and 12,064 lunar eclipses, 2000 BC – AD 3000.
- Canon files: <https://eclipse.gsfc.nasa.gov/SEcat5/SEcatalog.html> and
  <https://eclipse.gsfc.nasa.gov/LEcat5/LEcatalog.html> (download
  `5MKSEcatalog.txt`, `5MKLEcatalog.txt`).

| | Solar | Lunar |
|---|---|---|
| Found | all but 2 (magnitude 0.0000 and 0.0003) | all |
| Extra | 1 (magnitude 0.0001) | 2 (borderline penumbral) |
| Greatest-eclipse time, AD 1000–2000 | ≤ 2.2 s | ≤ 3.9 s |
| Greatest-eclipse time, 2000 BC | ≤ 358 s | ≤ 355 s |
| Type differences | 65 | 6 |

- Old and future time gaps come from NASA's older Sun/Moon theory (VSOP87,
  ELP-2000/82), not from us.
- Most solar type differences come from NASA's smaller lunar radius for total
  phases (k = 0.272281 vs our IAU 1737.4 km): about 1 eclipse in 300 changes
  hybrid↔total or annular↔hybrid. See
  <https://eclipse.gsfc.nasa.gov/SEmono/reference/radius.html>.

## 4. Bugs these runs found (all fixed)

1. **Light-time "no convergence" far from J2000** (about 1 call in 70,000 for
   Mercury, thousands of years away). Time steps there are 61 µs, so the loop
   could flip between two values. Fix: accept a flip that small. Test:
   `light_time_converges_far_from_j2000` in `src/ephemeris/engine.rs`.
2. **Faint polar solar eclipses missed** (8 in the canon). The stretched-Earth
   frame needed the shadow's reach widened near the poles (up to ~11 km). Test:
   `grazing_polar_partials_are_found` in `tests/validation/eclipses.rs`.
3. **Hybrid classification** now checks the umbra at both ends of the path.
4. **No-std build:** one test module needed `std`.

Found by fuzzing the decoder (2026-12-16):

5. **Damaged guide page:** bodies whose data depend on it could be returned
   wrong, without an error. Now always an error. Test:
   `a_damaged_guide_page_is_an_error_for_every_body_using_it`.
6. **Damaged pages decoded thousands of times over**, up to seconds per
   query. Decoding now stops at the first failure.

## 5. Accuracy against other references

See the "Accuracy (measured)" table in `README.md` and `docs/BENCHMARKS.md`
for JPL Horizons, NASA GSFC, Yallop, Meeus and speed comparisons.

### Precession far from today

The IAU 2006 precession was made for the centuries around J2000. This is how
far it is from long-term poles derived from DE441. Positions on fixed (ICRF)
axes are not affected.

| Year | Shift of tropical longitudes | Equator's pole | Obliquity, IAU 2006 / long-term |
|---|---|---|---|
| −13000 | 0.073° | 0.750° | 24.346° / 23.886° |
| −10000 | 0.017° | 0.270° | 24.305° / 24.159° |
| −8000 | 0.001° | 0.107° | 24.288° / 24.231° |
| −6000 | 0.007° | 0.033° | 24.228° / 24.210° |
| −3000 | 0.005° | 0.004° | 24.023° / 24.021° |
| 0 | 0.0009° | 0.0004° | |
| 3000 | 0.0002° | 0.0001° | |
| 6000 | 0.005° | 0.002° | |
| 8000 | 0.017° | 0.010° | 22.767° / 22.771° |
| 10000 | 0.056° | 0.040° | 22.637° / 22.653° |
| 13000 | 0.270° | 0.214° | 22.531° / 22.613° |
| 17000 | 1.413° | 0.973° | 22.368° / 22.798° |

## 6. Not covered yet (next steps)

- **Line coverage** is not measured. Install `cargo-llvm-cov` and run
  `cargo llvm-cov --features embedded --html` to find untested code.
- **Real users.** No production track record yet; turn every reported
  strange chart into a test.
- **Open decision:** offer NASA's lunar radius (k = 0.272281) for eclipses as
  an option?
- **A long-term precession model** for dates many thousands of years away
  (see the table in section 5).

## 7. Data needed for the full runs

| File | Size | Where |
|---|---|---|
| `de440s.bsp` | 32 MB | <https://naif.jpl.nasa.gov/pub/naif/generic_kernels/spk/planets/> |
| `de440.bsp` (builds the 1600–2599 file) | 114 MB | same folder |
| `jup348.bsp`, `sat459.bsp`, `plu060.bsp` (planet centres) | 266 MB | <https://naif.jpl.nasa.gov/pub/naif/generic_kernels/spk/satellites/> |
| `de441_part-1.bsp`, `de441_part-2.bsp` | 3.3 GB | same folder |
| `canon/5MKSEcatalog.txt`, `canon/5MKLEcatalog.txt` | 3 MB | NASA eclipse canons, links in §3.4 |
| 32 DE441 `.aeph` files | 48 MB | repository `astroeph-data` |

None of these are in git. NASA's `.bsp` files go in a folder `raw-data/` beside
the repository, the `.aeph` set in `astroeph-data/` beside it, the rest in `data/`.
