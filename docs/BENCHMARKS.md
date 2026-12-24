# Benchmarks

Queries and features: Intel Core i5-14600K (one core used), Linux,
rustc 1.100.1, `--release`, measured 2026-12-16 with `examples/quick_bench.rs` and `examples/feature_bench.rs`. Times
are per call, averaged over many calls.

## Queries

| Query | SPK `de440s.bsp`, in memory | SPK, read from file | `.aeph` (`data/de440_1850-2149ce.aeph`) |
|---|---|---|---|
| Moon, geometric | 0.24 µs | 0.66 µs | 0.30 µs |
| Mars, apparent (light-time, deflection, aberration) | 1.73 µs | 4.65 µs | 1.6 µs |
| Moon, topocentric apparent | 2.0 µs | 5.4 µs | 1.9 µs |
| Frame rotation of date (IAU 2006 precession + IAU 2000A nutation, with rates) | 0.1 µs | 0.1 µs | 0.1 µs |
| 10-body apparent chart, true ecliptic of date (2026-12-19, with the true centres of Jupiter, Saturn and Pluto) | 9.8 µs | 16.4 µs | 9.4 µs |

These hold at any date: nutation is remembered as polynomials made from the
1320-term series on first use, 8 days at a time.

`.aeph` numbers are with the needed pages already decoded; decoded pages stay
in memory (up to 64 MB for all open files), and each thread also keeps its
last 32 pages so a chart takes no lock. See "Cold start" for the first use of a page.

## Everyday functions (`.aeph` 1850–2149 built-in data, 2026-12-16)

| Call | Time |
|---|---|
| `positions`, ten bodies: longitude, latitude, distance, RA, declination and all speeds | 9.2 µs |
| `position`, the Moon | 2.3 µs |
| `next_rise_set`, the next sunrise | 4.7 µs |
| 100 years of solar eclipses (226; 2026-12-19) | 158 ms the first time, then 22 ms |
| 100 years of lunar eclipses (228; 2026-12-19) | 154 ms the first time, 17 ms after the solar ones or again |
| 100 years of Mercury stations (630), the first time | 241 ms |

The chart rows above are `observe` and a rotation: place and distance, with
no right ascension.

## Features (`.aeph` 1850–2149 built-in data, Kathmandu)

| Feature | Time per call |
|---|---|
| Placidus houses (includes nutation and sidereal time) | 2.5 µs |
| Lahiri ayanamsha (true, includes nutation) | 0.14 µs |
| Sidereal Sun + Moon | 1.9 µs |
| Star lookup by name (1,935 stars; 2026-12-19) | 0.17 µs |
| Hypothetical body (Hades), geocentric | 0.67 µs |
| Odeh crescent quantities at an instant | 2.1 µs |
| Crescent visibility for one evening (sunset, moonset, Yallop + Odeh) | 86 µs |
| One year of Moon phases | 0.52 ms |
| One year of solar eclipse search (2026-12-19) | 0.21 ms |
| One year of lunar eclipse search (2026-12-19) | 0.18 ms |
| Both limits of an eclipse path at a moment (2026-12-19) | 6.4 µs |
| Ten years of transits of Mercury (2026-12-19) | 1.1 ms |
| Constellation of the Moon (2026-12-19) | 0.71 µs |
| Cold start: open built-in data + first Sun and Moon | 6.6 ms |

## Cold start (`.aeph`)

| Case | Time |
|---|---|
| Open the 1850–2149 file | 0.26 ms |
| …and compute a first 10-body chart | 7.7 ms |
| Open the 1600–2599 file and compute a 10-body chart at a random date | 9.6 ms |
| 5,000 charts at random dates in 1850–2149, the first time | 0.20 ms each |
| …and again | 11 µs each |

The cold time is unpacking the pages a date needs, the first time it is asked
for.

## Reproduce

```sh
cargo run --release --example quick_bench -- path/to/de440.bsp
cargo run --release --example quick_bench -- path/to/file.aeph
cargo run --release --example aeph_bench  -- path/to/file.aeph
cargo run --release --example feature_bench --features embedded -- path/to/file
```
