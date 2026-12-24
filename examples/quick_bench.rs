//! Rough timing of queries, for any data file (`.bsp` or `.aeph`).
//!
//! Usage: `cargo run --release --example quick_bench -- path/to/file`
//!
//! Prints per-query times for: geometric Moon, apparent Mars, topocentric
//! apparent Moon, a frame rotation of date (precession + nutation), and a
//! full chart (10 bodies, apparent, true ecliptic of date, one rotation).

use std::time::Instant;

use astroeph::{Body, Correction, Engine, Frame, FrameRotation, Place, Time};

const CHART: [Body; 10] = [
    Body::Sun,
    Body::Moon,
    Body::Mercury,
    Body::Venus,
    Body::Mars,
    Body::Jupiter,
    Body::Saturn,
    Body::Uranus,
    Body::Neptune,
    Body::Pluto,
];

fn time_it<F: FnMut(usize) -> f64>(n: usize, mut f: F) -> (f64, f64) {
    let t0 = Instant::now();
    let mut acc = 0.0;
    for i in 0..n {
        acc += f(i);
    }
    (t0.elapsed().as_secs_f64() / n as f64 * 1e6, acc)
}

fn main() -> Result<(), Box<dyn std::error::Error>> {
    let path = std::env::args().nth(1).ok_or("give a data file path")?;
    let n = 50_000;
    // Hourly times through 2026 (inside every data file).
    let times: Vec<Time> = (0..n)
        .map(|i| Time::from_tdb_seconds(8.2e8 + i as f64 * 600.0))
        .collect::<Result<_, _>>()?;
    let site = Place::new(27.7172, 85.324, 1400.0)?;
    for (label, eph) in [
        ("file", Engine::load_file(&path)?),
        ("in memory", Engine::load_bytes(std::fs::read(&path)?)?),
    ] {
        let (geo, a) = time_it(n, |i| {
            eph.state(Body::Moon, Body::Earth, times[i])
                .unwrap()
                .position[0]
        });
        let (app, b) = time_it(n, |i| {
            eph.observe(Body::Mars, Body::Earth, times[i], Correction::Apparent)
                .unwrap()
                .position[0]
        });
        let (topo, c) = time_it(n / 10, |i| {
            eph.observe_at(Body::Moon, &site, times[i], Correction::Apparent)
                .unwrap()
                .position[0]
        });
        let (rot, d) = time_it(n / 10, |i| {
            FrameRotation::new(Frame::TrueEclipticOfDate, times[i]).matrix[0][0]
        });
        let chart_at = |i: usize| -> f64 {
            let t = times[i * 50];
            let r = FrameRotation::new(Frame::TrueEclipticOfDate, t);
            CHART
                .iter()
                .map(|&b| {
                    r.apply(
                        &eph.observe(b, Body::Earth, t, Correction::Apparent)
                            .unwrap(),
                    )
                    .spherical()
                    .longitude_deg
                })
                .sum()
        };
        // Once untimed first, so `.aeph` pages are already decoded.
        time_it(n / 50, chart_at);
        let (chart, e) = time_it(n / 50, chart_at);
        println!(
            "{label:>10}: Moon geometric {geo:.2} µs | Mars apparent {app:.2} µs | topocentric Moon {topo:.2} µs"
        );
        println!(
            "{:>10}  frame rotation of date {rot:.1} µs | 10-body apparent chart {chart:.1} µs  ({:.0})",
            "",
            a + b + c + d + e
        );
    }
    Ok(())
}
