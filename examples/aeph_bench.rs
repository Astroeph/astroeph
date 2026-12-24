//! Timing of `.aeph` queries: cold (page must be decoded) and warm.
//!
//! Usage: `cargo run --release --example aeph_bench -- file.aeph`

use std::time::Instant;

use astroeph::{Body, Engine, Time};

fn main() -> Result<(), Box<dyn std::error::Error>> {
    let path = std::env::args().nth(1).ok_or("give an .aeph path")?;
    let bodies = [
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
    let mut seed = 12345u64;
    let mut rnd = || {
        seed ^= seed << 13;
        seed ^= seed >> 7;
        seed ^= seed << 17;
        (seed >> 11) as f64 / (1u64 << 53) as f64
    };
    // Cold: a fresh engine for each random date (every page decoded anew).
    let n = 50;
    let t0 = Instant::now();
    for _ in 0..n {
        let eph = Engine::load_file(&path)?;
        let t = Time::from_tdb_seconds((rnd() * 500.0 - 150.0) * 365.25 * 86_400.0)?;
        for &b in &bodies {
            eph.state(b, Body::Earth, t)?;
        }
    }
    let cold = t0.elapsed().as_secs_f64() / n as f64;
    // Warm: same engine, dates within one year.
    let eph = Engine::load_file(&path)?;
    let base = 26.0 * 365.25 * 86_400.0;
    let m = 100_000;
    let t0 = Instant::now();
    let mut acc = 0.0;
    for i in 0..m {
        let t = Time::from_tdb_seconds(base + (i % 365) as f64 * 86_400.0)?;
        acc += eph.state(Body::Moon, Body::Earth, t)?.position[0];
    }
    let warm = t0.elapsed().as_secs_f64() / m as f64;
    println!(
        "cold chart (10 bodies, random date, fresh engine): {:.2} ms",
        cold * 1e3
    );
    println!("warm Moon query: {:.2} µs  ({acc:.0})", warm * 1e6);
    Ok(())
}
