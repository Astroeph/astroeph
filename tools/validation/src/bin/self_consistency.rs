//! physical self-consistency of every event search across
//! 30,000 years (DE441 .aeph set), plus calendar round trips and
//! thread-safety.
use astroeph::eclipses::ShadowEnlargement;
use astroeph::time::{date_to_jd, jd_to_date};
use astroeph::{
    Ayanamsha, Body, Calendar, Engine, EventKind, MoonPhase, Place, RiseSetOptions, Season, Time,
    TimeScale, Zodiac,
};
use std::sync::{Arc, Mutex};

fn w180(x: f64) -> f64 {
    (x + 540.0).rem_euclid(360.0) - 180.0
}
#[derive(Default)]
struct Worst {
    v: Vec<(&'static str, f64, f64, u64)>,
}
impl Worst {
    fn put(&mut self, name: &'static str, val: f64, jd: f64) {
        if let Some(e) = self.v.iter_mut().find(|e| e.0 == name) {
            e.3 += 1;
            if val > e.1 {
                e.1 = val;
                e.2 = jd;
            }
        } else {
            self.v.push((name, val, jd, 1));
        }
    }
    fn merge(&mut self, o: Worst) {
        for (n, v, j, c) in o.v {
            if let Some(e) = self.v.iter_mut().find(|e| e.0 == n) {
                e.3 += c;
                if v > e.1 {
                    e.1 = v;
                    e.2 = j;
                }
            } else {
                self.v.push((n, v, j, c));
            }
        }
    }
}

fn main() {
    let aeph = astroeph_validation::aeph_files();
    let eng = Arc::new(Engine::load_files(&aeph).unwrap());
    let (jd0, jd1) = (-3_100_015.5 + 400.0, 7_999_928.0 - 800.0);
    let step = 365.25 * 10.0;
    let threads = 20usize;
    let worst = Mutex::new(Worst::default());
    let problems = Mutex::new(Vec::<String>::new());
    let t0 = std::time::Instant::now();
    std::thread::scope(|sc| {
        for th in 0..threads {
            let (eng, worst, problems) = (eng.clone(), &worst, &problems);
            sc.spawn(move || {
                let e = &*eng;
                let mut w = Worst::default();
                let mut bad = Vec::new();
                let mut k = th;
                loop {
                    let jd = jd0 + k as f64 * step + 0.37 * th as f64;
                    if jd > jd1 {
                        break;
                    }
                    k += threads;
                    let s = Time::from_jd(TimeScale::TT, jd, 0.0).unwrap();
                    let e1 = Time::from_jd(TimeScale::TT, jd + 365.25, 0.0).unwrap();
                    let lon_of = |b: Body, t: Time, z: Zodiac| e.longitudes(&[b], t, z).unwrap()[0];
                    // Moon phases.
                    let ph = e.moon_phases(s, e1).unwrap();
                    let news = ph.iter().filter(|p| p.phase == MoonPhase::New).count();
                    if !(12..=13).contains(&news) {
                        bad.push(format!("jd {jd}: {news} new moons in a year"));
                    }
                    for p in &ph {
                        let el = lon_of(Body::Moon, p.at.time, Zodiac::Tropical)
                            - lon_of(Body::Sun, p.at.time, Zodiac::Tropical);
                        let want = match p.phase {
                            MoonPhase::New => 0.0,
                            MoonPhase::FirstQuarter => 90.0,
                            MoonPhase::Full => 180.0,
                            MoonPhase::LastQuarter => 270.0,
                        };
                        w.put("phase: elongation residual (°)", w180(el - want).abs(), jd);
                    }
                    for pair in ph.windows(2) {
                        let want = match pair[0].phase {
                            MoonPhase::New => MoonPhase::FirstQuarter,
                            MoonPhase::FirstQuarter => MoonPhase::Full,
                            MoonPhase::Full => MoonPhase::LastQuarter,
                            MoonPhase::LastQuarter => MoonPhase::New,
                        };
                        if pair[1].phase != want {
                            bad.push(format!("jd {jd}: phases out of order"));
                        }
                    }
                    let nm: Vec<f64> = ph
                        .iter()
                        .filter(|p| p.phase == MoonPhase::New)
                        .map(|p| p.at.time.tdb_seconds() / 86400.0)
                        .collect();
                    for d in nm.windows(2) {
                        let g = d[1] - d[0];
                        if !(29.1..29.95).contains(&g) {
                            bad.push(format!("jd {jd}: lunation of {g:.3} d"));
                        }
                        w.put("lunation length (d), max", g, jd);
                    }
                    // Seasons.
                    let se = e.seasons(s, e1).unwrap();
                    if !(4..=5).contains(&se.len()) {
                        bad.push(format!("jd {jd}: {} seasons", se.len()));
                    }
                    for x in &se {
                        let want = match x.season {
                            Season::MarchEquinox => 0.0,
                            Season::JuneSolstice => 90.0,
                            Season::SeptemberEquinox => 180.0,
                            Season::DecemberSolstice => 270.0,
                        };
                        w.put(
                            "season: Sun longitude residual (°)",
                            w180(lon_of(Body::Sun, x.at.time, Zodiac::Tropical) - want).abs(),
                            jd,
                        );
                    }
                    // Eclipses near syzygies, and yearly counts.
                    let sol = e.solar_eclipses(s, e1).unwrap();
                    let lun = e.lunar_eclipses(s, e1, ShadowEnlargement::Danjon).unwrap();
                    if !(2..=5).contains(&sol.len())
                        || !(2..=5).contains(&lun.len())
                        || !(4..=7).contains(&(sol.len() + lun.len()))
                    {
                        bad.push(format!(
                            "jd {jd}: {} solar, {} lunar eclipses in a year",
                            sol.len(),
                            lun.len()
                        ));
                    }
                    let near = |t: f64, kind: MoonPhase| {
                        ph.iter()
                            .filter(|p| p.phase == kind)
                            .map(|p| (p.at.time.tdb_seconds() - t).abs() / 86400.0)
                            .fold(f64::INFINITY, f64::min)
                    };
                    for x in &sol {
                        let d = near(x.greatest.time.tdb_seconds(), MoonPhase::New);
                        if d < 1.0 {
                            w.put("solar eclipse to new moon (d)", d, jd);
                        } else if d > 1.0 && d < 20.0 {
                            bad.push(format!("jd {jd}: solar eclipse {d:.2} d from new moon"));
                        }
                    }
                    for x in &lun {
                        let d = near(x.greatest.time.tdb_seconds(), MoonPhase::Full);
                        if d < 1.0 {
                            w.put("lunar eclipse to full moon (d)", d, jd);
                        } else if d > 1.0 && d < 20.0 {
                            bad.push(format!("jd {jd}: lunar eclipse {d:.2} d from full moon"));
                        }
                    }
                    // Sign ingresses: longitude on the boundary.
                    let z = Zodiac::Sidereal(Ayanamsha::Lahiri);
                    for b in [Body::Sun, Body::Moon, Body::Mars, Body::Jupiter] {
                        let end = if b == Body::Moon {
                            Time::from_jd(TimeScale::TT, jd + 30.0, 0.0).unwrap()
                        } else {
                            e1
                        };
                        for x in e.ingresses(b, 30.0, s, end, z).unwrap() {
                            w.put(
                                "ingress: longitude residual (°)",
                                w180(lon_of(b, x.at.time, z) - 30.0 * x.index as f64).abs(),
                                jd,
                            );
                        }
                    }
                    // Rise/set: altitude at the event equals the target.
                    let lat = -60.0 + 120.0 * ((k * 7919) % 1000) as f64 / 1000.0;
                    let obs = Place::new(lat, ((k * 104729) % 360) as f64 - 180.0, 0.0).unwrap();
                    let m1 = Time::from_jd(TimeScale::TT, jd + 10.0, 0.0).unwrap();
                    for (b, r) in [(Body::Sun, 695_700.0), (Body::Moon, 1_737.4)] {
                        for x in e
                            .rise_set(b, &obs, s, m1, &RiseSetOptions::default())
                            .unwrap()
                        {
                            if matches!(x.kind, EventKind::Rise | EventKind::Set) {
                                let sd = (r / x.horizontal.distance_km).asin().to_degrees();
                                w.put(
                                    "rise/set: altitude residual (°)",
                                    (x.horizontal.altitude_deg - (-34.0 / 60.0 - sd)).abs(),
                                    jd,
                                );
                            } else {
                                let h = x.horizontal.hour_angle_deg;
                                let want = if x.kind == EventKind::UpperTransit {
                                    0.0
                                } else {
                                    180.0
                                };
                                w.put("transit: hour-angle residual (°)", w180(h - want).abs(), jd);
                            }
                        }
                    }
                }
                // Calendar round trips, every day of the range.
                let span = (jd1 - jd0) / threads as f64;
                let (a, z) = (
                    (jd0 + th as f64 * span).floor(),
                    (jd0 + (th + 1) as f64 * span).floor(),
                );
                let mut d = a + 0.5;
                while d < z {
                    for cal in [Calendar::Standard, Calendar::Gregorian, Calendar::Julian] {
                        let g = jd_to_date(d, 0.0, cal).unwrap();
                        let (y, m, dd, frac) = (g.year, g.month, g.day, g.day_fraction);
                        let back = date_to_jd(y, m, dd, cal).unwrap() + frac;
                        if (back - d).abs() > 1e-9 {
                            bad.push(format!("calendar {cal:?} jd {d}: {y}-{m}-{dd} -> {back}"));
                        }
                    }
                    d += 1.0;
                }
                w.put("calendar round trips (days × 3)", 0.0, z);
                worst.lock().unwrap().merge(w);
                problems.lock().unwrap().extend(bad);
            });
        }
    });
    // Thread safety: one shared engine, 20 threads, same results as one thread.
    let times: Vec<f64> = (0..200_000).map(|i| -3.0e11 + i as f64 * 3.7e6).collect();
    let seq: Vec<u64> = times.iter().map(|&x| e_hash(&eng, x)).collect();
    let par = Mutex::new(vec![0u64; times.len()]);
    std::thread::scope(|sc| {
        for th in 0..20 {
            let (eng, times, par) = (eng.clone(), &times, &par);
            sc.spawn(move || {
                let mut out = vec![];
                let mut i = (th * 7919) % times.len();
                for _ in 0..times.len() / 20 {
                    out.push((i, e_hash(&eng, times[i])));
                    i = (i + 20 * 7 + 1) % times.len();
                }
                let mut p = par.lock().unwrap();
                for (i, h) in out {
                    p[i] = h;
                }
            });
        }
    });
    let par = par.into_inner().unwrap();
    let mism = seq
        .iter()
        .zip(&par)
        .filter(|(a, b)| **b != 0 && a != b)
        .count();
    let covered = par.iter().filter(|b| **b != 0).count();
    println!("time {:.0} s", t0.elapsed().as_secs_f64());
    for (n, v, j, c) in worst.into_inner().unwrap().v {
        println!("{n:<40} worst {v:.3e} (at jd {j:.0}, {c} checks)");
    }
    println!(
        "thread safety: {covered} shared-engine results compared, {mism} differ from single-thread"
    );
    let p = problems.into_inner().unwrap();
    println!("problems: {}", p.len());
    for x in p.iter().take(30) {
        println!("  {x}");
    }
}

fn e_hash(e: &Engine, et: f64) -> u64 {
    let t = Time::from_tdb_seconds(et).unwrap();
    let mut h = 0xcbf29ce484222325u64;
    for b in [Body::Sun, Body::Moon, Body::Mars, Body::Neptune] {
        if let Ok(s) = e.observe(b, Body::Earth, t, astroeph::Correction::Apparent) {
            for x in s.position {
                h ^= x.to_bits();
                h = h.wrapping_mul(0x100000001b3);
            }
        }
    }
    h | 1
}
