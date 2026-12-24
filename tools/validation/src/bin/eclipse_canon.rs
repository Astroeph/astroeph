//! our eclipses vs NASA's Five Millennium Canons (Espenak & Meeus).
use astroeph::eclipses::{LunarEclipseKind, ShadowEnlargement, SolarEclipseKind};
use astroeph::time::date_to_jd;
use astroeph::{Calendar, Engine, Time, TimeScale};
use std::sync::Mutex;

struct C {
    jd: f64,
    kind: char,
    gamma: f64,
    mag: f64,
    line: String,
}
fn month(m: &str) -> u32 {
    [
        "Jan", "Feb", "Mar", "Apr", "May", "Jun", "Jul", "Aug", "Sep", "Oct", "Nov", "Dec",
    ]
    .iter()
    .position(|x| *x == m)
    .unwrap() as u32
        + 1
}
fn parse(path: &str, lunar: bool) -> Vec<C> {
    String::from_utf8_lossy(&std::fs::read(path).unwrap())
        .lines()
        .filter_map(|l| {
            let f: Vec<&str> = l.split_whitespace().collect();
            if f.len() < 12 || f[0].parse::<u32>().is_err() {
                return None;
            }
            let o = if lunar { 1 } else { 2 }; // solar has a plate column
            let y: i32 = f[o].parse().ok()?;
            let (mo, d) = (month(f[o + 1]), f[o + 2].parse::<u32>().ok()?);
            let hms: Vec<f64> = f[o + 3].split(':').map(|x| x.parse().unwrap()).collect();
            let jd = date_to_jd(y, mo, d, Calendar::Standard).ok()?
                + (hms[0] * 3600.0 + hms[1] * 60.0 + hms[2]) / 86400.0;
            let kind = f[o + 7].chars().next()?;
            let gamma: f64 = f[o + 9].parse().ok()?;
            let mag: f64 = if lunar {
                f[o + 11].parse().ok()?
            } else {
                f[o + 10].parse().ok()?
            };
            Some(C {
                jd,
                kind,
                gamma,
                mag,
                line: l.to_string(),
            })
        })
        .collect()
}

fn main() {
    let d = "data/canon/";
    let sol_c = parse(&format!("{d}5MKSEcatalog.txt"), false);
    let lun_c = parse(&format!("{d}5MKLEcatalog.txt"), true);
    println!("canon: {} solar, {} lunar", sol_c.len(), lun_c.len());
    let aeph = astroeph_validation::aeph_files();
    let eng = Engine::load_files(&aeph).unwrap();
    let (a, z) = (
        sol_c[0].jd.min(lun_c[0].jd) - 30.0,
        sol_c.last().unwrap().jd.max(lun_c.last().unwrap().jd) + 30.0,
    );
    let ours_s = Mutex::new(Vec::new());
    let ours_l = Mutex::new(Vec::new());
    std::thread::scope(|s| {
        for th in 0..20 {
            let (eng, ours_s, ours_l) = (&eng, &ours_s, &ours_l);
            s.spawn(move || {
                let span = (z - a) / 20.0;
                let (x0, x1) = (a + th as f64 * span, a + (th + 1) as f64 * span);
                let t0 = Time::from_jd(TimeScale::TT, x0, 0.0).unwrap();
                let t1 = Time::from_jd(TimeScale::TT, x1, 0.0).unwrap();
                let so: Vec<_> = eng
                    .solar_eclipses(t0, t1)
                    .unwrap()
                    .into_iter()
                    .map(|e| {
                        let (j1, j2) = e.greatest.time.tt_jd();
                        (
                            j1 + j2,
                            match e.kind {
                                SolarEclipseKind::Partial => 'P',
                                SolarEclipseKind::Total => 'T',
                                SolarEclipseKind::Annular => 'A',
                                SolarEclipseKind::Hybrid => 'H',
                            },
                            e.gamma,
                            e.magnitude,
                        )
                    })
                    .collect();
                let lu: Vec<_> = eng
                    .lunar_eclipses(t0, t1, ShadowEnlargement::Danjon)
                    .unwrap()
                    .into_iter()
                    .map(|e| {
                        let (j1, j2) = e.greatest.time.tt_jd();
                        (
                            j1 + j2,
                            match e.kind {
                                LunarEclipseKind::Penumbral => 'N',
                                LunarEclipseKind::Partial => 'P',
                                LunarEclipseKind::Total => 'T',
                            },
                            0.0,
                            e.umbral_magnitude,
                        )
                    })
                    .collect();
                ours_s.lock().unwrap().extend(so);
                ours_l.lock().unwrap().extend(lu);
            });
        }
    });
    for (name, canon, mut ours) in [
        ("solar", sol_c, ours_s.into_inner().unwrap()),
        ("lunar", lun_c, ours_l.into_inner().unwrap()),
    ] {
        ours.sort_by(|x, y| x.0.total_cmp(&y.0));
        ours.dedup_by(|x, y| (x.0 - y.0).abs() < 0.5);
        let (lo, hi) = (canon[0].jd - 1.0, canon.last().unwrap().jd + 1.0);
        let ours: Vec<_> = ours.into_iter().filter(|o| o.0 > lo && o.0 < hi).collect();
        let mut used = vec![false; ours.len()];
        let (mut missing, mut kind_diff) = (Vec::new(), Vec::new());
        let (mut dts, mut dg, mut dm) = (Vec::new(), 0.0f64, 0.0f64);
        let mut by_era = [(0.0f64, 0usize); 5];
        for c in &canon {
            let k = ours.partition_point(|o| o.0 < c.jd - 0.5);
            match (k..ours.len())
                .take_while(|&i| ours[i].0 < c.jd + 0.5)
                .next()
            {
                Some(i) => {
                    used[i] = true;
                    let o = ours[i];
                    let dt = (o.0 - c.jd) * 86400.0;
                    dts.push(dt.abs());
                    let era = (((c.jd - 990_557.5) / 365.25 / 1000.0)
                        .floor()
                        .clamp(0.0, 4.0)) as usize;
                    by_era[era].0 = by_era[era].0.max(dt.abs());
                    by_era[era].1 += 1;
                    if name == "solar" {
                        dg = dg.max((o.2 - c.gamma).abs());
                    }
                    dm = dm.max((o.3 - c.mag).abs());
                    if o.1 != c.kind {
                        kind_diff.push(format!(
                            "{}  ours {} (mag {:.4})",
                            c.line.trim_end(),
                            o.1,
                            o.3
                        ));
                    }
                }
                None => missing.push(c.line.clone()),
            }
        }
        let extra: Vec<_> = ours
            .iter()
            .zip(&used)
            .filter(|(_, u)| !**u)
            .map(|(o, _)| *o)
            .collect();
        dts.sort_by(f64::total_cmp);
        let pct = |p: f64| dts[((dts.len() - 1) as f64 * p) as usize];
        println!(
            "\n{name}: canon {}, ours {}, matched {}, missing {}, extra {}",
            canon.len(),
            ours.len(),
            dts.len(),
            missing.len(),
            extra.len()
        );
        println!(
            "  greatest eclipse time (TD) diff: median {:.1} s, 99% {:.1} s, max {:.1} s",
            pct(0.5),
            pct(0.99),
            pct(1.0)
        );
        for (i, (m, n)) in by_era.iter().enumerate() {
            println!(
                "    {}–{}: max {m:.1} s ({n} eclipses)",
                -2000 + 1000 * i as i32,
                -1000 + 1000 * i as i32
            );
        }
        if name == "solar" {
            println!("  gamma max diff {dg:.4}");
        }
        println!("  magnitude max diff {dm:.4}");
        println!("  type differences: {}", kind_diff.len());
        for x in kind_diff.iter().take(40) {
            println!("    {x}");
        }
        for x in missing.iter().take(10) {
            println!("  missing: {x}");
        }
        for x in extra.iter().take(10) {
            println!("  extra: jd {:.4} {} mag {:.4}", x.0, x.1, x.3);
        }
    }
}
