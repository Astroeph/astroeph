//! every day of DE441's 30,000 years at a random time, our 32
//! .aeph files against NASA's original DE441 .bsp files.
use astroeph::{Body, Correction, Engine, Time, TimeScale};
use std::sync::Mutex;

const BODIES: [Body; 10] = [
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
const MAS: f64 = 180.0 / std::f64::consts::PI * 3600.0 * 1000.0;

fn angle(a: [f64; 3], b: [f64; 3]) -> f64 {
    let c = [
        a[1] * b[2] - a[2] * b[1],
        a[2] * b[0] - a[0] * b[2],
        a[0] * b[1] - a[1] * b[0],
    ];
    let cn = (c[0] * c[0] + c[1] * c[1] + c[2] * c[2]).sqrt();
    let d = a[0] * b[0] + a[1] * b[1] + a[2] * b[2];
    cn.atan2(d) * MAS
}
fn norm(a: [f64; 3]) -> f64 {
    (a[0] * a[0] + a[1] * a[1] + a[2] * a[2]).sqrt()
}

#[derive(Default, Clone)]
struct Stats {
    days: u64,
    outside: u64,
    apparent_days: u64,
    geo: [(f64, f64); 10], // worst mas, at jd
    app: [(f64, f64); 10],
    moon_km: (f64, f64),
    earth_km: (f64, f64),
    mismatch: Vec<String>,
}
impl Stats {
    fn merge(&mut self, o: &Stats) {
        self.days += o.days;
        self.outside += o.outside;
        self.apparent_days += o.apparent_days;
        for k in 0..10 {
            if o.geo[k].0 > self.geo[k].0 {
                self.geo[k] = o.geo[k];
            }
            if o.app[k].0 > self.app[k].0 {
                self.app[k] = o.app[k];
            }
        }
        if o.moon_km.0 > self.moon_km.0 {
            self.moon_km = o.moon_km;
        }
        if o.earth_km.0 > self.earth_km.0 {
            self.earth_km = o.earth_km;
        }
        self.mismatch.extend(o.mismatch.iter().cloned());
    }
}

fn main() {
    let aeph = astroeph_validation::aeph_files();
    assert_eq!(aeph.len(), 32);
    let bsp = astroeph_validation::NASA_FILES;
    let (jd0, jd1) = (-3_100_020i64, 8_000_020i64);
    let threads = 20i64;
    let total = Mutex::new(Stats::default());
    let t0 = std::time::Instant::now();
    std::thread::scope(|s| {
        for th in 0..threads {
            let (aeph, total) = (&aeph, &total);
            s.spawn(move || {
                let n = Engine::load_files(aeph).unwrap();
                let b = Engine::load_files(bsp).unwrap();
                let mut st = Stats::default();
                let span = (jd1 - jd0) / threads + 1;
                let (a, z) = (jd0 + th * span, (jd0 + (th + 1) * span).min(jd1));
                let mut rng: u64 = 0x9E37_79B9_7F4A_7C15 ^ (th as u64 + 1);
                for day in a..z {
                    rng ^= rng << 13;
                    rng ^= rng >> 7;
                    rng ^= rng << 17;
                    let frac = (rng >> 11) as f64 / (1u64 << 53) as f64;
                    let jd = day as f64 + 0.5 + frac;
                    let t = Time::from_jd(TimeScale::TDB, jd, 0.0).unwrap();
                    let en = n.state(Body::Earth, Body::SolarSystemBarycenter, t);
                    let eb = b.state(Body::Earth, Body::SolarSystemBarycenter, t);
                    let (en, eb) = match (en, eb) {
                        (Ok(x), Ok(y)) => (x, y),
                        (Err(_), Err(_)) => {
                            st.outside += 1;
                            continue;
                        }
                        (x, y) => {
                            st.mismatch.push(format!(
                                "jd {jd:.5}: aeph {:?} bsp {:?}",
                                x.err(),
                                y.err()
                            ));
                            continue;
                        }
                    };
                    st.days += 1;
                    let de = norm([
                        en.position[0] - eb.position[0],
                        en.position[1] - eb.position[1],
                        en.position[2] - eb.position[2],
                    ]);
                    if de > st.earth_km.0 {
                        st.earth_km = (de, jd);
                    }
                    let apparent = day % 30 == 0;
                    if apparent {
                        st.apparent_days += 1;
                    }
                    for (k, &body) in BODIES.iter().enumerate() {
                        match (n.state(body, Body::Earth, t), b.state(body, Body::Earth, t)) {
                            (Ok(x), Ok(y)) => {
                                let g = angle(x.position, y.position);
                                if g > st.geo[k].0 {
                                    st.geo[k] = (g, jd);
                                }
                                if body == Body::Moon {
                                    let dm = (norm(x.position) - norm(y.position)).abs();
                                    if dm > st.moon_km.0 {
                                        st.moon_km = (dm, jd);
                                    }
                                }
                            }
                            (x, y) => st.mismatch.push(format!(
                                "{body:?} jd {jd:.5}: aeph {:?} bsp {:?}",
                                x.err(),
                                y.err()
                            )),
                        }
                        if apparent {
                            match (
                                n.observe(body, Body::Earth, t, Correction::Apparent),
                                b.observe(body, Body::Earth, t, Correction::Apparent),
                            ) {
                                (Ok(x), Ok(y)) => {
                                    let g = angle(x.position, y.position);
                                    if g > st.app[k].0 {
                                        st.app[k] = (g, jd);
                                    }
                                }
                                (x, y) => st.mismatch.push(format!(
                                    "apparent {body:?} jd {jd:.5}: aeph {:?} bsp {:?}",
                                    x.err(),
                                    y.err()
                                )),
                            }
                        }
                    }
                }
                total.lock().unwrap().merge(&st);
            });
        }
    });
    let st = total.into_inner().unwrap();
    let year = |jd: f64| {
        let y = (jd - 2451545.0) / 365.25 + 2000.0;
        if y < 1.0 {
            format!("{:.0} BCE", 1.0 - y)
        } else {
            format!("{y:.0} CE")
        }
    };
    println!(
        "days compared: {} (apparent on {}), outside both files: {}, time {:.0} s",
        st.days,
        st.apparent_days,
        st.outside,
        t0.elapsed().as_secs_f64()
    );
    println!(
        "{:<8} {:>12} {:>12}   {:>12} {:>12}",
        "body", "geom mas", "when", "apparent mas", "when"
    );
    for (k, b) in BODIES.iter().enumerate() {
        println!(
            "{:<8} {:>12.4} {:>12}   {:>12.4} {:>12}",
            format!("{b:?}"),
            st.geo[k].0,
            year(st.geo[k].1),
            st.app[k].0,
            year(st.app[k].1)
        );
    }
    println!(
        "Moon distance worst {:.2} m ({}); Earth barycentric worst {:.1} m ({})",
        st.moon_km.0 * 1000.0,
        year(st.moon_km.1),
        st.earth_km.0 * 1000.0,
        year(st.earth_km.1)
    );
    println!(
        "mismatches (one file answers, the other not): {}",
        st.mismatch.len()
    );
    for m in st.mismatch.iter().take(300) {
        println!("  {m}");
    }
}
