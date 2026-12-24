//! every feature across DE441's 30,000 years, .aeph set vs NASA DE441.
use astroeph::eclipses::ShadowEnlargement;
use astroeph::heliacal::HeliacalTarget;
use astroeph::hypothetical::Hypothetical;
use astroeph::occultations::OccultationTarget;
use astroeph::orbits::NodeMethod;
use astroeph::stars;
use astroeph::visibility::CrescentSession;
use astroeph::vislimit::{SkyConditions, VisualTarget};
use astroeph::{
    Ayanamsha, Body, Engine, EventKind, Frame, HouseSystem, LunarPoint, Place, RiseSetOptions,
    Time, TimeScale, Twilight, Zodiac,
};
use std::collections::BTreeMap;
use std::panic::{AssertUnwindSafe, catch_unwind};
use std::sync::Mutex;

type R = astroeph::Error;
#[derive(Clone, Copy)]
enum U {
    Deg,
    Sec,
    Num,
}
#[derive(Default, Clone)]
struct Acc {
    calls: u64,
    both_err: u64,
    one_err: u64,
    panics: u64,
    nonfinite: u64,
    count_diff: u64,
    discrete_diff: u64,
    max: f64,
    max_at: f64,
    examples: Vec<String>,
}
#[derive(Default)]
struct Rec(BTreeMap<&'static str, (U, Acc)>);
impl Rec {
    fn note(&mut self, name: &'static str, u: U) -> &mut Acc {
        &mut self.0.entry(name).or_insert((u, Acc::default())).1
    }
    fn run(
        &mut self,
        name: &'static str,
        u: U,
        jd: f64,
        n: &Engine,
        b: &Engine,
        f: &dyn Fn(&Engine) -> Result<(Vec<f64>, Vec<i64>), R>,
    ) {
        let ra = catch_unwind(AssertUnwindSafe(|| f(n)));
        let rb = catch_unwind(AssertUnwindSafe(|| f(b)));
        let a = self.note(name, u);
        a.calls += 1;
        let (ra, rb) = match (ra, rb) {
            (Ok(x), Ok(y)) => (x, y),
            _ => {
                a.panics += 1;
                if a.examples.len() < 5 {
                    a.examples.push(format!("PANIC jd {jd:.3}"));
                }
                return;
            }
        };
        match (ra, rb) {
            (Err(_), Err(_)) => a.both_err += 1,
            (Ok((fa, da)), Ok((fb, db))) => {
                if fa.iter().chain(&fb).any(|x| !x.is_finite()) {
                    a.nonfinite += 1;
                    if a.examples.len() < 5 {
                        a.examples.push(format!("non-finite jd {jd:.3}"));
                    }
                }
                if fa.len() != fb.len() || da.len() != db.len() {
                    a.count_diff += 1;
                    if a.examples.len() < 5 {
                        a.examples.push(format!(
                            "count {}/{} vs {}/{} jd {jd:.3}",
                            fa.len(),
                            da.len(),
                            fb.len(),
                            db.len()
                        ));
                    }
                    return;
                }
                if da != db {
                    a.discrete_diff += 1;
                    if a.examples.len() < 5 {
                        a.examples
                            .push(format!("discrete {da:?} vs {db:?} jd {jd:.3}"));
                    }
                }
                for (x, y) in fa.iter().zip(&fb) {
                    let d = match u {
                        U::Deg => ((x - y + 540.0).rem_euclid(360.0) - 180.0).abs(),
                        _ => (x - y).abs(),
                    };
                    if d > a.max {
                        a.max = d;
                        a.max_at = jd;
                    }
                }
            }
            (x, y) => {
                a.one_err += 1;
                if a.examples.len() < 5 {
                    a.examples.push(format!(
                        "one error jd {jd:.3}: aeph {:?} | nasa {:?}",
                        x.err(),
                        y.err()
                    ));
                }
            }
        }
    }
    fn merge(&mut self, o: Rec) {
        for (k, (u, x)) in o.0 {
            let a = self.note(k, u);
            a.calls += x.calls;
            a.both_err += x.both_err;
            a.one_err += x.one_err;
            a.panics += x.panics;
            a.nonfinite += x.nonfinite;
            a.count_diff += x.count_diff;
            a.discrete_diff += x.discrete_diff;
            if x.max > a.max {
                a.max = x.max;
                a.max_at = x.max_at;
            }
            for e in x.examples {
                if a.examples.len() < 5 {
                    a.examples.push(e);
                }
            }
        }
    }
}
fn secs(t: Time) -> f64 {
    t.tdb_seconds()
}

struct Rng(u64);
impl Rng {
    fn f(&mut self) -> f64 {
        self.0 ^= self.0 << 13;
        self.0 ^= self.0 >> 7;
        self.0 ^= self.0 << 17;
        (self.0 >> 11) as f64 / (1u64 << 53) as f64
    }
}

fn instant(r: &mut Rec, n: &Engine, b: &Engine, jd: f64, rng: &mut Rng) {
    let t = Time::from_jd(TimeScale::TT, jd, 0.0).unwrap();
    let lat = -89.0 + 178.0 * rng.f();
    let lon = -180.0 + 360.0 * rng.f();
    let obs = Place::new(lat, lon, 3000.0 * rng.f()).unwrap();
    let hs = HouseSystem::ALL[(rng.f() * 21.0) as usize % 21];
    let ay =
        Ayanamsha::ALL[(rng.f() * Ayanamsha::ALL.len() as f64) as usize % Ayanamsha::ALL.len()];
    // Pure maths (no ephemeris), still run on every date.
    r.run("houses (21 systems, any place)", U::Deg, jd, n, b, &|e| {
        let h = e.houses_at(&obs, t, hs, Zodiac::Tropical)?;
        let mut v = h.cusps_deg.to_vec();
        v.extend([h.angles.ascendant_deg, h.angles.mc_deg, h.angles.vertex_deg]);
        Ok((v, vec![]))
    });
    r.run("houses sidereal", U::Deg, jd, n, b, &|e| {
        let h = e.houses_at(&obs, t, hs, Zodiac::Sidereal(ay))?;
        Ok((h.cusps_deg.to_vec(), vec![]))
    });
    r.run("ayanamsha", U::Deg, jd, n, b, &|_| {
        let v = ay.value(t)?;
        Ok((vec![v.mean_deg, v.true_deg], vec![]))
    });
    // Ephemeris-based.
    for lp in [
        LunarPoint::MeanNode,
        LunarPoint::TrueNode,
        LunarPoint::MeanApogee,
        LunarPoint::OsculatingApogee,
    ] {
        r.run("lunar points (nodes, Lilith)", U::Deg, jd, n, b, &|e| {
            let p = e.lunar_point(lp, t, Frame::TrueEclipticOfDate)?;
            Ok((vec![p.longitude_deg, p.latitude_deg], vec![]))
        });
    }
    let hy = Hypothetical::ALL[(rng.f() * 9.0) as usize % 9];
    r.run(
        "hypothetical (Uranian, Transpluto)",
        U::Deg,
        jd,
        n,
        b,
        &|e| {
            let p = e.hypothetical_position(hy, t)?;
            let (l, la) = (p.longitude_deg, p.latitude_deg);
            Ok((vec![l, la], vec![]))
        },
    );
    let body = [
        Body::Moon,
        Body::Mercury,
        Body::Venus,
        Body::Mars,
        Body::Jupiter,
        Body::Saturn,
        Body::Uranus,
        Body::Neptune,
        Body::Pluto,
    ][(rng.f() * 9.0) as usize % 9];
    r.run("visibility (phase, magnitude)", U::Num, jd, n, b, &|e| {
        let v = e.appearance(body, t)?;
        Ok((
            vec![
                v.phase_angle_deg,
                v.elongation_deg,
                v.illuminated_fraction,
                v.magnitude.unwrap_or(0.0),
            ],
            vec![],
        ))
    });
    r.run("nodes & apsides", U::Deg, jd, n, b, &|e| {
        let x = e.nodes_and_apsides(body, t, NodeMethod::Osculating)?;
        let g = |p: [f64; 3]| p[1].atan2(p[0]).to_degrees();
        Ok((
            vec![g(x.ascending_node.geocentric), g(x.perihelion.geocentric)],
            vec![],
        ))
    });
    r.run("apparent longitudes (sidereal)", U::Deg, jd, n, b, &|e| {
        Ok((
            e.longitudes(&[Body::Sun, Body::Moon, body], t, Zodiac::Sidereal(ay))?,
            vec![],
        ))
    });
    r.run("horizontal (alt/az)", U::Deg, jd, n, b, &|e| {
        let h = e.altitude_azimuth(body, &obs, t)?;
        Ok((vec![h.altitude_deg, h.azimuth_deg], vec![]))
    });
    r.run("house position", U::Num, jd, n, b, &|e| {
        Ok((vec![e.house_position(body, &obs, t, hs)?], vec![]))
    });
    r.run("Gauquelin sector", U::Num, jd, n, b, &|e| {
        Ok((vec![e.gauquelin_sector(body, &obs, t)?], vec![]))
    });
    let star = stars::find(
        ["Spica", "Sirius", "Aldebaran", "Regulus", "Polaris"][(rng.f() * 5.0) as usize % 5],
    )
    .unwrap()
    .star;
    r.run("fixed star longitude", U::Deg, jd, n, b, &|e| {
        Ok((vec![e.star_longitude(&star, t, Zodiac::Tropical)?], vec![]))
    });
    r.run("Odeh crescent at instant", U::Num, jd, n, b, &|e| {
        let o = e.odeh_crescent(&obs, t)?;
        Ok((vec![o.arcv_deg, o.arcl_deg, o.v], vec![]))
    });
}

fn window(r: &mut Rec, n: &Engine, b: &Engine, jd: f64, rng: &mut Rng) {
    let s = Time::from_jd(TimeScale::TT, jd, 0.0).unwrap();
    let e1 = Time::from_jd(TimeScale::TT, jd + 365.25, 0.0).unwrap();
    let m1 = Time::from_jd(TimeScale::TT, jd + 30.0, 0.0).unwrap();
    let lat = -65.0 + 130.0 * rng.f();
    let obs = Place::new(lat, -180.0 + 360.0 * rng.f(), 500.0).unwrap();
    let ev = |v: Vec<f64>| v;
    r.run("moon phases (1 yr)", U::Sec, jd, n, b, &|e| {
        let x = e.moon_phases(s, e1)?;
        Ok((
            ev(x.iter().map(|p| secs(p.at.time)).collect()),
            x.iter().map(|p| p.phase as i64).collect(),
        ))
    });
    r.run("seasons (1 yr)", U::Sec, jd, n, b, &|e| {
        let x = e.seasons(s, e1)?;
        Ok((
            x.iter().map(|p| secs(p.at.time)).collect(),
            x.iter().map(|p| p.season as i64).collect(),
        ))
    });
    r.run("solar eclipses (1 yr)", U::Sec, jd, n, b, &|e| {
        let x = e.solar_eclipses(s, e1)?;
        Ok((
            x.iter()
                .flat_map(|q| [secs(q.greatest.time), q.magnitude * 1e3])
                .collect(),
            x.iter().map(|q| q.kind as i64).collect(),
        ))
    });
    r.run("lunar eclipses (1 yr)", U::Sec, jd, n, b, &|e| {
        let x = e.lunar_eclipses(s, e1, ShadowEnlargement::Danjon)?;
        Ok((
            x.iter()
                .flat_map(|q| [secs(q.greatest.time), q.umbral_magnitude * 1e3])
                .collect(),
            x.iter().map(|q| q.kind as i64).collect(),
        ))
    });
    r.run("local solar eclipses (1 yr)", U::Sec, jd, n, b, &|e| {
        let x = e.solar_eclipses_at(&obs, s, e1)?;
        Ok((
            x.iter().map(|q| secs(q.maximum.time)).collect(),
            x.iter().map(|q| q.kind as i64).collect(),
        ))
    });
    r.run("local lunar eclipses (1 yr)", U::Sec, jd, n, b, &|e| {
        let x = e.lunar_eclipses_at(&obs, s, e1, ShadowEnlargement::Danjon)?;
        Ok((
            x.iter().map(|q| secs(q.eclipse.greatest.time)).collect(),
            x.iter().map(|q| q.visible as i64).collect(),
        ))
    });
    r.run("occultations of planets (1 yr)", U::Sec, jd, n, b, &|e| {
        let mut v = vec![];
        for p in [Body::Venus, Body::Mars, Body::Jupiter, Body::Saturn] {
            v.extend(
                e.occultations(OccultationTarget::Body(p), s, e1)?
                    .iter()
                    .map(|q| secs(q.greatest.time)),
            );
        }
        Ok((v, vec![]))
    });
    let regulus = stars::find("Regulus").unwrap().star;
    r.run(
        "occultations of Regulus, local (1 yr)",
        U::Sec,
        jd,
        n,
        b,
        &|e| {
            let x = e.occultations_at(OccultationTarget::Star(regulus.clone()), &obs, s, e1)?;
            Ok((x.iter().map(|q| secs(q.maximum.time)).collect(), vec![]))
        },
    );
    r.run(
        "rise/set/transits Sun+Moon (30 d)",
        U::Sec,
        jd,
        n,
        b,
        &|e| {
            let mut v = vec![];
            let mut k = vec![];
            for bd in [Body::Sun, Body::Moon] {
                for x in e.rise_set(bd, &obs, s, m1, &RiseSetOptions::default())? {
                    v.push(secs(x.time));
                    k.push(x.kind as i64);
                }
            }
            Ok((v, k))
        },
    );
    r.run("twilight (30 d)", U::Sec, jd, n, b, &|e| {
        let x = e.rise_set(
            Body::Sun,
            &obs,
            s,
            m1,
            &RiseSetOptions::twilight(Twilight::Astronomical),
        )?;
        Ok((
            x.iter().map(|q| secs(q.time)).collect(),
            x.iter().map(|q| q.kind as i64).collect(),
        ))
    });
    r.run("next sunrise / moonset", U::Sec, jd, n, b, &|e| {
        let mut v = vec![];
        for (bd, k) in [(Body::Sun, EventKind::Rise), (Body::Moon, EventKind::Set)] {
            if let Some(x) = e.next_rise_set(bd, &obs, s, k, &RiseSetOptions::default())? {
                v.push(secs(x.time));
            }
        }
        Ok((v, vec![]))
    });
    r.run(
        "sign ingresses, all planets (1 yr)",
        U::Sec,
        jd,
        n,
        b,
        &|e| {
            let mut v = vec![];
            let mut k = vec![];
            for bd in [
                Body::Sun,
                Body::Mercury,
                Body::Venus,
                Body::Mars,
                Body::Jupiter,
                Body::Saturn,
            ] {
                for x in e.ingresses(bd, 30.0, s, e1, Zodiac::Sidereal(Ayanamsha::Lahiri))? {
                    v.push(secs(x.at.time));
                    k.push(x.index as i64);
                }
            }
            Ok((v, k))
        },
    );
    r.run("Moon 27-part ingresses (30 d)", U::Sec, jd, n, b, &|e| {
        let x = e.ingresses(
            Body::Moon,
            360.0 / 27.0,
            s,
            m1,
            Zodiac::Sidereal(Ayanamsha::Lahiri),
        )?;
        Ok((
            x.iter().map(|q| secs(q.at.time)).collect(),
            x.iter().map(|q| q.index as i64).collect(),
        ))
    });
    r.run("stations / retrogrades (1 yr)", U::Sec, jd, n, b, &|e| {
        let mut v = vec![];
        let mut k = vec![];
        for bd in [
            Body::Mercury,
            Body::Venus,
            Body::Mars,
            Body::Jupiter,
            Body::Saturn,
        ] {
            for x in e.stations(bd, s, e1, Zodiac::Tropical)? {
                v.push(secs(x.at.time));
                k.push(x.retrograde as i64);
            }
        }
        Ok((v, k))
    });
    r.run(
        "aspects Sun–Mars 0/90/180 (1 yr)",
        U::Sec,
        jd,
        n,
        b,
        &|e| {
            let mut v = vec![];
            for a in [0.0, 90.0, 180.0] {
                v.extend(
                    e.aspects(Body::Sun, Body::Mars, a, s, e1)?
                        .iter()
                        .map(|q| secs(q.time)),
                );
            }
            Ok((v, vec![]))
        },
    );
    r.run("heliocentric crossings (1 yr)", U::Sec, jd, n, b, &|e| {
        Ok((
            e.heliocentric_longitude_crossings(Body::Mars, 0.0, s, e1, Zodiac::Tropical)?
                .iter()
                .map(|q| secs(q.time))
                .collect(),
            vec![],
        ))
    });
    r.run("Moon perigee/apogee (1 yr)", U::Sec, jd, n, b, &|e| {
        let x = e.closest_and_farthest(Body::Moon, Body::Earth, s, e1)?;
        Ok((
            x.iter().map(|q| secs(q.at.time)).collect(),
            x.iter().map(|q| q.farthest as i64).collect(),
        ))
    });
    r.run("Moon node crossings (1 yr)", U::Sec, jd, n, b, &|e| {
        let x = e.node_crossings(Body::Moon, s, e1)?;
        Ok((
            x.iter().map(|q| secs(q.at.time)).collect(),
            x.iter().map(|q| q.north as i64).collect(),
        ))
    });
    r.run("latitude extremes (1 yr)", U::Sec, jd, n, b, &|e| {
        let x = e.latitude_extremes(Body::Venus, s, e1)?;
        Ok((x.iter().map(|q| secs(q.at.time)).collect(), vec![]))
    });
    r.run("crescent visibility (Yallop)", U::Num, jd, n, b, &|e| {
        Ok(
            match e.crescent_visibility(&obs, s, CrescentSession::Evening)? {
                Some(c) => (vec![c.q, c.arcl_deg], vec![c.category as i64]),
                None => (vec![], vec![]),
            },
        )
    });
    r.run("heliacal events Venus (1 yr)", U::Sec, jd, n, b, &|e| {
        let x = e.heliacal_events(HeliacalTarget::Body(Body::Venus), &obs, s, e1, 10.0)?;
        Ok((
            x.iter().map(|q| secs(q.at.time)).collect(),
            x.iter().map(|q| q.kind as i64).collect(),
        ))
    });
    r.run("heliacal physical Sirius (1 yr)", U::Sec, jd, n, b, &|e| {
        let sirius = stars::find("Sirius").unwrap();
        let x = e.heliacal_events_by_brightness(
            VisualTarget::Star {
                star: sirius.star,
                magnitude: sirius.magnitude,
            },
            &obs,
            s,
            e1,
            &SkyConditions::default(),
        )?;
        Ok((
            x.iter().map(|q| secs(q.at.time)).collect(),
            x.iter().map(|q| q.kind as i64).collect(),
        ))
    });
}

fn main() {
    std::panic::set_hook(Box::new(|_| {}));
    let aeph = astroeph_validation::aeph_files();
    let bsp = astroeph_validation::NASA_FILES;
    // A year inside the files at both ends.
    let (jd0, jd1) = (-3_100_015.5 + 400.0, 7_999_928.0 - 400.0);
    let step_i: f64 = std::env::var("STEP_I")
        .ok()
        .and_then(|x| x.parse().ok())
        .unwrap_or(7.0);
    let step_w: f64 = std::env::var("STEP_W")
        .ok()
        .and_then(|x| x.parse().ok())
        .unwrap_or(365.25 * 20.0);
    let threads = 20usize;
    let total = Mutex::new(Rec::default());
    let t0 = std::time::Instant::now();
    std::thread::scope(|sc| {
        for th in 0..threads {
            let (aeph, total) = (&aeph, &total);
            sc.spawn(move || {
                let n = Engine::load_files(aeph).unwrap();
                let b = Engine::load_files(bsp).unwrap();
                let mut r = Rec::default();
                let mut rng = Rng(0x2545_F491_4F6C_DD1D ^ (th as u64 * 7919 + 1));
                let mut k = th;
                loop {
                    let jd = jd0 + k as f64 * step_i;
                    if jd > jd1 {
                        break;
                    }
                    instant(&mut r, &n, &b, jd + rng.f(), &mut rng);
                    k += threads;
                }
                let mut k = th;
                loop {
                    let jd = jd0 + k as f64 * step_w;
                    if jd > jd1 - 366.0 {
                        break;
                    }
                    window(&mut r, &n, &b, jd + rng.f(), &mut rng);
                    k += threads;
                }
                total.lock().unwrap().merge(r);
            });
        }
    });
    let r = total.into_inner().unwrap();
    let year = |jd: f64| {
        let y = (jd - 2451545.0) / 365.25 + 2000.0;
        if y < 1.0 {
            format!("{:.0} BCE", 1.0 - y)
        } else {
            format!("{y:.0} CE")
        }
    };
    println!("time {:.0} s", t0.elapsed().as_secs_f64());
    println!(
        "{:<46} {:>8} {:>7} {:>6} {:>6} {:>6} {:>6} {:>6}  {:>14} {}",
        "feature",
        "calls",
        "both-er",
        "1-err",
        "panic",
        "NaN",
        "count",
        "discr",
        "max .aeph-NASA",
        "at"
    );
    for (k, (u, a)) in &r.0 {
        let unit = match u {
            U::Deg => "°",
            U::Sec => " s",
            U::Num => "",
        };
        println!(
            "{:<46} {:>8} {:>7} {:>6} {:>6} {:>6} {:>6} {:>6}  {:>12.3e}{} {}",
            k,
            a.calls,
            a.both_err,
            a.one_err,
            a.panics,
            a.nonfinite,
            a.count_diff,
            a.discrete_diff,
            a.max,
            unit,
            year(a.max_at)
        );
    }
    for (k, (_, a)) in &r.0 {
        for e in &a.examples {
            println!("  {k}: {e}");
        }
    }
}
