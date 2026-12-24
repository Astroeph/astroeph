//! `eclipses` (global, local with `--at`, central line with `--path`),
//! `occult` (lunar occultations of planets and stars), `transits` (Mercury
//! and Venus in front of the Sun).

use crate::Res;
use crate::args::{Opts, body_name, parse_planets, span};
use crate::output::fmt_time;
use astroeph::eclipses::ShadowEnlargement;
use astroeph::occultations::OccultationTarget;
use astroeph::stars;
use astroeph::{Body, Engine, EventKind, EventTime, Place, RiseSetOptions, Time};

fn kind<T: core::fmt::Debug>(k: T) -> String {
    format!("{k:?}").to_lowercase()
}

/// Lines sorted by time.
struct Rows(Vec<(f64, String)>);

impl Rows {
    fn push(&mut self, t: Time, line: String) {
        self.0.push((t.tdb_seconds(), line));
    }
    fn print(mut self, empty: &str) {
        self.0.sort_by(|x, y| x.0.total_cmp(&y.0));
        if self.0.is_empty() {
            out!("{empty}");
        }
        for (_, r) in self.0 {
            out!("{r}");
        }
    }
}

fn hm(at: &EventTime, o: &Opts) -> String {
    // "YYYY-MM-DD HH:MM:SS ZONE" → "HH:MM:SS"
    fmt_time(at.time, o.tz_h)
        .split(' ')
        .nth(1)
        .unwrap_or("?")
        .to_string()
}

pub fn cmd_eclipses(eph: &Engine, o: &Opts) -> Res<()> {
    let (a, b) = span(o, 365.0)?;
    match &o.at {
        Some(p) => local_eclipses(eph, o, p, a, b),
        None => global_eclipses(eph, o, a, b),
    }
}

fn global_eclipses(eph: &Engine, o: &Opts, a: Time, b: Time) -> Res<()> {
    let mut rows = Rows(Vec::new());
    for e in eph.solar_eclipses(a, b).map_err(|e| e.to_string())? {
        let mut line = format!(
            "{}  solar  {:<10} magnitude {:.4}  gamma {:+.4}  saros {}",
            fmt_time(e.greatest.time, o.tz_h),
            kind(e.kind),
            e.magnitude,
            e.gamma,
            e.saros
        );
        if let (true, Some(c0), Some(c1)) = (o.path, e.central_begin, e.central_end) {
            line += "\n      central line (time, latitude, longitude, Sun altitude, width), \
                     northern and southern limit:";
            let (x0, x1) = (c0.time.tdb_seconds(), c1.time.tdb_seconds());
            let n = ((x1 - x0) / 600.0).ceil().max(1.0) as usize;
            for i in 0..=n {
                let t = Time::from_tdb_seconds(x0 + (x1 - x0) * i as f64 / n as f64)
                    .map_err(|e| e.to_string())?;
                // Skip the grazing ends, where the width is not meaningful.
                if let Some(c) = eph
                    .solar_eclipse_center(t)
                    .ok()
                    .flatten()
                    .filter(|c| c.sun_altitude_deg > 0.5)
                {
                    line += &format!(
                        "\n      {}  {:>8.3}  {:>9.3}  {:>5.1}°  {:>5.0} km  {}",
                        fmt_time(t, o.tz_h),
                        c.latitude_deg,
                        c.longitude_deg,
                        c.sun_altitude_deg,
                        c.path_width_km,
                        if c.total { "total  " } else { "annular" }
                    );
                    let limits = eph.solar_eclipse_limits(t).ok().flatten();
                    for p in limits.map_or([None; 2], |l| [l.north, l.south]) {
                        line += &p.map_or_else(
                            || format!("  {:>8}  {:>9}", "-", "-"),
                            |p| format!("  {:>8.3}  {:>9.3}", p.latitude_deg, p.longitude_deg),
                        );
                    }
                }
            }
        }
        rows.push(e.greatest.time, line);
    }
    for e in eph
        .lunar_eclipses(a, b, ShadowEnlargement::Danjon)
        .map_err(|e| e.to_string())?
    {
        rows.push(
            e.greatest.time,
            format!(
                "{}  lunar  {:<10} umbral {:.4}  penumbral {:.4}  saros {}",
                fmt_time(e.greatest.time, o.tz_h),
                kind(e.kind),
                e.umbral_magnitude,
                e.penumbral_magnitude,
                e.saros
            ),
        );
    }
    rows.print("no eclipses in that span");
    Ok(())
}

/// Whether `body` is above the horizon at some moment from `begin` to `end`.
fn up_during(eph: &Engine, body: Body, p: &Place, begin: Time, end: Time) -> Res<bool> {
    for t in [begin, end] {
        let h = eph.altitude_azimuth(body, p, t);
        // Standard refraction and the upper limb: about −0.83° airless.
        if h.map_err(|e| e.to_string())?.altitude_deg > -0.833 {
            return Ok(true);
        }
    }
    // Below it at both ends: up in between only if it rises.
    let rises = eph
        .rise_set(body, p, begin, end, &RiseSetOptions::default())
        .map_err(|e| e.to_string())?;
    Ok(rises.iter().any(|r| r.kind == EventKind::Rise))
}

fn local_eclipses(eph: &Engine, o: &Opts, p: &Place, a: Time, b: Time) -> Res<()> {
    let mut rows = Rows(Vec::new());
    for e in eph.solar_eclipses_at(p, a, b).map_err(|e| e.to_string())? {
        let (begin, end) = (e.partial.begin.time, e.partial.end.time);
        if !up_during(eph, Body::Sun, p, begin, end)? {
            continue;
        }
        let central = match e.central {
            Some(p) => format!(", central {} – {}", hm(&p.begin, o), hm(&p.end, o)),
            None => String::new(),
        };
        rows.push(
            e.maximum.time,
            format!(
                "{}  solar  {:<10} magnitude {:.4}  obscuration {:.2}%  Sun at {:.1}°\n      \
                 partial {} – {}{central}",
                fmt_time(e.maximum.time, o.tz_h),
                kind(e.kind),
                e.magnitude,
                e.obscuration * 100.0,
                e.sun_altitude_deg,
                hm(&e.partial.begin, o),
                hm(&e.partial.end, o),
            ),
        );
    }
    for e in eph
        .lunar_eclipses_at(p, a, b, ShadowEnlargement::Danjon)
        .map_err(|e| e.to_string())?
    {
        if !e.visible {
            continue;
        }
        let g = &e.eclipse;
        let mut line = format!(
            "{}  lunar  {:<10} umbral {:.4}  Moon at {:.1}°\n      penumbral {} – {}",
            fmt_time(g.greatest.time, o.tz_h),
            kind(g.kind),
            g.umbral_magnitude,
            e.moon_altitude_at_greatest_deg,
            hm(&g.penumbral.begin, o),
            hm(&g.penumbral.end, o),
        );
        if let Some(p) = g.partial {
            line += &format!(", umbral {} – {}", hm(&p.begin, o), hm(&p.end, o));
        }
        if let Some(p) = g.total {
            line += &format!(", total {} – {}", hm(&p.begin, o), hm(&p.end, o));
        }
        rows.push(g.greatest.time, line);
    }
    rows.print("no eclipses visible from there in that span");
    Ok(())
}

pub fn cmd_occult(eph: &Engine, o: &Opts) -> Res<()> {
    let (a, b) = span(o, 365.0)?;
    let targets: Vec<(String, OccultationTarget)> = match &o.star {
        Some(q) => {
            let s = stars::find(q)
                .ok_or(format!("no star `{q}` in the catalogue"))?
                .star;
            vec![(q.clone(), OccultationTarget::Star(s))]
        }
        None => parse_planets(
            o.bodies.as_deref(),
            &[
                Body::Mercury,
                Body::Venus,
                Body::Mars,
                Body::Jupiter,
                Body::Saturn,
                Body::Uranus,
                Body::Neptune,
                Body::Pluto,
            ],
        )?
        .into_iter()
        .map(|b| (body_name(b).to_string(), OccultationTarget::Body(b)))
        .collect(),
    };
    let mut rows = Rows(Vec::new());
    for (name, target) in targets {
        match &o.at {
            None => {
                for oc in eph
                    .occultations(target, a, b)
                    .map_err(|e| format!("{name}: {e}"))?
                {
                    rows.push(
                        oc.greatest.time,
                        format!(
                            "{}  Moon occults {name:<9} gamma {:+.3}",
                            fmt_time(oc.greatest.time, o.tz_h),
                            oc.gamma
                        ),
                    );
                }
            }
            Some(p) => {
                for oc in eph
                    .occultations_at(target, p, a, b)
                    .map_err(|e| format!("{name}: {e}"))?
                {
                    let (Some(begin), Some(end)) = (oc.disappearance, oc.reappearance) else {
                        continue; // no occultation there
                    };
                    if !up_during(eph, Body::Moon, p, begin.time, end.time)? {
                        continue;
                    }
                    let t = |e: Option<EventTime>| e.map_or("—".to_string(), |e| hm(&e, o));
                    rows.push(
                        oc.maximum.time,
                        format!(
                            "{}  Moon occults {name:<9} disappears {}  reappears {}  \
                             Moon at {:.1}°, Sun at {:.1}°",
                            fmt_time(oc.maximum.time, o.tz_h),
                            t(oc.disappearance),
                            t(oc.reappearance),
                            oc.moon_altitude_deg,
                            oc.sun_altitude_deg
                        ),
                    );
                }
            }
        }
    }
    rows.print("no occultations in that span");
    Ok(())
}

pub fn cmd_transits(eph: &Engine, o: &Opts) -> Res<()> {
    let (a, b) = span(o, 20.0 * 365.25)?;
    let mut rows = Rows(Vec::new());
    for planet in parse_planets(o.bodies.as_deref(), &[Body::Mercury, Body::Venus])? {
        let name = body_name(planet);
        let found: Vec<_> = match &o.at {
            None => eph
                .transits(planet, a, b)
                .map(|v| v.into_iter().map(|t| (t, None)).collect()),
            Some(p) => eph.transits_at(planet, p, a, b).map(|v| {
                v.into_iter()
                    .filter(|l| l.visible)
                    .map(|l| (l.transit, Some(l)))
                    .collect()
            }),
        }
        .map_err(|e| format!("{name}: {e}"))?;
        for (t, local) in found {
            let mut line = format!(
                "{}  {name:<8} {:.1}″ from the Sun's centre\n      on the Sun {} – {}",
                fmt_time(t.greatest.time, o.tz_h),
                t.separation_arcsec,
                hm(&t.exterior.begin, o),
                hm(&t.exterior.end, o),
            );
            line += &match t.interior {
                Some(p) => format!(", fully {} – {}", hm(&p.begin, o), hm(&p.end, o)),
                None => ", only grazing its edge".into(),
            };
            if let Some(l) = local {
                line += &format!(
                    "; Sun at {:.1}°, {:.1}°, {:.1}°",
                    l.sun_altitude_begin_deg, l.sun_altitude_deg, l.sun_altitude_end_deg
                );
            }
            rows.push(t.greatest.time, line);
        }
    }
    rows.print("no transits in that span");
    Ok(())
}
