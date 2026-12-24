//! Events in time: `phases`, `seasons`, `ingress`, `stations`, `aspects`,
//! `apsides` and `nodes`. Each prints one line per event, sorted by time,
//! with the ± from ΔT.

use crate::Res;
use crate::args::{Center, Opts, body_name, parse_planets, span};
use crate::output::{fmt_deg, fmt_sign, fmt_time, zodiac};
use astroeph::format::SIGN_NAMES;
use astroeph::{Body, Engine, EventTime, MoonPhase, Season};

/// Events collected from several searches, printed in time order.
struct Events(Vec<(EventTime, String, String)>);

impl Events {
    fn new() -> Events {
        Events(Vec::new())
    }
    fn push(&mut self, at: EventTime, who: &str, what: String) {
        self.0.push((at, who.to_string(), what));
    }
    fn print(mut self, o: &Opts) {
        self.0
            .sort_by(|a, b| a.0.time.tdb_seconds().total_cmp(&b.0.time.tdb_seconds()));
        if o.csv {
            out!("time,body,event,uncertainty_s");
        } else if self.0.is_empty() {
            out!("no events in that span");
        }
        for (at, who, what) in self.0 {
            if o.csv {
                out!(
                    "{},{who},{what},{:.1}",
                    fmt_time(at.time, o.tz_h),
                    at.ut_uncertainty_s
                );
            } else {
                let u = at.ut_uncertainty_s;
                let pm = if u < 10.0 {
                    format!("± {u:.1} s")
                } else {
                    format!("± {u:.0} s")
                };
                out!("{}  {who:<9} {what}  ({pm})", fmt_time(at.time, o.tz_h));
            }
        }
    }
}

const MERCURY_TO_PLUTO: [Body; 8] = [
    Body::Mercury,
    Body::Venus,
    Body::Mars,
    Body::Jupiter,
    Body::Saturn,
    Body::Uranus,
    Body::Neptune,
    Body::Pluto,
];

const SUN_TO_PLUTO: [Body; 10] = [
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

pub fn cmd_phases(eph: &Engine, o: &Opts) -> Res<()> {
    let (a, b) = span(o, 30.0)?;
    let mut ev = Events::new();
    for e in eph.moon_phases(a, b).map_err(|e| e.to_string())? {
        let n = match e.phase {
            MoonPhase::New => "New Moon",
            MoonPhase::FirstQuarter => "First quarter",
            MoonPhase::Full => "Full Moon",
            MoonPhase::LastQuarter => "Last quarter",
        };
        ev.push(e.at, "Moon", n.into());
    }
    ev.print(o);
    Ok(())
}

pub fn cmd_seasons(eph: &Engine, o: &Opts) -> Res<()> {
    let (a, b) = span(o, 365.0)?;
    let mut ev = Events::new();
    for e in eph.seasons(a, b).map_err(|e| e.to_string())? {
        let n = match e.season {
            Season::MarchEquinox => "March equinox",
            Season::JuneSolstice => "June solstice",
            Season::SeptemberEquinox => "September equinox",
            Season::DecemberSolstice => "December solstice",
        };
        ev.push(e.at, "Sun", n.into());
    }
    ev.print(o);
    Ok(())
}

pub fn cmd_ingress(eph: &Engine, o: &Opts) -> Res<()> {
    let (a, b) = span(o, 365.0)?;
    let helio = o.center == Center::Sun;
    let default: &[Body] = if helio {
        &MERCURY_TO_PLUTO
    } else {
        &SUN_TO_PLUTO
    };
    let bodies = parse_planets(o.bodies.as_deref(), default)?;
    let z = zodiac(o);
    let mut ev = Events::new();
    for body in bodies {
        let who = body_name(body);
        if helio {
            for (k, name) in SIGN_NAMES.iter().enumerate() {
                for at in eph
                    .heliocentric_longitude_crossings(body, k as f64 * 30.0, a, b, z)
                    .map_err(|e| format!("{who}: {e}"))?
                {
                    ev.push(at, who, format!("enters {name} (heliocentric)"));
                }
            }
        } else {
            for i in eph
                .ingresses(body, 30.0, a, b, z)
                .map_err(|e| format!("{who}: {e}"))?
            {
                let name = SIGN_NAMES.get(i.index as usize).copied().unwrap_or("?");
                let r = if i.direct { "" } else { " (retrograde)" };
                ev.push(i.at, who, format!("enters {name}{r}"));
            }
        }
    }
    ev.print(o);
    Ok(())
}

pub fn cmd_stations(eph: &Engine, o: &Opts) -> Res<()> {
    let (a, b) = span(o, 365.0)?;
    let bodies = parse_planets(o.bodies.as_deref(), &MERCURY_TO_PLUTO)?;
    let z = zodiac(o);
    let mut ev = Events::new();
    for body in bodies {
        let who = body_name(body);
        for s in eph
            .stations(body, a, b, z)
            .map_err(|e| format!("{who}: {e}"))?
        {
            let turn = if s.retrograde {
                "stationary retrograde"
            } else {
                "stationary direct"
            };
            ev.push(
                s.at,
                who,
                format!("{turn} at {}", fmt_sign(s.longitude_deg, o)),
            );
        }
    }
    ev.print(o);
    Ok(())
}

fn aspect_name(angle: f64) -> String {
    let named = [
        (0.0, "conjunction"),
        (30.0, "semi-sextile"),
        (45.0, "semi-square"),
        (60.0, "sextile"),
        (72.0, "quintile"),
        (90.0, "square"),
        (120.0, "trine"),
        (135.0, "sesquiquadrate"),
        (144.0, "biquintile"),
        (150.0, "quincunx"),
        (180.0, "opposition"),
    ];
    named
        .iter()
        .find(|(a, _)| (a - angle).abs() < 1e-9)
        .map_or(format!("{angle}° aspect"), |(_, n)| (*n).to_string())
}

pub fn cmd_aspects(eph: &Engine, o: &Opts) -> Res<()> {
    let (a, b) = span(o, 30.0)?;
    let bodies = parse_planets(o.bodies.as_deref(), &SUN_TO_PLUTO)?;
    if bodies.len() < 2 {
        return Err("aspects need at least two bodies in -b".into());
    }
    let angles = o
        .angles
        .clone()
        .unwrap_or_else(|| vec![0.0, 60.0, 90.0, 120.0, 180.0]);
    let mut ev = Events::new();
    for e in eph
        .all_aspects(&bodies, &angles, a, b)
        .map_err(|e| e.to_string())?
    {
        let what = format!("{} {}", aspect_name(e.angle_deg), body_name(e.second));
        ev.push(e.at, body_name(e.first), what);
    }
    ev.print(o);
    Ok(())
}

pub fn cmd_apsides(eph: &Engine, o: &Opts) -> Res<()> {
    let helio = o.center == Center::Sun;
    let (a, b) = span(o, if helio { 365.0 } else { 30.0 })?;
    let default: &[Body] = if helio {
        &[
            Body::Mercury,
            Body::Venus,
            Body::Earth,
            Body::Mars,
            Body::Jupiter,
            Body::Saturn,
            Body::Uranus,
            Body::Neptune,
            Body::Pluto,
        ]
    } else {
        &[Body::Moon]
    };
    let mut ev = Events::new();
    for body in parse_planets(o.bodies.as_deref(), default)? {
        let who = body_name(body);
        let (center, near, far) = match (helio, body) {
            (true, _) => (Body::Sun, "perihelion", "aphelion"),
            (false, Body::Moon) => (Body::Earth, "perigee", "apogee"),
            (false, Body::Sun) => (
                Body::Earth,
                "closest to the Earth (perihelion)",
                "farthest from the Earth (aphelion)",
            ),
            (false, _) => (
                Body::Earth,
                "closest to the Earth",
                "farthest from the Earth",
            ),
        };
        for e in eph
            .closest_and_farthest(body, center, a, b)
            .map_err(|e| format!("{who}: {e}"))?
        {
            let what = if e.farthest { far } else { near };
            let au = e.distance_km / astroeph::AU_KM;
            let d = if body == Body::Moon && !helio {
                format!("{:.0} km", e.distance_km)
            } else {
                format!("{au:.6} AU")
            };
            ev.push(e.at, who, format!("{what}, {d}"));
        }
    }
    ev.print(o);
    Ok(())
}

pub fn cmd_nodes(eph: &Engine, o: &Opts) -> Res<()> {
    let (a, b) = span(o, 30.0)?;
    let mut ev = Events::new();
    for body in parse_planets(o.bodies.as_deref(), &[Body::Moon])? {
        let who = body_name(body);
        for e in eph
            .node_crossings(body, a, b)
            .map_err(|e| format!("{who}: {e}"))?
        {
            let what = if e.north {
                "ascending node"
            } else {
                "descending node"
            };
            ev.push(
                e.at,
                who,
                format!(
                    "{what} at {}",
                    fmt_sign(in_zodiac(o, e.longitude_deg, e.at.time)?, o)
                ),
            );
        }
        for e in eph
            .latitude_extremes(body, a, b)
            .map_err(|e| format!("{who}: {e}"))?
        {
            let what = if e.north {
                "greatest north latitude"
            } else {
                "greatest south latitude"
            };
            ev.push(e.at, who, format!("{what} {}", fmt_deg(e.latitude_deg, o)));
        }
    }
    ev.print(o);
    Ok(())
}

/// A tropical longitude in the zodiac asked for (`--sid`) at `t`.
fn in_zodiac(o: &Opts, lon: f64, t: astroeph::Time) -> Res<f64> {
    Ok(match o.sid {
        Some(a) => (lon - a.value(t).map_err(|e| e.to_string())?.true_deg).rem_euclid(360.0),
        None => lon,
    })
}
