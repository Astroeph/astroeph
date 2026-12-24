//! `orbit`: osculating (or, with `--mean`, mean) orbital elements of the
//! planets, with their nodes and apsides.

use crate::Res;
use crate::args::{Opts, body_name, parse_planets, times};
use crate::output::{fmt_sign, fmt_time, header};
use astroeph::orbits::{NodeMethod, OrbitPoint};
use astroeph::{AU_KM, Body, Engine, Frame, FrameRotation, State, Time};

/// Geocentric tropical longitude of date of an orbit point, and its
/// distance from the orbit's centre in AU.
fn point(p: &OrbitPoint, t: Time) -> (f64, f64) {
    let s = State {
        position: p.geocentric,
        velocity: [0.0; 3],
    };
    let lon = FrameRotation::new(Frame::TrueEclipticOfDate, t)
        .apply(&s)
        .spherical()
        .longitude_deg;
    let r = p.from_center.iter().map(|x| x * x).sum::<f64>().sqrt();
    (lon, r / AU_KM)
}

pub fn cmd_orbit(eph: &Engine, o: &Opts) -> Res<()> {
    let bodies = parse_planets(
        o.bodies.as_deref(),
        &[
            Body::Moon,
            Body::Mercury,
            Body::Venus,
            Body::Earth,
            Body::Mars,
            Body::Jupiter,
            Body::Saturn,
            Body::Uranus,
            Body::Neptune,
            Body::Pluto,
        ],
    )?;
    let method = if o.mean {
        NodeMethod::Mean
    } else {
        NodeMethod::Osculating
    };
    if o.csv {
        out!(
            "time,body,a_au,e,i_deg,node_deg,arg_peri_deg,peri_lon_deg,mean_anomaly_deg,\
             period_days,perihelion_au,aphelion_au"
        );
    }
    for t in times(o)? {
        header(o, t)?;
        for &body in &bodies {
            let who = body_name(body);
            let na = match eph.nodes_and_apsides(body, t, method) {
                Ok(n) => n,
                // Mean elements exist only for Mercury–Neptune.
                Err(_) if o.mean && matches!(body, Body::Moon | Body::Pluto) => continue,
                Err(e) => return Err(format!("{who}: {e}")),
            };
            let el = na.elements;
            let period = el.period_days.map_or(String::new(), |p| format!("{p:.3}"));
            let aph = el
                .aphelion_distance_au
                .map_or(String::new(), |q| format!("{q:.6}"));
            if o.csv {
                out!(
                    "{},{who},{:.9},{:.9},{:.6},{:.6},{:.6},{:.6},{:.6},{period},{:.9},{aph}",
                    fmt_time(t, o.tz_h),
                    el.semi_major_axis_au,
                    el.eccentricity,
                    el.inclination_deg,
                    el.node_deg,
                    el.arg_perihelion_deg,
                    el.perihelion_longitude_deg,
                    el.mean_anomaly_deg,
                    el.perihelion_distance_au
                );
                continue;
            }
            let (near, far) = if body == Body::Moon {
                ("perigee", "apogee")
            } else {
                ("perihelion", "aphelion")
            };
            out!(
                "{who}{}",
                if o.mean {
                    "  (mean orbit)"
                } else {
                    "  (osculating orbit)"
                }
            );
            out!(
                "  a {:.6} AU   e {:.6}   i {:.4}°   period {} d",
                el.semi_major_axis_au,
                el.eccentricity,
                el.inclination_deg,
                if period.is_empty() { "—" } else { &period }
            );
            out!(
                "  node {:.4}°   arg. of {near} {:.4}°   longitude of {near} {:.4}°   M {:.4}°",
                el.node_deg,
                el.arg_perihelion_deg,
                el.perihelion_longitude_deg,
                el.mean_anomaly_deg
            );
            let rows = [
                ("ascending node", Some(na.ascending_node)),
                ("descending node", Some(na.descending_node)),
                (near, Some(na.perihelion)),
                (far, na.aphelion),
            ];
            for (name, p) in rows {
                if let Some(p) = p {
                    let (lon, r) = point(&p, t);
                    out!(
                        "  {name:<16} seen from the Earth at {}   ({r:.6} AU from the {})",
                        fmt_sign(lon, o),
                        if body == Body::Moon { "Earth" } else { "Sun" }
                    );
                }
            }
        }
    }
    Ok(())
}
