//! Seeing things in the sky from a place: `rise`, `heliacal` and
//! `crescent`.

use super::need_place;
use crate::Res;
use crate::args::{Opts, body_name, parse_body, parse_planets, span, times};
use crate::output::fmt_time;
use astroeph::heliacal::{HeliacalEvent, HeliacalKind, HeliacalTarget, arcus_visionis_ptolemy};
use astroeph::stars;
use astroeph::visibility::CrescentSession;
use astroeph::vislimit::{SkyConditions, VisualTarget};
use astroeph::{Body, Engine, EventKind, RiseSetOptions};

pub fn cmd_rise(eph: &Engine, o: &Opts) -> Res<()> {
    let p = need_place(o, "rise")?;
    let body = match o.bodies.as_deref() {
        Some(b) => parse_body(b)?,
        None => Body::Sun,
    };
    let (a, b) = span(o, 1.0)?;
    let ev = eph
        .rise_set(body, &p, a, b, &RiseSetOptions::default())
        .map_err(|e| e.to_string())?;
    if o.csv {
        out!("time,event,altitude,azimuth");
    } else {
        out!(
            "{} from {:.4}, {:.4}",
            body_name(body),
            p.latitude_deg,
            p.longitude_deg
        );
    }
    for e in ev {
        let k = match e.kind {
            EventKind::Rise => "rise",
            EventKind::Set => "set",
            EventKind::UpperTransit => "transit",
            EventKind::LowerTransit => "lower transit",
        };
        let h = &e.horizontal;
        let az = if h.azimuth_deg >= 359.995 {
            0.0
        } else {
            h.azimuth_deg
        };
        if o.csv {
            out!(
                "{},{k},{:.4},{az:.4}",
                fmt_time(e.time, o.tz_h),
                h.altitude_deg
            );
        } else {
            out!(
                "  {}  {k:<14} alt {:>7.2}°  az {az:>7.2}°",
                fmt_time(e.time, o.tz_h),
                h.altitude_deg
            );
        }
    }
    Ok(())
}

pub fn cmd_heliacal(eph: &Engine, o: &Opts) -> Res<()> {
    let p = need_place(o, "heliacal")?;
    let (a, b) = span(o, 365.0)?;
    // (name, planet or star with its magnitude)
    let targets: Vec<(String, VisualTarget)> = match &o.star {
        Some(q) => {
            let stars::NamedStar {
                star, magnitude, ..
            } = stars::find(q).ok_or(format!("no star `{q}` in the catalogue"))?;
            vec![(q.clone(), VisualTarget::Star { star, magnitude })]
        }
        None => parse_planets(
            o.bodies.as_deref(),
            &[
                Body::Mercury,
                Body::Venus,
                Body::Mars,
                Body::Jupiter,
                Body::Saturn,
            ],
        )?
        .into_iter()
        .map(|b| (body_name(b).to_string(), VisualTarget::Body(b)))
        .collect(),
    };
    // (name, inner planet?, event)
    let mut rows: Vec<(String, bool, HeliacalEvent)> = Vec::new();
    for (name, target) in targets {
        let ev = match o.av.as_deref() {
            None => eph
                .heliacal_events_by_brightness(target, &p, a, b, &SkyConditions::default())
                .map_err(|e| format!("{name}: {e}"))?,
            Some(av) => {
                let (ht, body) = match target {
                    VisualTarget::Body(b) => (HeliacalTarget::Body(b), Some(b)),
                    VisualTarget::Star { star, .. } => (HeliacalTarget::Star(star), None),
                };
                let deg = if av.eq_ignore_ascii_case("ptolemy") {
                    body.and_then(arcus_visionis_ptolemy).ok_or(format!(
                        "{name}: Ptolemy gives arcus visionis for the five planets only; \
                         use --av DEG"
                    ))?
                } else {
                    crate::args::num(av, "--av")?
                };
                eph.heliacal_events(ht, &p, a, b, deg)
                    .map_err(|e| format!("{name}: {e}"))?
            }
        };
        let inner = matches!(target, VisualTarget::Body(Body::Mercury | Body::Venus));
        rows.extend(ev.into_iter().map(|e| (name.clone(), inner, e)));
    }
    rows.sort_by(|x, y| {
        x.2.at
            .time
            .tdb_seconds()
            .total_cmp(&y.2.at.time.tdb_seconds())
    });
    if o.csv {
        out!("time,body,event,sun_altitude_deg");
    } else if rows.is_empty() {
        out!("no heliacal events in that span");
    }
    for (name, inner, e) in rows {
        let k = match (e.kind, inner) {
            (HeliacalKind::MorningFirst, _) => "heliacal rising (first morning visibility)",
            (HeliacalKind::MorningLast, true) => "last morning visibility",
            (HeliacalKind::MorningLast, false) => "acronychal rising (last evening rising seen)",
            (HeliacalKind::EveningFirst, true) => "first evening visibility",
            (HeliacalKind::EveningFirst, false) => "cosmic setting (first morning setting seen)",
            (HeliacalKind::EveningLast, _) => "heliacal setting (last evening visibility)",
        };
        if o.csv {
            out!(
                "{},{name},{k},{:.2}",
                fmt_time(e.at.time, o.tz_h),
                e.sun_altitude_deg
            );
        } else {
            out!(
                "{}  {name:<9} {k}  (Sun at {:.1}°)",
                fmt_time(e.at.time, o.tz_h),
                e.sun_altitude_deg
            );
        }
    }
    Ok(())
}

pub fn cmd_crescent(eph: &Engine, o: &Opts) -> Res<()> {
    let p = need_place(o, "crescent")?;
    let session = if o.morning {
        CrescentSession::Morning
    } else {
        CrescentSession::Evening
    };
    if o.csv {
        out!("best_time,lag_min,arcl_deg,arcv_deg,width_arcmin,yallop_q,yallop,odeh_v,odeh");
    }
    for t in times(o)? {
        let Some(y) = eph
            .crescent_visibility(&p, t, session)
            .map_err(|e| e.to_string())?
        else {
            if !o.csv {
                out!(
                    "{}  no crescent: the Moon {} the Sun",
                    fmt_time(t, o.tz_h),
                    if o.morning {
                        "rises after"
                    } else {
                        "sets before"
                    }
                );
            }
            continue;
        };
        let od = eph
            .odeh_crescent(&p, y.best_time)
            .map_err(|e| e.to_string())?;
        let yallop = format!("{:?}", y.category);
        let yallop_text = match yallop.as_str() {
            "A" => "A: easily visible to the naked eye",
            "B" => "B: visible in perfect conditions",
            "C" => "C: may need optical aid to find",
            "D" => "D: optical aid needed",
            "E" => "E: not visible with a telescope",
            _ => "F: not visible (below the Danjon limit)",
        };
        let odeh = format!("{:?}", od.zone);
        let odeh_text = match odeh.as_str() {
            "A" => "A: visible to the naked eye",
            "B" => "B: visible with optical aid, may be seen by eye",
            "C" => "C: visible with optical aid only",
            _ => "D: not visible even with optical aid",
        };
        if o.csv {
            out!(
                "{},{:.1},{:.3},{:.3},{:.3},{:.4},{yallop},{:.3},{odeh}",
                fmt_time(y.best_time, o.tz_h),
                y.lag_minutes,
                y.arcl_deg,
                y.arcv_deg,
                y.width_arcmin,
                y.q,
                od.v
            );
            continue;
        }
        out!(
            "{} at {:.4}, {:.4}",
            if o.morning {
                "Old Moon (morning)"
            } else {
                "Young Moon (evening)"
            },
            p.latitude_deg,
            p.longitude_deg
        );
        out!(
            "  Sun {}     {}",
            if o.morning { "rise" } else { "set " },
            fmt_time(y.sun_event, o.tz_h)
        );
        out!(
            "  Moon {}    {}",
            if o.morning { "rise" } else { "set " },
            fmt_time(y.moon_event, o.tz_h)
        );
        out!(
            "  lag          {:.0} min; best time {}",
            y.lag_minutes,
            fmt_time(y.best_time, o.tz_h)
        );
        out!(
            "  ARCL {:.2}°   ARCV {:.2}°   width {:.2}′",
            y.arcl_deg,
            y.arcv_deg,
            y.width_arcmin
        );
        out!("  Yallop q {:+.3}  {yallop_text}", y.q);
        out!("  Odeh   V {:+.2}  {odeh_text}", od.v);
        if o.count > 1 {
            out!();
        }
    }
    Ok(())
}
