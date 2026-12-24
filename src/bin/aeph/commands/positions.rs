//! `pos` (planets, lunar points, hypothetical bodies, asteroids and comets,
//! with selectable columns) and `star`.

use super::need_place;
use crate::Res;
use crate::args::{Center, Field, Item, Opts, item_name, parse_items, times};
use crate::data::no_data;
use crate::output::{below_360, fmt_deg, fmt_hms, fmt_sign, fmt_time, header, zodiac};
use astroeph::coords::{Spherical, ecliptic_to_equatorial, equatorial_to_horizontal};
use astroeph::format::{self, SIGN_NAMES};
use astroeph::hypothetical::HypotheticalPosition;
use astroeph::smallbody::SmallBody;
use astroeph::{AU_KM, Body, Correction, Engine, Frame, FrameRotation, LunarPoint, State, Time};
use astroeph::{constellations, stars};

/// Everything `pos` needs besides the item and the time.
struct Ctx<'a> {
    eph: &'a Engine,
    o: &'a Opts,
    /// The `--elements` orbit, integrated over the requested times.
    object: Option<SmallBody>,
}

/// Tropical ecliptic longitude and latitude of date (degrees) and distance
/// (AU) of `item` at `t` from the chosen centre; `None` when the item has
/// no meaning there (the Sun seen from the Sun, Rahu seen from the Sun, …).
fn ecliptic(c: &Ctx, item: Item, t: Time) -> Res<Option<(f64, f64, f64)>> {
    let (eph, o) = (c.eph, c.o);
    let err = |e: astroeph::Error| no_data(eph, t, &format!("{}: {e}", item_name(item)));
    let to_ecl = |s: State| {
        let Spherical {
            longitude_deg: lon,
            latitude_deg: lat,
            distance_km: d,
        } = FrameRotation::new(Frame::TrueEclipticOfDate, t)
            .apply(&s)
            .spherical();
        Some((lon, lat, d / AU_KM))
    };
    let hypo = |p: HypotheticalPosition| (p.longitude_deg, p.latitude_deg, p.distance_au);
    let body_state = |b: Body| -> Res<Option<State>> {
        let center = match o.center {
            Center::Earth if b == Body::Earth => return Ok(None),
            Center::Sun if b == Body::Sun => return Ok(None),
            Center::Earth => {
                return match &o.at {
                    Some(p) => eph.observe_at(b, p, t, Correction::Apparent),
                    None => eph.observe(b, Body::Earth, t, Correction::Apparent),
                }
                .map(Some)
                .map_err(err);
            }
            Center::Sun => Body::Sun,
            Center::Barycenter => Body::SolarSystemBarycenter,
        };
        eph.state(b, center, t).map(Some).map_err(err)
    };
    Ok(match item {
        Item::Body(b) => body_state(b)?.and_then(to_ecl),
        Item::Naif(id) => body_state(Body::Naif(id))?.and_then(to_ecl),
        Item::Point(_) | Item::Ketu => {
            if o.center != Center::Earth {
                return Ok(None);
            }
            let p = match item {
                Item::Point(p) => p,
                _ => LunarPoint::TrueNode,
            };
            let a = eph
                .lunar_point(p, t, Frame::TrueEclipticOfDate)
                .map_err(err)?;
            let (lon, lat) = if item == Item::Ketu {
                ((a.longitude_deg + 180.0).rem_euclid(360.0), -a.latitude_deg)
            } else {
                (a.longitude_deg, a.latitude_deg)
            };
            Some((lon, lat, a.distance_km / AU_KM))
        }
        Item::Hypothetical(h) => match o.center {
            Center::Earth => Some(hypo(eph.hypothetical_position(h, t).map_err(err)?)),
            Center::Sun => Some(hypo(
                eph.hypothetical_heliocentric_position(h, t).map_err(err)?,
            )),
            Center::Barycenter => None,
        },
        Item::Elements => {
            let sb = c
                .object
                .as_ref()
                .ok_or("`elements` needs --elements or --mean-elements")?;
            let s = match o.center {
                Center::Earth => match &o.at {
                    Some(p) => eph.observe_small_body_at(sb, p, t, Correction::Apparent),
                    None => eph.observe_small_body(sb, t, Correction::Apparent),
                }
                .map_err(err)?,
                Center::Sun | Center::Barycenter => {
                    let mut s = sb.barycentric_state(t.tdb_seconds()).map_err(err)?;
                    if o.center == Center::Sun {
                        let sun = eph
                            .state(Body::Sun, Body::SolarSystemBarycenter, t)
                            .map_err(err)?;
                        for i in 0..3 {
                            s.position[i] -= sun.position[i];
                            s.velocity[i] -= sun.velocity[i];
                        }
                    }
                    s
                }
            };
            to_ecl(s)
        }
    })
}

/// Longitude speed in degrees per day in the zodiac asked for, from
/// positions half an hour either side of `t`.
fn speed(c: &Ctx, item: Item, t: Time) -> Res<f64> {
    let at = |dt: f64| -> Res<f64> {
        let t = t.add_seconds(dt).map_err(|e| e.to_string())?;
        let ayan = match c.o.sid {
            Some(a) => a.value(t).map_err(|e| e.to_string())?.true_deg,
            None => 0.0,
        };
        Ok(ecliptic(c, item, t)?.map_or(0.0, |p| p.0) - ayan)
    };
    let d = at(1800.0)? - at(-1800.0)?;
    Ok(((d + 540.0).rem_euclid(360.0) - 180.0) * 24.0)
}

/// One printed cell: text for the terminal, a plain value for CSV.
struct Cell {
    text: String,
    csv: String,
}

impl Cell {
    fn num(text: String, v: f64, digits: usize) -> Cell {
        Cell {
            text,
            csv: format!("{v:.digits$}"),
        }
    }
    fn text(s: String) -> Cell {
        Cell {
            csv: s.clone(),
            text: s,
        }
    }
    fn none() -> Cell {
        Cell::text(String::new())
    }
}

fn width(f: Field) -> (usize, bool) {
    // (width, left-aligned)
    match f {
        Field::Lon | Field::Ra => (17, false),
        Field::Lat | Field::Dec => (16, false),
        Field::Dist | Field::Speed => (14, false),
        Field::Sign => (16, true),
        Field::Constellation => (21, true),
        Field::Alt | Field::Az | Field::Elong | Field::Diam => (10, false),
        Field::House | Field::Sector | Field::Mag | Field::Phase => (8, false),
    }
}

fn csv_name(f: Field) -> &'static str {
    match f {
        Field::Lon => "longitude",
        Field::Lat => "latitude",
        Field::Dist => "distance_au",
        Field::Speed => "speed_deg_per_day",
        Field::Sign => "sign",
        Field::Ra => "ra_deg",
        Field::Dec => "dec_deg",
        Field::Alt => "altitude_deg",
        Field::Az => "azimuth_deg",
        Field::House => "house",
        Field::Sector => "gauquelin_sector",
        Field::Mag => "magnitude",
        Field::Phase => "illuminated_fraction",
        Field::Elong => "elongation_deg",
        Field::Diam => "diameter_arcsec",
        Field::Constellation => "constellation",
    }
}

fn title(f: Field) -> &'static str {
    match f {
        Field::Lon => "longitude",
        Field::Lat => "latitude",
        Field::Dist => "dist (AU)",
        Field::Speed => "speed °/d",
        Field::Sign => "  sign",
        Field::Ra => "ra",
        Field::Dec => "dec",
        Field::Alt => "alt °",
        Field::Az => "az °",
        Field::House => "house",
        Field::Sector => "sector",
        Field::Mag => "mag",
        Field::Phase => "illum",
        Field::Elong => "elong °",
        Field::Diam => "diam ″",
        Field::Constellation => "  constellation",
    }
}

pub fn cmd_pos(eph: &Engine, o: &Opts) -> Res<()> {
    let items = parse_items(o.bodies.as_deref())?;
    let ts = times(o)?;
    let fields = match (&o.fields, o.eq, o.csv) {
        (Some(f), _, _) => f.clone(),
        (None, true, _) => vec![Field::Ra, Field::Dec, Field::Dist, Field::Speed],
        (None, false, true) => vec![Field::Lon, Field::Lat, Field::Dist, Field::Speed],
        (None, false, false) => vec![
            Field::Lon,
            Field::Sign,
            Field::Lat,
            Field::Dist,
            Field::Speed,
        ],
    };
    let needs_place = [Field::Alt, Field::Az, Field::House, Field::Sector];
    if let Some(f) = fields.iter().find(|f| needs_place.contains(f)) {
        need_place(o, &format!("field `{}`", f.name()))?;
    }
    let object = match (&o.elements, items.contains(&Item::Elements)) {
        (Some(el), true) => {
            let (a, b) = (ts[0], ts[ts.len() - 1]);
            let pad = 2.0 * 86_400.0;
            Some(
                eph.integrate_orbit(
                    el,
                    a.add_seconds(-pad).map_err(|e| e.to_string())?,
                    b.add_seconds(pad).map_err(|e| e.to_string())?,
                )
                .map_err(|e| format!("integrating --elements: {e}"))?,
            )
        }
        _ => None,
    };
    let c = Ctx { eph, o, object };
    if o.csv {
        let cols: Vec<&str> = fields.iter().map(|&f| csv_name(f)).collect();
        out!("time,body,{}", cols.join(","));
    }
    for t in ts {
        header(o, t)?;
        if !o.csv {
            let mut line = format!("{:<16}", "body");
            for &f in &fields {
                let (w, left) = width(f);
                line += &if left {
                    format!("{:<w$}", title(f))
                } else {
                    format!("{:>w$}", title(f))
                };
            }
            out!("{}", line.trim_end());
        }
        let ayan = match o.sid {
            Some(a) => a.value(t).map_err(|e| e.to_string())?.true_deg,
            None => 0.0,
        };
        let turn = eph
            .sidereal_time(t, o.at.map_or(0.0, |p| p.longitude_deg))
            .map_err(|e| e.to_string())?;
        let chart = match &o.at {
            // For what is not a body. Some systems have no cusps inside the
            // polar circles: those cells stay empty.
            Some(p) if fields.contains(&Field::House) => {
                eph.houses_at(p, t, o.hsys, astroeph::Zodiac::Tropical).ok()
            }
            _ => None,
        };
        for &item in &items {
            let Some((lon_t, lat, dist)) = ecliptic(&c, item, t)? else {
                continue;
            };
            let lat = if lat.abs() < 5e-9 { 0.0 } else { lat };
            let lon = (lon_t - ayan).rem_euclid(360.0);
            let body = match item {
                Item::Body(b) => Some(b),
                Item::Naif(id) => Some(Body::Naif(id)),
                _ => None,
            };
            let geo = o.center == Center::Earth;
            let spd = if fields.contains(&Field::Speed) {
                speed(&c, item, t)?
            } else {
                0.0
            };
            let e = ecliptic_to_equatorial(lon_t, lat, turn.obliquity_deg)
                .map_err(|e| e.to_string())?;
            let (ra, dec) = (e.right_ascension_deg, e.declination_deg);
            let horiz = |p: &astroeph::Place| -> Res<(f64, f64)> {
                match body {
                    Some(b) => {
                        let h = eph.altitude_azimuth(b, p, t).map_err(|e| e.to_string())?;
                        Ok((h.altitude_deg, h.azimuth_deg))
                    }
                    None => {
                        let h = equatorial_to_horizontal(ra, dec, p.latitude_deg, turn.armc_deg)
                            .map_err(|e| e.to_string())?;
                        Ok((h.altitude_deg, h.azimuth_deg))
                    }
                }
            };
            let vis = match body {
                Some(b)
                    if geo
                        && fields.iter().any(|f| {
                            matches!(f, Field::Mag | Field::Phase | Field::Elong | Field::Diam)
                        }) =>
                {
                    eph.appearance(b, t).ok()
                }
                _ => None,
            };
            let mut cells = Vec::new();
            for &f in &fields {
                let cell = match f {
                    Field::Lon => Cell::num(fmt_deg(lon, o), below_360(lon, 1e-6), 6),
                    Field::Lat => Cell::num(fmt_deg(lat, o), lat, 6),
                    Field::Dist if dist > 0.0 => Cell::num(format!("{dist:.9}"), dist, 9),
                    Field::Dist => Cell::none(),
                    Field::Speed => {
                        let r = spd < 0.0
                            && matches!(
                                item,
                                Item::Body(_)
                                    | Item::Naif(_)
                                    | Item::Hypothetical(_)
                                    | Item::Elements
                            );
                        let mark = if r { " R" } else { "  " };
                        Cell::num(format!("{spd:.6}{mark}"), spd, 6)
                    }
                    Field::Sign => {
                        let s = format!("  {}", fmt_sign(lon, o));
                        let name = format::zodiac_sign(lon).map_or("?", |z| SIGN_NAMES[z.sign]);
                        Cell {
                            text: s,
                            csv: name.into(),
                        }
                    }
                    Field::Constellation => {
                        let c = match (body, geo, &o.at) {
                            (Some(b), true, None) => eph.constellation(b, t),
                            (Some(b), true, Some(p)) => eph.constellation_at(b, p, t),
                            _ => constellations::find_of_date(ra, dec, t),
                        };
                        let name = c.map_err(|e| e.to_string())?.name;
                        Cell {
                            text: format!("  {name}"),
                            csv: name.into(),
                        }
                    }
                    Field::Ra => Cell::num(fmt_hms(ra / 15.0, o), below_360(ra, 1e-6), 6),
                    Field::Dec => Cell::num(fmt_deg(dec, o), dec, 6),
                    Field::Alt | Field::Az => match &o.at {
                        Some(p) => {
                            let (alt, az) = horiz(p)?;
                            let az = if az >= 359.995 { 0.0 } else { az };
                            let v = if f == Field::Alt { alt } else { az };
                            Cell::num(format!("{v:.2}"), v, 4)
                        }
                        None => Cell::none(),
                    },
                    Field::House => match (&o.at, body, &chart) {
                        (Some(p), Some(b), _) if geo => match eph.house_position(b, p, t, o.hsys) {
                            Ok(h) => Cell::num(format!("{h:.2}"), h, 4),
                            Err(_) => Cell::none(),
                        },
                        (_, _, Some(ch)) if geo => match ch.house_of(lon_t) {
                            Ok(h) => Cell::num(format!("{h:.2}"), h, 4),
                            Err(_) => Cell::none(),
                        },
                        _ => Cell::none(),
                    },
                    Field::Sector => match (&o.at, body) {
                        (Some(p), Some(b)) if geo => match eph.gauquelin_sector(b, p, t) {
                            Ok(s) => Cell::num(format!("{s:.2}"), s, 4),
                            Err(_) => Cell::none(),
                        },
                        _ => Cell::none(),
                    },
                    Field::Mag => match vis.and_then(|v| v.magnitude) {
                        Some(m) => Cell::num(format!("{m:.2}"), m, 3),
                        None => Cell::none(),
                    },
                    Field::Phase => match vis {
                        Some(v) => Cell::num(
                            format!("{:.3}", v.illuminated_fraction),
                            v.illuminated_fraction,
                            4,
                        ),
                        None => Cell::none(),
                    },
                    Field::Elong => match vis {
                        Some(v) => {
                            Cell::num(format!("{:.2}", v.elongation_deg), v.elongation_deg, 4)
                        }
                        None => Cell::none(),
                    },
                    Field::Diam => match vis {
                        Some(v) => Cell::num(
                            format!("{:.2}", v.angular_diameter_arcsec),
                            v.angular_diameter_arcsec,
                            3,
                        ),
                        None => Cell::none(),
                    },
                };
                cells.push((f, cell));
            }
            let name = item_name(item);
            if o.csv {
                let v: Vec<String> = cells.into_iter().map(|(_, c)| c.csv).collect();
                out!("{},{name},{}", fmt_time(t, o.tz_h), v.join(","));
            } else {
                let mut line = format!("{name:<16}");
                for (f, c) in cells {
                    let (w, left) = width(f);
                    line += &if left {
                        format!("{:<w$}", c.text)
                    } else {
                        format!("{:>w$}", c.text)
                    };
                }
                out!("{}", line.trim_end());
            }
        }
        if !o.csv && o.count > 1 {
            out!();
        }
    }
    Ok(())
}

pub fn cmd_star(eph: &Engine, o: &Opts) -> Res<()> {
    let q = o
        .arg
        .as_deref()
        .ok_or("star needs a name, e.g. `aeph star Sirius`")?;
    let stars::NamedStar {
        star,
        magnitude: vmag,
        ..
    } = stars::find(q).ok_or(format!("no star `{q}` in the catalogue"))?;
    for t in times(o)? {
        header(o, t)?;
        let s = eph.observe_star(&star, t).map_err(|e| e.to_string())?;
        let lat = FrameRotation::new(Frame::TrueEclipticOfDate, t)
            .apply(&s)
            .spherical()
            .latitude_deg;
        let Spherical {
            longitude_deg: ra,
            latitude_deg: dec,
            ..
        } = FrameRotation::new(Frame::TrueEquatorOfDate, t)
            .apply(&s)
            .spherical();
        let lon_z = eph
            .star_longitude(&star, t, zodiac(o))
            .map_err(|e| e.to_string())?;
        if o.csv {
            out!(
                "{},{q},{lon_z:.6},{lat:.6},{ra:.6},{dec:.6},{vmag:.2}",
                fmt_time(t, o.tz_h)
            );
            continue;
        }
        out!("{q}  (V {vmag:.2})");
        out!(
            "  longitude  {:>16}  {}",
            fmt_deg(lon_z, o),
            fmt_sign(lon_z, o)
        );
        out!("  latitude   {:>16}", fmt_deg(lat, o));
        out!("  RA         {:>16}", fmt_hms(ra / 15.0, o));
        out!("  Dec        {:>16}", fmt_deg(dec, o));
        let c = constellations::find(star.ra_deg, star.dec_deg).map_err(|e| e.to_string())?;
        out!("  in         {:>16}", c.name);
    }
    Ok(())
}
