//! Formatting for the terminal and for CSV: times, time zones, angles and
//! zodiac signs.

use crate::Res;
use crate::args::Opts;
use astroeph::format::{self, SIGN_NAMES};
use astroeph::time::{Calendar, jd_to_date};
use astroeph::{Time, Zodiac};

/// A time as local clock time (UTC from 1961, UT1 before).
pub fn fmt_time(t: Time, tz_h: f64) -> String {
    // + 0.5 s so the floor below rounds to the nearest second.
    let Ok(t) = t.add_seconds(tz_h * 3600.0 + 0.5) else {
        return "?".into();
    };
    let zone = if tz_h == 0.0 {
        "UT".to_string()
    } else {
        fmt_tz(tz_h)
    };
    if let Ok(u) = t.to_utc() {
        let s = u.second.floor();
        return format!(
            "{:04}-{:02}-{:02} {:02}:{:02}:{:02} {zone}",
            u.year, u.month, u.day, u.hour, u.minute, s as u32
        );
    }
    let (a, b) = t.ut1_jd();
    let cal = if a + b < 2_299_160.5 {
        Calendar::Julian
    } else {
        Calendar::Gregorian
    };
    match jd_to_date(a, b, cal) {
        Ok(date) => {
            let (y, m, d) = (date.year, date.month, date.day);
            let secs = (date.day_fraction * 86_400.0).floor() as u32;
            let mark = if matches!(cal, Calendar::Julian) {
                " (Julian)"
            } else {
                ""
            };
            format!(
                "{y}-{m:02}-{d:02} {:02}:{:02}:{:02} {zone}{mark}",
                secs / 3600,
                secs / 60 % 60,
                secs % 60
            )
        }
        Err(_) => "?".into(),
    }
}

pub fn fmt_tz(h: f64) -> String {
    let m = (h.abs() * 60.0).round() as u32;
    format!(
        "{}{:02}:{:02}",
        if h < 0.0 { '-' } else { '+' },
        m / 60,
        m % 60
    )
}

/// `d`, or 0 where it would round up to a full circle at a precision of
/// `unit`.
pub fn below_360(d: f64, unit: f64) -> f64 {
    if d >= 360.0 - 0.5 * unit { 0.0 } else { d }
}

pub fn fmt_deg(d: f64, o: &Opts) -> String {
    if o.dec || o.csv {
        return format!("{:.6}", below_360(d, 1e-6));
    }
    let d = below_360(d, 0.01 / 3600.0);
    format::Dms::from_degrees(d, 2).map_or("?".into(), |x| x.to_string())
}

pub fn fmt_sign(lon: f64, o: &Opts) -> String {
    let Ok(z) = format::zodiac_sign(lon) else {
        return "?".into();
    };
    let decimal = o.dec || o.csv;
    let (mut in_sign, mut sign) = (z.degrees_in_sign, z.sign);
    // What rounds up to 30° is 0° of the next sign.
    let unit = if decimal { 1e-4 } else { 1.0 / 3600.0 };
    if in_sign >= 30.0 - 0.5 * unit {
        (in_sign, sign) = (0.0, (sign + 1) % 12);
    }
    let in_sign = if decimal {
        format!("{in_sign:.4}")
    } else {
        let secs = (in_sign * 3600.0).round() as u32;
        format!("{:2}°{:02}′{:02}″", secs / 3600, secs / 60 % 60, secs % 60)
    };
    format!("{in_sign} {}", &SIGN_NAMES[sign][..3])
}

pub fn zodiac(o: &Opts) -> Zodiac {
    o.sid.map_or(Zodiac::Tropical, Zodiac::Sidereal)
}

pub fn header(o: &Opts, t: Time) -> Res<()> {
    if o.csv {
        return Ok(());
    }
    let z = match o.sid {
        Some(a) => {
            let v = a.value(t).map_err(|e| e.to_string())?;
            format!("sidereal, {} = {}", a.name(), fmt_deg(v.true_deg, o))
        }
        None => "tropical".into(),
    };
    let dt = t.delta_t();
    out!("{}   ({z}; ΔT {:.1} s)", fmt_time(t, o.tz_h), dt.seconds);
    Ok(())
}

pub fn fmt_hms(h: f64, o: &Opts) -> String {
    // What rounds up to 24 h is 0 h.
    let decimal = o.dec || o.csv;
    let unit = if decimal { 1e-6 } else { 0.01 / 3600.0 };
    let h = if h >= 24.0 - 0.5 * unit { 0.0 } else { h };
    if decimal {
        return format!("{h:.6}h");
    }
    let s = (h * 3600.0 * 100.0).round() / 100.0;
    let (hh, mm, ss) = ((s / 3600.0).floor(), (s / 60.0).floor() % 60.0, s % 60.0);
    format!("{hh:02}h{mm:02}m{ss:05.2}s")
}
