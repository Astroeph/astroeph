//! Formatting helpers: degrees ↔ degrees-minutes-seconds, zodiac sign
//! of a longitude, day of the week.

use crate::{Error, Result, Time};

/// The twelve zodiac signs, from 0° (Aries).
pub const SIGN_NAMES: [&str; 12] = [
    "Aries",
    "Taurus",
    "Gemini",
    "Cancer",
    "Leo",
    "Virgo",
    "Libra",
    "Scorpio",
    "Sagittarius",
    "Capricorn",
    "Aquarius",
    "Pisces",
];

/// Weekday names from Sunday.
pub const WEEKDAY_NAMES: [&str; 7] = [
    "Sunday",
    "Monday",
    "Tuesday",
    "Wednesday",
    "Thursday",
    "Friday",
    "Saturday",
];

/// An angle split into sign, degrees, minutes and seconds.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Dms {
    /// `-1` for negative angles, else `1`.
    pub sign: i8,
    /// Whole degrees.
    pub degrees: u32,
    /// Whole minutes, 0–59.
    pub minutes: u32,
    /// Seconds, `[0, 60)`, rounded to `decimals` places.
    pub seconds: f64,
}

impl Dms {
    /// Split `deg` into degrees, minutes and seconds, the seconds rounded
    /// to `decimals` places (0–9) with the carry propagated (59.9996″ → 1′).
    pub fn from_degrees(deg: f64, decimals: u32) -> Result<Dms> {
        if !deg.is_finite() {
            return Err(Error::NotFinite);
        }
        if decimals > 9 || deg.abs() > 1e9 {
            return Err(Error::OutOfRange("decimals 0–9, |degrees| < 1e9"));
        }
        let scale = 10f64.powi(decimals as i32);
        // Work in integer units of the last decimal of a second.
        let units = (deg.abs() * 3600.0 * scale).round();
        let per_min = 60.0 * scale;
        let per_deg = 3600.0 * scale;
        let d = (units / per_deg).floor();
        let rem = units - d * per_deg;
        let m = (rem / per_min).floor();
        let sec = (rem - m * per_min) / scale;
        Ok(Dms {
            sign: if deg < 0.0 && units > 0.0 { -1 } else { 1 },
            degrees: d as u32,
            minutes: m as u32,
            seconds: sec,
        })
    }
}

impl core::fmt::Display for Dms {
    fn fmt(&self, f: &mut core::fmt::Formatter<'_>) -> core::fmt::Result {
        let s = if self.sign < 0 { "-" } else { "" };
        let (mut degrees, mut minutes, mut seconds) = (self.degrees, self.minutes, self.seconds);
        // Seconds split with more than two decimals can round to 60 here.
        if seconds > 59.995 {
            seconds = 0.0;
            minutes += 1;
            if minutes == 60 {
                minutes = 0;
                degrees += 1;
            }
        }
        write!(f, "{s}{degrees}°{minutes:02}′{seconds:05.2}″")
    }
}

/// Where a longitude falls in the zodiac.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct ZodiacPosition {
    /// Sign index, 0 = Aries … 11 = Pisces.
    pub sign: usize,
    /// Degrees within the sign, `[0, 30)`.
    pub degrees_in_sign: f64,
}

/// Sign of an ecliptic longitude (degrees, any range; tropical or sidereal).
pub fn zodiac_sign(longitude_deg: f64) -> Result<ZodiacPosition> {
    if !longitude_deg.is_finite() {
        return Err(Error::NotFinite);
    }
    let l = longitude_deg.rem_euclid(360.0) % 360.0;
    let sign = ((l / 30.0).floor() as usize).min(11);
    Ok(ZodiacPosition {
        sign,
        degrees_in_sign: l - sign as f64 * 30.0,
    })
}

/// Day of the week of the civil date containing `t` at UTC offset
/// `utc_offset_hours` (e.g. 5.75 for Nepal): 0 = Sunday … 6 = Saturday.
/// Before 1961, when UTC begins, the date is that of UT1.
pub fn weekday(t: Time, utc_offset_hours: f64) -> Result<usize> {
    if !utc_offset_hours.is_finite() || utc_offset_hours.abs() > 24.0 {
        return Err(Error::OutOfRange("UTC offset"));
    }
    let d = t.to_local(utc_offset_hours)?;
    let jd = crate::time::date_to_jd(d.year, d.month, d.day, crate::Calendar::Gregorian)?;
    // JD of the local civil day's midnight; JD 2451544.5 (2000-01-01) was a
    // Saturday.
    let day = (jd - 0.5).round() as i64;
    Ok((day - 2_451_544 + 6).rem_euclid(7) as usize)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn dms_rounding_and_carry() {
        let d = Dms::from_degrees(23.0 + 59.0 / 60.0 + 59.9996 / 3600.0, 2).unwrap();
        assert_eq!((d.degrees, d.minutes), (24, 0));
        assert!(d.seconds.abs() < 1e-9);
        let d = Dms::from_degrees(-12.5, 0).unwrap();
        assert_eq!((d.sign, d.degrees, d.minutes), (-1, 12, 30));
        assert_eq!(
            format!("{}", Dms::from_degrees(1.0 / 3.0, 2).unwrap()),
            "0°20′00.00″"
        );
        assert!(Dms::from_degrees(f64::NAN, 0).is_err());
        // Split to four decimals but written with two: never 60 seconds.
        let deg = 29.0 + 59.0 / 60.0 + 59.9999 / 3600.0;
        let d = Dms::from_degrees(deg, 4).unwrap();
        assert_eq!((d.degrees, d.minutes, d.seconds), (29, 59, 59.9999));
        assert_eq!(format!("{d}"), "30°00′00.00″");
        let d = Dms::from_degrees(-12.0 - 59.994 / 3600.0, 3).unwrap();
        assert_eq!(format!("{d}"), "-12°00′59.99″");
    }

    #[test]
    fn zodiac_signs() {
        let z = zodiac_sign(0.0).unwrap();
        assert_eq!((z.sign, z.degrees_in_sign), (0, 0.0));
        let z = zodiac_sign(200.5).unwrap();
        assert_eq!((z.sign, z.degrees_in_sign), (6, 20.5));
        let z = zodiac_sign(-1e-9).unwrap();
        assert_eq!(SIGN_NAMES[z.sign], "Pisces");
        assert!(z.degrees_in_sign < 30.0);
        assert!(zodiac_sign(f64::NAN).is_err());
    }

    #[test]
    fn weekdays() {
        // 2000-01-01 12:00 UTC: Saturday. 2026-12-15: Tuesday.
        let t = Time::from_utc(2000, 1, 1, 12, 0, 0.0).unwrap();
        assert_eq!(weekday(t, 0.0).unwrap(), 6);
        let t = Time::from_utc(2026, 12, 15, 3, 0, 0.0).unwrap();
        assert_eq!(WEEKDAY_NAMES[weekday(t, 0.0).unwrap()], "Tuesday");
        // 20:00 UTC on Monday 14 Dec is already Tuesday in Nepal (+5:45).
        let t = Time::from_utc(2026, 12, 14, 20, 0, 0.0).unwrap();
        assert_eq!(weekday(t, 0.0).unwrap(), 1);
        assert_eq!(weekday(t, 5.75).unwrap(), 2);
        assert!(weekday(t, f64::NAN).is_err() && weekday(t, 24.5).is_err());
        // Before UTC began in 1961: 1950 January 1 was a Sunday, 1582
        // October 15 (the first day of the Gregorian calendar) a Friday.
        let noon = |y, m, d| {
            let jd = crate::time::date_to_jd(y, m, d, crate::Calendar::Gregorian).unwrap();
            Time::from_jd(crate::TimeScale::UT1, jd, 0.5).unwrap()
        };
        assert_eq!(weekday(noon(1950, 1, 1), 0.0).unwrap(), 0);
        assert_eq!(weekday(noon(1950, 1, 1), 13.0).unwrap(), 1);
        assert_eq!(weekday(noon(1582, 10, 15), 0.0).unwrap(), 5);
    }
}
