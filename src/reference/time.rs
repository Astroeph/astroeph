//! Time scales and calendar conversion.
//!
//! [`Time`] stores **Terrestrial Time (TT)** as a split Julian Date
//! `(jd1, jd2)`: `jd1` is the Julian Date of a midnight (always `n + 0.5`) and
//! `jd2` the fraction of the day in `[0, 1)`. Keeping the two parts separate
//! preserves about 10 microseconds of precision over ±20,000 years, where a
//! single `f64` Julian Date would only keep ~40 microseconds near the present
//! and much less far away.
//!
//! Supported scales:
//!
//! * **TT**, Terrestrial Time: the uniform time scale of an Earth clock.
//! * **TDB**, Barycentric Dynamical Time: the time argument of the JPL
//!   ephemerides (called `T_eph` by JPL). Differs from TT by < 2 ms.
//! * **UT1**: Earth-rotation time. `TT = UT1 + ΔT` (see [`crate::deltat`]).
//! * **UTC**: civil time, with leap seconds, defined from 1961.
//! * **TAI**: International Atomic Time, `TT = TAI + 32.184 s` exactly.
//!
//! Sources:
//! * Calendar ↔ day-number arithmetic: our own derivation from the calendar
//!   rules, in the March-based "era" form described by H. Hinnant,
//!   *chrono-Compatible Low-Level Date Algorithms* (public domain), extended
//!   to the Julian calendar. Checked against the examples in J. Meeus,
//!   *Astronomical Algorithms*, 2nd ed. (1998), ch. 7.
//! * TT − TAI = 32.184 s and TDB − TT: G. H. Kaplan, *The IAU Resolutions on
//!   Astronomical Reference Systems, Time Scales, and Earth Rotation Models*,
//!   USNO Circular 179 (2005), §2 and eq. 2.6.
//! * TAI − UTC: IERS Bulletin C (`Leap_Second.dat`) from 1972, and the
//!   1961–1971 offset-and-rate table published by the USNO/BIH.

use crate::deltat::{DeltaT, DeltaTModel};
use crate::{Error, Result};

/// Julian Date of J2000.0 (2000-01-01 12:00 TT).
pub const J2000: f64 = 2_451_545.0;
/// Seconds per day.
pub const SECONDS_PER_DAY: f64 = 86_400.0;
/// Days per Julian century.
pub const DAYS_PER_CENTURY: f64 = 36_525.0;
/// Offset between JD and MJD.
pub(crate) const MJD_OFFSET: f64 = 2_400_000.5;
/// TT − TAI in seconds (exact, by definition).
pub const TT_MINUS_TAI: f64 = 32.184;

/// Which calendar a year/month/day refers to.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Default)]
pub enum Calendar {
    /// Julian calendar before 1582-10-15 and Gregorian from then on, as used
    /// in most historical astronomy. (Julian 1582-10-04 is followed by
    /// Gregorian 1582-10-15; the dates in between do not exist.)
    #[default]
    Standard,
    /// Proleptic Gregorian calendar for all dates (ISO 8601 style).
    Gregorian,
    /// Proleptic Julian calendar for all dates.
    Julian,
}

/// A time scale for input and output.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum TimeScale {
    /// Terrestrial Time.
    TT,
    /// Barycentric Dynamical Time (the JPL ephemeris time argument).
    TDB,
    /// Universal Time UT1 (Earth rotation).
    UT1,
}

/// Floor division for i64.
fn div_floor(a: i64, b: i64) -> i64 {
    let q = a / b;
    if (a % b != 0) && ((a < 0) != (b < 0)) {
        q - 1
    } else {
        q
    }
}

/// Day of the March-based year (March 1 = 0) for month 1..=12, day 1..=31.
fn day_of_march_year(month: i64, day: i64) -> i64 {
    let mp = if month > 2 { month - 3 } else { month + 9 };
    (153 * mp + 2) / 5 + day - 1
}

fn days_in_month(year: i64, month: u32, cal: Calendar) -> u32 {
    let leap = match cal {
        Calendar::Julian => year.rem_euclid(4) == 0,
        _ => year.rem_euclid(4) == 0 && (year.rem_euclid(100) != 0 || year.rem_euclid(400) == 0),
    };
    match month {
        1 | 3 | 5 | 7 | 8 | 10 | 12 => 31,
        4 | 6 | 9 | 11 => 30,
        2 if leap => 29,
        _ => 28,
    }
}

/// Integer day number `jd0 − 0.5` (Julian Day Number of the date's noon) for
/// a proleptic calendar date. Does not validate.
fn jdn(year: i64, month: i64, day: i64, julian: bool) -> i64 {
    let y = if month <= 2 { year - 1 } else { year };
    let doy = day_of_march_year(month, day);
    if julian {
        // 4-year cycles of 1461 days; Julian 0000-03-01 is JDN 1721118.
        let era = div_floor(y, 4);
        let yoe = y - era * 4;
        era * 1461 + yoe * 365 + doy + 1_721_118
    } else {
        // 400-year cycles of 146097 days; Gregorian 0000-03-01 is JDN 1721120.
        let era = div_floor(y, 400);
        let yoe = y - era * 400;
        era * 146_097 + yoe * 365 + yoe / 4 - yoe / 100 + doy + 1_721_120
    }
}

/// First JDN of the Gregorian calendar under [`Calendar::Standard`]
/// (1582-10-15).
const GREGORIAN_START_JDN: i64 = 2_299_161;

/// Julian Date at 0h of a calendar date (year is astronomical: 1 BC = 0,
/// 2 BC = −1).
///
/// Returns an error for months outside 1–12, days that do not exist in that
/// month, and the ten skipped days of October 1582 under
/// [`Calendar::Standard`].
///
/// Example (Meeus, *Astronomical Algorithms*, ex. 7.a): 1957 October 4 at 0h
/// is JD 2436115.5.
pub fn date_to_jd(year: i32, month: u32, day: u32, cal: Calendar) -> Result<f64> {
    let y = i64::from(year);
    let julian = match cal {
        Calendar::Julian => true,
        Calendar::Gregorian => false,
        Calendar::Standard => (y, month, day) < (1582, 10, 15),
    };
    let rules = if julian {
        Calendar::Julian
    } else {
        Calendar::Gregorian
    };
    if !(1..=12).contains(&month) || day == 0 || day > days_in_month(y, month, rules) {
        return Err(Error::InvalidDate);
    }
    if cal == Calendar::Standard && (y, month, day) > (1582, 10, 4) && julian {
        return Err(Error::InvalidDate); // 1582-10-05 ..= 1582-10-14 never existed
    }
    let n = jdn(y, i64::from(month), i64::from(day), julian);
    Ok(n as f64 - 0.5)
}

/// Calendar date for a Julian Day Number (the noon of a day). An error if
/// the year does not fit an `i32`.
fn jdn_to_calendar(n: i64, cal: Calendar) -> Result<(i32, u32, u32)> {
    // More days than there are in 2³¹ years, and few enough to calculate with.
    if n.unsigned_abs() > 1_000_000_000_000 {
        return Err(Error::InvalidDate);
    }
    let julian = match cal {
        Calendar::Julian => true,
        Calendar::Gregorian => false,
        Calendar::Standard => n < GREGORIAN_START_JDN,
    };
    let (y, doy) = if julian {
        let d = n - 1_721_118;
        let era = div_floor(d, 1461);
        let doe = d - era * 1461; // 0..=1460
        let yoe = (doe / 365).min(3);
        (era * 4 + yoe, doe - yoe * 365)
    } else {
        let d = n - 1_721_120;
        let era = div_floor(d, 146_097);
        let doe = d - era * 146_097; // 0..=146096
        let yoe = (doe - doe / 1460 + doe / 36_524 - doe / 146_096) / 365;
        (era * 400 + yoe, doe - (365 * yoe + yoe / 4 - yoe / 100))
    };
    let mp = (5 * doy + 2) / 153;
    let day = doy - (153 * mp + 2) / 5 + 1;
    let month = if mp < 10 { mp + 3 } else { mp - 9 };
    let year = if month <= 2 { y + 1 } else { y };
    let year = i32::try_from(year).map_err(|_| Error::InvalidDate)?;
    Ok((year, month as u32, day as u32))
}

/// Converts a split Julian Date to a calendar date.
///
/// Returns an error if the date is not finite or is too far away to
/// represent.
pub fn jd_to_date(jd1: f64, jd2: f64, cal: Calendar) -> Result<Date> {
    let (d, f) = normalize(jd1, jd2)?;
    let n = (d + 0.5) as i64;
    let (year, month, day) = jdn_to_calendar(n, cal)?;
    Ok(Date {
        year,
        month,
        day,
        day_fraction: f,
    })
}

/// Splits `jd1 + jd2` into `(midnight JD, fraction in [0, 1))` without losing
/// precision.
fn normalize(jd1: f64, jd2: f64) -> Result<(f64, f64)> {
    if !jd1.is_finite() || !jd2.is_finite() {
        return Err(Error::NotFinite);
    }
    let a = jd1 - 0.5;
    let ai = a.floor();
    let b = (a - ai) + jd2;
    let bi = b.floor();
    let mut f = b - bi;
    let mut d = ai + bi + 0.5;
    if f >= 1.0 {
        // b - bi can round up to 1.0 for tiny negative b.
        f -= 1.0;
        d += 1.0;
    }
    if !d.is_finite() {
        return Err(Error::NotFinite); // two huge halves
    }
    Ok((d, f))
}

/// TDB − TT in seconds at TT Julian Date `jd1 + jd2`.
///
/// Source: Kaplan, USNO Circular 179 (2005), eq. 2.6 (after Fairhead &
/// Bretagnon 1990). Accurate to about 10 µs between 1600 and 2200; the
/// periodic terms remain the dominant part of the difference at all dates.
pub fn tdb_minus_tt(jd1: f64, jd2: f64) -> f64 {
    let t = ((jd1 - J2000) + jd2) / DAYS_PER_CENTURY;
    0.001657 * (628.3076 * t + 6.2401).sin()
        + 0.000022 * (575.3385 * t + 4.2970).sin()
        + 0.000014 * (1256.6152 * t + 6.1969).sin()
        + 0.000005 * (606.9777 * t + 4.0212).sin()
        + 0.000005 * (52.9691 * t + 0.4444).sin()
        + 0.000002 * (21.3299 * t + 5.5431).sin()
        + 0.000010 * t * (628.3076 * t + 4.2490).sin()
}

/// TAI − UTC table: `(MJD from which the row applies, offset s, reference MJD,
/// rate s/day)`. Rows before 1972 drift linearly; from 1972 the rate is 0 and
/// each row is a leap second.
///
/// Source: USNO/BIH TAI−UTC table (1961–1971) and IERS Bulletin C
/// `Leap_Second.dat` (1972 onwards; file issued July 2026, valid until
/// 2027-06-28, no leap second since 2017-01-01).
const TAI_UTC: &[(f64, f64, f64, f64)] = &[
    (37300.0, 1.422_818_0, 37300.0, 0.001_296),
    (37512.0, 1.372_818_0, 37300.0, 0.001_296),
    (37665.0, 1.845_858_0, 37665.0, 0.001_123_2),
    (38334.0, 1.945_858_0, 37665.0, 0.001_123_2),
    (38395.0, 3.240_130_0, 38761.0, 0.001_296),
    (38486.0, 3.340_130_0, 38761.0, 0.001_296),
    (38639.0, 3.440_130_0, 38761.0, 0.001_296),
    (38761.0, 3.540_130_0, 38761.0, 0.001_296),
    (38820.0, 3.640_130_0, 38761.0, 0.001_296),
    (38942.0, 3.740_130_0, 38761.0, 0.001_296),
    (39004.0, 3.840_130_0, 38761.0, 0.001_296),
    (39126.0, 4.313_170_0, 39126.0, 0.002_592),
    (39887.0, 4.213_170_0, 39126.0, 0.002_592),
    (41317.0, 10.0, 0.0, 0.0),
    (41499.0, 11.0, 0.0, 0.0),
    (41683.0, 12.0, 0.0, 0.0),
    (42048.0, 13.0, 0.0, 0.0),
    (42413.0, 14.0, 0.0, 0.0),
    (42778.0, 15.0, 0.0, 0.0),
    (43144.0, 16.0, 0.0, 0.0),
    (43509.0, 17.0, 0.0, 0.0),
    (43874.0, 18.0, 0.0, 0.0),
    (44239.0, 19.0, 0.0, 0.0),
    (44786.0, 20.0, 0.0, 0.0),
    (45151.0, 21.0, 0.0, 0.0),
    (45516.0, 22.0, 0.0, 0.0),
    (46247.0, 23.0, 0.0, 0.0),
    (47161.0, 24.0, 0.0, 0.0),
    (47892.0, 25.0, 0.0, 0.0),
    (48257.0, 26.0, 0.0, 0.0),
    (48804.0, 27.0, 0.0, 0.0),
    (49169.0, 28.0, 0.0, 0.0),
    (49534.0, 29.0, 0.0, 0.0),
    (50083.0, 30.0, 0.0, 0.0),
    (50630.0, 31.0, 0.0, 0.0),
    (51179.0, 32.0, 0.0, 0.0),
    (53736.0, 33.0, 0.0, 0.0),
    (54832.0, 34.0, 0.0, 0.0),
    (56109.0, 35.0, 0.0, 0.0),
    (57204.0, 36.0, 0.0, 0.0),
    (57754.0, 37.0, 0.0, 0.0),
];

/// TAI − UTC in seconds at a UTC Modified Julian Date.
///
/// Errors before 1961-01-01. After the last tabulated leap second the last
/// value is used: future leap seconds cannot be known in advance.
pub fn tai_minus_utc(mjd_utc: f64) -> Result<f64> {
    let (_, a, r, k) = tai_utc_row(mjd_utc)?;
    Ok(a + (mjd_utc - r) * k)
}

/// The row of [`TAI_UTC`] for a UTC Modified Julian Date.
fn tai_utc_row(mjd_utc: f64) -> Result<(f64, f64, f64, f64)> {
    let i = TAI_UTC.partition_point(|row| row.0 <= mjd_utc.floor());
    if i == 0 {
        return Err(Error::UtcOutOfRange);
    }
    Ok(TAI_UTC[i - 1])
}

/// A calendar date and clock time, as returned by [`Time::to_utc`] and
/// [`Time::to_local`].
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct DateTime {
    /// Gregorian year.
    pub year: i32,
    /// Month, 1–12.
    pub month: u32,
    /// Day of month, 1–31.
    pub day: u32,
    /// Hour, 0–23.
    pub hour: u32,
    /// Minute, 0–59.
    pub minute: u32,
    /// Second, `0 ≤ s < 60`, or up to 61 during a leap second (up to 60.11
    /// at the end of the days before 1972 on which UTC was put back a
    /// fraction of a second).
    pub second: f64,
}

/// The time from `start` to `end`.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct TimeSpan {
    /// First moment.
    pub start: Time,
    /// Last moment.
    pub end: Time,
}

/// A calendar date and how much of its day has passed.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Date {
    /// Astronomical year (1 BC = 0).
    pub year: i32,
    /// Month, 1–12.
    pub month: u32,
    /// Day of month, 1–31.
    pub day: u32,
    /// Fraction of the day since midnight, `[0, 1)`.
    pub day_fraction: f64,
}

/// A moment in time, stored as Terrestrial Time in split Julian Date form.
///
/// Construct with [`Time::from_utc`], [`Time::from_calendar`],
/// [`Time::from_jd`] or [`Time::from_tdb_seconds`]; read back in any scale.
#[derive(Debug, Clone, Copy, PartialEq, PartialOrd)]
pub struct Time {
    /// TT Julian Date of a midnight (`n + 0.5`).
    tt1: f64,
    /// Fraction of the TT day, `[0, 1)`.
    tt2: f64,
}

impl Time {
    /// J2000.0 = 2000-01-01 12:00:00 TT.
    pub const J2000: Time = Time {
        tt1: 2_451_544.5,
        tt2: 0.5,
    };

    fn from_tt_parts(jd1: f64, jd2: f64) -> Result<Time> {
        let (tt1, tt2) = normalize(jd1, jd2)?;
        Ok(Time { tt1, tt2 })
    }

    /// Creates a time from a split Julian Date `jd1 + jd2` in the given scale.
    ///
    /// Any split works (e.g. `(2451545.0, 0.25)` or `(2451545.25, 0.0)`);
    /// for best precision put the whole days in `jd1` and the fraction in
    /// `jd2`. For [`TimeScale::UT1`] the conversion uses
    /// [`Time::delta_t`].
    pub fn from_jd(scale: TimeScale, jd1: f64, jd2: f64) -> Result<Time> {
        let (d, f) = normalize(jd1, jd2)?;
        match scale {
            TimeScale::TT => Ok(Time { tt1: d, tt2: f }),
            TimeScale::TDB => {
                // TT = TDB − (TDB − TT); evaluating the small periodic
                // difference at TDB instead of TT changes it by < 1e-12 s.
                Time::from_tt_parts(d, f - tdb_minus_tt(d, f) / SECONDS_PER_DAY)
            }
            TimeScale::UT1 => Time::from_ut1_jd_with(d, f, &DeltaTModel::BUILT_IN),
        }
    }

    /// Creates a time from a split UT1 Julian Date with a ΔT model of your
    /// own ([`Time::from_jd`] uses the built-in one).
    pub fn from_ut1_jd_with(jd1: f64, jd2: f64, model: &DeltaTModel) -> Result<Time> {
        let (d, f) = normalize(jd1, jd2)?;
        // TT = UT1 + ΔT(TT): iterate so ΔT is evaluated at the TT
        // instant, which keeps UT1 → TT → UT1 consistent even in the
        // distant past where ΔT is days long and changes quickly.
        let mut dt = 0.0;
        for _ in 0..4 {
            dt = model
                .at_mjd((d - MJD_OFFSET) + f + dt / SECONDS_PER_DAY)
                .seconds;
        }
        Time::from_tt_parts(d, f + dt / SECONDS_PER_DAY)
    }

    /// Creates a time from TDB seconds past J2000 (the time argument used
    /// inside JPL SPK kernels, often called "ephemeris time", ET).
    pub fn from_tdb_seconds(seconds: f64) -> Result<Time> {
        if !seconds.is_finite() {
            return Err(Error::NotFinite);
        }
        let days = (seconds / SECONDS_PER_DAY).floor();
        let rem = seconds - days * SECONDS_PER_DAY;
        Time::from_jd(TimeScale::TDB, J2000 + days, rem / SECONDS_PER_DAY)
    }

    /// Creates a time from a calendar date and time of day in the given
    /// scale. `year` is astronomical (1 BC = 0). `second` may be fractional.
    #[allow(clippy::too_many_arguments)]
    pub fn from_calendar(
        scale: TimeScale,
        year: i32,
        month: u32,
        day: u32,
        hour: u32,
        minute: u32,
        second: f64,
        cal: Calendar,
    ) -> Result<Time> {
        if !second.is_finite() {
            return Err(Error::NotFinite);
        }
        if hour > 23 || minute > 59 || !(0.0..60.0).contains(&second) {
            return Err(Error::InvalidDate);
        }
        let jd0 = date_to_jd(year, month, day, cal)?;
        let secs = f64::from(hour * 3600 + minute * 60) + second;
        Time::from_jd(scale, jd0, secs / SECONDS_PER_DAY)
    }

    /// Creates a time from a UTC date and time (Gregorian calendar).
    ///
    /// UTC is defined from 1961-01-01; earlier dates return
    /// [`Error::UtcOutOfRange`] (use [`TimeScale::UT1`] for historical
    /// dates). During a positive leap second, `second` may be in `[60, 61)`.
    /// Before 1972 UTC was adjusted by 0.05 or 0.1 s instead: those days end
    /// that much after or before second 60.
    /// Future leap seconds are unknown, so for dates after the bundled table
    /// the last known TAI − UTC (37 s) is used.
    pub fn from_utc(
        year: i32,
        month: u32,
        day: u32,
        hour: u32,
        minute: u32,
        second: f64,
    ) -> Result<Time> {
        if !second.is_finite() {
            return Err(Error::NotFinite);
        }
        let jd0 = date_to_jd(year, month, day, Calendar::Gregorian)?;
        let mjd0 = jd0 - MJD_OFFSET;
        let day_len = utc_day_length(mjd0)?;
        let max_sec = 60.0 + (day_len - SECONDS_PER_DAY);
        let last_minute = hour == 23 && minute == 59;
        let limit = if last_minute { max_sec } else { 60.0 };
        if hour > 23 || minute > 59 || second < 0.0 || second >= limit {
            return Err(Error::InvalidDate);
        }
        let secs = f64::from(hour * 3600 + minute * 60) + second;
        // The offset drifts before 1972: evaluated at the instant itself, by
        // the row of this day also for the seconds after second 60.
        let (_, a, r, k) = tai_utc_row(mjd0)?;
        let tai_utc = a + (mjd0 + secs / SECONDS_PER_DAY - r) * k;
        Time::from_tt_parts(jd0, (secs + tai_utc + TT_MINUS_TAI) / SECONDS_PER_DAY)
    }

    /// Creates a time from the date and time on a local clock (Gregorian
    /// calendar) that is `utc_offset_hours` ahead of UTC: 5.75 for Nepal,
    /// −5.0 for New York in winter. Daylight saving time must already be in
    /// the offset; the library holds no time zone history.
    ///
    /// Before 1961, when UTC did not exist, the clock is taken to follow
    /// UT1 (as Greenwich Mean Time did), so old birth times work too.
    pub fn from_local(
        year: i32,
        month: u32,
        day: u32,
        hour: u32,
        minute: u32,
        second: f64,
        utc_offset_hours: f64,
    ) -> Result<Time> {
        let offset = offset_seconds(utc_offset_hours)?;
        if !second.is_finite() {
            return Err(Error::NotFinite);
        }
        if hour > 23 || minute > 59 || !(0.0..61.0).contains(&second) {
            return Err(Error::InvalidDate);
        }
        // A leap second is the one after UTC second 59, whatever the zone.
        let leap = if second >= 60.0 { 1.0 } else { 0.0 };
        let second = second - leap;
        let whole = second.floor();
        let midnight = date_to_jd(year, month, day, Calendar::Gregorian)?;
        let clock = i64::from(hour * 3600 + minute * 60) + whole as i64 - offset;
        let mut d = civil(midnight, clock, second - whole)?;
        if leap > 0.0 {
            if d.second < 59.0 {
                return Err(Error::InvalidDate);
            }
            d.second += leap;
        }
        match Time::from_utc(d.year, d.month, d.day, d.hour, d.minute, d.second) {
            Err(Error::UtcOutOfRange) => Time::from_calendar(
                TimeScale::UT1,
                d.year,
                d.month,
                d.day,
                d.hour,
                d.minute,
                d.second,
                Calendar::Gregorian,
            ),
            r => r,
        }
    }

    /// The date and time on a local clock `utc_offset_hours` ahead of UTC
    /// (Gregorian calendar); the reverse of [`Time::from_local`], including
    /// UT1 before 1961.
    pub fn to_local(&self, utc_offset_hours: f64) -> Result<DateTime> {
        let offset = offset_seconds(utc_offset_hours)?;
        match self.to_utc() {
            Ok(u) => {
                let leap = if u.second >= 60.0 { 1.0 } else { 0.0 };
                let second = u.second - leap;
                let midnight = date_to_jd(u.year, u.month, u.day, Calendar::Gregorian)?;
                let clock = i64::from(u.hour * 3600 + u.minute * 60) + second.floor() as i64;
                let mut d = civil(midnight, clock + offset, second - second.floor())?;
                d.second += leap;
                Ok(d)
            }
            Err(Error::UtcOutOfRange) => {
                let (midnight, fraction) = self.ut1_jd();
                // To the microsecond, so 30 s does not read 29.9999999 s.
                let s = (fraction * SECONDS_PER_DAY * 1e6).round() / 1e6;
                civil(
                    midnight,
                    (s.floor() as i64).saturating_add(offset),
                    s - s.floor(),
                )
            }
            Err(e) => Err(e),
        }
    }

    /// The current UTC time from the system clock (needs the `std` feature;
    /// not available on `wasm32-unknown-unknown`, where the clock panics).
    #[cfg(all(feature = "std", not(target_arch = "wasm32")))]
    pub fn now() -> Result<Time> {
        let d = std::time::SystemTime::now()
            .duration_since(std::time::UNIX_EPOCH)
            .map_err(|_| Error::InvalidDate)?;
        let secs = d.as_secs();
        let days = (secs / 86_400) as f64;
        let rem = (secs % 86_400) as f64 + f64::from(d.subsec_nanos()) * 1e-9;
        let mjd0 = 40587.0 + days;
        let tai_utc = tai_minus_utc(mjd0)?;
        Time::from_tt_parts(
            mjd0 + MJD_OFFSET,
            (rem + tai_utc + TT_MINUS_TAI) / SECONDS_PER_DAY,
        )
    }

    /// TT as a split Julian Date `(midnight JD, fraction)`.
    pub fn tt_jd(&self) -> (f64, f64) {
        (self.tt1, self.tt2)
    }

    /// TDB as a split Julian Date.
    pub fn tdb_jd(&self) -> (f64, f64) {
        (
            self.tt1,
            self.tt2 + tdb_minus_tt(self.tt1, self.tt2) / SECONDS_PER_DAY,
        )
    }

    /// TDB seconds past J2000: the time argument of JPL SPK kernels.
    pub fn tdb_seconds(&self) -> f64 {
        (self.tt1 - J2000) * SECONDS_PER_DAY
            + self.tt2 * SECONDS_PER_DAY
            + tdb_minus_tt(self.tt1, self.tt2)
    }

    /// Julian centuries of TT since J2000.0.
    pub fn tt_centuries(&self) -> f64 {
        ((self.tt1 - J2000) + self.tt2) / DAYS_PER_CENTURY
    }

    /// ΔT = TT − UT1 at this moment, with its uncertainty, from the built-in
    /// model ([`Engine::delta_t`](crate::Engine::delta_t) uses the engine's).
    pub fn delta_t(&self) -> DeltaT {
        DeltaTModel::BUILT_IN.at(*self)
    }

    /// UT1 as a split Julian Date, using [`Time::delta_t`].
    pub fn ut1_jd(&self) -> (f64, f64) {
        self.ut1_jd_with(&DeltaTModel::BUILT_IN)
    }

    /// UT1 as a split Julian Date, with a ΔT model of your own.
    pub fn ut1_jd_with(&self, model: &DeltaTModel) -> (f64, f64) {
        (
            self.tt1,
            self.tt2 - model.at(*self).seconds / SECONDS_PER_DAY,
        )
    }

    /// Returns this time shifted by `seconds` of TT.
    pub fn add_seconds(&self, seconds: f64) -> Result<Time> {
        Time::from_tt_parts(self.tt1, self.tt2 + seconds / SECONDS_PER_DAY)
    }

    /// Converts to a UTC date and time. Leap seconds come out as second 60.
    ///
    /// Errors before 1961-01-01.
    pub fn to_utc(&self) -> Result<DateTime> {
        // TAI as (midnight, seconds into that TT day).
        let tai_secs = self.tt2 * SECONDS_PER_DAY - TT_MINUS_TAI;
        let base_mjd = self.tt1 - MJD_OFFSET;
        // The UTC day is this TT day, or the one before (TAI is ahead of UTC).
        for k in [0.0, -1.0, 1.0] {
            let mjd0 = base_mjd + k;
            let Ok(start_offset) = tai_minus_utc(mjd0) else {
                continue;
            };
            // Seconds of TAI since this UTC day's midnight, and the TAI length
            // of the UTC day (86401 s on a leap-second day).
            let s = tai_secs - k * SECONDS_PER_DAY - start_offset;
            let tai_len = SECONDS_PER_DAY + tai_minus_utc(mjd0 + 1.0)? - start_offset;
            // Rounding can put midnight itself just before both days' range.
            if !(-1e-9..tai_len).contains(&s) {
                continue;
            }
            let s = s.max(0.0);
            // Before 1972 UTC seconds were stretched by the drift of that
            // day. A step at the end of the day (a leap second, or the
            // fractions of one before 1972) does not change their length.
            let utc_s = s * (SECONDS_PER_DAY / (SECONDS_PER_DAY + tai_utc_row(mjd0)?.3));
            // Round to the nanosecond so values like 59.9999999999 s do not
            // show up as the previous minute; carry into the next day if needed.
            let mut utc_s = (utc_s * 1e9).round() / 1e9;
            let mut mjd0 = mjd0;
            let utc_len = utc_day_length(mjd0)?;
            if utc_s >= utc_len {
                utc_s -= utc_len;
                mjd0 += 1.0;
            }
            let (year, month, day) =
                jdn_to_calendar((mjd0 + MJD_OFFSET + 0.5) as i64, Calendar::Gregorian)?;
            let (hour, minute, second) = if utc_s >= SECONDS_PER_DAY - 60.0 {
                (23, 59, utc_s - (SECONDS_PER_DAY - 60.0))
            } else {
                let h = (utc_s / 3600.0).floor();
                let m = ((utc_s - h * 3600.0) / 60.0).floor();
                (h as u32, m as u32, utc_s - h * 3600.0 - m * 60.0)
            };
            return Ok(DateTime {
                year,
                month,
                day,
                hour,
                minute,
                second,
            });
        }
        Err(Error::UtcOutOfRange)
    }
}

/// A zone offset in whole seconds.
fn offset_seconds(hours: f64) -> Result<i64> {
    if !hours.is_finite() {
        return Err(Error::NotFinite);
    }
    if hours.abs() > 24.0 {
        return Err(Error::OutOfRange("UTC offset must be within 24 hours"));
    }
    Ok((hours * 3600.0).round() as i64)
}

/// The Gregorian date and time `seconds + fraction` after the midnight with
/// Julian Date `midnight` (`seconds` may be negative or longer than a day).
fn civil(midnight: f64, seconds: i64, fraction: f64) -> Result<DateTime> {
    let jdn = ((midnight + 0.5).floor() as i64).saturating_add(seconds.div_euclid(86_400));
    let s = seconds.rem_euclid(86_400);
    let (year, month, day) = jdn_to_calendar(jdn, Calendar::Gregorian)?;
    Ok(DateTime {
        year,
        month,
        day,
        hour: (s / 3600) as u32,
        minute: (s % 3600 / 60) as u32,
        second: (s % 60) as f64 + fraction,
    })
}

/// Length of a UTC day in its own seconds: 86401 on a leap-second day,
/// 86400 ± a fraction where UTC was adjusted before 1972, otherwise 86400.
fn utc_day_length(mjd0: f64) -> Result<f64> {
    let drift = tai_utc_row(mjd0)?.3;
    let step = tai_minus_utc(mjd0 + 1.0)? - tai_minus_utc(mjd0)? - drift;
    Ok(SECONDS_PER_DAY + step)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn a_date_too_far_for_a_calendar_is_an_error() {
        // Found by fuzzing: the zone offset overflowed the count of seconds.
        for days in [1e14, -1e14, 5.7e250, -5.7e250] {
            let t = Time::from_jd(TimeScale::TT, 85.3, days).unwrap();
            for offset in [-24.0, 0.0, 24.0] {
                assert!(t.to_local(offset).is_err());
            }
        }
    }

    #[test]
    fn meeus_chapter7_examples() {
        // (year, month, day with fraction, calendar, JD) from Meeus ch. 7.
        let cases: &[(i32, u32, f64, Calendar, f64)] = &[
            (2000, 1, 1.5, Calendar::Standard, 2451545.0),
            (1999, 1, 1.0, Calendar::Standard, 2451179.5),
            (1987, 1, 27.0, Calendar::Standard, 2446822.5),
            (1987, 6, 19.5, Calendar::Standard, 2446966.0),
            (1988, 1, 27.0, Calendar::Standard, 2447187.5),
            (1988, 6, 19.5, Calendar::Standard, 2447332.0),
            (1900, 1, 1.0, Calendar::Standard, 2415020.5),
            (1600, 1, 1.0, Calendar::Standard, 2305447.5),
            (1600, 12, 31.0, Calendar::Standard, 2305812.5),
            (837, 4, 10.3, Calendar::Standard, 2026871.8),
            (-123, 12, 31.0, Calendar::Standard, 1676496.5),
            (-122, 1, 1.0, Calendar::Standard, 1676497.5),
            (-1000, 7, 12.5, Calendar::Standard, 1356001.0),
            (-1000, 2, 29.0, Calendar::Standard, 1355866.5),
            (-1001, 8, 17.9, Calendar::Standard, 1355671.4),
            (-4712, 1, 1.5, Calendar::Standard, 0.0),
            (1957, 10, 4.81, Calendar::Standard, 2436116.31),
            (333, 1, 27.5, Calendar::Standard, 1842713.0),
            (1582, 10, 4.0, Calendar::Standard, 2299159.5),
            (1582, 10, 15.0, Calendar::Standard, 2299160.5),
        ];
        for &(y, m, d, cal, want) in cases {
            let jd0 = date_to_jd(y, m, d.floor() as u32, cal).unwrap();
            let jd = jd0 + d.fract();
            assert!((jd - want).abs() < 1e-9, "{y}-{m}-{d}: {jd} vs {want}");
            let Date {
                year: yy,
                month: mm,
                day: dd,
                day_fraction: f,
            } = jd_to_date(jd0, d.fract(), cal).unwrap();
            assert_eq!((yy, mm, dd), (y, m, d.floor() as u32));
            assert!((f - d.fract()).abs() < 1e-9);
        }
    }

    #[test]
    fn invalid_dates_rejected() {
        assert_eq!(
            date_to_jd(2023, 2, 29, Calendar::Gregorian),
            Err(Error::InvalidDate)
        );
        assert!(date_to_jd(1900, 2, 29, Calendar::Julian).is_ok());
        assert!(date_to_jd(1900, 2, 29, Calendar::Gregorian).is_err());
        assert_eq!(
            date_to_jd(1582, 10, 10, Calendar::Standard),
            Err(Error::InvalidDate)
        );
        assert!(date_to_jd(1582, 10, 10, Calendar::Gregorian).is_ok());
        assert!(date_to_jd(2000, 13, 1, Calendar::Standard).is_err());
        assert!(date_to_jd(2000, 4, 31, Calendar::Standard).is_err());
        assert!(Time::from_jd(TimeScale::TT, f64::NAN, 0.0).is_err());
    }

    #[test]
    fn round_trip_every_day_over_30000_years() {
        for cal in [Calendar::Standard, Calendar::Gregorian, Calendar::Julian] {
            let start = date_to_jd(-13200, 1, 1, cal).unwrap();
            let end = date_to_jd(17191, 12, 31, cal).unwrap();
            let mut jd0 = start;
            let mut prev = (i32::MIN, 0, 0);
            while jd0 <= end {
                let Date {
                    year: y,
                    month: m,
                    day: d,
                    ..
                } = jd_to_date(jd0, 0.0, cal).unwrap();
                assert_eq!(date_to_jd(y, m, d, cal).unwrap(), jd0);
                assert!((y, m, d) > prev, "dates must increase");
                prev = (y, m, d);
                jd0 += 1.0;
            }
        }
    }

    #[test]
    fn split_jd_precision_and_round_trip() {
        // A time far from J2000 keeps sub-microsecond precision.
        for &jd in &[-3_100_000.5, 0.5, 2_451_544.5, 7_000_000.5] {
            for &frac in &[0.0, 1e-9, 0.123_456_789_012, 0.999_999_999] {
                let t = Time::from_jd(TimeScale::TT, jd, frac).unwrap();
                let (a, b) = t.tt_jd();
                assert_eq!(a, jd);
                assert!(((b - frac) * SECONDS_PER_DAY).abs() < 1e-6);
                let (d1, d2) = t.tdb_jd();
                let back = Time::from_jd(TimeScale::TDB, d1, d2).unwrap();
                let dt = ((back.tt1 - t.tt1) + (back.tt2 - t.tt2)) * SECONDS_PER_DAY;
                assert!(dt.abs() < 1e-6, "TDB round trip {dt} s");
                // UT1 round trip (ΔT evaluated at slightly different instants).
                let (u1, u2) = t.ut1_jd();
                let back = Time::from_jd(TimeScale::UT1, u1, u2).unwrap();
                let dt = ((back.tt1 - t.tt1) + (back.tt2 - t.tt2)) * SECONDS_PER_DAY;
                assert!(dt.abs() < 1e-3, "UT1 round trip {dt} s at {jd}");
            }
        }
    }

    #[test]
    fn tdb_seconds_matches_definition() {
        assert!(Time::J2000.tdb_seconds().abs() < 0.002);
        let t = Time::from_tdb_seconds(1.0e9).unwrap();
        assert!((t.tdb_seconds() - 1.0e9).abs() < 1e-6);
        let t = Time::from_tdb_seconds(-4.0e11).unwrap();
        assert!((t.tdb_seconds() + 4.0e11).abs() < 1e-3);
    }

    #[test]
    fn tdb_minus_tt_amplitude() {
        let mut max: f64 = 0.0;
        for i in 0..3650 {
            max = max.max(tdb_minus_tt(J2000, i as f64 * 0.1).abs());
        }
        assert!(max > 0.0016 && max < 0.0017, "{max}");
    }

    /// Midnight reached by adding seconds can lie a rounding error before
    /// it, in neither day.
    #[test]
    fn utc_midnights_after_adding_days() {
        let mut failed = 0;
        for year in [1961, 1965, 1972, 2017, 2026, 2150] {
            let start = Time::from_utc(year, 1, 1, 0, 0, 0.0).unwrap();
            for days in 1..=700 {
                let t = start
                    .add_seconds(f64::from(days) * SECONDS_PER_DAY)
                    .unwrap();
                let ok = t.to_utc().is_ok_and(|d| {
                    let s = f64::from(d.hour * 3600 + d.minute * 60) + d.second;
                    // Leap seconds and the stretched seconds before 1972.
                    s.min((SECONDS_PER_DAY - s).abs()) < 3.0
                });
                failed += u32::from(!ok);
            }
        }
        assert_eq!(failed, 0);
    }

    /// The days before 1972 at whose end UTC was adjusted: the step is no
    /// part of the length of their seconds.
    #[test]
    fn utc_days_with_a_step() {
        let mut steps = 0;
        for w in TAI_UTC.windows(2).filter(|w| w[0].3 != 0.0) {
            let mjd0 = w[1].0 - 1.0;
            let step = utc_day_length(mjd0).unwrap() - SECONDS_PER_DAY;
            // The rate alone changed on 1962-01-01 and 1966-01-01.
            steps += i32::from(step.abs() > 0.01);
            let d = jd_to_date(mjd0 + MJD_OFFSET, 0.0, Calendar::Gregorian).unwrap();
            let trip = |h, mi, s: f64| {
                let u = Time::from_utc(d.year, d.month, d.day, h, mi, s)?.to_utc()?;
                assert_eq!(
                    (u.day, u.hour, u.minute),
                    (d.day, h, mi),
                    "{d:?} {s}: {u:?}"
                );
                assert!((u.second - s).abs() < 1e-7, "{d:?} {h}:{mi}:{s}: {u:?}");
                Ok::<(), Error>(())
            };
            trip(0, 0, 0.0).unwrap();
            trip(12, 0, 0.0).unwrap();
            trip(23, 59, 59.9 + step.min(0.0)).unwrap();
            // The last moment of the day exists, what follows does not.
            trip(23, 59, 60.0 + step - 0.001).unwrap();
            assert_eq!(trip(23, 59, 60.0 + step + 0.001), Err(Error::InvalidDate));
        }
        assert_eq!(steps, 10);
    }

    #[test]
    fn dates_too_far_away_are_errors() {
        for jd in [-1e19, 1e19, 9e11, -9e11, 1e300] {
            assert_eq!(
                jd_to_date(jd, 0.0, Calendar::Gregorian),
                Err(Error::InvalidDate)
            );
            let t = Time::from_jd(TimeScale::TT, jd, 0.0).unwrap();
            assert_eq!(t.to_local(5.75), Err(Error::InvalidDate), "{jd}");
        }
        let far = date_to_jd(i32::MAX, 12, 31, Calendar::Gregorian).unwrap();
        let d = jd_to_date(far, 0.0, Calendar::Gregorian).unwrap();
        assert_eq!((d.year, d.month, d.day), (i32::MAX, 12, 31));
        assert_eq!(
            Time::from_jd(TimeScale::TT, 1.5e308, 1.5e308),
            Err(Error::NotFinite)
        );
    }

    #[test]
    fn utc_conversions() {
        // 2017-01-01 00:00:00 UTC: TAI − UTC = 37 s → TT = UTC + 69.184 s.
        let t = Time::from_utc(2017, 1, 1, 0, 0, 0.0).unwrap();
        let (a, b) = t.tt_jd();
        assert_eq!(a, 2457754.5);
        assert!((b * SECONDS_PER_DAY - 69.184).abs() < 1e-6);
        // The leap second 2016-12-31 23:59:60 exists and is 1 s before.
        let leap = Time::from_utc(2016, 12, 31, 23, 59, 60.0).unwrap();
        let gap = ((t.tt1 - leap.tt1) + (t.tt2 - leap.tt2)) * SECONDS_PER_DAY;
        assert!((gap - 1.0).abs() < 1e-6, "{gap}");
        // ...but not on an ordinary day.
        assert!(Time::from_utc(2016, 12, 30, 23, 59, 60.0).is_err());
        // Round trips, including the leap second itself.
        for (y, mo, d, h, mi, s) in [
            (2016, 12, 31, 23, 59, 60.5),
            (2016, 12, 31, 23, 59, 59.25),
            (2017, 1, 1, 0, 0, 0.0),
            (1999, 6, 15, 12, 34, 56.789),
            (1965, 3, 1, 6, 0, 0.0),
            (2040, 1, 1, 0, 0, 0.0),
        ] {
            let u = Time::from_utc(y, mo, d, h, mi, s)
                .unwrap()
                .to_utc()
                .unwrap();
            assert_eq!(
                (u.year, u.month, u.day, u.hour, u.minute),
                (y, mo, d, h, mi)
            );
            assert!((u.second - s).abs() < 1e-5, "{u:?}");
        }
        assert_eq!(
            Time::from_utc(1950, 1, 1, 0, 0, 0.0),
            Err(Error::UtcOutOfRange)
        );
    }
}
