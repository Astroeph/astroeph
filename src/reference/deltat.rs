//! ΔT = TT − UT1: the difference between uniform time and Earth-rotation time.
//!
//! ΔT is needed whenever a time given in civil/rotation time (UT1, or UTC for
//! anything that depends on Earth's orientation) has to be turned into the
//! uniform time scale (TT/TDB) that the ephemeris uses. It cannot be computed
//! from theory; it is measured, or estimated where it cannot be measured.
//!
//! This module combines three sources and **always reports an uncertainty**:
//!
//! 1. **1962 – present: measured.** Monthly values derived from the IERS
//!    EOP 20 C04 series: `ΔT = 32.184 s + (TAI−UTC) − (UT1−UTC)`, interpolated
//!    linearly. Error from monthly sampling is a few milliseconds.
//! 2. **Before 1962: historical model.** The piecewise polynomials of
//!    F. Espenak and J. Meeus, *Five Millennium Canon of Solar Eclipses:
//!    −1999 to +3000*, NASA/TP-2006-214141 (2006), based on
//!    L. V. Morrison & F. R. Stephenson, *J. Hist. Astron.* 35 (2004) 327–336.
//!    Outside −500…+1600 this is the long-term parabola `−20 + 32u²`,
//!    `u = (year − 1820)/100`.
//! 3. **After the last measurement: prediction.** Starts at the last measured
//!    value and blends into the long-term Espenak–Meeus/Morrison–Stephenson
//!    model over 100 years.
//!
//! ## Uncertainty
//!
//! * Measured: 0.01 s (covers monthly interpolation).
//! * Historical: 0.5 s after 1820; before that `max(0.5 s, 0.8·u²)` with
//!   `u = (year − 1820)/100`. The `0.8u²`
//!   form approximates the standard errors of Morrison & Stephenson (2004);
//!   0.5 s covers the polynomial fit in the telescopic era.
//! * Prediction: `0.3 s × (years after last measurement)` plus the long-term
//!   term `0.8u²`. **This is an engineering estimate, not a published value**:
//!   ΔT forecasts have historically drifted by several seconds per decade.

use crate::generated::deltat_table::MEASURED;
use crate::{Error, Result, Time};

/// Where a ΔT value came from.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
#[non_exhaustive]
pub enum DeltaTSource {
    /// Interpolated from IERS measurements (1962 to the end of the bundled table).
    Measured,
    /// Espenak–Meeus / Morrison–Stephenson model of historical observations.
    HistoricalModel,
    /// Extrapolation beyond the last measurement.
    Prediction,
    /// A fixed value, from [`DeltaTModel::fixed`].
    User,
}

/// A ΔT value with its estimated 1-sigma uncertainty.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct DeltaT {
    /// ΔT = TT − UT1, in seconds.
    pub seconds: f64,
    /// Estimated 1-sigma uncertainty of `seconds`, in seconds.
    pub uncertainty_seconds: f64,
    /// Which model produced the value.
    pub source: DeltaTSource,
}

/// Lunar tidal acceleration of the built-in historical ΔT, ″/cy²
/// (Morrison & Stephenson 2004).
pub const TIDAL_ACCELERATION: f64 = -26.0;

/// How ΔT is found. The default is the built-in model; another one can be
/// given to an [`Engine`](crate::Engine::set_delta_t_model), whose sunrises,
/// houses, eclipses and so on then all use it.
#[derive(Debug, Clone, Copy, PartialEq, Default)]
pub struct DeltaTModel {
    fixed_seconds: Option<f64>,
    tidal_acceleration: Option<f64>,
}

impl DeltaTModel {
    /// The built-in model: measurements, history and prediction.
    pub const BUILT_IN: DeltaTModel = DeltaTModel {
        fixed_seconds: None,
        tidal_acceleration: None,
    };

    /// The same ΔT (seconds) at every time, to reproduce another source's
    /// predictions or to apply a newer IERS value. Error for a non-finite
    /// value or `|ΔT| > 10⁶ s`.
    pub fn fixed(seconds: f64) -> Result<DeltaTModel> {
        if !(seconds.is_finite() && seconds.abs() <= 1e6) {
            return Err(Error::OutOfRange("ΔT must be finite, |ΔT| ≤ 1e6 s"));
        }
        Ok(DeltaTModel {
            fixed_seconds: Some(seconds),
            ..DeltaTModel::BUILT_IN
        })
    }

    /// The built-in model with ΔT before 1955 adjusted to another tidal
    /// acceleration of the Moon (″ per century², e.g. −25.858; the model as
    /// published has [`TIDAL_ACCELERATION`]).
    ///
    /// Ancient ΔT is derived from eclipse records with an assumed tidal
    /// acceleration; another value changes it by
    /// `−0.91072 (ṅ + 26.0) ((year − 1955) / 100)²` seconds (F. Espenak,
    /// "Polynomial Expressions for Delta T", NASA GSFC eclipse web site). The
    /// effect is far below the uncertainty of ΔT itself; use it to reproduce
    /// another source. Error unless the value is between −40 and −10.
    pub fn with_tidal_acceleration(arcsec_per_century2: f64) -> Result<DeltaTModel> {
        if !(-40.0..=-10.0).contains(&arcsec_per_century2) {
            return Err(Error::OutOfRange(
                "tidal acceleration must be between -40 and -10 arcsec/cy²",
            ));
        }
        Ok(DeltaTModel {
            tidal_acceleration: Some(arcsec_per_century2),
            ..DeltaTModel::BUILT_IN
        })
    }

    /// ΔT at `t`.
    pub fn at(&self, t: Time) -> DeltaT {
        let (a, b) = t.tt_jd();
        self.at_mjd((a - crate::time::MJD_OFFSET) + b)
    }

    /// ΔT for a moment given as a Modified Julian Date (JD − 2400000.5).
    ///
    /// The argument may be in TT or UT: ΔT changes by well under a millisecond
    /// over the ~70 s difference between them.
    pub(crate) fn at_mjd(&self, mjd: f64) -> DeltaT {
        match self.fixed_seconds {
            Some(seconds) => DeltaT {
                seconds,
                uncertainty_seconds: 0.0,
                source: DeltaTSource::User,
            },
            None => built_in(mjd, self.tidal_acceleration),
        }
    }
}

/// Change of ΔT (s) at `year` for another tidal acceleration.
fn tidal_correction(year: f64, tidal_acceleration: Option<f64>) -> f64 {
    match tidal_acceleration {
        Some(n) if year < 1955.0 => {
            let u = (year - 1955.0) / 100.0;
            -0.91072 * (n - TIDAL_ACCELERATION) * u * u
        }
        _ => 0.0,
    }
}

/// Modified Julian Date (TT or UT, the difference does not matter at this
/// precision) to decimal Gregorian year, using the mean Julian year.
fn mjd_to_year(mjd: f64) -> f64 {
    2000.0 + (mjd - 51544.5) / 365.25
}

fn built_in(mjd: f64, tidal_acceleration: Option<f64>) -> DeltaT {
    let (first, last) = (MEASURED[0], MEASURED[MEASURED.len() - 1]);
    let year = mjd_to_year(mjd);
    if mjd < f64::from(first.0) {
        return DeltaT {
            seconds: espenak_meeus(year) + tidal_correction(year, tidal_acceleration),
            uncertainty_seconds: historical_sigma(year),
            source: DeltaTSource::HistoricalModel,
        };
    }
    if mjd >= f64::from(last.0) {
        let y0 = mjd_to_year(f64::from(last.0));
        let dt0 = f64::from(last.1) * 1e-4;
        let years = year - y0;
        // Offset that makes the long-term model match the last measurement,
        // fading out linearly over 100 years.
        let offset = dt0 - espenak_meeus(y0);
        let fade = (1.0 - years / 100.0).max(0.0);
        let u = (year - 1820.0) / 100.0;
        return DeltaT {
            seconds: espenak_meeus(year) + offset * fade,
            uncertainty_seconds: 0.01 + 0.3 * years + 0.8 * u * u * (1.0 - fade),
            source: DeltaTSource::Prediction,
        };
    }
    // Binary search for the bracketing pair of monthly samples.
    let i = MEASURED.partition_point(|&(m, _)| f64::from(m) <= mjd) - 1;
    let (m0, v0) = MEASURED[i];
    let (m1, v1) = MEASURED[i + 1];
    let f = (mjd - f64::from(m0)) / f64::from(m1 - m0);
    DeltaT {
        seconds: (f64::from(v0) + f * f64::from(v1 - v0)) * 1e-4,
        uncertainty_seconds: 0.01,
        source: DeltaTSource::Measured,
    }
}

/// The last MJD covered by measured ΔT data bundled in this build.
pub fn measured_until_mjd() -> f64 {
    f64::from(MEASURED[MEASURED.len() - 1].0)
}

fn historical_sigma(year: f64) -> f64 {
    if year >= 1820.0 {
        return 0.5;
    }
    let u = (year - 1820.0) / 100.0;
    (0.8 * u * u).max(0.5)
}

/// Espenak & Meeus (2006) piecewise polynomial ΔT in seconds, for a decimal
/// year (e.g. 1900.5).
///
/// Source: F. Espenak, J. Meeus, NASA/TP-2006-214141, "Polynomial expressions
/// for Delta T". The 2005–2050 and 2050–2150 pieces are their predictions; this
/// crate only uses them as the long-term target of the ΔT forecast.
pub fn espenak_meeus(y: f64) -> f64 {
    let p = |t: f64, c: &[f64]| c.iter().rev().fold(0.0, |acc, &k| acc * t + k);
    if y < -500.0 {
        let u = (y - 1820.0) / 100.0;
        -20.0 + 32.0 * u * u
    } else if y < 500.0 {
        p(
            y / 100.0,
            &[
                10583.6,
                -1014.41,
                33.78311,
                -5.952053,
                -0.1798452,
                0.022174192,
                0.0090316521,
            ],
        )
    } else if y < 1600.0 {
        p(
            (y - 1000.0) / 100.0,
            &[
                1574.2,
                -556.01,
                71.23472,
                0.319781,
                -0.8503463,
                -0.005050998,
                0.0083572073,
            ],
        )
    } else if y < 1700.0 {
        p(y - 1600.0, &[120.0, -0.9808, -0.01532, 1.0 / 7129.0])
    } else if y < 1800.0 {
        p(
            y - 1700.0,
            &[8.83, 0.1603, -0.0059285, 0.00013336, -1.0 / 1_174_000.0],
        )
    } else if y < 1860.0 {
        p(
            y - 1800.0,
            &[
                13.72,
                -0.332447,
                0.0068612,
                0.0041116,
                -0.00037436,
                0.0000121272,
                -0.0000001699,
                0.000000000875,
            ],
        )
    } else if y < 1900.0 {
        p(
            y - 1860.0,
            &[
                7.62,
                0.5737,
                -0.251754,
                0.01680668,
                -0.0004473624,
                1.0 / 233_174.0,
            ],
        )
    } else if y < 1920.0 {
        p(
            y - 1900.0,
            &[-2.79, 1.494119, -0.0598939, 0.0061966, -0.000197],
        )
    } else if y < 1941.0 {
        p(y - 1920.0, &[21.20, 0.84493, -0.076100, 0.0020936])
    } else if y < 1961.0 {
        p(y - 1950.0, &[29.07, 0.407, -1.0 / 233.0, 1.0 / 2547.0])
    } else if y < 1986.0 {
        p(y - 1975.0, &[45.45, 1.067, -1.0 / 260.0, -1.0 / 718.0])
    } else if y < 2005.0 {
        p(
            y - 2000.0,
            &[
                63.86,
                0.3345,
                -0.060374,
                0.0017275,
                0.000651814,
                0.00002373599,
            ],
        )
    } else if y < 2050.0 {
        p(y - 2000.0, &[62.92, 0.32217, 0.005589])
    } else if y < 2150.0 {
        let u = (y - 1820.0) / 100.0;
        -20.0 + 32.0 * u * u - 0.5628 * (2150.0 - y)
    } else {
        let u = (y - 1820.0) / 100.0;
        -20.0 + 32.0 * u * u
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn mjd_of_year(y: f64) -> f64 {
        51544.5 + (y - 2000.0) * 365.25
    }

    #[test]
    fn measured_values() {
        // IERS: ΔT on 2017-01-01 (after the last leap second) is close to 68.59 s,
        // and on 2000-01-01 close to 63.83 s.
        let d = DeltaTModel::BUILT_IN.at_mjd(57754.0);
        assert_eq!(d.source, DeltaTSource::Measured);
        assert!((d.seconds - 68.59).abs() < 0.02, "{}", d.seconds);
        let d = DeltaTModel::BUILT_IN.at_mjd(51544.0);
        assert!((d.seconds - 63.83).abs() < 0.02, "{}", d.seconds);
    }

    #[test]
    fn model_continuity_at_piece_boundaries() {
        // The published pieces join to within about a second.
        for b in [
            -500.0, 500.0, 1600.0, 1700.0, 1800.0, 1860.0, 1900.0, 1920.0, 1941.0, 1961.0, 1986.0,
            2005.0, 2050.0, 2150.0,
        ] {
            let jump = espenak_meeus(b - 1e-9) - espenak_meeus(b);
            assert!(jump.abs() < 2.0, "jump {jump} s at {b}");
        }
    }

    #[test]
    fn model_spot_values() {
        // Values from the Espenak–Meeus tables: 1900 ≈ −2.8 s, 1800 ≈ 13.7 s,
        // 1000 ≈ 1574 s, 0 ≈ 10584 s.
        assert!((espenak_meeus(1900.0) + 2.79).abs() < 0.01);
        assert!((espenak_meeus(1800.0) - 13.72).abs() < 0.01);
        assert!((espenak_meeus(1000.0) - 1574.2).abs() < 0.01);
        assert!((espenak_meeus(0.0) - 10583.6).abs() < 0.01);
    }

    #[test]
    fn joins_and_grows_uncertainty() {
        // Historical model meets measurements smoothly at 1962.
        let before = DeltaTModel::BUILT_IN.at_mjd(f64::from(MEASURED[0].0) - 0.001);
        let after = DeltaTModel::BUILT_IN.at_mjd(f64::from(MEASURED[0].0));
        assert!((before.seconds - after.seconds).abs() < 0.1);
        // Prediction starts at the last measurement.
        let end = measured_until_mjd();
        let p = DeltaTModel::BUILT_IN.at_mjd(end + 0.001);
        assert_eq!(p.source, DeltaTSource::Prediction);
        assert!((p.seconds - f64::from(MEASURED[MEASURED.len() - 1].1) * 1e-4).abs() < 0.01);
        // Uncertainty grows into the past and the future.
        assert!(
            DeltaTModel::BUILT_IN
                .at_mjd(mjd_of_year(-1000.0))
                .uncertainty_seconds
                > 500.0
        );
        assert!(
            DeltaTModel::BUILT_IN
                .at_mjd(mjd_of_year(2100.0))
                .uncertainty_seconds
                > 20.0
        );
        assert!(
            DeltaTModel::BUILT_IN
                .at_mjd(mjd_of_year(1950.0))
                .uncertainty_seconds
                <= 0.5
        );
    }
}
