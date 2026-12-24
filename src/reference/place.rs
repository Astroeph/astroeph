//! A place on the Earth, for topocentric positions.
//!
//! Sources:
//! * WGS 84 ellipsoid (a = 6378137 m, 1/f = 298.257223563) and the geodetic →
//!   Cartesian formula: NGA, *Department of Defense World Geodetic System
//!   1984*, NGA.STND.0036 (2014), §2 and eq. 4-14/4-15; also *Explanatory
//!   Supplement to the Astronomical Almanac*, 3rd ed. (2013), §7.
//! * Terrestrial → celestial transformation (equinox-based):
//!   `[GCRS] = (NPB)ᵀ · R3(−GAST) · W · [ITRS]`,
//!   `W = R3(−s′)·R2(xₚ)·R1(yₚ)`, `s′ = −47 µas × t`:
//!   IERS Conventions (2010) eqs. 5.1, 5.3, 5.13 and §5.5.
//! * Earth rotation rate `ω = 2π × 1.00273781191135448 / 86400 s`
//!   (from the ERA, IERS Conventions 2010 eq. 5.15).

use crate::deltat::DeltaTModel;
use crate::frames::{self, ARCSEC_TO_RAD, mul, r1, r2, r3};
use crate::{Error, Result, State, Time, precnut};

const WGS84_A_KM: f64 = 6_378.137;
const WGS84_INV_F: f64 = 298.257_223_563;
/// Earth rotation rate, rad per UT1 second.
#[allow(clippy::excessive_precision)] // published IERS digits
pub const EARTH_ROTATION_RATE: f64 = core::f64::consts::TAU * 1.002_737_811_911_354_48 / 86_400.0;

/// A place on the Earth: geodetic coordinates on the WGS 84 ellipsoid.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Place {
    /// Geodetic latitude, degrees, north positive.
    pub latitude_deg: f64,
    /// Longitude, degrees, **east** positive.
    pub longitude_deg: f64,
    /// Height above the ellipsoid, metres.
    pub height_m: f64,
    /// Polar motion xₚ, arcseconds (from IERS Bulletin A/B; 0 if unknown,
    /// which moves the observer by up to ~15 m).
    pub polar_motion_x_arcsec: f64,
    /// Polar motion yₚ, arcseconds.
    pub polar_motion_y_arcsec: f64,
}

impl Place {
    /// An observer at geodetic latitude and east longitude (degrees) and
    /// height above the WGS 84 ellipsoid (metres), without polar motion.
    pub fn new(latitude_deg: f64, longitude_deg: f64, height_m: f64) -> Result<Place> {
        if !(latitude_deg.is_finite() && longitude_deg.is_finite() && height_m.is_finite()) {
            return Err(Error::NotFinite);
        }
        if latitude_deg.abs() > 90.0 {
            return Err(Error::OutOfRange("latitude must be within ±90°"));
        }
        if height_m.abs() > 1.0e7 {
            return Err(Error::OutOfRange("height must be within ±10,000 km"));
        }
        Ok(Place {
            latitude_deg,
            longitude_deg,
            height_m,
            polar_motion_x_arcsec: 0.0,
            polar_motion_y_arcsec: 0.0,
        })
    }

    /// The same observer with polar motion `(xₚ, yₚ)` in arcseconds.
    pub fn with_polar_motion(mut self, xp_arcsec: f64, yp_arcsec: f64) -> Place {
        self.polar_motion_x_arcsec = xp_arcsec;
        self.polar_motion_y_arcsec = yp_arcsec;
        self
    }

    /// Position in the ITRS (Earth-fixed), km.
    pub fn itrs_position_km(&self) -> [f64; 3] {
        let f = 1.0 / WGS84_INV_F;
        let e2 = f * (2.0 - f);
        let (sp, cp) = self.latitude_deg.to_radians().sin_cos();
        let (sl, cl) = self.longitude_deg.to_radians().sin_cos();
        let n = WGS84_A_KM / (1.0 - e2 * sp * sp).sqrt();
        let h = self.height_m / 1000.0;
        [
            (n + h) * cp * cl,
            (n + h) * cp * sl,
            (n * (1.0 - e2) + h) * sp,
        ]
    }

    /// Position (km) and velocity (km/s) relative to the geocentre at `t`,
    /// GCRS axes. Uses UT1 from the built-in ΔT ([`Time::ut1_jd`]).
    pub fn gcrs_state(&self, t: Time) -> State {
        self.gcrs_state_with(&EarthOrientation::at(t, &DeltaTModel::BUILT_IN))
    }

    /// [`Place::gcrs_state`] with the Earth's orientation already known.
    pub(crate) fn gcrs_state_with(&self, eo: &EarthOrientation) -> State {
        let (tc, npb, gast) = (eo.tc, eo.npb, eo.gast);
        let (xp, yp) = (self.polar_motion_x_arcsec, self.polar_motion_y_arcsec);
        let sp = -47e-6 * tc * ARCSEC_TO_RAD;
        let w = mul(
            &r3(-sp),
            &mul(&r2(xp * ARCSEC_TO_RAD), &r1(yp * ARCSEC_TO_RAD)),
        );
        // ITRS → TIRS (W), TIRS → true of date (R3(−GAST)), → GCRS (NPBᵀ).
        let r_tirs = frames::apply(&w, self.itrs_position_km());
        let v_tirs = [
            -EARTH_ROTATION_RATE * r_tirs[1],
            EARTH_ROTATION_RATE * r_tirs[0],
            0.0,
        ];
        let rot = r3(-gast);
        State {
            position: frames::apply_transpose(&npb, frames::apply(&rot, r_tirs)),
            velocity: frames::apply_transpose(&npb, frames::apply(&rot, v_tirs)),
        }
    }
}

/// The Earth's orientation at an instant: precession–nutation matrix (GCRS
/// to true equator of date) and Greenwich apparent sidereal time. Computed
/// once and shared by everything that needs it at that instant.
pub(crate) struct EarthOrientation {
    /// TT Julian centuries from J2000.
    pub(crate) tc: f64,
    pub(crate) npb: frames::Matrix3,
    /// Radians.
    pub(crate) gast: f64,
}

impl EarthOrientation {
    pub(crate) fn at(t: Time, delta_t: &DeltaTModel) -> EarthOrientation {
        let tc = t.tt_centuries();
        let (ut1a, ut1b) = t.ut1_jd_with(delta_t);
        let ((dpsi, deps), gast) = precnut::nutation_and_gast(ut1a, ut1b, tc);
        EarthOrientation {
            tc,
            npb: precnut::bias_precession_nutation_matrix(tc, dpsi, deps),
            gast,
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn equator_and_pole() {
        let o = Place::new(0.0, 0.0, 0.0).unwrap();
        let r = o.itrs_position_km();
        assert!((r[0] - WGS84_A_KM).abs() < 1e-9 && r[1].abs() < 1e-9 && r[2].abs() < 1e-9);
        let p = Place::new(90.0, 0.0, 0.0).unwrap().itrs_position_km();
        // Polar radius b = a (1 − f) = 6356.752314 km.
        assert!((p[2] - 6_356.752_314_245).abs() < 1e-6, "{}", p[2]);
    }

    #[test]
    fn rotates_once_per_sidereal_day() {
        let o = Place::new(27.7172, 85.324, 1400.0).unwrap();
        let t = Time::from_utc(2024, 3, 20, 6, 0, 0.0).unwrap();
        let a = o.gcrs_state(t);
        let speed = a.velocity.iter().map(|v| v * v).sum::<f64>().sqrt();
        // ω × R cos φ ≈ 0.4115 km/s at 27.7°.
        assert!((speed - 0.4123).abs() < 0.002, "{speed}");
        // Velocity is consistent with the change in position.
        let b = o.gcrs_state(t.add_seconds(1.0).unwrap());
        for i in 0..3 {
            let fd = b.position[i] - a.position[i];
            assert!((fd - a.velocity[i]).abs() < 1e-4, "{fd} {}", a.velocity[i]);
        }
    }

    #[test]
    fn rejects_bad_input() {
        assert!(Place::new(91.0, 0.0, 0.0).is_err());
        assert!(Place::new(f64::NAN, 0.0, 0.0).is_err());
    }
}
