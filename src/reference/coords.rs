//! Coordinate conversions on the sphere (pure geometry, degrees), and solar
//! time: equation of time, local mean time and local apparent time.
//!
//! # Conventions
//!
//! * Azimuth is measured from the **north** point through east (0° = N,
//!   90° = E), as in [`crate::Engine::altitude_azimuth`].
//! * Hour angle `H = LST − α`, positive west of the meridian.
//! * The **equation of time** is apparent solar time minus mean solar time
//!   (positive when a sundial is ahead of the clock), with apparent solar
//!   time = hour angle of the true (apparent, geocentric) Sun + 12 h, and
//!   mean solar time = UT1 + longitude/15° (local mean time).
//!
//! # Sources
//!
//! * Spherical triangles horizon–equator–ecliptic: W. M. Smart, *Textbook on
//!   Spherical Astronomy*, 6th ed. (1977), ch. II; J. Meeus, *Astronomical
//!   Algorithms*, 2nd ed. (1998), eqs. 13.1–13.6.
//! * Equation of time (definition, sign): Meeus (1998) ch. 28 and example
//!   28.a; *Explanatory Supplement to the Astronomical Almanac*, 3rd ed.
//!   (2013) ch. 7. Sidereal time and the Sun's apparent place come from
//!   [`crate::precnut`] and [`crate::Engine::observe`].

use crate::deltat::DeltaTModel;
use crate::frames::{Frame, FrameRotation};
use crate::{Body, Correction, Engine, Error, Result, Time, precnut};

/// A direction on the ecliptic.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Ecliptic {
    /// Longitude, degrees in `[0, 360)`.
    pub longitude_deg: f64,
    /// Latitude, degrees, north positive.
    pub latitude_deg: f64,
}

/// A direction relative to the equator.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Equatorial {
    /// Right ascension, degrees in `[0, 360)`.
    pub right_ascension_deg: f64,
    /// Declination, degrees, north positive.
    pub declination_deg: f64,
}

/// A direction in the sky of a place.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct AzAlt {
    /// Azimuth from north through east, degrees in `[0, 360)`.
    pub azimuth_deg: f64,
    /// Altitude above the horizon, degrees.
    pub altitude_deg: f64,
}

/// Longitude, latitude and distance.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Spherical {
    /// Longitude, degrees in `[0, 360)`.
    pub longitude_deg: f64,
    /// Latitude, degrees, north positive.
    pub latitude_deg: f64,
    /// Distance, km.
    pub distance_km: f64,
}

/// How fast [`Spherical`] coordinates change.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct SphericalRates {
    /// Change of longitude, degrees per day.
    pub longitude_deg_day: f64,
    /// Change of latitude, degrees per day.
    pub latitude_deg_day: f64,
    /// Change of distance, km/s.
    pub distance_km_s: f64,
}

/// A point on the Earth's surface.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct GroundPoint {
    /// Geodetic latitude, degrees, north positive.
    pub latitude_deg: f64,
    /// Longitude, degrees, east positive.
    pub longitude_deg: f64,
}

/// Brings an angle into `[0, 360)` degrees.
pub fn normalize_degrees(angle: f64) -> f64 {
    angle.rem_euclid(360.0) % 360.0
}

/// How far `a` is ahead of `b` on the circle: `a − b` the short way round,
/// degrees in `[−180, 180)`. `angle_difference(5.0, 355.0)` is `10.0`.
pub fn angle_difference(a: f64, b: f64) -> f64 {
    (a - b + 180.0).rem_euclid(360.0) % 360.0 - 180.0
}

/// Middle of the shorter arc between two longitudes, degrees in `[0, 360)`
/// (for opposite points, the one 90° behind `a`).
pub fn midpoint(a: f64, b: f64) -> f64 {
    normalize_degrees(a + 0.5 * angle_difference(b, a))
}

fn finite(xs: &[f64]) -> Result<()> {
    if xs.iter().all(|x| x.is_finite()) {
        Ok(())
    } else {
        Err(Error::NotFinite)
    }
}

fn norm360(x: f64) -> f64 {
    let r = x.rem_euclid(360.0);
    if r >= 360.0 { 0.0 } else { r }
}

/// `hours` in `[0, 24)`: like [`norm360`], `rem_euclid` alone can give 24.0.
fn norm24(hours: f64) -> f64 {
    let r = hours.rem_euclid(24.0);
    if r >= 24.0 { 0.0 } else { r }
}

/// Right ascension and declination → azimuth and altitude, for latitude
/// `lat` and local sidereal time `lst` (all degrees).
pub fn equatorial_to_horizontal(ra: f64, dec: f64, lat: f64, lst: f64) -> Result<AzAlt> {
    finite(&[ra, dec, lat, lst])?;
    let h = (lst - ra).to_radians();
    let (sp, cp) = lat.to_radians().sin_cos();
    let (sd, cd) = dec.to_radians().sin_cos();
    let (sh, ch) = h.sin_cos();
    let alt = (sp * sd + cp * cd * ch).clamp(-1.0, 1.0).asin();
    let az = (-cd * sh).atan2(sd * cp - cd * sp * ch);
    Ok(AzAlt {
        azimuth_deg: norm360(az.to_degrees()),
        altitude_deg: alt.to_degrees(),
    })
}

/// Azimuth and altitude → right ascension and declination, for latitude
/// `lat` and local sidereal time `lst` (all degrees).
/// The inverse of [`equatorial_to_horizontal`].
pub fn horizontal_to_equatorial(az: f64, alt: f64, lat: f64, lst: f64) -> Result<Equatorial> {
    finite(&[az, alt, lat, lst])?;
    let (sp, cp) = lat.to_radians().sin_cos();
    let (sa, ca) = az.to_radians().sin_cos();
    let (sh, ch) = alt.to_radians().sin_cos();
    let dec = (sp * sh + cp * ch * ca).clamp(-1.0, 1.0).asin();
    // Hour angle from the same triangle with the roles of pole and zenith
    // exchanged (azimuth from north, hour angle positive west).
    let h = (-ch * sa).atan2(sh * cp - ch * sp * ca);
    Ok(Equatorial {
        right_ascension_deg: norm360(lst - h.to_degrees()),
        declination_deg: dec.to_degrees(),
    })
}

/// Ecliptic longitude and latitude → right ascension and declination for
/// obliquity `eps` (degrees).
pub fn ecliptic_to_equatorial(lon: f64, lat: f64, eps: f64) -> Result<Equatorial> {
    finite(&[lon, lat, eps])?;
    let (sl, cl) = lon.to_radians().sin_cos();
    let (sb, cb) = lat.to_radians().sin_cos();
    let (se, ce) = eps.to_radians().sin_cos();
    let ra = (sl * ce - (sb / cb) * se).atan2(cl);
    let dec = (sb * ce + cb * se * sl).clamp(-1.0, 1.0).asin();
    Ok(Equatorial {
        right_ascension_deg: norm360(ra.to_degrees()),
        declination_deg: dec.to_degrees(),
    })
}

/// Right ascension and declination → ecliptic longitude and latitude for
/// obliquity `eps` (degrees).
pub fn equatorial_to_ecliptic(ra: f64, dec: f64, eps: f64) -> Result<Ecliptic> {
    finite(&[ra, dec, eps])?;
    let (sa, ca) = ra.to_radians().sin_cos();
    let (sd, cd) = dec.to_radians().sin_cos();
    let (se, ce) = eps.to_radians().sin_cos();
    let lon = (sa * ce + (sd / cd) * se).atan2(ca);
    let lat = (sd * ce - cd * se * sa).clamp(-1.0, 1.0).asin();
    Ok(Ecliptic {
        longitude_deg: norm360(lon.to_degrees()),
        latitude_deg: lat.to_degrees(),
    })
}

/// The state of the sky's rotation over a meridian (see
/// [`Engine::sidereal_time`]).
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct SiderealTime {
    /// Right ascension of the meridian: local apparent sidereal time as an
    /// angle, degrees in `[0, 360)` (15° are one sidereal hour).
    pub armc_deg: f64,
    /// True obliquity of the ecliptic, degrees.
    pub obliquity_deg: f64,
}

/// Hours of `t`'s UT1 day elapsed since 0h UT1, `[0, 24)`.
fn ut1_hours(t: Time, delta_t: &DeltaTModel) -> f64 {
    let (a, b) = t.ut1_jd_with(delta_t);
    let fa = a - a.floor();
    let fb = b - b.floor();
    ((fa + fb + 0.5).rem_euclid(1.0)) * 24.0
}

fn wrap12(h: f64) -> f64 {
    (h + 12.0).rem_euclid(24.0) - 12.0
}

impl Engine {
    /// Equation of time at `t`: apparent minus mean solar time, **seconds**
    /// (about −14 min in February to +16 min in early November).
    pub fn equation_of_time(&self, t: Time) -> Result<f64> {
        let sun = self.sight(Body::Sun, Body::Earth, t, Correction::Apparent)?;
        let ra = FrameRotation::new(Frame::TrueEquatorOfDate, t)
            .apply(&sun)
            .ra_dec()
            .right_ascension_deg;
        let tc = t.tt_centuries();
        let (ut1a, ut1b) = t.ut1_jd_with(&self.delta_t);
        let (_, gast) = precnut::nutation_and_gast(ut1a, ut1b, tc);
        let lat_greenwich = (gast.to_degrees() - ra) / 15.0 + 12.0;
        Ok(wrap12(lat_greenwich - ut1_hours(t, &self.delta_t)) * 3600.0)
    }

    /// Local mean time at east longitude `longitude_deg`: UT1 + longitude/15,
    /// hours in `[0, 24)`.
    pub fn local_mean_time(&self, t: Time, longitude_deg: f64) -> Result<f64> {
        mean_time(t, longitude_deg, &self.delta_t)
    }

    /// Local apparent sidereal time and the true obliquity of the ecliptic
    /// at `t` for east longitude `longitude_deg`: what the houses of a place
    /// depend on besides its latitude.
    pub fn sidereal_time(&self, t: Time, longitude_deg: f64) -> Result<SiderealTime> {
        sidereal_time(t, longitude_deg, &self.delta_t)
    }

    /// Local apparent (sundial) time at east longitude `longitude_deg`,
    /// hours in `[0, 24)`.
    pub fn local_apparent_time(&self, t: Time, longitude_deg: f64) -> Result<f64> {
        let lmt = self.local_mean_time(t, longitude_deg)?;
        Ok(norm24(lmt + self.equation_of_time(t)? / 3600.0))
    }
}

/// [`Engine::sidereal_time`] with a ΔT model.
pub(crate) fn sidereal_time(
    t: Time,
    longitude_deg: f64,
    delta_t: &DeltaTModel,
) -> Result<SiderealTime> {
    finite(&[longitude_deg])?;
    let tc = t.tt_centuries();
    let (ut1a, ut1b) = t.ut1_jd_with(delta_t);
    let ((_, deps), gast) = precnut::nutation_and_gast(ut1a, ut1b, tc);
    let eps_a = precnut::mean_obliquity(tc);
    Ok(SiderealTime {
        armc_deg: norm360(gast.to_degrees() + longitude_deg),
        obliquity_deg: (eps_a + deps).to_degrees(),
    })
}

fn mean_time(t: Time, longitude_deg: f64, delta_t: &DeltaTModel) -> Result<f64> {
    finite(&[longitude_deg])?;
    Ok(norm24(ut1_hours(t, delta_t) + longitude_deg / 15.0))
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn horizontal_round_trip() {
        for &(ra, dec) in &[(10.0, 20.0), (200.0, -45.0), (359.0, 80.0), (90.0, -5.0)] {
            for &lat in &[-60.0, 0.0, 27.7, 69.6] {
                let lst = 123.4;
                let AzAlt {
                    azimuth_deg: az,
                    altitude_deg: alt,
                } = equatorial_to_horizontal(ra, dec, lat, lst).unwrap();
                let Equatorial {
                    right_ascension_deg: r2,
                    declination_deg: d2,
                } = horizontal_to_equatorial(az, alt, lat, lst).unwrap();
                let dra = ((r2 - ra + 540.0) % 360.0 - 180.0).abs();
                assert!(dra < 1e-9 && (d2 - dec).abs() < 1e-9, "{ra} {dec} {lat}");
            }
        }
    }

    #[test]
    fn meeus_13b_horizontal() {
        // Meeus example 13.b: Venus at Washington, H = 64.352133°,
        // δ = −6.719892°, φ = 38.921389° → A = 68.0337° from the south,
        // h = 15.1249°.
        let AzAlt {
            azimuth_deg: az,
            altitude_deg: alt,
        } = equatorial_to_horizontal(0.0, -6.719_892, 38.921_389, 64.352_133).unwrap();
        assert!((alt - 15.1249).abs() < 1e-4, "{alt}");
        assert!(((az - 180.0) - 68.0337).abs() < 1e-4, "{az}");
    }

    #[test]
    fn ecliptic_round_trip_and_meeus_13a() {
        // Meeus example 13.a: Pollux α = 116.328942°, δ = 28.026183°,
        // ε = 23.4392911° → λ = 113.215630°, β = 6.684170°.
        let Ecliptic {
            longitude_deg: l,
            latitude_deg: b,
        } = equatorial_to_ecliptic(116.328_942, 28.026_183, 23.439_291_1).unwrap();
        assert!((l - 113.215_630).abs() < 1e-5 && (b - 6.684_170).abs() < 1e-5);
        let Equatorial {
            right_ascension_deg: a,
            declination_deg: d,
        } = ecliptic_to_equatorial(l, b, 23.439_291_1).unwrap();
        assert!((a - 116.328_942).abs() < 1e-9 && (d - 28.026_183).abs() < 1e-9);
    }

    #[test]
    fn local_mean_time_is_below_24() {
        for i in 0..20_000 {
            let t = Time::from_jd(crate::TimeScale::UT1, 2_451_545.0, f64::from(i) * 1e-4).unwrap();
            let model = &DeltaTModel::BUILT_IN;
            let hours = mean_time(t, 0.0, model).unwrap();
            let m = mean_time(t, -15.0 * hours, model).unwrap();
            assert!((0.0..24.0).contains(&m), "{m}");
        }
    }

    #[test]
    fn local_mean_time_offsets_by_longitude() {
        let t = Time::from_jd(crate::TimeScale::UT1, 2_451_545.0, 0.0).unwrap();
        assert!((mean_time(t, 0.0, &DeltaTModel::BUILT_IN).unwrap() - 12.0).abs() < 1e-9);
        assert!((mean_time(t, 90.0, &DeltaTModel::BUILT_IN).unwrap() - 18.0).abs() < 1e-9);
        assert!((mean_time(t, -180.0, &DeltaTModel::BUILT_IN).unwrap() - 0.0).abs() < 1e-9);
    }
}
