//! The junction stars of the *Sūrya Siddhānta* and its polar coordinates.

use crate::coords::Ecliptic;
use crate::{Error, Result};

/// A junction star (*yogatārā*) of a lunar mansion as given by the *Sūrya
/// Siddhānta*.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct JunctionStar {
    /// Name of the asterism (nakshatra).
    pub name: &'static str,
    /// Polar longitude (*dhruvaka*), degrees: where the star's circle of
    /// declination meets the ecliptic, from the initial point.
    pub polar_longitude_deg: f64,
    /// Polar latitude (*vikshepa*), degrees, north positive: the star's
    /// distance from that point along the circle of declination.
    pub polar_latitude_deg: f64,
}

const fn js(name: &'static str, bhoga: u32, share: f64, lat: f64) -> JunctionStar {
    // VIII.1: polar longitude in minutes = 800′ × (portions passed) + 10 ×
    // the share stated for the asterism.
    JunctionStar {
        name,
        polar_longitude_deg: (bhoga as f64 * 800.0 + share * 10.0) / 60.0,
        polar_latitude_deg: lat,
    }
}

/// The 28 junction stars of the *Sūrya Siddhānta*, VIII.2–9 (E. Burgess,
/// W. D. Whitney, "Translation of the Sûrya-Siddhânta", *JAOS* 6 (1860)
/// pp. 319–328), in the text's order from Aśvinī: the polar longitude is
/// built from each asterism's "share" in its 13° 20′ portion (v. 1); for
/// Uttarāṣāḍhā, Abhijit, Śravaṇa and Śraviṣṭhā the text states the point
/// directly (vv. 4–5). Abhijit has no portion of its own.
pub const SURYA_SIDDHANTA_JUNCTION_STARS: [JunctionStar; 28] = [
    js("Ashvini", 0, 48.0, 10.0),
    js("Bharani", 1, 40.0, 12.0),
    js("Krittika", 2, 65.0, 5.0),
    js("Rohini", 3, 57.0, -5.0),
    js("Mrigashira", 4, 58.0, -10.0),
    js("Ardra", 5, 4.0, -9.0),
    js("Punarvasu", 6, 78.0, 6.0),
    js("Pushya", 7, 76.0, 0.0),
    js("Ashlesha", 8, 14.0, -7.0),
    js("Magha", 9, 54.0, 0.0),
    js("Purva Phalguni", 10, 64.0, 12.0),
    js("Uttara Phalguni", 11, 50.0, 13.0),
    js("Hasta", 12, 60.0, -11.0),
    js("Chitra", 13, 40.0, -2.0),
    js("Swati", 14, 74.0, 37.0),
    js("Vishakha", 15, 78.0, -1.5),
    js("Anuradha", 16, 64.0, -3.0),
    js("Jyeshtha", 17, 14.0, -4.0),
    js("Mula", 18, 6.0, -9.0),
    js("Purva Ashadha", 19, 4.0, -5.5),
    // "at the middle of the portion of Pūrvāṣāḍhā".
    js("Uttara Ashadha", 19, 40.0, -5.0),
    // "at the end of Pūrvāṣāḍhā".
    js("Abhijit", 19, 80.0, 60.0),
    // "at the end of Uttarāṣāḍhā".
    js("Shravana", 20, 80.0, 30.0),
    // "at the junction of the third and fourth quarters of Śravaṇa".
    js("Shravishtha", 21, 60.0, 36.0),
    js("Shatabhisha", 23, 80.0, -0.5),
    js("Purva Bhadrapada", 24, 36.0, 24.0),
    js("Uttara Bhadrapada", 25, 22.0, 26.0),
    js("Revati", 26, 79.0, 0.0),
];

/// Ecliptic position of a point given in the
/// *Sūrya Siddhānta*'s polar coordinates, for obliquity `eps_deg` (the
/// text uses 24°): the point of the ecliptic at polar longitude, moved
/// along its circle of declination by the polar latitude.
pub fn polar_to_ecliptic(polar_lon_deg: f64, polar_lat_deg: f64, eps_deg: f64) -> Result<Ecliptic> {
    if !(polar_lon_deg.is_finite() && polar_lat_deg.is_finite() && eps_deg.is_finite()) {
        return Err(Error::NotFinite);
    }
    let (l, e) = (polar_lon_deg.to_radians(), eps_deg.to_radians());
    let (x, y, z) = (l.cos(), l.sin() * e.cos(), l.sin() * e.sin());
    let ra = y.atan2(x);
    let dec = z.clamp(-1.0, 1.0).asin() + polar_lat_deg.to_radians();
    let (sd, cd) = dec.sin_cos();
    let (xs, ys, zs) = (cd * ra.cos(), cd * ra.sin(), sd);
    let ye = ys * e.cos() + zs * e.sin();
    let ze = -ys * e.sin() + zs * e.cos();
    Ok(Ecliptic {
        longitude_deg: ye.atan2(xs).to_degrees().rem_euclid(360.0),
        latitude_deg: ze.clamp(-1.0, 1.0).asin().to_degrees(),
    })
}
