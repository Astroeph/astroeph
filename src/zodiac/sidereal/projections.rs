//! Sidereal positions on the ecliptic of date, a fixed ecliptic and the
//! invariable plane.

use super::Ayanamsha;
use crate::coords::Spherical;
use crate::frames::Frame;
use crate::{Error, Result, State, Time, frames};

/// Sidereal ecliptic longitude and latitude (degrees) and distance (km) of a
/// geocentric or topocentric [`State`] on ICRF axes (for example from
/// [`crate::Engine::observe`] with [`crate::Correction::Apparent`]): the
/// longitude on the true ecliptic and equinox of date minus the true
/// ayanamsha, in `[0, 360)`.
pub fn sidereal_position(s: &State, t: Time, ayanamsha: Ayanamsha) -> Result<Spherical> {
    let a = ayanamsha.value(t)?;
    let Spherical {
        longitude_deg: lon,
        latitude_deg: lat,
        distance_km: dist,
    } = s.to_frame(Frame::TrueEclipticOfDate, t).spherical();
    Ok(Spherical {
        longitude_deg: (lon - a.true_deg).rem_euclid(360.0) % 360.0,
        latitude_deg: lat,
        distance_km: dist,
    })
}

/// Sidereal position measured on the **fixed** mean ecliptic of `epoch`
/// instead of the moving ecliptic of date: the longitude in the mean
/// ecliptic and equinox of `epoch` (IAU 2006 precession carries the body's
/// position there) minus the mean ayanamsha at `epoch`, in `[0, 360)`;
/// latitude is from that fixed ecliptic. Distance in km.
///
/// The ordinary [`sidereal_position`] measures along the ecliptic of date,
/// which slowly tilts (≈ 47″ per century); this projection keeps the
/// ecliptic of the ayanamsha's defining epoch (see [`Ayanamsha::epoch`]),
/// so a fixed star keeps an almost constant sidereal longitude *and*
/// latitude for millennia. The two agree at `epoch` (to the nutation
/// difference between mean and true, < 0.01″ for bodies near the ecliptic)
/// and drift apart by up to a few arcseconds per century away from it.
pub fn sidereal_position_fixed_ecliptic(
    s: &State,
    ayanamsha: Ayanamsha,
    epoch: Time,
) -> Result<Spherical> {
    let a0 = ayanamsha.value(epoch)?.mean_deg;
    let m = frames::frame_matrix(Frame::MeanEclipticOfDate, epoch.tt_centuries());
    let v = frames::apply(&m, s.position);
    let r = (v[0] * v[0] + v[1] * v[1] + v[2] * v[2]).sqrt();
    if !(r.is_finite() && r > 0.0 && a0.is_finite()) {
        return Err(Error::NotFinite);
    }
    let lon = v[1].atan2(v[0]).to_degrees();
    let lat = (v[2] / r).clamp(-1.0, 1.0).asin().to_degrees();
    Ok(Spherical {
        longitude_deg: (lon - a0).rem_euclid(360.0) % 360.0,
        latitude_deg: lat,
        distance_km: r,
    })
}

/// Longitude of the ascending node of the solar system's invariable plane
/// on the J2000 ecliptic, degrees: 107° 34′ 56″ (J.-L. Souami, J. Souchay,
/// "The solar system's invariable plane", *A&A* 543 (2012) A133, Table 4).
pub const INVARIABLE_PLANE_NODE_DEG: f64 = 107.0 + 34.0 / 60.0 + 56.0 / 3600.0;

/// Inclination of the invariable plane to the J2000 ecliptic, degrees:
/// 1° 34′ 43.3″ (Souami & Souchay 2012).
pub const INVARIABLE_PLANE_INCLINATION_DEG: f64 = 1.0 + 34.0 / 60.0 + 43.3 / 3600.0;

/// ICRF → invariable-plane frame (x towards its ascending node on the J2000
/// ecliptic, z along the solar system's total angular momentum).
pub fn invariable_plane_matrix() -> frames::Matrix3 {
    let e = frames::icrs_to_ecliptic_j2000_matrix();
    let r = frames::mul(
        &frames::r1(INVARIABLE_PLANE_INCLINATION_DEG.to_radians()),
        &frames::r3(INVARIABLE_PLANE_NODE_DEG.to_radians()),
    );
    frames::mul(&r, &e)
}

/// Sidereal position projected on the solar system's **invariable plane**
/// (the plane perpendicular to its total angular momentum, which does not
/// precess): longitude along that plane from the projection of the
/// sidereal zero point of `epoch` (the point at the mean ayanamsha on the
/// mean ecliptic of `epoch`), latitude from that plane, distance in km.
///
/// Planets keep within about 2° of this plane (Jupiter 0.3° heliocentric),
/// so it serves as a fixed "ecliptic" for long-term sidereal work, free of
/// the drift of the Earth's own orbit plane.
pub fn sidereal_position_invariable_plane(
    s: &State,
    ayanamsha: Ayanamsha,
    epoch: Time,
) -> Result<Spherical> {
    let a0 = ayanamsha.value(epoch)?.mean_deg.to_radians();
    let m0 = frames::frame_matrix(Frame::MeanEclipticOfDate, epoch.tt_centuries());
    let zero = frames::apply_transpose(&m0, [a0.cos(), a0.sin(), 0.0]);
    let ip = invariable_plane_matrix();
    let (z, v) = (frames::apply(&ip, zero), frames::apply(&ip, s.position));
    let r = (v[0] * v[0] + v[1] * v[1] + v[2] * v[2]).sqrt();
    if !(r.is_finite() && r > 0.0 && z.iter().all(|x| x.is_finite())) {
        return Err(Error::NotFinite);
    }
    let lon = (v[1].atan2(v[0]) - z[1].atan2(z[0])).to_degrees();
    let lat = (v[2] / r).clamp(-1.0, 1.0).asin().to_degrees();
    Ok(Spherical {
        longitude_deg: lon.rem_euclid(360.0) % 360.0,
        latitude_deg: lat,
        distance_km: r,
    })
}
