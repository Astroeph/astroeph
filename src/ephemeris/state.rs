use crate::coords::{Equatorial, Spherical, SphericalRates};
use crate::frames;
use crate::{AU_KM, SPEED_OF_LIGHT_KM_S};

/// Position and velocity of one body relative to another.
///
/// Axes are the ICRF (the frame of the JPL ephemerides). Position in **km**,
/// velocity in **km/s**.
#[derive(Debug, Clone, Copy, PartialEq, Default)]
pub struct State {
    /// Position vector, km, ICRF axes.
    pub position: [f64; 3],
    /// Velocity vector, km/s, ICRF axes.
    pub velocity: [f64; 3],
}

impl State {
    /// Distance in km.
    pub fn distance_km(&self) -> f64 {
        let [x, y, z] = self.position;
        x.hypot(y).hypot(z)
    }

    /// Distance in astronomical units.
    pub fn distance_au(&self) -> f64 {
        self.distance_km() / AU_KM
    }

    /// One-way light travel time over this distance, seconds.
    pub fn light_time_s(&self) -> f64 {
        self.distance_km() / SPEED_OF_LIGHT_KM_S
    }

    /// Right ascension and declination on this state's own axes: ICRF, or
    /// the equator of date after [`State::to_frame`].
    pub fn ra_dec(&self) -> Equatorial {
        let (right_ascension_deg, declination_deg, _) = frames::to_spherical(self.position);
        Equatorial {
            right_ascension_deg,
            declination_deg,
        }
    }

    /// This state rotated to the J2000 mean ecliptic and equinox (IAU 2006,
    /// with frame bias). See [`crate::frames`].
    pub fn to_ecliptic_j2000(&self) -> State {
        let m = frames::icrs_to_ecliptic_j2000_matrix();
        State {
            position: frames::apply(&m, self.position),
            velocity: frames::apply(&m, self.velocity),
        }
    }

    /// Ecliptic longitude, latitude and distance, J2000 mean ecliptic and
    /// equinox (IAU 2006).
    pub fn ecliptic_j2000(&self) -> Spherical {
        self.to_ecliptic_j2000().spherical()
    }

    /// Rates of the [`State::ecliptic_j2000`] coordinates.
    pub fn ecliptic_j2000_rates(&self) -> SphericalRates {
        self.to_ecliptic_j2000().spherical_rates()
    }

    /// This state on the axes of `frame` at time `t` (velocity includes the
    /// frame's own rotation). For many states at one time, build a
    /// [`FrameRotation`](frames::FrameRotation) once instead.
    pub fn to_frame(&self, frame: frames::Frame, t: crate::Time) -> State {
        frames::FrameRotation::new(frame, t).apply(self)
    }

    /// Longitude, latitude and distance on this state's own axes: for a
    /// state from [`State::to_frame`] with an ecliptic frame, ecliptic
    /// longitude and latitude. With an equatorial frame use
    /// [`State::ra_dec`].
    pub fn spherical(&self) -> Spherical {
        let (longitude_deg, latitude_deg, distance_km) = frames::to_spherical(self.position);
        Spherical {
            longitude_deg,
            latitude_deg,
            distance_km,
        }
    }

    /// Rates of the [`State::spherical`] coordinates.
    pub fn spherical_rates(&self) -> SphericalRates {
        let [x, y, z] = self.position;
        let [vx, vy, vz] = self.velocity;
        let rxy2 = x * x + y * y;
        let r2 = rxy2 + z * z;
        if r2 == 0.0 {
            return SphericalRates {
                longitude_deg_day: 0.0,
                latitude_deg_day: 0.0,
                distance_km_s: 0.0,
            };
        }
        let r = r2.sqrt();
        let rxy = rxy2.sqrt();
        let to_deg_day = 86_400.0_f64.to_degrees();
        let dlon = if rxy2 == 0.0 {
            0.0
        } else {
            (x * vy - y * vx) / rxy2
        };
        let dr = (x * vx + y * vy + z * vz) / r;
        let dlat = if rxy == 0.0 {
            0.0
        } else {
            (vz * rxy2 - z * (x * vx + y * vy)) / (r2 * rxy)
        };
        SphericalRates {
            longitude_deg_day: dlon * to_deg_day,
            latitude_deg_day: dlat * to_deg_day,
            distance_km_s: dr,
        }
    }

    pub(crate) fn sub(&self, other: &State) -> State {
        State {
            position: sub3(self.position, other.position),
            velocity: sub3(self.velocity, other.velocity),
        }
    }

    pub(crate) fn add(&self, other: &State) -> State {
        State {
            position: add3(self.position, other.position),
            velocity: add3(self.velocity, other.velocity),
        }
    }
}

pub(crate) fn add3(a: [f64; 3], b: [f64; 3]) -> [f64; 3] {
    [a[0] + b[0], a[1] + b[1], a[2] + b[2]]
}

pub(crate) fn sub3(a: [f64; 3], b: [f64; 3]) -> [f64; 3] {
    [a[0] - b[0], a[1] - b[1], a[2] - b[2]]
}

pub(crate) fn cross(a: [f64; 3], b: [f64; 3]) -> [f64; 3] {
    [
        a[1] * b[2] - a[2] * b[1],
        a[2] * b[0] - a[0] * b[2],
        a[0] * b[1] - a[1] * b[0],
    ]
}

pub(crate) fn dot(a: [f64; 3], b: [f64; 3]) -> f64 {
    a[0] * b[0] + a[1] * b[1] + a[2] * b[2]
}

pub(crate) fn scale(a: [f64; 3], k: f64) -> [f64; 3] {
    [a[0] * k, a[1] * k, a[2] * k]
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn rates_match_finite_differences() {
        let s = State {
            position: [1.2e8, -0.7e8, 0.3e8],
            velocity: [12.0, 25.0, -3.0],
        };
        let rates = s.ecliptic_j2000_rates();
        // Central differences over ±1 s.
        let at = |h: f64| {
            State {
                position: add3(s.position, scale(s.velocity, h)),
                velocity: s.velocity,
            }
            .ecliptic_j2000()
        };
        let (p0, p1) = (at(-1.0), at(1.0));
        let dl = rates.longitude_deg_day;
        assert!(
            ((p1.longitude_deg - p0.longitude_deg) / 2.0 * 86400.0 - dl).abs() < 1e-8,
            "{} {}",
            (p1.longitude_deg - p0.longitude_deg) / 2.0 * 86400.0,
            dl
        );
        assert!(
            ((p1.latitude_deg - p0.latitude_deg) / 2.0 * 86400.0 - rates.latitude_deg_day).abs()
                < 1e-8
        );
        assert!(((p1.distance_km - p0.distance_km) / 2.0 - rates.distance_km_s).abs() < 1e-6);
    }
}
