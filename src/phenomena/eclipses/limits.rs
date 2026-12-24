//! Northern and southern limits of the path of a total or annular eclipse.
//!
//! At one moment the umbra's edge on the ground is a closed curve. Most of
//! it is about to be swept over by the shadow or has just been; only two
//! points, one on each side, are touched and no more. Those lie on the
//! limits of the path. At such a point the distance to the shadow axis
//! equals the shadow's radius, and the difference of the two is at its
//! minimum in time (W. Chauvenet, *A Manual of Spherical and Practical
//! Astronomy* (1891) vol. I, on the limits of eclipses).
//!
//! The umbral cone is made of straight lines, so the ground point of each
//! follows exactly from a quadratic equation. One angle around the axis is
//! then left to find, by secant steps.

use super::{EARTH_A, EARTH_F, MOON_R, SUN_R, cross, dot, norm, sub};
use crate::{Engine, Result, Time, precnut};

/// A point of the northern or southern limit of an eclipse's path.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct PathLimitPoint {
    /// Geodetic latitude, degrees (WGS 84).
    pub latitude_deg: f64,
    /// Longitude, degrees east of Greenwich (−180, 180].
    pub longitude_deg: f64,
    /// The Sun's (airless, centre) altitude there, degrees.
    pub sun_altitude_deg: f64,
}

/// Both limits of the path of a total or annular eclipse at one moment.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct SolarEclipsePathLimits {
    /// The northern limit: on the left of the shadow's motion. Near a pole
    /// it can lie further south than the other one.
    /// `None` if the shadow's northern edge misses the Earth.
    pub north: Option<PathLimitPoint>,
    /// The southern limit, on the right of the shadow's motion.
    pub south: Option<PathLimitPoint>,
    /// `true` where the eclipse is total (umbra), `false` annular (antumbra).
    pub total: bool,
}

/// Seconds before and after the moment that give the rates of change.
const STEP: f64 = 10.0;

/// The umbral cone at one moment, Earth-fixed, km.
struct Cone {
    moon: [f64; 3],
    /// Unit vector from the Sun to the Moon.
    axis: [f64; 3],
    /// Radius at distance `z` beyond the Moon: `radius − slope·z`.
    radius: f64,
    slope: f64,
}

impl Cone {
    /// How far the ground point `p` is outside the cone, in the direction
    /// `n`, km. Along `n` through the axis point that is nearest.
    fn outside(&self, p: [f64; 3], n: [f64; 3]) -> f64 {
        let v = sub(p, self.moon);
        let z = dot(v, self.axis);
        let off = [
            v[0] - z * self.axis[0],
            v[1] - z * self.axis[1],
            v[2] - z * self.axis[2],
        ];
        dot(off, n) - self.radius_at(z)
    }

    /// Radius at the distance `z` beyond the Moon (negative: antumbra).
    fn radius_at(&self, z: f64) -> f64 {
        self.radius - self.slope * z
    }

    /// Where the cone's line on the side `n` (a unit vector perpendicular to
    /// the axis) meets the Earth; if it misses, the point where it passes
    /// nearest, and `false`.
    fn ground(&self, n: [f64; 3]) -> ([f64; 3], bool) {
        let stretch = 1.0 / (1.0 - EARTH_F);
        let (mut from, mut along) = ([0.0; 3], [0.0; 3]);
        for i in 0..3 {
            from[i] = self.moon[i] + self.radius * n[i];
            along[i] = self.axis[i] - self.slope * n[i];
        }
        from[2] *= stretch;
        along[2] *= stretch;
        let a = dot(along, along);
        let b = dot(from, along);
        let disc = b * b - a * (dot(from, from) - EARTH_A * EARTH_A);
        let z = (-b - disc.max(0.0).sqrt()) / a;
        let p = [
            from[0] + z * along[0],
            from[1] + z * along[1],
            (from[2] + z * along[2]) / stretch,
        ];
        (p, disc >= 0.0)
    }
}

impl Engine {
    fn umbral_cone(&self, x: f64) -> Result<Cone> {
        let t = Time::from_tdb_seconds(x)?;
        let (s, m) = self.sun_moon_equator(t)?;
        let (ut1a, ut1b) = t.ut1_jd_with(&self.delta_t);
        let (_, gast) = precnut::nutation_and_gast(ut1a, ut1b, t.tt_centuries());
        let (sn, cs) = gast.sin_cos();
        let fixed = |v: [f64; 3]| [cs * v[0] + sn * v[1], -sn * v[0] + cs * v[1], v[2]];
        let (s, m) = (fixed(s), fixed(m));
        let sm = sub(m, s);
        let dist = norm(sm);
        let sin = (SUN_R - MOON_R) / dist;
        let cos = (1.0 - sin * sin).sqrt();
        Ok(Cone {
            moon: m,
            axis: [sm[0] / dist, sm[1] / dist, sm[2] / dist],
            radius: MOON_R / cos,
            slope: sin / cos,
        })
    }

    /// The limits of the path of totality or annularity at `t`: the two
    /// points, north and south of the central line, where the shadow's edge
    /// just touches. Between them the eclipse is total or annular. `None`
    /// when neither edge meets the Earth there.
    ///
    /// Call it for moments from a few minutes before
    /// [`SolarEclipse::central_begin`](super::SolarEclipse) to a few minutes
    /// after `central_end` to draw the path on a map; one limit begins before
    /// the central line and the other after it. An eclipse whose central line
    /// misses the Earth can still have one limit.
    ///
    /// The places are at sea level and the Moon is a smooth sphere of radius
    /// 1737.4 km; real limb valleys and mountains shift the edges by up to
    /// a few kilometres.
    pub fn solar_eclipse_limits(&self, t: Time) -> Result<Option<SolarEclipsePathLimits>> {
        let x = t.tdb_seconds();
        let now = self.umbral_cone(x)?;
        // Quickly out when the shadow is nowhere near.
        let z = -dot(now.moon, now.axis);
        let off = norm(cross(now.moon, now.axis));
        if z < 0.0 || off > EARTH_A + now.radius_at(z).abs() + 100.0 {
            return Ok(None);
        }
        let (before, after) = (self.umbral_cone(x - STEP)?, self.umbral_cone(x + STEP)?);

        // Directions across the axis: `ahead` with the shadow's motion over
        // the ground, `left` to the left of it, seen from the Sun.
        let (p, _) = Cone {
            radius: 0.0,
            slope: 0.0,
            ..now
        }
        .ground([0.0; 3]);
        let across = |c: &Cone| {
            let v = sub(p, c.moon);
            let z = dot(v, c.axis);
            [
                z * c.axis[0] - v[0],
                z * c.axis[1] - v[1],
                z * c.axis[2] - v[2],
            ]
        };
        let v = sub(across(&after), across(&before));
        let along = dot(v, now.axis);
        let v = [
            v[0] - along * now.axis[0],
            v[1] - along * now.axis[1],
            v[2] - along * now.axis[2],
        ];
        let speed = norm(v);
        if speed == 0.0 {
            return Ok(None);
        }
        let ahead = [v[0] / speed, v[1] / speed, v[2] / speed];
        let left = cross(ahead, now.axis);

        // `side` 1: the half of the cone on the left, −1: on the right.
        let solve = |side: f64| {
            let direction = |q: f64| {
                let (sn, cs) = q.sin_cos();
                [
                    cs * ahead[0] + side * sn * left[0],
                    cs * ahead[1] + side * sn * left[1],
                    cs * ahead[2] + side * sn * left[2],
                ]
            };
            // Rate at which the ground point leaves the cone: negative ahead
            // of the shadow, positive behind it, zero on the limit.
            let rate = |q: f64| {
                let n = direction(q);
                let (p, _) = now.ground(n);
                after.outside(p, n) - before.outside(p, n)
            };
            let q = zero(rate, 0.0, core::f64::consts::PI);
            let (p, hit) = now.ground(direction(q));
            let r = now.radius_at(dot(sub(p, now.moon), now.axis));
            (p, hit, r)
        };
        let (a, b) = (solve(1.0), solve(-1.0));
        let total = a.2 + b.2 > 0.0;
        // Beyond the umbra's tip the cone's lines have crossed over.
        let (north, south) = if total { (a, b) } else { (b, a) };
        let point = |(p, hit, _): ([f64; 3], bool, f64)| hit.then(|| limit_point(p, now.axis));
        let limits = SolarEclipsePathLimits {
            north: point(north),
            south: point(south),
            total,
        };
        Ok((limits.north.is_some() || limits.south.is_some()).then_some(limits))
    }
}

fn limit_point(p: [f64; 3], axis: [f64; 3]) -> PathLimitPoint {
    let rho = (p[0] * p[0] + p[1] * p[1]).sqrt();
    let lat = p[2].atan2((1.0 - EARTH_F) * (1.0 - EARTH_F) * rho);
    let lon = p[1].atan2(p[0]);
    let up = [lat.cos() * lon.cos(), lat.cos() * lon.sin(), lat.sin()];
    PathLimitPoint {
        latitude_deg: lat.to_degrees(),
        longitude_deg: (lon.to_degrees() + 540.0).rem_euclid(360.0) - 180.0,
        sun_altitude_deg: (-dot(up, axis)).clamp(-1.0, 1.0).asin().to_degrees(),
    }
}

/// The zero of `f` between `a` and `b`, where its sign changes: secant steps
/// that keep it enclosed (the Illinois rule).
fn zero(f: impl Fn(f64) -> f64, mut a: f64, mut b: f64) -> f64 {
    let (mut fa, mut fb) = (f(a), f(b));
    let (mut c, mut last) = (a, 0);
    for _ in 0..100 {
        let next = (a * fb - b * fa) / (fb - fa);
        // Also stops on the NaN of two equal values.
        if (next - c).abs() < 1e-12 || next.is_nan() {
            break;
        }
        c = next;
        let fc = f(c);
        if (fc > 0.0) == (fb > 0.0) {
            (b, fb) = (c, fc);
            if last == 1 {
                fa *= 0.5;
            }
            last = 1;
        } else {
            (a, fa) = (c, fc);
            if last == -1 {
                fb *= 0.5;
            }
            last = -1;
        }
    }
    c
}
