//! The geometry: cusps and angles from sidereal time, latitude and obliquity.

use super::{Angles, HouseSystem, Houses};
use crate::{Error, Result};
use core::f64::consts::{FRAC_PI_2, PI, TAU};

type V3 = [f64; 3];

pub(super) fn dot(a: V3, b: V3) -> f64 {
    a[0] * b[0] + a[1] * b[1] + a[2] * b[2]
}

pub(super) fn cross(a: V3, b: V3) -> V3 {
    [
        a[1] * b[2] - a[2] * b[1],
        a[2] * b[0] - a[0] * b[2],
        a[0] * b[1] - a[1] * b[0],
    ]
}

pub(super) fn scale(a: V3, k: f64) -> V3 {
    [a[0] * k, a[1] * k, a[2] * k]
}

pub(super) fn add(a: V3, b: V3) -> V3 {
    [a[0] + b[0], a[1] + b[1], a[2] + b[2]]
}

pub(super) fn norm360(x: f64) -> f64 {
    let r = x.rem_euclid(360.0);
    if r >= 360.0 { 0.0 } else { r }
}

/// Geometry of one chart: radians internally.
pub(super) struct Sphere {
    pub(super) eps: f64,
    phi: f64,
    armc: f64,
    pub(super) z: V3,
    pub(super) e: V3,
    pub(super) n: V3,
    pub(super) u: V3,
    k: V3,
}

impl Sphere {
    pub(super) fn new(armc: f64, phi: f64, eps: f64) -> Sphere {
        let (sa, ca) = armc.sin_cos();
        let (sp, cp) = phi.sin_cos();
        let (se, ce) = eps.sin_cos();
        Sphere {
            eps,
            phi,
            armc,
            z: [cp * ca, cp * sa, sp],
            e: [-sa, ca, 0.0],
            n: [-sp * ca, -sp * sa, cp],
            u: [ca, sa, 0.0],
            k: [0.0, -se, ce],
        }
    }

    /// Ecliptic longitude (radians) of an equatorial unit vector.
    fn lon(&self, d: V3) -> f64 {
        let (se, ce) = self.eps.sin_cos();
        (d[1] * ce + d[2] * se).atan2(d[0])
    }

    /// Where the great circle with normal `normal` meets the ecliptic, on
    /// the side of `side`.
    fn meet(&self, normal: V3, side: V3) -> f64 {
        let d = cross(normal, self.k);
        let d = if dot(d, side) < 0.0 {
            scale(d, -1.0)
        } else {
            d
        };
        self.lon(d)
    }

    /// Ecliptic longitude of the ecliptic point with right ascension `ra`.
    fn lon_of_ra(&self, ra: f64) -> f64 {
        ra.sin().atan2(ra.cos() * self.eps.cos())
    }

    /// Declination of the ecliptic point at longitude `lon`.
    fn dec(&self, lon: f64) -> f64 {
        (self.eps.sin() * lon.sin()).asin()
    }

    /// Diurnal semi-arc (radians) of a point at declination `dec`, for
    /// latitude `phi`; `None` if it never rises or never sets.
    pub(super) fn semi_arc(phi: f64, dec: f64) -> Option<f64> {
        let x = -phi.tan() * dec.tan();
        (x.abs() <= 1.0).then(|| x.acos())
    }

    /// Ascendant (radians) for sidereal time `armc` and pole height `pole`.
    fn asc(&self, armc: f64, pole: f64) -> f64 {
        let s = Sphere::new(armc, pole, self.eps);
        s.meet(s.z, s.e)
    }

    /// Circle through the horizon's N and S points and the direction `w`;
    /// its ecliptic crossing on the side of `w`.
    fn through_ns(&self, w: V3) -> f64 {
        let w_perp = add(w, scale(self.n, -dot(w, self.n)));
        self.meet(cross(self.n, w), w_perp)
    }
}

/// Ascendant, MC, ARMC, Vertex and East point for a sidereal time, latitude
/// and obliquity (all degrees). Pure geometry: no time scales involved.
pub fn angles_from_armc(armc_deg: f64, latitude_deg: f64, obliquity_deg: f64) -> Result<Angles> {
    check(armc_deg, latitude_deg, obliquity_deg)?;
    let s = Sphere::new(
        armc_deg.to_radians(),
        latitude_deg.to_radians(),
        obliquity_deg.to_radians(),
    );
    Ok(angles(&s))
}

pub(super) fn angles(s: &Sphere) -> Angles {
    Angles {
        ascendant_deg: norm360(s.meet(s.z, s.e).to_degrees()),
        mc_deg: norm360(s.meet(s.e, s.u).to_degrees()),
        armc_deg: norm360(s.armc.to_degrees()),
        vertex_deg: norm360(s.meet(s.n, scale(s.e, -1.0)).to_degrees()),
        east_point_deg: norm360(s.lon_of_ra(s.armc + FRAC_PI_2).to_degrees()),
    }
}

pub(super) fn check(armc: f64, lat: f64, eps: f64) -> Result<()> {
    if !(armc.is_finite() && lat.is_finite() && eps.is_finite()) {
        return Err(Error::NotFinite);
    }
    if lat.abs() >= 90.0 {
        return Err(Error::OutOfRange(
            "latitude must be strictly between -90 and 90",
        ));
    }
    if !(0.0..45.0).contains(&eps) {
        return Err(Error::OutOfRange("obliquity"));
    }
    Ok(())
}

/// House cusps (tropical) for a sidereal time, latitude and obliquity (all
/// degrees). Pure geometry; see
/// [`crate::Engine::houses_at`] for a time and place.
pub fn houses_from_armc(
    armc_deg: f64,
    latitude_deg: f64,
    obliquity_deg: f64,
    system: HouseSystem,
) -> Result<Houses> {
    houses_offset(armc_deg, latitude_deg, obliquity_deg, system, 0.0)
}

/// `offset_deg` is subtracted from every longitude (an ayanamsha); whole
/// signs are then taken in the shifted zodiac.
pub(super) fn houses_offset(
    armc_deg: f64,
    latitude_deg: f64,
    obliquity_deg: f64,
    system: HouseSystem,
    offset_deg: f64,
) -> Result<Houses> {
    check(armc_deg, latitude_deg, obliquity_deg)?;
    let s = Sphere::new(
        armc_deg.to_radians(),
        latitude_deg.to_radians(),
        obliquity_deg.to_radians(),
    );
    let a = angles(&s);
    let asc = a.ascendant_deg - offset_deg;
    let mc = a.mc_deg - offset_deg;
    let mut c = [0.0f64; 12];
    let equal = |c: &mut [f64; 12], start: f64, at: usize| {
        for (i, v) in c.iter_mut().enumerate() {
            *v = start + 30.0 * (i as f64 - at as f64);
        }
    };
    use HouseSystem::*;
    match system {
        WholeSign => equal(&mut c, (norm360(asc) / 30.0).floor() * 30.0, 0),
        Equal => equal(&mut c, asc, 0),
        EqualMc => equal(&mut c, mc, 9),
        Vehlow => equal(&mut c, asc - 15.0, 0),
        EqualAries => equal(&mut c, 0.0, 0),
        Carter => {
            let asc_r = (asc + offset_deg).to_radians();
            let ra_asc = (asc_r.sin() * s.eps.cos()).atan2(asc_r.cos());
            for (i, v) in c.iter_mut().enumerate() {
                *v = s.lon_of_ra(ra_asc + (i as f64) * PI / 6.0).to_degrees() - offset_deg;
            }
            c[0] = asc;
        }
        Krusinski => {
            // Ascendant direction A (on the horizon, so A ⟂ zenith Z).
            let asc_r = (asc + offset_deg).to_radians();
            let (sl, cl) = asc_r.sin_cos();
            let (se, ce) = s.eps.sin_cos();
            let a = [cl, sl * ce, sl * se];
            let b = add(s.z, scale(a, -dot(s.z, a)));
            let nb = dot(b, b).sqrt();
            let b = scale(b, 1.0 / nb);
            for (i, v) in c.iter_mut().enumerate() {
                // House 1 at A, 12 at +30° towards Z, …: house k at
                // θ = −30°·(k − 1).
                let th = -(i as f64) * PI / 6.0;
                let p = add(scale(a, th.cos()), scale(b, th.sin()));
                *v = s.lon_of_ra(p[1].atan2(p[0])).to_degrees() - offset_deg;
            }
            c[0] = asc;
            c[9] = mc;
            c[3] = mc + 180.0;
            c[6] = asc + 180.0;
        }
        Horizontal => {
            // Azimuth A from north through east: house k at 90° − 30°(k−1)
            // (10 at the south point). In the tropics the MC can lie north
            // of the zenith; then house 10 is at the north point and the
            // houses run north → east: A = 90° + 30°(k−1).
            let mc_r = (mc + offset_deg).to_radians();
            let (sl, cl) = mc_r.sin_cos();
            let (se, ce) = s.eps.sin_cos();
            let mc_north = dot([cl, sl * ce, sl * se], s.n) > 0.0;
            let dir = if mc_north { 1.0 } else { -1.0 };
            for k in [0usize, 1, 2, 9, 10, 11] {
                let az = (90.0 + dir * 30.0 * k as f64).to_radians();
                let h = add(scale(s.n, az.cos()), scale(s.e, az.sin()));
                c[k] = s.meet(cross(s.z, h), h).to_degrees() - offset_deg;
            }
            for i in [3, 4, 5, 6, 7, 8] {
                c[i] = c[(i + 6) % 12] + 180.0;
            }
        }
        Apc => {
            let asc_r = (asc + offset_deg).to_radians();
            let dec = s.dec(asc_r);
            let d = declination_circle_cusps(&s, dec, "APC")?;
            for (v, x) in c.iter_mut().zip(d) {
                *v = x.to_degrees() - offset_deg;
            }
            c[0] = asc;
            c[9] = mc;
            c[3] = mc + 180.0;
            c[6] = asc + 180.0;
        }
        PullenSd | PullenSr => {
            let q = norm360(asc - mc);
            let (top, bottom) = if system == PullenSd {
                pullen_sd(q)
            } else {
                pullen_sr(q)?
            };
            // top: houses 10, 11, 12; bottom: houses 7, 8, 9.
            c[9] = mc;
            c[10] = mc + top[0];
            c[11] = c[10] + top[1];
            c[0] = asc;
            c[1] = asc + bottom[0];
            c[2] = c[1] + bottom[1];
            for i in [3, 4, 5, 6, 7, 8] {
                c[i] = c[(i + 6) % 12] + 180.0;
            }
        }
        Porphyry | Sripati => {
            let q1 = norm360(asc - mc) / 3.0;
            let q2 = norm360(mc + 180.0 - asc) / 3.0;
            let p = porphyry(mc, asc, q1, q2);
            if system == Porphyry {
                c = p;
            } else {
                for i in 0..12 {
                    let prev = p[(i + 11) % 12];
                    c[i] = prev + norm360(p[i] - prev) / 2.0;
                }
            }
        }
        _ => {
            // Quadrant systems: compute houses 11, 12, 2, 3 in radians.
            let q = quadrant(&s, system)?;
            let off = offset_deg.to_radians();
            c[0] = asc;
            c[9] = mc;
            c[10] = (q[0] - off).to_degrees();
            c[11] = (q[1] - off).to_degrees();
            c[1] = (q[2] - off).to_degrees();
            c[2] = (q[3] - off).to_degrees();
            if system == Meridian || system == Morinus {
                // Houses 1 and 10 are themselves equator projections.
                let proj = |ra: f64| -> f64 {
                    if system == Meridian {
                        s.lon_of_ra(ra)
                    } else {
                        morinus_lon(&s, ra)
                    }
                };
                c[9] = (proj(s.armc) - off).to_degrees();
                c[0] = (proj(s.armc + FRAC_PI_2) - off).to_degrees();
            }
            for i in [3, 4, 5, 6, 7, 8] {
                c[i] = c[(i + 6) % 12] + 180.0;
            }
        }
    }
    for v in c.iter_mut() {
        *v = norm360(*v);
    }
    let shift = |x: f64| norm360(x - offset_deg);
    Ok(Houses {
        cusps_deg: c,
        angles: Angles {
            ascendant_deg: shift(a.ascendant_deg),
            mc_deg: shift(a.mc_deg),
            armc_deg: a.armc_deg,
            vertex_deg: shift(a.vertex_deg),
            east_point_deg: shift(a.east_point_deg),
        },
        obliquity_deg,
    })
}

/// Cusps 1–12 (radians) from a parallel of declination `dec` divided into
/// six equal hour-angle parts above and below the horizon, projected along
/// circles through the north and south points of the horizon (APC,
/// Sunshine).
fn declination_circle_cusps(s: &Sphere, dec: f64, what: &'static str) -> Result<[f64; 12]> {
    let sa = Sphere::semi_arc(s.phi, dec).ok_or(Error::OutOfRange(match what {
        "APC" => "APC: the Ascendant's parallel is circumpolar",
        _ => "Sunshine: undefined when the Sun is circumpolar",
    }))?;
    let na = PI - sa;
    // Hour angle (west positive) of each cusp's division point.
    let h = [
        -sa,
        -sa - na / 3.0,
        -sa - 2.0 * na / 3.0,
        PI,
        sa + 2.0 * na / 3.0,
        sa + na / 3.0,
        sa,
        2.0 * sa / 3.0,
        sa / 3.0,
        0.0,
        -sa / 3.0,
        -2.0 * sa / 3.0,
    ];
    let (sd, cd) = dec.sin_cos();
    let mut out = [0.0; 12];
    for (o, hk) in out.iter_mut().zip(h) {
        let ra = s.armc - hk;
        *o = s.through_ns([cd * ra.cos(), cd * ra.sin(), sd]);
    }
    Ok(out)
}

/// Pullen SD house sizes (degrees): (houses 10, 11, 12), (houses 7, 8, 9);
/// `q` is the arc MC → Ascendant.
pub(super) fn pullen_sd(q: f64) -> ([f64; 3], [f64; 3]) {
    let w = 180.0 - q;
    if q < 30.0 {
        ([q / 2.0, 0.0, q / 2.0], [0.3 * w, 0.4 * w, 0.3 * w])
    } else if q > 150.0 {
        ([0.3 * q, 0.4 * q, 0.3 * q], [w / 2.0, 0.0, w / 2.0])
    } else {
        let n = (90.0 - q) / 4.0;
        let x = (q - 30.0) / 2.0;
        ([x + n, x, x + n], [x + 3.0 * n, x + 4.0 * n, x + 3.0 * n])
    }
}

/// Pullen SR house sizes (degrees), as [`pullen_sd`].
pub(super) fn pullen_sr(q: f64) -> Result<([f64; 3], [f64; 3])> {
    if !(q > 0.0 && q < 180.0) {
        return Err(Error::OutOfRange("Pullen SR: degenerate quadrant"));
    }
    let target = (180.0 - q) / q;
    let f = |r: f64| r * r * r * (2.0 + r) / (2.0 * r + 1.0);
    // f increases from 0 (r = 0) to ∞; bracket and bisect.
    let (mut lo, mut hi) = (0.0f64, 1.0f64);
    while f(hi) < target {
        hi *= 2.0;
        if hi > 1e6 {
            return Err(Error::OutOfRange("Pullen SR: quadrant too small"));
        }
    }
    for _ in 0..200 {
        let mid = 0.5 * (lo + hi);
        if f(mid) < target {
            lo = mid;
        } else {
            hi = mid;
        }
    }
    let r = 0.5 * (lo + hi);
    let x = q / (2.0 * r + 1.0);
    let r3 = r * r * r;
    Ok(([r * x, x, r * x], [r3 * x, r3 * r * x, r3 * x]))
}

/// Sunshine house cusps (Makransky) for a sidereal time, latitude,
/// obliquity and the Sun's declination (all degrees): the Sun's diurnal and
/// nocturnal semi-arcs divided in six, projected onto the ecliptic by
/// circles through the north and south points of the horizon. Houses 1, 4,
/// 7, 10 are the angles. Error if the Sun is circumpolar.
pub fn sunshine_houses_from_armc(
    armc_deg: f64,
    latitude_deg: f64,
    obliquity_deg: f64,
    sun_declination_deg: f64,
) -> Result<Houses> {
    sunshine_offset(
        armc_deg,
        latitude_deg,
        obliquity_deg,
        sun_declination_deg,
        0.0,
    )
}

pub(super) fn sunshine_offset(
    armc_deg: f64,
    latitude_deg: f64,
    obliquity_deg: f64,
    sun_declination_deg: f64,
    offset_deg: f64,
) -> Result<Houses> {
    if !(sun_declination_deg.is_finite() && sun_declination_deg.abs() <= 90.0) {
        return Err(Error::OutOfRange("Sun declination"));
    }
    // Start from Equal houses for the angles, then replace the cusps.
    let mut h = houses_offset(
        armc_deg,
        latitude_deg,
        obliquity_deg,
        HouseSystem::Equal,
        offset_deg,
    )?;
    let s = Sphere::new(
        armc_deg.to_radians(),
        latitude_deg.to_radians(),
        obliquity_deg.to_radians(),
    );
    let d = declination_circle_cusps(&s, sun_declination_deg.to_radians(), "Sunshine")?;
    for (v, x) in h.cusps_deg.iter_mut().zip(d) {
        *v = norm360(x.to_degrees() - offset_deg);
    }
    h.cusps_deg[0] = h.angles.ascendant_deg;
    h.cusps_deg[9] = h.angles.mc_deg;
    h.cusps_deg[3] = norm360(h.angles.mc_deg + 180.0);
    h.cusps_deg[6] = norm360(h.angles.ascendant_deg + 180.0);
    Ok(h)
}

fn porphyry(mc: f64, asc: f64, q1: f64, q2: f64) -> [f64; 12] {
    let mut p = [0.0; 12];
    p[9] = mc;
    p[10] = mc + q1;
    p[11] = mc + 2.0 * q1;
    p[0] = asc;
    p[1] = asc + q2;
    p[2] = asc + 2.0 * q2;
    for i in [3, 4, 5, 6, 7, 8] {
        p[i] = p[(i + 6) % 12] + 180.0;
    }
    p
}

/// Ecliptic longitude of the equator point at right ascension `ra`
/// (projection along a circle through the ecliptic poles).
fn morinus_lon(s: &Sphere, ra: f64) -> f64 {
    (ra.sin() * s.eps.cos()).atan2(ra.cos())
}

/// Cusps 11, 12, 2, 3 (radians) for the quadrant systems.
pub(super) fn quadrant(s: &Sphere, system: HouseSystem) -> Result<[f64; 4]> {
    use HouseSystem::*;
    let third = PI / 6.0; // 30°
    Ok(match system {
        Regiomontanus => {
            let at = |h: f64| s.through_ns(add(scale(s.u, h.cos()), scale(s.e, h.sin())));
            [at(third), at(2.0 * third), at(4.0 * third), at(5.0 * third)]
        }
        Campanus => {
            let at = |h: f64| s.through_ns(add(scale(s.z, h.cos()), scale(s.e, h.sin())));
            [at(third), at(2.0 * third), at(4.0 * third), at(5.0 * third)]
        }
        Meridian => {
            let at = |h: f64| s.lon_of_ra(s.armc + h);
            [at(third), at(2.0 * third), at(4.0 * third), at(5.0 * third)]
        }
        Morinus => {
            let at = |h: f64| morinus_lon(s, s.armc + h);
            [at(third), at(2.0 * third), at(4.0 * third), at(5.0 * third)]
        }
        Alcabitius => {
            let asc = s.meet(s.z, s.e);
            let d = Sphere::semi_arc(s.phi, s.dec(asc)).ok_or(Error::OutOfRange(
                "Alcabitius: the Ascendant degree is circumpolar at this latitude",
            ))?;
            let nsa = PI - d;
            let at = |ra: f64| s.lon_of_ra(s.armc + ra);
            [
                at(d / 3.0),
                at(2.0 * d / 3.0),
                at(d + nsa / 3.0),
                at(d + 2.0 * nsa / 3.0),
            ]
        }
        Koch => {
            let mc = s.meet(s.e, s.u);
            let d = Sphere::semi_arc(s.phi, s.dec(mc)).ok_or(Error::OutOfRange(
                "Koch: undefined inside the polar circles (MC degree circumpolar)",
            ))?;
            let at = |dt: f64| s.asc(s.armc + dt, s.phi);
            [
                at(-2.0 * d / 3.0),
                at(-d / 3.0),
                at(d / 3.0),
                at(2.0 * d / 3.0),
            ]
        }
        Topocentric => {
            let pole = |k: f64| (k * s.phi.tan()).atan();
            [
                s.asc(s.armc - 2.0 * third, pole(1.0 / 3.0)),
                s.asc(s.armc - third, pole(2.0 / 3.0)),
                s.asc(s.armc + third, pole(2.0 / 3.0)),
                s.asc(s.armc + 2.0 * third, pole(1.0 / 3.0)),
            ]
        }
        Placidus => [
            placidus(s, 1.0 / 3.0, true)?,
            placidus(s, 2.0 / 3.0, true)?,
            placidus(s, 1.0 / 3.0, false)?,
            placidus(s, 2.0 / 3.0, false)?,
        ],
        Sunshine => {
            return Err(Error::OutOfRange(
                "Sunshine houses need the Sun: use Engine::houses_at",
            ));
        }
        _ => return Err(Error::OutOfRange("not a quadrant house system")),
    })
}

/// Placidus cusp: the ecliptic point whose right ascension exceeds ARMC by
/// `f × SA` (above the horizon: houses 11, 12) or by `SA + f × (π − SA)`
/// (below: houses 2, 3), with SA its own diurnal semi-arc. Solved by
/// fixed-point iteration on the longitude.
fn placidus(s: &Sphere, f: f64, above: bool) -> Result<f64> {
    let err =
        || Error::OutOfRange("Placidus: undefined inside the polar circles (circumpolar degree)");
    let target = |lon: f64| -> Option<f64> {
        let sa = Sphere::semi_arc(s.phi, s.dec(lon))?;
        Some(if above { f * sa } else { sa + f * (PI - sa) })
    };
    // Start from the Porphyry-like guess: equal right-ascension steps.
    let mut lon = s.lon_of_ra(
        s.armc
            + if above {
                f * FRAC_PI_2
            } else {
                FRAC_PI_2 * (1.0 + f)
            },
    );
    let step = |x: f64| -> Result<f64> { Ok(s.lon_of_ra(s.armc + target(x).ok_or_else(err)?)) };
    let wrap = |d: f64| (d + PI).rem_euclid(TAU) - PI;
    // The cusp is the fixed point of `step`. Secant steps on
    // g(x) = step(x) − x reach it in a few iterations; plain iteration of
    // `step` (linear convergence) takes over if a secant step misbehaves.
    let (mut x0, mut g0) = (lon, wrap(step(lon)? - lon));
    let mut x1 = (x0 + g0).rem_euclid(TAU);
    for _ in 0..12 {
        let next = step(x1)?;
        let g1 = wrap(next - x1);
        if g1.abs() < 1e-13 {
            return Ok(next);
        }
        let d = g1 - g0;
        let jump = if d != 0.0 {
            -g1 * wrap(x1 - x0) / d
        } else {
            g1
        };
        let jump = if jump.is_finite() && jump.abs() < 0.5 {
            jump
        } else {
            g1
        };
        (x0, g0) = (x1, g1);
        x1 = (x1 + jump).rem_euclid(TAU);
    }
    lon = x1;
    for _ in 0..200 {
        let next = step(lon)?;
        let diff = wrap(next - lon);
        lon = next;
        if diff.abs() < 1e-13 {
            return Ok(lon);
        }
    }
    Err(Error::NoConvergence)
}

/// The 36 Gauquelin sectors (start of sectors 1–36, degrees, tropical) for a
/// sidereal time, latitude and obliquity (degrees). Sector 1 begins at the
/// Ascendant and the numbers run clockwise (with the diurnal motion): 10
/// begins at the MC, 19 at the Descendant, 28 at the IC. Undefined where
/// a needed degree is circumpolar.
pub fn gauquelin_sectors(
    armc_deg: f64,
    latitude_deg: f64,
    obliquity_deg: f64,
) -> Result<[f64; 36]> {
    check(armc_deg, latitude_deg, obliquity_deg)?;
    let s = Sphere::new(
        armc_deg.to_radians(),
        latitude_deg.to_radians(),
        obliquity_deg.to_radians(),
    );
    let a = angles(&s);
    let mut out = [0.0; 36];
    for k in 0..9 {
        let f = k as f64 / 9.0;
        // Sectors 1–9: from the Ascendant up to the MC, the fraction of the
        // diurnal semi-arc still to run before culmination is 1 − f.
        out[k] = if k == 0 {
            a.ascendant_deg
        } else {
            norm360(placidus(&s, 1.0 - f, true)?.to_degrees())
        };
        // Sectors 10–18: from the MC down to the Descendant (west, above
        // the horizon): opposite the points 28–36 below the eastern horizon.
        out[9 + k] = if k == 0 {
            a.mc_deg
        } else {
            // West, above the horizon, f of the semi-arc past the meridian:
            // the opposite point is east, below the horizon, (1 − f) of the
            // nocturnal semi-arc before lower culmination's antipode.
            norm360(placidus(&s, 1.0 - f, false)?.to_degrees() + 180.0)
        };
        out[18 + k] = norm360(out[k] + 180.0);
        out[27 + k] = norm360(out[9 + k] + 180.0);
    }
    Ok(out)
}
