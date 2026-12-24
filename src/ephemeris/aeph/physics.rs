//! Orbit arithmetic for unpacking `.aeph` pages.
//!
//! As in `model`, results must be the same bit for bit on every machine:
//! only `+ − × ÷ √` in a fixed order. The nodes of a segment are worked out
//! in groups (see `wide`), each as it would be alone.
//!
//! Sources:
//! * Picard iteration on Chebyshev nodes: C. W. Clenshaw, H. J. Norton,
//!   *The Computer Journal* 6 (1963) 88–92; X. Bai, J. L. Junkins, *Journal
//!   of the Astronautical Sciences* 58 (2011) 583–613.
//! * Post-Newtonian accelerations, oblateness, lunar gravity field: R. S.
//!   Park et al., *AJ* 161:105 (2021) §2; IERS Conventions (2010) eq. 10.12.
//! * Mean elements and largest periodic terms of the Moon: J. Meeus,
//!   *Astronomical Algorithms*, 2nd ed. ch. 47; Cassini's laws: ch. 53.

use super::MAX_DEGREE;
use super::long_term::{EARTH_POLE, ECLIPTIC_POLE, LONG_TERM_SPAN, MOON_ARGUMENTS};
use super::model::{MAX_PERTURBERS, Perturbers, fit, nodes};
use super::wide::{WIDTH, Wide, Wide3, groups};
use crate::cheb::clenshaw;
use core::ops::{Add, Mul, Sub};

type V3 = [f64; 3];

const PI: f64 = core::f64::consts::PI;
const GM_SUN: f64 = 132_712_440_041.279_42;
/// The Sun loses mass by shining and as wind: yearly rate of its GM as a
/// fraction (measured from DE441's Mercury and Venus).
const SUN_LOSS: f64 = -9e-14;
/// Speed of light squared, km²/s².
const C2: f64 = 299_792.458 * 299_792.458;
/// J2, J3 and equatorial radius of the Earth.
const EARTH_J2: f64 = 1.082_626e-3;
/// DE441 lets J2 grow with the square of time, per century² (measured
/// from its Moon, the same over 30,000 years).
const J2_GROWTH: f64 = 8.324e-6;
const EARTH_J3: f64 = -2.532_4e-6;
/// How much the Earth yields to the tide (Love number).
const EARTH_K2: f64 = 0.3;
const EARTH_RADIUS: f64 = 6_378.136_6;
/// J2, C22 and reference radius of the Moon.
const MOON_J2: f64 = 2.032_157e-4;
const MOON_C22: f64 = 2.238_274e-5;
const MOON_RADIUS: f64 = 1_738.0;
const JULIAN_CENTURY_S: f64 = 36_525.0 * 86_400.0;
/// How closely the equations are solved, in steps.
const TOLERANCE: f64 = 1.0 / 16.0;
/// Most passes over the forces, and most solutions of the two-body part
/// within a pass; both loops normally stop much earlier.
const MAX_PASSES: usize = 10;
const MAX_ITERATIONS: usize = 60;

/// Which forces act besides the central body and the perturbers.
#[derive(Debug, Clone, Copy, PartialEq)]
pub enum Kind {
    /// A planet around the Sun.
    Planet,
    /// The Sun around the barycenter of the Solar System; perturbers are
    /// relative to the Sun.
    Sun,
    /// The Earth–Moon barycenter around the Sun.
    EarthMoon,
    /// The Moon around the Earth, which is at `f × r` from the Earth–Moon
    /// barycenter; perturbers (the Sun first) are relative to the latter.
    Moon { f: f64 },
}

/// A vector of numbers or of groups of them.
type Vector<T> = [T; 3];

#[inline(always)]
fn dot<T: Copy + Add<Output = T> + Mul<Output = T>>(a: Vector<T>, b: Vector<T>) -> T {
    a[0] * b[0] + a[1] * b[1] + a[2] * b[2]
}

#[inline(always)]
fn sub<T: Copy + Sub<Output = T>>(a: Vector<T>, b: Vector<T>) -> Vector<T> {
    [a[0] - b[0], a[1] - b[1], a[2] - b[2]]
}

/// Adds `k × v` to `a`.
#[inline(always)]
fn add<K: Copy + Mul<T, Output = T>, T: Copy + Add<Output = T>>(
    a: &mut Vector<T>,
    k: K,
    v: Vector<T>,
) {
    for c in 0..3 {
        a[c] = a[c] + k * v[c];
    }
}

/// `mu / |r|³`, 0 without a central body.
#[inline(always)]
fn central(mu: f64, r: Wide3) -> Wide {
    if mu == 0.0 {
        return Wide::ZERO;
    }
    let d2 = dot(r, r);
    mu / (d2 * d2.sqrt())
}

/// The Sun's tide on the Moon, to first order in its distance `r`.
#[inline(always)]
fn tide(n: &Nodes, r: Wide3) -> Wide3 {
    let s = n.pos[0];
    let (d2, k) = n.sun;
    let z = 3.0 * dot(s, r) / d2;
    [0, 1, 2].map(|c| k * (z * s[c] - r[c]))
}

/// [`det_cos`](super::model::det_cos) of some angles together.
#[inline]
fn det_cos<const N: usize>(t: [Wide; N]) -> [Wide; N] {
    // Without branches, which would be taken at random.
    let far = |t: f64| u64::from(t > PI / 2.0);
    let sign = t.map(|t| t.map(|t| f64::from_bits(1f64.to_bits() | far(t) << 63)));
    // t or π − t; only its square counts.
    let t2 = t.map(|t| {
        let t = t.map(|t| f64::from_bits(PI.to_bits() & far(t).wrapping_neg()) - t);
        t * t
    });
    let (mut term, mut sum) = ([Wide::of(1.0); N], [Wide::of(1.0); N]);
    for i in 1..14 {
        let k = (2 * i) as f64;
        let k = (k - 1.0) * k;
        for a in 0..N {
            term[a] = -term[a] * t2[a] / k;
            sum[a] = sum[a] + term[a];
        }
    }
    core::array::from_fn(|a| sign[a] * sum[a])
}

/// Sine and cosine of an angle in degrees.
#[inline]
fn sin_cos(deg: Wide) -> (Wide, Wide) {
    let d = deg - 360.0 * (deg / 360.0).round(); // [−180, 180]
    let s = d.map(|d| f64::from_bits(1f64.to_bits() | u64::from(d < 0.0) << 63));
    let a = d * s;
    let r = PI / 180.0;
    let [sin, cos] = det_cos([(90.0 - a).abs() * r, a * r]);
    (s * sin, cos)
}

/// The Moon's largest periodic terms: multiples of D, M, M', F; longitude
/// (10⁻⁶ degrees, sine), distance (km, cosine).
const MOON_LONGITUDE_DISTANCE: [([i8; 4], f64, f64); 24] = [
    ([0, 0, 1, 0], 6_288_774.0, -20_905.355),
    ([2, 0, -1, 0], 1_274_027.0, -3_699.111),
    ([2, 0, 0, 0], 658_314.0, -2_955.968),
    ([0, 0, 2, 0], 213_618.0, -569.925),
    ([0, 1, 0, 0], -185_116.0, 48.888),
    ([0, 0, 0, 2], -114_332.0, -3.149),
    ([2, 0, -2, 0], 58_793.0, 246.158),
    ([2, -1, -1, 0], 57_066.0, -152.138),
    ([2, 0, 1, 0], 53_322.0, -170.733),
    ([2, -1, 0, 0], 45_758.0, -204.586),
    ([0, 1, -1, 0], -40_923.0, -129.62),
    ([1, 0, 0, 0], -34_720.0, 108.743),
    ([0, 1, 1, 0], -30_383.0, 104.755),
    ([2, 0, 0, -2], 15_327.0, 10.321),
    ([0, 0, 1, 2], -12_528.0, 0.0),
    ([0, 0, 1, -2], 10_980.0, 79.661),
    ([4, 0, -1, 0], 10_675.0, -34.782),
    ([0, 0, 3, 0], 10_034.0, -23.21),
    ([4, 0, -2, 0], 8_548.0, -21.636),
    ([2, 1, -1, 0], -7_888.0, 24.208),
    ([2, 1, 0, 0], -6_766.0, 30.824),
    ([1, 0, -1, 0], -5_163.0, -8.379),
    ([1, 1, 0, 0], 4_987.0, -16.675),
    ([2, -1, 1, 0], 4_036.0, -12.831),
];
/// The same for latitude (10⁻⁶ degrees, sine).
const MOON_LATITUDE: [([i8; 4], f64); 10] = [
    ([0, 0, 0, 1], 5_128_122.0),
    ([0, 0, 1, 1], 280_602.0),
    ([0, 0, 1, -1], 277_693.0),
    ([2, 0, 0, -1], 173_237.0),
    ([2, 0, -1, 1], 55_413.0),
    ([2, 0, -1, -1], 46_271.0),
    ([2, 0, 0, 1], 32_573.0),
    ([0, 0, 2, 1], 17_198.0),
    ([2, 0, 1, -1], 9_266.0),
    ([0, 0, 2, -1], 8_822.0),
];

/// What changes over centuries only.
pub struct Slow {
    /// The ecliptic of date: the J2000 equinox projected on it, the
    /// direction 90° ahead, the pole.
    pub ecliptic: [V3; 3],
    /// The Earth's mean pole.
    pub pole: V3,
    /// Corrections to the mean arguments `L, D, M, M', F`, degrees.
    pub arguments: [f64; 5],
}

/// Values `t` Julian centuries from J2000, for 15,000 years each way.
pub fn slow(t: f64) -> Slow {
    let s = (t / LONG_TERM_SPAN).clamp(-1.0, 1.0);
    let c = |c: &[f64]| clenshaw(c, s).0;
    let (x, y) = (c(&ECLIPTIC_POLE[0]), c(&ECLIPTIC_POLE[1]));
    let n = [x, y, (1.0 - x * x - y * y).sqrt()];
    let k = 1.0 / (1.0 - x * x).sqrt();
    let e1 = [(1.0 - x * x) * k, -x * y * k, -x * n[2] * k];
    let e2 = [
        n[1] * e1[2] - n[2] * e1[1],
        n[2] * e1[0] - n[0] * e1[2],
        n[0] * e1[1] - n[1] * e1[0],
    ];
    let p = [0, 1, 2].map(|a| c(&EARTH_POLE[a]));
    let k = 1.0 / dot(p, p).sqrt();
    Slow {
        ecliptic: [e1, e2, n],
        pole: p.map(|v| v * k),
        arguments: [0, 1, 2, 3, 4].map(|a| c(&MOON_ARGUMENTS[a])),
    }
}

/// From the ecliptic of date to ICRF.
fn from_ecliptic(s: &Slow, v: Wide3) -> Wide3 {
    let [a, b, c] = &s.ecliptic;
    [0, 1, 2].map(|i| v[0] * a[i] + v[1] * b[i] + v[2] * c[i])
}

/// Mean arguments of the Moon's motion, degrees: mean longitude (from the
/// first axis of [`Slow::ecliptic`]), elongation, the Sun's and the Moon's
/// anomaly, argument of latitude.
pub fn mean_arguments(t: Wide, s: &Slow) -> [Wide; 5] {
    let precession = t * 1.396_971;
    let a = [
        218.316_447_7 + t * (481_267.881_234_21 + t * -0.001_578_6) - precession,
        297.850_192_1 + t * (445_267.111_403_4 + t * -0.001_881_9),
        357.529_109_2 + t * (35_999.050_290_9 - t * 0.000_153_6),
        134.963_396_4 + t * (477_198.867_505_5 + t * 0.008_741_4),
        93.272_095 + t * (483_202.017_523_3 - t * 0.003_653_9),
    ];
    [0, 1, 2, 3, 4].map(|i| a[i] + s.arguments[i])
}

/// [`mean_arguments`] at one time, TDB seconds from J2000.
#[allow(dead_code)]
pub fn mean_arguments_at(et: f64) -> [f64; 5] {
    let t = et / JULIAN_CENTURY_S;
    mean_arguments(Wide::of(t), &slow(t)).map(|a| a.0[0])
}

/// The Moon's approximate ecliptic longitude and latitude (degrees) and
/// distance (km) from its mean arguments (largest terms of ELP 2000,
/// Chapront-Touzé & Chapront 1988).
pub fn rough_spherical([l, d, m, mp, f]: [Wide; 5]) -> Wide3 {
    let angle = |k: &[i8; 4]| {
        f64::from(k[0]) * d + f64::from(k[1]) * m + f64::from(k[2]) * mp + f64::from(k[3]) * f
    };
    let (mut lon, mut lat, mut r) = (l, Wide::ZERO, Wide::of(385_000.56));
    for (k, dl, dr) in &MOON_LONGITUDE_DISTANCE {
        let (s, c) = sin_cos(angle(k));
        lon = lon + dl * 1e-6 * s;
        r = r + *dr * c;
    }
    for (k, db) in &MOON_LATITUDE {
        lat = lat + db * 1e-6 * sin_cos(angle(k)).0;
    }
    [lon, lat, r]
}

/// The Moon's approximate geocentric position, km, good to about 0.1 %.
fn rough_moon(et: Wide, s: &Slow) -> Wide3 {
    let [lon, lat, r] = rough_spherical(mean_arguments(et / JULIAN_CENTURY_S, s));
    let ((sl, cl), (sb, cb)) = (sin_cos(lon), sin_cos(lat));
    from_ecliptic(s, [r * cb * cl, r * cb * sl, r * sb])
}

/// The pole of the Earth, and the Moon's long axis and pole.
fn axes(et: Wide, s: &Slow) -> [Wide3; 3] {
    let [l, d, _, _, f] = mean_arguments(et / JULIAN_CENTURY_S, s);
    // Nutation of the Earth's pole, two largest terms, from the equinox and
    // the solstice of date.
    let [e1, e2, n] = s.ecliptic;
    let cos = dot(s.pole, n);
    let across = sub(s.pole, n.map(|v| v * cos)); // sin ε towards the pole
    let ahead = [
        n[1] * across[2] - n[2] * across[1],
        n[2] * across[0] - n[0] * across[2],
        n[0] * across[1] - n[1] * across[0],
    ];
    let sin = dot(across, across).sqrt();
    // Longitude of the first axis from the equinox of date, which is 90°
    // behind the pole's: as sine and cosine.
    let (y, x) = (dot(across, e1) / sin, dot(across, e2) / sin);
    let ((so, co), (s2, c2)) = (sin_cos(l - f), sin_cos(2.0 * (l - d)));
    let (so, co) = (so * x + co * y, co * x - so * y);
    let (x2, y2) = (x * x - y * y, 2.0 * x * y);
    let (s2, c2) = (s2 * x2 + c2 * y2, c2 * x2 - s2 * y2);
    let arcsec = PI / 648_000.0;
    let mut pole = s.pole.map(Wide::of);
    let n = n.map(Wide::of);
    let ahead = ahead.map(Wide::of);
    let across = across.map(Wide::of);
    // What DE441's pole differs by, in the long run.
    let t = et / JULIAN_CENTURY_S;
    add(&mut pole, t * t * (4.5e-8 - 1.6e-10 * t), ahead);
    add(&mut pole, t * (4.0e-6 - 8.0e-9 * t), across);
    add(&mut pole, (17.2 * so + 1.32 * s2) * arcsec, ahead);
    let deps = (9.2 * co + 0.57 * c2) * arcsec;
    add(&mut pole, deps * cos / sin, across);
    add(&mut pole, -deps * sin, n);
    // Cassini: the Moon's equator is tilted to the ecliptic, with its
    // ascending node at the orbit's descending one. The tilt is 1.543°; a
    // little more makes up for small forces left out.
    let ((sa, ca), (sn, cn)) = (sin_cos(l), sin_cos(l - f));
    let (si, ci) = (0.031_4, 0.999_506_9);
    [
        pole,
        from_ecliptic(s, [ca, sa, Wide::ZERO]),
        from_ecliptic(s, [-si * sn, si * cn, Wide::of(ci)]),
    ]
}

/// Adds the pull of the J2 term about the axis `n`:
/// `k = 3/2 J2 GM R²`.
#[inline(always)]
fn oblate(a: &mut Wide3, k: Wide, n: Wide3, r: Wide3) {
    let r2 = dot(r, r);
    let z = dot(r, n);
    let q = k / (r2 * r2 * r2.sqrt());
    add(a, q * (5.0 * z * z / r2 - 1.0), r);
    add(a, -2.0 * q * z, n);
}

/// What is known of a group of nodes before solving: the perturbers, and for the
/// Moon the Sun's velocity, the axes of both bodies.
#[derive(Clone)]
struct Nodes {
    pos: [Wide3; MAX_PERTURBERS],
    /// The Moon: the Sun's distance squared, and its GM over the cube.
    sun: (Wide, Wide),
    /// Planets: the perturbers' pull on the Sun, summed.
    on_sun: Wide3,
    /// Planets: GM of the Sun then, less its value at J2000.
    sun_loss: Wide,
    sun_velocity: Wide3,
    /// The Moon: J2 of the Earth then, in units of today's.
    flattening: Wide,
    axes: [Wide3; 3],
}

/// Post-Newtonian acceleration of the Moon minus that of the Earth: Sun,
/// Earth and Moon as point masses (Einstein–Infeld–Hoffmann). `r`, `v` are
/// geocentric; `sun`, `sun_v` relative to the Earth–Moon barycenter.
#[inline(always)]
fn relativity_moon(mu: f64, f: f64, r: Wide3, v: Wide3, sun: Wide3, sun_v: Wide3) -> Wide3 {
    const NONE: Wide3 = [Wide::ZERO; 3];
    let scale = |k: f64, a: Wide3| [k * a[0], k * a[1], k * a[2]];
    let gm = [GM_SUN, mu * (1.0 + f), -mu * f];
    let x = [sun, scale(f, r), scale(1.0 + f, r)];
    // Velocities relative to the Sun, which is nearly at rest.
    let u = [NONE, sub(scale(f, v), sun_v), sub(scale(1.0 + f, v), sun_v)];
    let mut inv = [NONE; 3];
    let mut newton = [NONE; 3];
    let mut potential = NONE;
    for (i, j) in [(0, 1), (0, 2), (1, 2)] {
        let w = sub(x[j], x[i]);
        let k = 1.0 / dot(w, w).sqrt();
        inv[i][j] = k;
        inv[j][i] = k;
    }
    for i in 0..3 {
        for j in 0..3 {
            if i != j {
                let w = sub(x[j], x[i]);
                let k = inv[i][j];
                potential[i] = potential[i] + gm[j] * k;
                add(&mut newton[i], gm[j] * k * k * k, w);
            }
        }
    }
    let on = |i: usize| {
        let mut a = NONE;
        for j in 0..3 {
            if j == i {
                continue;
            }
            let k = inv[i][j];
            let w = sub(x[j], x[i]);
            let along = dot(w, u[j]) * k;
            let m = -4.0 * potential[i] - potential[j] + dot(u[i], u[i]) + 2.0 * dot(u[j], u[j])
                - 4.0 * dot(u[i], u[j])
                - 1.5 * along * along
                + 0.5 * dot(w, newton[j]);
            let g = -(4.0 * dot(w, u[i]) - 3.0 * dot(w, u[j]));
            let q = gm[j] * k * k * k;
            add(&mut a, q * m, w);
            add(&mut a, q * g, sub(u[i], u[j]));
            add(&mut a, 3.5 * gm[j] * k, newton[j]);
        }
        a
    };
    scale(1.0 / C2, sub(on(2), on(1)))
}

/// Integration over one segment on the Chebyshev nodes of a given degree.
pub struct Solver {
    /// The nodes, descending.
    pub x: Vec<f64>,
    /// The same in groups.
    groups: Vec<Wide>,
    /// Accelerations at the nodes to velocity and position changes since
    /// the start of the segment (see [`Self::apply`]), for a half-length
    /// of 1.
    velocity: Vec<Wide>,
    position: Vec<Wide>,
    /// Values at the nodes to their derivatives.
    derivative: Vec<Wide>,
    /// Values at the nodes to coefficients, before scaling (see [`fit`]).
    series: Vec<Wide>,
    /// As `velocity` and `position`, at the end of the segment.
    end_velocity: Vec<f64>,
    end_position: Vec<f64>,
}

/// One body's motion while its segments are predicted in order.
pub struct Orbit<'a, P: Perturbers> {
    kind: Kind,
    mu: f64,
    perturbers: &'a P,
    /// Segment length, s.
    len: f64,
    /// Quantization step, km.
    step: f64,
    /// The nodes of the segment predicted last.
    known: Option<Vec<Nodes>>,
}

impl<'a, P: Perturbers> Orbit<'a, P> {
    /// `step` is the stream's quantization step, km.
    pub fn new(kind: Kind, mu: f64, perturbers: &'a P, len: f64, step: f64) -> Self {
        Orbit {
            kind,
            mu,
            perturbers,
            len,
            step,
            known: None,
        }
    }
}

impl Solver {
    pub fn new(n: usize) -> Solver {
        let x = nodes(n);
        let m = n + 1;
        // The integral from −1 of a Chebyshev series.
        let integral = |c: &[f64]| -> Vec<f64> {
            let g = |k: usize| c.get(k).copied().unwrap_or(0.0);
            let mut b = vec![0.0; c.len() + 1];
            for (k, bk) in b.iter_mut().enumerate().skip(1) {
                *bk = if k == 1 {
                    g(0) - g(2) / 2.0
                } else {
                    (g(k - 1) - g(k + 1)) / (2.0 * k as f64)
                };
            }
            let mut start = 0.0;
            for (k, &bk) in b.iter().enumerate().skip(1) {
                start += if k % 2 == 1 { bk } else { -bk };
            }
            b[0] = start;
            b
        };
        let mut s = Solver {
            velocity: Vec::new(),
            position: Vec::new(),
            derivative: Vec::new(),
            series: Vec::new(),
            end_velocity: vec![0.0; m],
            end_position: vec![0.0; m],
            groups: groups(&x),
            x,
        };
        let mut tables = [const { Vec::new() }; 4].map(|_: Vec<f64>| vec![0.0; m * m]);
        for j in 0..m {
            let mut e = vec![0.0; m];
            e[j] = 1.0;
            let c = fit(&e, &s.x, n);
            let v = integral(&c);
            let p = integral(&v);
            s.end_velocity[j] = clenshaw(&v, 1.0).0;
            s.end_position[j] = clenshaw(&p, 1.0).0;
            for i in 0..m {
                tables[0][i * m + j] = clenshaw(&v, s.x[i]).0;
                tables[1][i * m + j] = clenshaw(&p, s.x[i]).0;
                tables[2][i * m + j] = clenshaw(&c, s.x[i]).1;
            }
            // T_k(x_j) by the three-term recurrence.
            let (mut t0, mut t1) = (1.0, s.x[j]);
            for k in 0..m {
                tables[3][k * m + j] = t0;
                (t0, t1) = (t1, 2.0 * s.x[j] * t1 - t0);
            }
        }
        [s.velocity, s.position, s.derivative, s.series] = tables.map(|t| in_groups(&t, m));
        s
    }

    /// `matrix × values`, one axis at a time. The matrix is stored for a
    /// group of rows at a time, column by column.
    fn apply(&self, matrix: &[Wide], values: &[Wide3], out: &mut [Wide3]) {
        let m = self.x.len();
        let mut each = [[0.0; 3]; MAX_DEGREE + 1];
        for (i, e) in each[..m].iter_mut().enumerate() {
            *e = node(values, i);
        }
        for (rows, o) in matrix.chunks_exact(m).zip(out) {
            let (mut x, mut y, mut z) = (Wide::ZERO, Wide::ZERO, Wide::ZERO);
            for (&k, v) in rows.iter().zip(&each) {
                x = x + k * v[0];
                y = y + k * v[1];
                z = z + k * v[2];
            }
            *o = [x, y, z];
        }
    }

    /// Position and velocity at the start and the end of a segment with
    /// coefficients `c`. The stored polynomial gives the forces along it;
    /// their double integral plus a straight line, fitted to the whole
    /// segment, gives states free of most of the polynomial's rounding.
    fn end_states<P: Perturbers>(
        &self,
        o: &Orbit<P>,
        known: &[Nodes],
        c: [&[f64]; 3],
    ) -> [[V3; 2]; 2] {
        let m = self.x.len();
        let h = o.len / 2.0;
        let mut acc = vec![[Wide::ZERO; 3]; known.len()];
        let mut at = acc.clone();
        for (i, &x) in self.groups.iter().enumerate() {
            let mut v = [Wide::ZERO; 3];
            for a in 0..3 {
                let (p, dp) = series(c[a], x);
                at[i][a] = p;
                v[a] = dp / h;
            }
            acc[i] = forces(o.kind, o.mu, o.perturbers, &known[i], at[i], v);
            add(&mut acc[i], -central(o.mu, at[i]), at[i]);
        }
        let mut sum = vec![[Wide::ZERO; 3]; known.len()];
        self.apply(&self.position, &acc, &mut sum);
        let (mut mean, mut slope) = ([0.0; 3], [0.0; 3]);
        for (i, &x) in self.x.iter().enumerate() {
            let mut line = node(&at, i);
            add(&mut line, -h * h, node(&sum, i));
            add(&mut mean, 1.0 / m as f64, line);
            add(&mut slope, 2.0 * x / m as f64, line);
        }
        let (mut first, mut p, mut v) = (mean, mean, [0.0; 3]);
        add(&mut first, -1.0, slope);
        add(&mut p, 1.0, slope);
        add(&mut v, 1.0 / h, slope);
        let start = [first, v];
        let ends = self.end_position.iter().zip(&self.end_velocity);
        for (i, (&kp, &kv)) in ends.enumerate() {
            let a = node(&acc, i);
            add(&mut p, h * h * kp, a);
            add(&mut v, h * kv, a);
        }
        [start, [p, v]]
    }

    /// The state at the start of a segment, as a page holds it: position,
    /// then velocity × half the segment's length, in units of 1/4 step.
    /// (For making files.)
    #[allow(dead_code)]
    pub fn start_state<P: Perturbers>(
        &self,
        o: &Orbit<P>,
        c: [&[f64]; 3],
        seg_start: f64,
    ) -> [i64; 6] {
        let h = o.len / 2.0;
        let known = self.known(o.kind, o.perturbers, seg_start, h);
        let [p, v] = self.end_states(o, &known, c)[0];
        let unit = o.step / 4.0;
        core::array::from_fn(|i| {
            let x = if i < 3 { p[i] } else { v[i - 3] * h };
            (x / unit).round() as i64
        })
    }

    /// Predicts the coefficients of a page's first segment from
    /// [`Self::start_state`].
    pub fn predict_first<P: Perturbers>(
        &self,
        o: &mut Orbit<P>,
        state: [i64; 6],
        seg_start: f64,
    ) -> [Vec<f64>; 3] {
        let h = o.len / 2.0;
        let unit = o.step / 4.0;
        let p = core::array::from_fn(|i| state[i] as f64 * unit);
        let v = core::array::from_fn(|i| state[i + 3] as f64 * unit / h);
        let known = self.known(o.kind, o.perturbers, seg_start, h);
        self.solve(o, p, v, known)
    }

    /// Predicts the coefficients of the segment that starts at `seg_start`
    /// from those of the segment before it, by solving the equations of
    /// motion.
    pub fn predict<P: Perturbers>(
        &self,
        o: &mut Orbit<P>,
        prev: [&[f64]; 3],
        seg_start: f64,
    ) -> [Vec<f64>; 3] {
        let (kind, perts) = (o.kind, o.perturbers);
        let h = o.len / 2.0;
        let before = match o.known.take() {
            Some(k) => k,
            None => self.known(kind, perts, seg_start - o.len, h),
        };
        let [_, [p, v]] = self.end_states(o, &before, prev);
        let known = self.known(kind, perts, seg_start, h);
        self.solve(o, p, v, known)
    }

    /// Solves the equations of motion over one segment from the state at
    /// its start.
    fn solve<P: Perturbers>(
        &self,
        o: &mut Orbit<P>,
        p0: V3,
        v0: V3,
        known: Vec<Nodes>,
    ) -> [Vec<f64>; 3] {
        let (kind, mu, perts, tol) = (o.kind, o.mu, o.perturbers, o.step * TOLERANCE);
        let m = self.x.len();
        let h = o.len / 2.0;
        let (p0, v0) = (p0.map(Wide::of), v0.map(Wide::of));
        // First guess: the series of two-body motion for a short time.
        let w = central(mu, p0);
        let mut r: Vec<Wide3> = Vec::with_capacity(known.len());
        let line: Vec<Wide3> = self
            .groups
            .iter()
            .map(|&x| {
                let t = (x + 1.0) * h;
                let q = w * t * t;
                let c = 1.0 - q / 2.0 * (1.0 - q / 12.0 * (1.0 - q / 30.0 * (1.0 - q / 56.0)));
                let s =
                    t * (1.0 - q / 6.0 * (1.0 - q / 20.0 * (1.0 - q / 42.0 * (1.0 - q / 72.0))));
                r.push([0, 1, 2].map(|a| p0[a] * c + v0[a] * s));
                [0, 1, 2].map(|a| p0[a] + v0[a] * t)
            })
            .collect();
        let mut v = vec![v0; known.len()];
        let mut acc = vec![[Wide::ZERO; 3]; known.len()];
        let mut extra = acc.clone();
        let mut sum = acc.clone();
        // Forces other than the central one (and the Sun's tide on the Moon)
        // change little from pass to pass.
        let tidal = matches!(kind, Kind::Moon { .. });
        for pass in 0..MAX_PASSES {
            for (i, n) in known.iter().enumerate() {
                extra[i] = forces(kind, mu, perts, n, r[i], v[i]);
                if tidal {
                    add(&mut extra[i], -1.0, tide(n, r[i]));
                }
            }
            let mut moved_in_pass = 0.0;
            for it in 0..MAX_ITERATIONS {
                for (i, n) in known.iter().enumerate() {
                    let mut a = extra[i];
                    add(&mut a, -central(mu, r[i]), r[i]);
                    if tidal {
                        add(&mut a, 1.0, tide(n, r[i]));
                    }
                    acc[i] = a;
                }
                self.apply(&self.position, &acc, &mut sum);
                let mut moved = Wide::ZERO;
                for (i, r) in r.iter_mut().enumerate() {
                    for c in 0..3 {
                        let new = line[i][c] + h * h * sum[i][c];
                        moved = moved.larger((new - r[c]).abs());
                        r[c] = new;
                    }
                }
                let moved = moved.largest();
                if it == 0 {
                    moved_in_pass = moved;
                }
                // Later passes start close to the answer.
                if moved <= tol || (pass == 0 && moved <= tol * 1e3) {
                    break;
                }
            }
            self.apply(&self.velocity, &acc, &mut sum);
            for (v, s) in v.iter_mut().zip(&sum) {
                *v = [0, 1, 2].map(|c| v0[c] + h * s[c]);
            }
            if pass > 0 && moved_in_pass <= tol {
                break;
            }
        }
        o.known = Some(known);
        // The coefficients, as `fit` gives them.
        self.apply(&self.series, &r, &mut sum);
        let scale = 2.0 / m as f64;
        [0, 1, 2].map(|a| {
            (0..m)
                .map(|k| node(&sum, k)[a] * if k == 0 { scale / 2.0 } else { scale })
                .collect()
        })
    }

    fn known<P: Perturbers>(&self, kind: Kind, perts: &P, seg_start: f64, h: f64) -> Vec<Nodes> {
        let blank = Nodes {
            pos: [[Wide::ZERO; 3]; MAX_PERTURBERS],
            sun: (Wide::ZERO, Wide::ZERO),
            on_sun: [Wide::ZERO; 3],
            sun_loss: Wide::ZERO,
            sun_velocity: [Wide::ZERO; 3],
            flattening: Wide::of(1.0),
            axes: [[Wide::ZERO; 3]; 3],
        };
        let mut known = vec![blank; self.groups.len()];
        let slow = slow(seg_start / JULIAN_CENTURY_S);
        let count = perts.count();
        let times: Vec<Wide> = (self.groups.iter())
            .map(|&x| seg_start + (x + 1.0) * h)
            .collect();
        let mut pos = vec![[[Wide::ZERO; 3]; MAX_PERTURBERS]; times.len()];
        perts.positions_at(&times, &mut pos);
        for ((&et, n), pos) in times.iter().zip(&mut known).zip(pos) {
            n.pos = pos;
            match kind {
                Kind::Moon { .. } => {
                    n.axes = axes(et, &slow);
                    let d2 = dot(pos[0], pos[0]);
                    n.sun = (d2, GM_SUN / (d2 * d2.sqrt()));
                    let t = et / JULIAN_CENTURY_S;
                    n.flattening = 1.0 + J2_GROWTH * t * t;
                }
                _ => {
                    for (i, &p) in n.pos[..count].iter().enumerate() {
                        let d2 = dot(p, p);
                        add(&mut n.on_sun, -perts.gm(i) / (d2 * d2.sqrt()), p);
                    }
                    n.sun_loss = GM_SUN * SUN_LOSS * et / 31_557_600.0;
                    if kind == Kind::EarthMoon {
                        n.axes[0] = rough_moon(et, &slow);
                    }
                }
            }
        }
        if matches!(kind, Kind::Moon { .. }) {
            let sun: Vec<Wide3> = known.iter().map(|n| n.pos[0]).collect();
            let mut rate = vec![[Wide::ZERO; 3]; sun.len()];
            self.apply(&self.derivative, &sun, &mut rate);
            for (n, r) in known.iter_mut().zip(rate) {
                n.sun_velocity = r.map(|v| v / h);
            }
        }
        known
    }
}

/// Node `i` of values in groups.
#[inline(always)]
fn node(values: &[Wide3], i: usize) -> V3 {
    values[i / WIDTH].map(|v| v.0[i % WIDTH])
}

/// An `m × m` matrix, row by row, as [`Solver::apply`] takes it: for each
/// group of rows the columns in turn, the last row repeated.
fn in_groups(matrix: &[f64], m: usize) -> Vec<Wide> {
    let mut out = Vec::with_capacity(m.div_ceil(WIDTH) * m);
    for first in (0..m).step_by(WIDTH) {
        for j in 0..m {
            out.push(Wide(core::array::from_fn(|i| {
                matrix[(first + i).min(m - 1) * m + j]
            })));
        }
    }
    out
}

/// [`clenshaw`] at a group of arguments.
#[inline(always)]
fn series(coeffs: &[f64], s: Wide) -> (Wide, Wide) {
    let Some((&c0, rest)) = coeffs.split_first() else {
        return (Wide::ZERO, Wide::ZERO);
    };
    let two_s = 2.0 * s;
    let (mut b1, mut b2) = (Wide::ZERO, Wide::ZERO);
    let (mut d1, mut d2) = (Wide::ZERO, Wide::ZERO);
    for &c in rest.iter().rev() {
        let b = c + two_s * b1 - b2;
        let d = 2.0 * b1 + two_s * d1 - d2;
        (b2, b1, d2, d1) = (b1, b, d1, d);
    }
    (c0 + s * b1 - b2, b1 + s * d1 - d2)
}

/// Every acceleration except the central body's.
fn forces<P: Perturbers>(kind: Kind, mu: f64, perts: &P, n: &Nodes, r: Wide3, v: Wide3) -> Wide3 {
    let count = perts.count();
    if let Kind::Moon { f } = kind {
        let mut a = [Wide::ZERO; 3];
        for (i, p) in n.pos.iter().enumerate().take(count) {
            let earth = [p[0] - f * r[0], p[1] - f * r[1], p[2] - f * r[2]];
            let moon = sub(earth, r);
            let (dd, pp) = (dot(moon, moon), dot(earth, earth));
            let gm = perts.gm(i);
            add(&mut a, gm / (dd * dd.sqrt()), moon);
            add(&mut a, -gm / (pp * pp.sqrt()), earth);
        }
        let [earth_pole, long, pole] = n.axes;
        let k = 1.5 * mu * EARTH_RADIUS * EARTH_RADIUS * EARTH_J2 * n.flattening;
        oblate(&mut a, k, earth_pole, r);
        // The Earth's J3 (pear shape) and the tide the Moon raises on it.
        let r2 = dot(r, r);
        let rn = r2.sqrt();
        let u = dot(r, earth_pole) / rn;
        let e3 = EARTH_RADIUS * EARTH_RADIUS * EARTH_RADIUS;
        let q = 0.5 * mu * EARTH_J3 * e3 / (r2 * r2 * rn);
        add(&mut a, 5.0 * q * u * (7.0 * u * u - 3.0) / rn, r);
        add(&mut a, 3.0 * q * (1.0 - 5.0 * u * u), earth_pole);
        let e5 = e3 * EARTH_RADIUS * EARTH_RADIUS;
        let q = 3.0 * EARTH_K2 * mu * (-f / (1.0 + f)) * e5 / (r2 * r2 * r2 * r2);
        add(&mut a, -q, r);
        let k = mu * MOON_RADIUS * MOON_RADIUS;
        oblate(&mut a, Wide::of(1.5 * MOON_J2 * k), pole, r);
        // C22: a triaxial body with its long axis along `long` and its
        // middle axis `side`.
        let side = [
            pole[1] * long[2] - pole[2] * long[1],
            pole[2] * long[0] - pole[0] * long[2],
            pole[0] * long[1] - pole[1] * long[0],
        ];
        let (x, y, r2) = (dot(r, long), dot(r, side), dot(r, r));
        let q = 3.0 * MOON_C22 * k / (r2 * r2 * r2.sqrt());
        add(&mut a, -5.0 * q * (x * x - y * y) / r2, r);
        add(&mut a, 2.0 * q * x, long);
        add(&mut a, -2.0 * q * y, side);
        let g = relativity_moon(mu, f, r, v, n.pos[0], n.sun_velocity);
        add(&mut a, 1.0, g);
        return a;
    }
    if kind == Kind::Sun {
        return n.on_sun.map(|a| -a);
    }
    let mut a = n.on_sun;
    let d2 = dot(r, r);
    add(&mut a, -(n.sun_loss / (d2 * d2.sqrt())), r);
    for (i, &p) in n.pos.iter().enumerate().take(count) {
        let d = sub(p, r);
        let d2 = dot(d, d);
        add(&mut a, perts.gm(i) / (d2 * d2.sqrt()), d);
    }
    let r2 = dot(r, r);
    let rn = r2.sqrt();
    let k = GM_SUN / (C2 * r2 * rn);
    add(&mut a, k * (4.0 * GM_SUN / rn - dot(v, v)), r);
    add(&mut a, 4.0 * k * dot(r, v), v);
    if kind == Kind::EarthMoon {
        // The Sun pulls the Earth and the Moon, not their barycenter:
        // quadrupole of the pair, with E·M/(E+M)² of its mass.
        let s = n.axes[0];
        const PAIR: f64 = 0.012_150_58 * (1.0 - 0.012_150_58);
        let z = dot(r, s) / r2;
        let q = 1.5 * PAIR * mu / (r2 * rn);
        add(&mut a, q * (dot(s, s) / r2 - 5.0 * z * z), r);
        add(&mut a, 2.0 * q * z, s);
    }
    a
}
