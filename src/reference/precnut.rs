//! IAU 2006 precession, IAU 2000A_R06 nutation, and sidereal time.
//!
//! All formulas are from G. Petit & B. Luzum (eds.), *IERS Conventions
//! (2010)*, IERS Technical Note 36, chapter 5:
//!
//! * Fundamental arguments: eq. 5.43 (Delaunay arguments, Simon et al. 1994)
//!   and eq. 5.44 (planetary longitudes and general precession).
//! * Nutation: Tables 5.3a and 5.3b, the IAU 2000A series with the IAU 2006
//!   adjustments already applied ("IAU 2000A_R06"), generated into
//!   `nutation_table.rs` by `tools/gen_nutation.py`.
//! * Precession: Fukushima–Williams angles γ̄, φ̄, ψ̄ and mean obliquity ε_A,
//!   eq. 5.40 (Hilton et al. 2006, Table 1). The bias–precession–nutation
//!   matrix is `R1(−ε)·R3(−ψ)·R1(φ̄)·R3(γ̄)` with `ε = ε_A + Δε`,
//!   `ψ = ψ̄ + Δψ` (§5.6.4, Fukushima 2003); it includes the frame bias.
//! * Earth rotation angle, eq. 5.15; Greenwich sidereal time, Table 5.2e
//!   (polynomial part plus `Δψ cos ε_A` plus complementary terms).
//!
//! Time arguments `t` are Julian centuries of TT from J2000 (TT is used for
//! TDB, as the Conventions allow, §5.6.4 and §5.7.1).

use crate::frames::{ARCSEC_TO_RAD, Matrix3, mul, r1, r3};
use crate::generated::nutation_table::{EE_COMPLEMENTARY, NUTATION};

const TAU: f64 = core::f64::consts::TAU;
/// Arcseconds in a full turn.
const TURN_AS: f64 = 1_296_000.0;
/// Microarcseconds to radians.
const UAS_TO_RAD: f64 = ARCSEC_TO_RAD * 1e-6;

/// Polynomial `c[0] + c[1] t + c[2] t² + …` by Horner's rule.
fn poly(c: &[f64], t: f64) -> f64 {
    c.iter().rev().fold(0.0, |acc, &k| acc * t + k)
}

/// Delaunay arguments l, l′, F, D, Ω: polynomial coefficients in arcseconds
/// (IERS Conventions 2010 eq. 5.43; the constant terms are the degree values
/// given there × 3600).
const DELAUNAY: [[f64; 5]; 5] = [
    [
        485_868.249_036,
        1_717_915_923.217_8,
        31.879_2,
        0.051_635,
        -0.000_244_70,
    ],
    [
        1_287_104.793_048,
        129_596_581.048_1,
        -0.553_2,
        0.000_136,
        -0.000_011_49,
    ],
    [
        335_779.526_232,
        1_739_527_262.847_8,
        -12.751_2,
        -0.001_037,
        0.000_004_17,
    ],
    [
        1_072_260.703_692,
        1_602_961_601.209_0,
        -6.370_6,
        0.006_593,
        -0.000_031_69,
    ],
    [
        450_160.398_036,
        -6_962_890.543_1,
        7.472_2,
        0.007_702,
        -0.000_059_39,
    ],
];

/// Planetary mean longitudes L_Me … L_Ne, radians (eq. 5.44).
const PLANETARY: [[f64; 2]; 8] = [
    [4.402_608_842, 2_608.790_314_157_4],
    [3.176_146_697, 1_021.328_554_621_1],
    [1.753_470_314, 628.307_584_999_1],
    [6.203_480_913, 334.061_242_670_0],
    [0.599_546_497, 52.969_096_264_1],
    [0.874_016_757, 21.329_910_496_0],
    [5.481_293_872, 7.478_159_856_7],
    [5.311_886_287, 3.813_303_563_8],
];

/// General precession in longitude p_A, radians (eq. 5.44).
const P_A: [f64; 3] = [0.0, 0.024_381_75, 0.000_005_386_91];

/// Derivative of [`poly`] with respect to `t`.
fn poly_rate(c: &[f64], t: f64) -> f64 {
    c.iter()
        .enumerate()
        .skip(1)
        .rev()
        .fold(0.0, |acc, (k, &ck)| acc * t + k as f64 * ck)
}

/// The 14 fundamental arguments of nutation (radians), IERS Conventions
/// (2010) eqs. 5.43 and 5.44: l, l′, F, D, Ω, L_Me, L_Ve, L_E, L_Ma, L_J,
/// L_Sa, L_U, L_Ne, p_A.
pub fn fundamental_arguments(t: f64) -> [f64; 14] {
    core::array::from_fn(|k| match k {
        0..5 => (poly(&DELAUNAY[k], t) % TURN_AS) * ARCSEC_TO_RAD,
        5..13 => poly(&PLANETARY[k - 5], t) % TAU,
        _ => poly(&P_A, t),
    })
}

/// Rates of the [`fundamental_arguments`], radians per Julian century.
fn fundamental_argument_rates(t: f64) -> [f64; 14] {
    core::array::from_fn(|k| match k {
        0..5 => poly_rate(&DELAUNAY[k], t) * ARCSEC_TO_RAD,
        5..13 => PLANETARY[k - 5][1],
        _ => poly_rate(&P_A, t),
    })
}

fn argument(m: &[i8; 14], f: &[f64; 14]) -> f64 {
    m.iter().zip(f).map(|(&k, &a)| f64::from(k) * a).sum()
}

// Fast evaluation of the 1320-term series. Every argument is a sum of small
// whole multiples (|k| ≤ 21, at most six non-zero) of the 14 fundamental
// arguments. Instead of a sine and cosine per term, the cosines and sines
// of k·F_i are computed once per call (≈120 of them) and each term's
// cos θ + i sin θ is their product. Same series, same coefficients; the
// results agree with term-by-term sine and cosine to rounding (≪ 1 nas).
//
// Layout, all built at compile time: the 39 terms whose coefficients change
// with time come first; the other 1281 follow, grouped by their number of
// multipliers so each group runs a fixed-length loop. A term holds only
// what the sum reads: the flat positions of its factors in the table of
// cosines and sines, and four coefficients.

/// Largest non-zero multipliers per term.
const MAX_NONZERO: usize = 6;
/// Largest |multiplier| of any argument.
const MAX_K: usize = 21;
/// Columns of the table of cosines and sines per argument: k = −MAX_K..=MAX_K.
const COLS: usize = 2 * MAX_K + 1;

/// One term: the positions in [`Powers`] of its factors, and its constant
/// coefficients in µas `[Δψ sin, Δψ cos, Δε cos, Δε sin]`.
#[derive(Clone, Copy)]
struct Term {
    at: [u16; MAX_NONZERO],
    c: [f64; 4],
}

/// A term's multipliers (for its rate): argument index and multiple.
#[derive(Clone, Copy)]
struct Mult {
    n: u8,
    idx: [u8; MAX_NONZERO],
    k: [i8; MAX_NONZERO],
}

impl Mult {
    /// dθ/dt from the fundamental-argument rates.
    #[inline]
    fn rate(&self, fr: &[f64; 14]) -> f64 {
        let mut w = 0.0;
        for j in 0..self.n as usize {
            w += f64::from(self.k[j]) * fr[self.idx[j] as usize];
        }
        w
    }
}

/// Number of terms whose coefficients change with time.
const SECULAR: usize = {
    let mut n = 0;
    let mut i = 0;
    while i < 1320 {
        let c = &NUTATION[i].1;
        if c[2] != 0.0 || c[3] != 0.0 || c[6] != 0.0 || c[7] != 0.0 {
            n += 1;
        }
        i += 1;
    }
    n
};

struct Tables {
    terms: [Term; 1320],
    mults: [Mult; 1320],
    /// Time coefficients of the first `SECULAR` terms, µas per century:
    /// `[Δψ t·sin, Δψ t·cos, Δε t·cos, Δε t·sin]`.
    secular: [[f64; 4]; SECULAR],
    /// The plain terms with `n` multipliers are `groups[n - 1]..groups[n]`.
    groups: [usize; MAX_NONZERO + 1],
}

const fn is_secular(c: &[f64; 8]) -> bool {
    c[2] != 0.0 || c[3] != 0.0 || c[6] != 0.0 || c[7] != 0.0
}

const fn n_mults(m: &[i8; 14]) -> usize {
    let mut n = 0;
    let mut a = 0;
    while a < 14 {
        if m[a] != 0 {
            n += 1;
        }
        a += 1;
    }
    n
}

/// The table in this layout. A term with more than `MAX_NONZERO`
/// multipliers, or one larger than `MAX_K`, fails the build.
const fn build() -> Tables {
    let mut t = Tables {
        terms: [Term {
            at: [0; MAX_NONZERO],
            c: [0.0; 4],
        }; 1320],
        mults: [Mult {
            n: 0,
            idx: [0; MAX_NONZERO],
            k: [0; MAX_NONZERO],
        }; 1320],
        secular: [[0.0; 4]; SECULAR],
        groups: [SECULAR; MAX_NONZERO + 1],
    };
    let mut at = 0;
    // Pass 0: the secular terms; passes 1..=MAX_NONZERO: plain terms with
    // that many multipliers. Each pass keeps the table's order.
    let mut pass = 0;
    while pass <= MAX_NONZERO {
        let mut i = 0;
        while i < 1320 {
            let (m, c) = &NUTATION[i];
            let take = if pass == 0 {
                is_secular(c)
            } else {
                !is_secular(c) && n_mults(m) == pass
            };
            if take {
                let mut n = 0;
                let mut a = 0;
                while a < 14 {
                    if m[a] != 0 {
                        assert!(n < MAX_NONZERO, "nutation term with too many multipliers");
                        assert!(
                            m[a].unsigned_abs() as usize <= MAX_K,
                            "nutation multiplier too large"
                        );
                        t.terms[at].at[n] =
                            (a * COLS + (m[a] as i16 + MAX_K as i16) as usize) as u16;
                        t.mults[at].idx[n] = a as u8;
                        t.mults[at].k[n] = m[a];
                        n += 1;
                    }
                    a += 1;
                }
                assert!(n > 0, "nutation term without multipliers");
                t.mults[at].n = n as u8;
                t.terms[at].c = [c[0], c[1], c[4], c[5]];
                if pass == 0 {
                    t.secular[at] = [c[2], c[3], c[6], c[7]];
                }
                at += 1;
            }
            i += 1;
        }
        if pass > 0 {
            t.groups[pass] = at;
        }
        pass += 1;
    }
    assert!(at == 1320, "nutation table incomplete");
    t
}

static TABLES: Tables = build();

/// The largest |multiplier| of each fundamental argument in the nutation
/// table and the complementary terms of the equation of the equinoxes.
const fn max_multipliers() -> [usize; 14] {
    let mut out = [0; 14];
    let mut i = 0;
    while i < 1320 + EE_COMPLEMENTARY.len() {
        let m = if i < 1320 {
            &NUTATION[i].0
        } else {
            &EE_COMPLEMENTARY[i - 1320].0
        };
        let mut a = 0;
        while a < 14 {
            let k = m[a].unsigned_abs() as usize;
            assert!(k <= MAX_K, "multiplier too large");
            if k > out[a] {
                out[a] = k;
            }
            a += 1;
        }
        i += 1;
    }
    out
}

/// One complementary term of the equation of the equinoxes: its factors
/// (as in [`Term`]), `sin` and `cos` coefficients (µas) and power of t.
#[derive(Clone, Copy)]
struct EeTerm {
    n: u8,
    at: [u16; MAX_NONZERO],
    s: f64,
    c: f64,
    p: u8,
}

const EE_TERMS: [EeTerm; EE_COMPLEMENTARY.len()] = {
    let mut out = [EeTerm {
        n: 0,
        at: [0; MAX_NONZERO],
        s: 0.0,
        c: 0.0,
        p: 0,
    }; EE_COMPLEMENTARY.len()];
    let mut i = 0;
    while i < EE_COMPLEMENTARY.len() {
        let (m, s, c, p) = EE_COMPLEMENTARY[i];
        let mut n = 0;
        let mut a = 0;
        while a < 14 {
            if m[a] != 0 {
                assert!(n < MAX_NONZERO, "term with too many multipliers");
                out[i].at[n] = (a * COLS + (m[a] as i16 + MAX_K as i16) as usize) as u16;
                n += 1;
            }
            a += 1;
        }
        assert!(n > 0, "term without multipliers");
        out[i].n = n as u8;
        out[i].s = s;
        out[i].c = c;
        out[i].p = p;
        i += 1;
    }
    out
};

const KMAX: [usize; 14] = max_multipliers();

/// `(cos k·F_i, sin k·F_i)` for `k = −KMAX[i]..=KMAX[i]`, at `i·COLS + k + MAX_K`.
struct Powers([(f64, f64); 14 * COLS]);

impl Powers {
    fn new(f: &[f64; 14]) -> Powers {
        let mut p = [(1.0, 0.0); 14 * COLS];
        for (i, row) in p.chunks_exact_mut(COLS).enumerate() {
            // An exact sine and cosine every fourth multiple, complex
            // multiplication in between: the rounding stays near 1e-16
            // (≪ 1 nas on any term).
            let (s1, c1) = f[i].sin_cos();
            let (mut c, mut s) = (1.0, 0.0);
            for k in 1..=KMAX[i] {
                (c, s) = if k % 4 == 1 {
                    let (s, c) = (k as f64 * f[i]).sin_cos();
                    (c, s)
                } else {
                    (c * c1 - s * s1, s * c1 + c * s1)
                };
                row[MAX_K + k] = (c, s);
                row[MAX_K - k] = (c, -s);
            }
        }
        Powers(p)
    }

    /// `(cos θ, sin θ)` of the argument of a term with `n` factors.
    #[inline(always)]
    fn term(&self, at: &[u16; MAX_NONZERO], n: usize) -> (f64, f64) {
        let (mut re, mut im) = self.0[at[0] as usize];
        for &at in &at[1..n] {
            let (c, s) = self.0[at as usize];
            (re, im) = (re * c - im * s, re * s + im * c);
        }
        (re, im)
    }
}

/// Δψ and Δε (µas) of the plain terms with `N` factors, in four interleaved
/// sums so consecutive terms do not wait on each other.
#[inline(always)]
fn sum_group<const N: usize>(p: &Powers) -> (f64, f64) {
    let g = &TABLES.groups;
    let terms = &TABLES.terms[g[N - 1]..g[N]];
    let (mut psi, mut eps) = ([0.0; 4], [0.0; 4]);
    let mut pairs = terms.chunks_exact(4);
    for pair in &mut pairs {
        for (lane, term) in pair.iter().enumerate() {
            let (co, s) = p.term(&term.at, N);
            let c = &term.c;
            psi[lane] += c[0] * s + c[1] * co;
            eps[lane] += c[2] * co + c[3] * s;
        }
    }
    for term in pairs.remainder() {
        let (co, s) = p.term(&term.at, N);
        let c = &term.c;
        psi[0] += c[0] * s + c[1] * co;
        eps[0] += c[2] * co + c[3] * s;
    }
    (
        (psi[0] + psi[1]) + (psi[2] + psi[3]),
        (eps[0] + eps[1]) + (eps[2] + eps[3]),
    )
}

/// [`sum_group`] with the time derivatives: `[Δψ, Δε, dΔψ/dt, dΔε/dt]`.
#[inline(always)]
fn sum_group_rate<const N: usize>(p: &Powers, rates: &[f64; 1320]) -> [f64; 4] {
    let g = &TABLES.groups;
    let mut acc = [0.0; 4];
    for i in g[N - 1]..g[N] {
        let term = &TABLES.terms[i];
        let (co, s) = p.term(&term.at, N);
        let w = rates[i];
        let c = &term.c;
        acc[0] += c[0] * s + c[1] * co;
        acc[1] += c[2] * co + c[3] * s;
        acc[2] += w * (c[0] * co - c[1] * s);
        acc[3] += w * (c[3] * co - c[2] * s);
    }
    acc
}

use super::nutation_cache::nutation as table;

/// Nutation in longitude and obliquity, `(Δψ, Δε)` in radians, IAU 2000A_R06
/// (IERS Conventions 2010, Tables 5.3a/5.3b; 1320 distinct arguments).
///
/// The series is summed once for every 8 days asked about, then remembered
/// as polynomials within 0.01 µas of it, about 100 times faster.
/// [`nutation_series`] always sums it.
pub fn nutation(t: f64) -> (f64, f64) {
    if let Some(s) = table(t, false) {
        return (s.position[0] * UAS_TO_RAD, s.position[1] * UAS_TO_RAD);
    }
    nutation_series(t)
}

/// [`nutation`], always summing the full series.
pub fn nutation_series(t: f64) -> (f64, f64) {
    let (dpsi, deps) = nutation_series_uas(t);
    (dpsi * UAS_TO_RAD, deps * UAS_TO_RAD)
}

/// [`nutation_series`] in µas.
pub(super) fn nutation_series_uas(t: f64) -> (f64, f64) {
    nutation_sum(&Powers::new(&fundamental_arguments(t)), t)
}

/// Nutation `(Δψ, Δε)` and the Greenwich apparent sidereal time (radians)
/// together: they share their sines and cosines, so this costs about the
/// same as [`nutation`] alone. Same results as [`nutation`] then [`gast`].
pub fn nutation_and_gast(ut1_jd1: f64, ut1_jd2: f64, t: f64) -> ((f64, f64), f64) {
    if let Some(s) = table(t, false) {
        let (dpsi, deps) = (s.position[0] * UAS_TO_RAD, s.position[1] * UAS_TO_RAD);
        let ee = dpsi * mean_obliquity(t).cos() + s.position[2] * UAS_TO_RAD;
        let gast = (gmst(ut1_jd1, ut1_jd2, t) + ee).rem_euclid(TAU);
        return ((dpsi, deps), gast);
    }
    let p = Powers::new(&fundamental_arguments(t));
    let (dpsi, deps) = nutation_sum(&p, t);
    let (dpsi, deps) = (dpsi * UAS_TO_RAD, deps * UAS_TO_RAD);
    let mut ct = 0.0;
    for e in EE_TERMS.iter().rev() {
        let (ca, sa) = p.term(&e.at, e.n as usize);
        let k = if e.p == 1 { t } else { 1.0 };
        ct += k * (e.s * sa + e.c * ca);
    }
    let ee = dpsi * mean_obliquity(t).cos() + ct * UAS_TO_RAD;
    let gast = (gmst(ut1_jd1, ut1_jd2, t) + ee).rem_euclid(TAU);
    ((dpsi, deps), gast)
}

/// Complementary terms of the equation of the equinoxes at `t` (TT
/// centuries), µas (IERS Conventions 2010, Table 5.2e).
pub fn equinox_complementary_terms(t: f64) -> f64 {
    let p = Powers::new(&fundamental_arguments(t));
    let mut ct = 0.0;
    for e in EE_TERMS.iter().rev() {
        let (ca, sa) = p.term(&e.at, e.n as usize);
        let k = if e.p == 1 { t } else { 1.0 };
        ct += k * (e.s * sa + e.c * ca);
    }
    ct
}

/// The nutation series (µas) summed from a table of cosines and sines.
fn nutation_sum(p: &Powers, t: f64) -> (f64, f64) {
    let (mut dpsi, mut deps) = (0.0, 0.0);
    for (i, tc) in TABLES.secular.iter().enumerate() {
        let term = &TABLES.terms[i];
        let (co, s) = p.term(&term.at, TABLES.mults[i].n as usize);
        let c = &term.c;
        dpsi += (c[0] + tc[0] * t) * s + (c[1] + tc[1] * t) * co;
        deps += (c[2] + tc[2] * t) * co + (c[3] + tc[3] * t) * s;
    }
    for (x, y) in [
        sum_group::<1>(p),
        sum_group::<2>(p),
        sum_group::<3>(p),
        sum_group::<4>(p),
        sum_group::<5>(p),
        sum_group::<6>(p),
    ] {
        dpsi += x;
        deps += y;
    }
    (dpsi, deps)
}

/// Each periodic term's argument rate (radians per century), from the
/// fundamental-argument rates at J2000. Those rates drift by about one part
/// in 10⁸ per century, so the nutation rate they give is exact to that
/// relative precision; computed once instead of on every call.
fn argument_rates() -> &'static [f64; 1320] {
    static RATES: std::sync::OnceLock<[f64; 1320]> = std::sync::OnceLock::new();
    RATES.get_or_init(|| {
        let fr = fundamental_argument_rates(0.0);
        core::array::from_fn(|i| TABLES.mults[i].rate(&fr))
    })
}

/// [`nutation`] and its time derivative: `((Δψ, Δε), (dΔψ/dt, dΔε/dt))`,
/// radians and radians per Julian century. From the series, the derivative
/// is analytic (from the same sines and cosines); from the polynomials it is
/// their own derivative, within 1 µas per day of the series'.
pub fn nutation_with_rate(t: f64) -> ((f64, f64), (f64, f64)) {
    if let Some(s) = table(t, true) {
        let k = UAS_TO_RAD;
        return (
            (s.position[0] * UAS_TO_RAD, s.position[1] * UAS_TO_RAD),
            (s.velocity[0] * k, s.velocity[1] * k),
        );
    }
    let f = fundamental_arguments(t);
    let fr = fundamental_argument_rates(t);
    let p = Powers::new(&f);
    let mut a = [0.0; 4];
    for (i, tc) in TABLES.secular.iter().enumerate() {
        let term = &TABLES.terms[i];
        let m = &TABLES.mults[i];
        let (co, s) = p.term(&term.at, m.n as usize);
        let w = m.rate(&fr);
        let c = &term.c;
        let (ps, pc) = (c[0] + tc[0] * t, c[1] + tc[1] * t);
        let (ec, es) = (c[2] + tc[2] * t, c[3] + tc[3] * t);
        a[0] += ps * s + pc * co;
        a[1] += ec * co + es * s;
        a[2] += tc[0] * s + tc[1] * co + w * (ps * co - pc * s);
        a[3] += tc[2] * co + tc[3] * s + w * (es * co - ec * s);
    }
    let rates = argument_rates();
    for g in [
        sum_group_rate::<1>(&p, rates),
        sum_group_rate::<2>(&p, rates),
        sum_group_rate::<3>(&p, rates),
        sum_group_rate::<4>(&p, rates),
        sum_group_rate::<5>(&p, rates),
        sum_group_rate::<6>(&p, rates),
    ] {
        for (x, y) in a.iter_mut().zip(g) {
            *x += y;
        }
    }
    let [dpsi, deps, rpsi, reps] = a;
    (
        (dpsi * UAS_TO_RAD, deps * UAS_TO_RAD),
        (rpsi * UAS_TO_RAD, reps * UAS_TO_RAD),
    )
}

/// IAU 2006 series, arcseconds (IERS Conventions 2010 eq. 5.40).
const EPS_A: [f64; 6] = [
    84_381.406,
    -46.836_769,
    -0.000_183_1,
    0.002_003_40,
    -0.000_000_576,
    -0.000_000_043_4,
];
const GAMMA_BAR: [f64; 6] = [
    -0.052_928,
    10.556_378,
    0.493_204_4,
    -0.000_312_38,
    -0.000_002_788,
    0.000_000_026_0,
];
const PHI_BAR: [f64; 6] = [
    84_381.412_819,
    -46.811_016,
    0.051_126_8,
    0.000_532_89,
    -0.000_000_440,
    -0.000_000_017_6,
];
const PSI_BAR: [f64; 6] = [
    -0.041_775,
    5_038.481_484,
    1.558_417_5,
    -0.000_185_22,
    -0.000_026_452,
    -0.000_000_014_8,
];

/// Mean obliquity of the ecliptic of date ε_A (radians), IAU 2006,
/// IERS Conventions (2010) eq. 5.40.
pub fn mean_obliquity(t: f64) -> f64 {
    poly(&EPS_A, t) * ARCSEC_TO_RAD
}

/// Fukushima–Williams precession angles `(γ̄, φ̄, ψ̄, ε_A)` in radians,
/// referred to the GCRS (frame bias included), IAU 2006, IERS Conventions
/// (2010) eq. 5.40.
pub fn fw_angles(t: f64) -> (f64, f64, f64, f64) {
    (
        poly(&GAMMA_BAR, t) * ARCSEC_TO_RAD,
        poly(&PHI_BAR, t) * ARCSEC_TO_RAD,
        poly(&PSI_BAR, t) * ARCSEC_TO_RAD,
        mean_obliquity(t),
    )
}

/// Rates of [`fw_angles`], radians per Julian century.
pub fn fw_angle_rates(t: f64) -> (f64, f64, f64, f64) {
    (
        poly_rate(&GAMMA_BAR, t) * ARCSEC_TO_RAD,
        poly_rate(&PHI_BAR, t) * ARCSEC_TO_RAD,
        poly_rate(&PSI_BAR, t) * ARCSEC_TO_RAD,
        poly_rate(&EPS_A, t) * ARCSEC_TO_RAD,
    )
}

/// `R1(−ε)·R3(−ψ)·R1(φ̄)·R3(γ̄)`.
fn fw_matrix(gamb: f64, phib: f64, psi: f64, eps: f64) -> Matrix3 {
    mul(&r1(-eps), &mul(&r3(-psi), &mul(&r1(phib), &r3(gamb))))
}

/// Bias–precession matrix: GCRS → mean equator and equinox of date.
pub fn bias_precession_matrix(t: f64) -> Matrix3 {
    let (g, p, s, e) = fw_angles(t);
    fw_matrix(g, p, s, e)
}

/// Bias–precession–nutation matrix: GCRS → true equator and equinox of
/// date, given the nutation angles (radians).
pub fn bias_precession_nutation_matrix(t: f64, dpsi: f64, deps: f64) -> Matrix3 {
    let (g, p, s, e) = fw_angles(t);
    fw_matrix(g, p, s + dpsi, e + deps)
}

/// Earth rotation angle (radians, `[0, 2π)`) for a UT1 Julian date split as
/// `jd1 + jd2`, IERS Conventions (2010) eq. 5.15.
pub fn earth_rotation_angle(ut1_jd1: f64, ut1_jd2: f64) -> f64 {
    // Split the day count so the fraction keeps full precision.
    let (d1, d2) = if ut1_jd1 < ut1_jd2 {
        (ut1_jd1, ut1_jd2)
    } else {
        (ut1_jd2, ut1_jd1)
    };
    let tu = d1 + (d2 - 2_451_545.0);
    let frac = d1.rem_euclid(1.0) + d2.rem_euclid(1.0);
    (TAU * (frac + 0.779_057_273_264_0 + 0.002_737_811_911_354_48 * tu)).rem_euclid(TAU)
}

/// Equation of the equinoxes (radians): `Δψ cos ε_A` plus the complementary
/// terms of IERS Conventions (2010) Table 5.2e.
pub fn equation_of_equinoxes(t: f64, dpsi: f64, eps_a: f64) -> f64 {
    if let Some(s) = table(t, false) {
        return dpsi * eps_a.cos() + s.position[2] * UAS_TO_RAD;
    }
    let f = fundamental_arguments(t);
    let mut ct = 0.0;
    for (m, s, c, p) in EE_COMPLEMENTARY.iter().rev() {
        let (sa, ca) = argument(m, &f).sin_cos();
        let k = if *p == 1 { t } else { 1.0 };
        ct += k * (s * sa + c * ca);
    }
    dpsi * eps_a.cos() + ct * UAS_TO_RAD
}

/// Greenwich mean sidereal time (radians, `[0, 2π)`), IAU 2006: ERA plus
/// the polynomial of IERS Conventions (2010) Table 5.2e. `t` is TT
/// centuries.
pub fn gmst(ut1_jd1: f64, ut1_jd2: f64, t: f64) -> f64 {
    let p = poly(
        &[
            0.014_506,
            4_612.156_534,
            1.391_581_7,
            -0.000_000_44,
            -0.000_029_956,
            -0.000_000_036_8,
        ],
        t,
    );
    (earth_rotation_angle(ut1_jd1, ut1_jd2) + p * ARCSEC_TO_RAD).rem_euclid(TAU)
}

/// Greenwich apparent sidereal time (radians, `[0, 2π)`): GMST plus the
/// equation of the equinoxes.
pub fn gast(ut1_jd1: f64, ut1_jd2: f64, t: f64, dpsi: f64, eps_a: f64) -> f64 {
    (gmst(ut1_jd1, ut1_jd2, t) + equation_of_equinoxes(t, dpsi, eps_a)).rem_euclid(TAU)
}

#[cfg(test)]
mod tests {
    use super::*;

    /// The remembered polynomials agree with the full series in the angles,
    /// the equation of the equinoxes and the rates.
    #[test]
    fn nutation_matches_series() {
        let uas = UAS_TO_RAD;
        let (mut worst, mut worst_ee, mut worst_rate) = (0.0f64, 0.0f64, 0.0f64);
        let mut seed = 0x1234_5678_9abc_def0_u64;
        for _ in 0..20_000 {
            seed ^= seed << 13;
            seed ^= seed >> 7;
            seed ^= seed << 17;
            let u = (seed >> 11) as f64 / (1u64 << 53) as f64;
            let t = -1.49 + 2.98 * u;
            let (p, e) = nutation(t);
            let (ps, es) = nutation_series(t);
            worst = worst.max((p - ps).abs()).max((e - es).abs());
            let eps = mean_obliquity(t);
            let ee = equation_of_equinoxes(t, ps, eps);
            let f = fundamental_arguments(t);
            let mut ct = 0.0;
            for (m, s, c, pw) in EE_COMPLEMENTARY.iter().rev() {
                let (sa, ca) = argument(m, &f).sin_cos();
                let k = if *pw == 1 { t } else { 1.0 };
                ct += k * (s * sa + c * ca);
            }
            worst_ee = worst_ee.max((ee - (ps * eps.cos() + ct * uas)).abs());
            let (_, (rp, re)) = nutation_with_rate(t);
            let h = 1e-6; // 32 s
            // Five-point formula: error of order h⁴.
            let [a, b, c, d] = [-2.0, -1.0, 1.0, 2.0].map(|k| nutation_series(t + k * h));
            let slope = |a: f64, b: f64, c: f64, d: f64| (a - d + 8.0 * (c - b)) / (12.0 * h);
            worst_rate = worst_rate
                .max((rp - slope(a.0, b.0, c.0, d.0)).abs())
                .max((re - slope(a.1, b.1, c.1, d.1)).abs());
        }
        assert!(worst < 0.01 * uas, "angles {} uas", worst / uas);
        assert!(
            worst_ee < 0.01 * uas,
            "equation of the equinoxes {} uas",
            worst_ee / uas
        );
        assert!(
            worst_rate < 1.0 * 36_525.0 * uas,
            "rate {} uas/day",
            worst_rate / uas / 36_525.0
        );
    }

    #[test]
    fn nutation_size_and_period() {
        // Leading terms: Δψ ≈ −17.2″ sin Ω, Δε ≈ 9.2″ cos Ω. At J2000,
        // Ω ≈ 125.04°, so Δψ ≈ −14.1″ and Δε ≈ −5.3″ (± the smaller terms).
        let (dpsi, deps) = nutation(0.0);
        let (dpsi, deps) = (dpsi / ARCSEC_TO_RAD, deps / ARCSEC_TO_RAD);
        assert!((dpsi + 13.9).abs() < 1.0, "{dpsi}");
        assert!((deps + 5.8).abs() < 1.0, "{deps}");
    }

    #[test]
    fn matrices_are_rotations() {
        let (dpsi, deps) = nutation(0.25);
        let m = bias_precession_nutation_matrix(0.25, dpsi, deps);
        for i in 0..3 {
            for j in 0..3 {
                let d: f64 = (0..3).map(|k| m[i][k] * m[j][k]).sum();
                assert!((d - f64::from(u8::from(i == j))).abs() < 1e-15);
            }
        }
    }

    #[test]
    fn precession_at_j2000_is_frame_bias() {
        // At t = 0 the bias–precession matrix is the frame bias (to the
        // rounding of the published constants, ~0.1 mas).
        let pb = bias_precession_matrix(0.0);
        let b = crate::frames::bias_matrix();
        for i in 0..3 {
            for j in 0..3 {
                assert!((pb[i][j] - b[i][j]).abs() < 1e-9, "{i}{j}");
            }
        }
    }

    #[test]
    fn precession_rate() {
        // General precession in longitude ≈ 5028.8″ per century: the mean
        // equinox moves along the ecliptic by that much.
        let lon_of = |t: f64| {
            let m = bias_precession_matrix(t);
            // J2000 ecliptic pole direction in the mean-of-date frame.
            let e = crate::frames::icrs_to_ecliptic_j2000_matrix();
            let x = crate::frames::apply_transpose(&e, [1.0, 0.0, 0.0]);
            let v = crate::frames::apply(&m, x);
            v[1].atan2(v[0])
        };
        let rate = (lon_of(0.01) - lon_of(-0.01)) / 0.02 / ARCSEC_TO_RAD;
        // RA of the J2000 equinox in the frame of date grows ≈ m = 4612″/cy.
        assert!((rate - 4612.2).abs() < 2.0, "{rate}");
    }

    #[test]
    fn earth_rotation_angle_at_j2000() {
        let era = earth_rotation_angle(2_451_545.0, 0.0);
        assert!((era - TAU * 0.779_057_273_264_0).abs() < 1e-12);
        // One UT1 day later: ERA advances by 2π × 0.00273781191135448.
        let era2 = earth_rotation_angle(2_451_546.0, 0.0);
        let adv = (era2 - era).rem_euclid(TAU);
        assert!((adv - TAU * 0.002_737_811_911_354_48).abs() < 1e-12);
    }

    #[test]
    fn nutation_rate_matches_difference() {
        let t = 0.123;
        let (_, (rpsi, reps)) = nutation_with_rate(t);
        let h = 1e-8; // ~32 seconds (shortest nutation periods are ~5 days)
        let (p1, e1) = nutation(t + h);
        let (p0, e0) = nutation(t - h);
        let (fpsi, feps) = ((p1 - p0) / (2.0 * h), (e1 - e0) / (2.0 * h));
        assert!(
            (rpsi - fpsi).abs() < 1e-6 * fpsi.abs().max(1e-6),
            "{rpsi} {fpsi}"
        );
        assert!(
            (reps - feps).abs() < 1e-6 * feps.abs().max(1e-6),
            "{reps} {feps}"
        );
        // Precession angles are smooth polynomials: a long step is exact
        // enough and keeps rounding small.
        let h = 1e-3;
        let (g, ph, ps, e) = fw_angle_rates(t);
        let (a, b) = (fw_angles(t + h), fw_angles(t - h));
        for (r, d) in [
            (g, a.0 - b.0),
            (ph, a.1 - b.1),
            (ps, a.2 - b.2),
            (e, a.3 - b.3),
        ] {
            let fd = d / (2.0 * h);
            assert!((r - fd).abs() < 1e-7 * r.abs(), "{r} {fd}");
        }
    }
}
