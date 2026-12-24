//! Chebyshev series evaluation.
//!
//! JPL ephemerides store each coordinate over a time interval as a sum of
//! Chebyshev polynomials of the first kind, `f(s) = Σ cₖ Tₖ(s)` for a
//! normalized time `s ∈ [-1, 1]`. We evaluate the sum and its exact derivative
//! with Clenshaw's recurrence, which is numerically stable and needs no
//! trigonometric functions.
//!
//! Sources:
//! * C. W. Clenshaw, "A note on the summation of Chebyshev series",
//!   *Mathematical Tables and Other Aids to Computation* 9 (1955) 118–120.
//! * W. H. Press et al., *Numerical Recipes*, 3rd ed., §5.4 and §5.8.
//! * NAIF, *SPK Required Reading*, segment types 2 and 3.

/// Evaluates `f(s) = Σ cₖ Tₖ(s)` and its derivative `df/ds` with Clenshaw's
/// recurrence.
///
/// `s` is the normalized argument (inside `[-1, 1]` for its intended use, but
/// any finite value is accepted). Returns `(value, derivative)`; the derivative
/// is with respect to `s`, so divide by the interval half-length to get a rate
/// per unit of time. An empty slice evaluates to `(0.0, 0.0)`.
///
/// Recurrence: `bₖ = cₖ + 2s·bₖ₊₁ − bₖ₊₂`, `f = c₀ + s·b₁ − b₂`, and
/// differentiating, `b′ₖ = 2bₖ₊₁ + 2s·b′ₖ₊₁ − b′ₖ₊₂`, `f′ = b₁ + s·b′₁ − b′₂`.
#[inline]
pub fn clenshaw(coeffs: &[f64], s: f64) -> (f64, f64) {
    let Some((&c0, rest)) = coeffs.split_first() else {
        return (0.0, 0.0);
    };
    let two_s = 2.0 * s;
    // b1, b2 track b_{k+1}, b_{k+2}; d1, d2 track their derivatives.
    let (mut b1, mut b2) = (0.0_f64, 0.0_f64);
    let (mut d1, mut d2) = (0.0_f64, 0.0_f64);
    for &c in rest.iter().rev() {
        let b = c + two_s * b1 - b2;
        let d = 2.0 * b1 + two_s * d1 - d2;
        b2 = b1;
        b1 = b;
        d2 = d1;
        d1 = d;
    }
    (c0 + s * b1 - b2, b1 + s * d1 - d2)
}

/// Evaluates three Chebyshev series that share an argument (x, y, z axes),
/// returning values and derivatives with respect to `s`.
///
/// `coeffs` holds `3 * n` coefficients: all x coefficients, then y, then z.
/// Extra trailing coefficients beyond a multiple of 3 are ignored.
///
/// The three recurrences run side by side, so the processor overlaps them;
/// each axis does exactly the operations of [`clenshaw`], so the results are
/// identical to three separate calls.
#[inline]
pub fn clenshaw3(coeffs: &[f64], s: f64) -> ([f64; 3], [f64; 3]) {
    let n = coeffs.len() / 3;
    if n == 0 {
        return ([0.0; 3], [0.0; 3]);
    }
    let (cx, rest) = coeffs.split_at(n);
    let (cy, rest) = rest.split_at(n);
    let cz = &rest[..n];
    let two_s = 2.0 * s;
    let (mut b1, mut b2) = ([0.0_f64; 3], [0.0_f64; 3]);
    let (mut d1, mut d2) = ([0.0_f64; 3], [0.0_f64; 3]);
    for ((&x, &y), &z) in cx[1..].iter().zip(&cy[1..]).zip(&cz[1..]).rev() {
        let c = [x, y, z];
        for a in 0..3 {
            let b = c[a] + two_s * b1[a] - b2[a];
            let d = 2.0 * b1[a] + two_s * d1[a] - d2[a];
            b2[a] = b1[a];
            b1[a] = b;
            d2[a] = d1[a];
            d1[a] = d;
        }
    }
    let c0 = [cx[0], cy[0], cz[0]];
    (
        core::array::from_fn(|a| c0[a] + s * b1[a] - b2[a]),
        core::array::from_fn(|a| b1[a] + s * d1[a] - d2[a]),
    )
}

/// Values only of three Chebyshev series sharing an argument (layout as
/// [`clenshaw3`]); identical to the value part of [`clenshaw`] per axis.
#[inline]
pub fn clenshaw3_value(coeffs: &[f64], s: f64) -> [f64; 3] {
    let n = coeffs.len() / 3;
    if n == 0 {
        return [0.0; 3];
    }
    let (cx, rest) = coeffs.split_at(n);
    let (cy, rest) = rest.split_at(n);
    let cz = &rest[..n];
    let two_s = 2.0 * s;
    let (mut b1, mut b2) = ([0.0_f64; 3], [0.0_f64; 3]);
    for ((&x, &y), &z) in cx[1..].iter().zip(&cy[1..]).zip(&cz[1..]).rev() {
        let c = [x, y, z];
        for a in 0..3 {
            let b = c[a] + two_s * b1[a] - b2[a];
            b2[a] = b1[a];
            b1[a] = b;
        }
    }
    let c0 = [cx[0], cy[0], cz[0]];
    core::array::from_fn(|a| c0[a] + s * b1[a] - b2[a])
}

#[cfg(test)]
mod tests {
    use super::*;

    /// Tₖ(s) and Tₖ'(s) computed independently by the three-term recurrence.
    fn direct(coeffs: &[f64], s: f64) -> (f64, f64) {
        let (mut t0, mut t1) = (1.0, s);
        let (mut u0, mut u1) = (0.0, 1.0); // derivatives
        let mut v = 0.0;
        let mut d = 0.0;
        for (k, &c) in coeffs.iter().enumerate() {
            let (tk, uk) = match k {
                0 => (t0, u0),
                1 => (t1, u1),
                _ => {
                    let t2 = 2.0 * s * t1 - t0;
                    let u2 = 2.0 * t1 + 2.0 * s * u1 - u0;
                    t0 = t1;
                    t1 = t2;
                    u0 = u1;
                    u1 = u2;
                    (t2, u2)
                }
            };
            v += c * tk;
            d += c * uk;
        }
        (v, d)
    }

    #[test]
    fn analytic_polynomial() {
        // 1 + 2 T1 + 3 T2 = 1 + 2s + 3(2s² − 1) = 6s² + 2s − 2
        for i in -10..=10 {
            let s = i as f64 / 10.0;
            let (v, d) = clenshaw(&[1.0, 2.0, 3.0], s);
            assert!((v - (6.0 * s * s + 2.0 * s - 2.0)).abs() < 1e-15);
            assert!((d - (12.0 * s + 2.0)).abs() < 1e-14);
        }
    }

    #[test]
    fn cosine_definition() {
        // Tₖ(cos θ) = cos(kθ), Tₖ'(cos θ) = k sin(kθ) / sin θ
        for k in 0..20 {
            let mut c = vec![0.0; k + 1];
            c[k] = 1.0;
            for i in 1..50 {
                let th = i as f64 * 0.06;
                let (v, d) = clenshaw(&c, th.cos());
                assert!((v - (k as f64 * th).cos()).abs() < 1e-13, "k={k}");
                let want = k as f64 * (k as f64 * th).sin() / th.sin();
                assert!((d - want).abs() < 1e-10 * (1.0 + want.abs()), "k={k}");
            }
        }
    }

    #[test]
    fn matches_direct_recurrence() {
        let c: Vec<f64> = (0..15).map(|k| 1.0 / (1.0 + k as f64).powi(2)).collect();
        for i in -20..=20 {
            let s = i as f64 / 20.0;
            let (v, d) = clenshaw(&c, s);
            let (v2, d2) = direct(&c, s);
            assert!((v - v2).abs() <= 1e-15 * v2.abs().max(1.0));
            assert!((d - d2).abs() <= 1e-13 * d2.abs().max(1.0));
        }
    }

    #[test]
    fn three_axes_identical_to_separate_calls() {
        let c: Vec<f64> = (0..3 * 29)
            .map(|k| ((k * 37 % 101) as f64 - 50.0) * 1.3e3)
            .collect();
        for i in 0..=40 {
            let s = -1.0 + f64::from(i) * 0.05;
            let (p, d) = clenshaw3(&c, s);
            let v = clenshaw3_value(&c, s);
            for a in 0..3 {
                let (pa, da) = clenshaw(&c[a * 29..(a + 1) * 29], s);
                assert_eq!(p[a].to_bits(), pa.to_bits());
                assert_eq!(d[a].to_bits(), da.to_bits());
                assert_eq!(v[a].to_bits(), pa.to_bits());
            }
        }
    }

    #[test]
    fn empty_and_three_axes() {
        assert_eq!(clenshaw(&[], 0.3), (0.0, 0.0));
        let (p, v) = clenshaw3(&[1.0, 2.0, 3.0, 4.0, 5.0, 6.0], 0.5);
        assert_eq!(p, [2.0, 5.0, 8.0]);
        assert_eq!(v, [2.0, 4.0, 6.0]);
    }
}
