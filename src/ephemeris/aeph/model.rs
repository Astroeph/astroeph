//! Deterministic arithmetic for unpacking `.aeph` pages.
//!
//! Results must be the same **bit for bit** on every machine, so
//! everything here uses only IEEE-754 basic operations (+, −, ×, ÷, √) in a
//! fixed order: no `sin`/`cos` from the platform's math library (whose last
//! bit can differ between systems), no fused multiply-add, no parallel sums.
//!
//! Sources:
//! * Chebyshev interpolation at Chebyshev–Gauss nodes: Press et al.,
//!   *Numerical Recipes*, 3rd ed. §5.8.

use super::wide::{Wide, Wide3};

const PI: f64 = core::f64::consts::PI;

/// Deterministic cosine for `t` in `[0, π]`: range reduction to `[0, π/2]`
/// and a Taylor series summed to full double precision.
pub fn det_cos(t: f64) -> f64 {
    let (t, sign) = if t > PI / 2.0 {
        (PI - t, -1.0)
    } else {
        (t, 1.0)
    };
    let t2 = t * t;
    // Σ (−1)^i t^{2i} / (2i)!, 14 terms (error < 1e-17 for t ≤ π/2).
    let mut term = 1.0;
    let mut sum = 1.0;
    for i in 1..14 {
        let k = (2 * i) as f64;
        term = -term * t2 / ((k - 1.0) * k);
        sum += term;
    }
    sign * sum
}

/// The `n + 1` Chebyshev–Gauss nodes `x_j = cos(π (j + ½) / (n + 1))`,
/// in descending order.
pub fn nodes(n: usize) -> Vec<f64> {
    let m = (n + 1) as f64;
    (0..=n)
        .map(|j| det_cos(PI * (j as f64 + 0.5) / m))
        .collect()
}

/// Chebyshev coefficients of the degree-`n` polynomial interpolating
/// `values[j]` at `nodes(n)[j]`.
pub fn fit(values: &[f64], x: &[f64], n: usize) -> Vec<f64> {
    let m = n + 1;
    let mut c = vec![0.0; m];
    for j in 0..m {
        // T_k(x_j) by the three-term recurrence.
        let (mut t0, mut t1) = (1.0, x[j]);
        c[0] += values[j];
        if m > 1 {
            c[1] += values[j] * t1;
        }
        for ck in c.iter_mut().skip(2) {
            let t2 = 2.0 * x[j] * t1 - t0;
            *ck += values[j] * t2;
            t0 = t1;
            t1 = t2;
        }
    }
    let scale = 2.0 / m as f64;
    for (k, ck) in c.iter_mut().enumerate() {
        *ck *= if k == 0 { scale / 2.0 } else { scale };
    }
    c
}

/// Something that can report a perturbing body's position (km, relative to
/// the predicted body's centre, for the Moon to the Earth–Moon barycenter)
/// at TDB seconds `et`.
pub trait Perturbers {
    /// Number of perturbers (at most [`MAX_PERTURBERS`]).
    fn count(&self) -> usize;
    /// Gravitational parameter (km³/s²) of perturber `i`.
    fn gm(&self, i: usize) -> f64;
    /// Positions of all perturbers at `et`, km.
    fn positions(&self, et: f64, out: &mut [[f64; 3]; MAX_PERTURBERS]);
    /// [`Self::positions`] at several times, with identical results.
    fn positions_at(&self, et: &[Wide], out: &mut [[Wide3; MAX_PERTURBERS]]) {
        for (et, out) in et.iter().zip(out) {
            for (i, &t) in et.0.iter().enumerate() {
                let mut one = [[0.0; 3]; MAX_PERTURBERS];
                self.positions(t, &mut one);
                for (o, v) in out.iter_mut().zip(one) {
                    for c in 0..3 {
                        o[c].0[i] = v[c];
                    }
                }
            }
        }
    }
}

/// Upper limit on perturbers per stream.
pub const MAX_PERTURBERS: usize = 16;

#[cfg(test)]
mod tests {
    use super::*;
    use crate::cheb::clenshaw;

    #[test]
    fn det_cos_accuracy() {
        for i in 0..=1000 {
            let t = PI * i as f64 / 1000.0;
            let e = (det_cos(t) - t.cos()).abs();
            assert!(e <= 2.0 * f64::EPSILON, "{t}: {e:e}");
        }
    }

    #[test]
    fn fit_reproduces_polynomial() {
        let n = 8;
        let x = nodes(n);
        let want = [0.5, -1.0, 0.25, 0.0, 3.0, 0.0, 0.0, -0.125, 0.0625];
        let vals: Vec<f64> = x.iter().map(|&xj| clenshaw(&want, xj).0).collect();
        let c = fit(&vals, &x, n);
        for k in 0..=n {
            assert!((c[k] - want[k]).abs() < 1e-14, "k={k}");
        }
    }
}
