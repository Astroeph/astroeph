//! A few numbers worked on side by side.
//!
//! Each of them goes through exactly the operations it would alone, in
//! the same order, so the results are the same bit for bit; but the
//! processor can do two or more of them at once.

use core::ops::{Add, Div, Mul, Neg, Sub};

/// How many numbers.
pub const WIDTH: usize = 4;

#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Wide(pub [f64; WIDTH]);

/// A vector for each of them.
pub type Wide3 = [Wide; 3];

impl Wide {
    pub const ZERO: Wide = Wide([0.0; WIDTH]);

    /// The same number in every place.
    #[inline(always)]
    pub fn of(v: f64) -> Wide {
        Wide([v; WIDTH])
    }

    #[inline(always)]
    pub fn map(mut self, f: impl Fn(f64) -> f64) -> Wide {
        for a in &mut self.0 {
            *a = f(*a);
        }
        self
    }

    #[inline(always)]
    fn zip(mut self, o: Wide, f: impl Fn(f64, f64) -> f64) -> Wide {
        for (a, b) in self.0.iter_mut().zip(o.0) {
            *a = f(*a, b);
        }
        self
    }

    #[inline(always)]
    pub fn sqrt(self) -> Wide {
        self.map(f64::sqrt)
    }

    #[inline(always)]
    pub fn abs(self) -> Wide {
        self.map(f64::abs)
    }

    /// The larger of the two; `self` where `o` is not a number.
    #[inline(always)]
    pub fn larger(self, o: Wide) -> Wide {
        self.zip(o, |a, b| if b > a { b } else { a })
    }

    /// The largest of them.
    #[inline(always)]
    pub fn largest(self) -> f64 {
        self.0
            .into_iter()
            .fold(0.0, |a, b| if b > a { b } else { a })
    }

    #[inline(always)]
    pub fn round(self) -> Wide {
        self.map(round)
    }
}

/// The largest number below a half: added, it makes cutting off the
/// fraction round to the nearest whole number.
pub const BELOW_HALF: f64 = 0.499_999_999_999_999_94;

/// The nearest whole number, halves away from zero, as [`f64::round`] but
/// without a call to the platform's library; for numbers up to 2⁶³.
#[inline(always)]
pub fn round(v: f64) -> f64 {
    (v + BELOW_HALF.copysign(v)) as i64 as f64
}

macro_rules! operator {
    ($trait:ident, $name:ident, $op:tt) => {
        impl $trait for Wide {
            type Output = Wide;
            #[inline(always)]
            fn $name(self, o: Wide) -> Wide {
                self.zip(o, |a, b| a $op b)
            }
        }
        impl $trait<f64> for Wide {
            type Output = Wide;
            #[inline(always)]
            fn $name(self, o: f64) -> Wide {
                self.map(|a| a $op o)
            }
        }
        impl $trait<Wide> for f64 {
            type Output = Wide;
            #[inline(always)]
            fn $name(self, o: Wide) -> Wide {
                o.map(|b| self $op b)
            }
        }
    };
}
operator!(Add, add, +);
operator!(Sub, sub, -);
operator!(Mul, mul, *);
operator!(Div, div, /);

impl Neg for Wide {
    type Output = Wide;
    #[inline(always)]
    fn neg(self) -> Wide {
        self.map(|a| -a)
    }
}

/// `values` in groups, the last one repeated to fill up its group.
pub fn groups(values: &[f64]) -> Vec<Wide> {
    values
        .chunks(WIDTH)
        .map(|c| Wide(core::array::from_fn(|i| c[i.min(c.len() - 1)])))
        .collect()
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn rounds_like_the_library() {
        let mut seed = 11u64;
        for i in 0..200_000u32 {
            seed ^= seed << 13;
            seed ^= seed >> 7;
            seed ^= seed << 17;
            let random = (seed as i64 as f64) / 2f64.powi(12 + (i % 50) as i32);
            let half = f64::from(i) - 100_000.5;
            let near = f64::from_bits(half.to_bits() - 1);
            let after = f64::from_bits(half.to_bits() + 1);
            for v in [random, half, near, after] {
                assert_eq!(round(v), v.round(), "{v:?}");
            }
        }
    }

    #[test]
    fn groups_repeat_the_last() {
        let values: Vec<f64> = (0..=2 * WIDTH).map(|i| i as f64).collect();
        let g = groups(&values);
        assert_eq!(g.len(), 3);
        assert_eq!(g[1].0[0], WIDTH as f64);
        assert_eq!(g[2], Wide::of(2.0 * WIDTH as f64));
    }
}
