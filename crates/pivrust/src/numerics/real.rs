//! `f32` and `f64` under one trait, for the code that has to run in the precision NumPy ran it in (single precision FFTs
//! and correlations in `wofv::correlation`, double precision where the reference implementation asks for it), and a pairwise
//! sum for either, with NumPy's summation order.

use rustfft::FftNum;

/// A float type of the PIV numerics: `f32` or `f64`.
pub trait Real: FftNum + PartialOrd {
    const ZERO: Self;
    const ONE: Self;
    const NEG_ZERO: Self;
    const NAN: Self;
    /// Round a double to this type (the cast NumPy's `astype` does).
    fn of_f64(value: f64) -> Self;
    fn as_f64(self) -> f64;
    /// The natural logarithm in this type's own precision (a double logarithm, rounded, for `f32`).
    fn ln(self) -> Self;
    fn sqrt(self) -> Self;
    fn magnitude(self) -> Self;
    fn is_nan(self) -> bool;
}

impl Real for f32 {
    const ZERO: Self = 0.0;
    const ONE: Self = 1.0;
    const NEG_ZERO: Self = -0.0;
    const NAN: Self = f32::NAN;
    #[inline]
    fn of_f64(value: f64) -> Self {
        value as f32
    }
    #[inline]
    fn as_f64(self) -> f64 {
        self as f64
    }
    #[inline]
    fn ln(self) -> Self {
        (self as f64).ln() as f32
    }
    #[inline]
    fn sqrt(self) -> Self {
        f32::sqrt(self)
    }
    #[inline]
    fn magnitude(self) -> Self {
        f32::abs(self)
    }
    #[inline]
    fn is_nan(self) -> bool {
        f32::is_nan(self)
    }
}

impl Real for f64 {
    const ZERO: Self = 0.0;
    const ONE: Self = 1.0;
    const NEG_ZERO: Self = -0.0;
    const NAN: Self = f64::NAN;
    #[inline]
    fn of_f64(value: f64) -> Self {
        value
    }
    #[inline]
    fn as_f64(self) -> f64 {
        self
    }
    #[inline]
    fn ln(self) -> Self {
        f64::ln(self)
    }
    #[inline]
    fn sqrt(self) -> Self {
        f64::sqrt(self)
    }
    #[inline]
    fn magnitude(self) -> Self {
        f64::abs(self)
    }
    #[inline]
    fn is_nan(self) -> bool {
        f64::is_nan(self)
    }
}

const BLOCK: usize = 128;

fn pairwise<T: Real>(a: &[T]) -> T {
    let n = a.len();
    if n < 8 {
        let mut res = T::NEG_ZERO;
        for &v in a {
            res = res + v;
        }
        res
    } else if n <= BLOCK {
        let mut r = [a[0], a[1], a[2], a[3], a[4], a[5], a[6], a[7]];
        let mut i = 8;
        while i < n - (n % 8) {
            for j in 0..8 {
                r[j] = r[j] + a[i + j];
            }
            i += 8;
        }
        let mut res = ((r[0] + r[1]) + (r[2] + r[3])) + ((r[4] + r[5]) + (r[6] + r[7]));
        while i < n {
            res = res + a[i];
            i += 1;
        }
        res
    } else {
        let mut half = n / 2;
        half -= half % 8;
        pairwise(&a[..half]) + pairwise(&a[half..])
    }
}

/// `np.sum` of a contiguous 1-d array of this type: NumPy's pairwise summation in blocks of eight, started from zero.
pub fn pairwise_sum<T: Real>(a: &[T]) -> T {
    T::ZERO + pairwise(a)
}

/// `np.mean` of a contiguous array of this type: the pairwise sum divided by the count (for `f32` NumPy divides in
/// double and rounds, which is the correctly rounded single precision quotient).
pub fn mean<T: Real>(a: &[T]) -> T {
    pairwise_sum(a) / T::of_f64(a.len() as f64)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn pairwise_sum_of_single_precision_follows_the_blocks() {
        // ten values of 0.1f32: eight lanes added as a tree, then the other two one by one (as NumPy does)
        let a = vec![0.1f32; 10];
        let pair = 0.1f32 + 0.1;
        let eight = (pair + pair) + (pair + pair);
        assert_eq!(pairwise_sum(&a), (eight + 0.1) + 0.1);
        assert_eq!(pairwise_sum::<f32>(&[]), 0.0);
        assert_eq!(mean(&[1.0f32, 2.0, 6.0]), 3.0);
        let b: Vec<f64> = (0..1000).map(|k| k as f64 * 0.1).collect();
        assert_eq!(pairwise_sum(&b), crate::numerics::sum::pairwise_sum(&b));
    }
}
