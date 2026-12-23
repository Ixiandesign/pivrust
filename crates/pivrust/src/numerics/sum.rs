//! Reductions that follow NumPy's summation order, so sums over the same numbers round the same way.

const BLOCK: usize = 128;

fn pairwise(a: &[f64]) -> f64 {
    let n = a.len();
    if n < 8 {
        let mut res = -0.0;
        for &v in a {
            res += v;
        }
        res
    } else if n <= BLOCK {
        let mut r = [a[0], a[1], a[2], a[3], a[4], a[5], a[6], a[7]];
        let mut i = 8;
        while i < n - (n % 8) {
            for j in 0..8 {
                r[j] += a[i + j];
            }
            i += 8;
        }
        let mut res = ((r[0] + r[1]) + (r[2] + r[3])) + ((r[4] + r[5]) + (r[6] + r[7]));
        while i < n {
            res += a[i];
            i += 1;
        }
        res
    } else {
        let mut half = n / 2;
        half -= half % 8;
        pairwise(&a[..half]) + pairwise(&a[half..])
    }
}

/// `np.sum` of a contiguous 1-d float64 array (pairwise summation in blocks of eight, started from zero).
pub fn pairwise_sum(a: &[f64]) -> f64 {
    0.0 + pairwise(a)
}

crate::numerics::simd::vectorized! {
    /// `target += factor * source`.
    pub fn add_scaled(target: &mut [f64], factor: f64, source: &[f64]) {
        for (t, &s) in target.iter_mut().zip(source) {
            *t += factor * s;
        }
    }
}

crate::numerics::simd::vectorized! {
/// Dot product with four independent accumulators (fast; its rounding is that of a BLAS kernel, not of a loop).
pub fn dot(a: &[f64], b: &[f64]) -> f64 {
    debug_assert_eq!(a.len(), b.len());
    let n = a.len().min(b.len());
    let (mut s0, mut s1, mut s2, mut s3) = (0.0, 0.0, 0.0, 0.0);
    let mut i = 0;
    while i + 4 <= n {
        s0 += a[i] * b[i];
        s1 += a[i + 1] * b[i + 1];
        s2 += a[i + 2] * b[i + 2];
        s3 += a[i + 3] * b[i + 3];
        i += 4;
    }
    let mut s = (s0 + s1) + (s2 + s3);
    while i < n {
        s += a[i] * b[i];
        i += 1;
    }
    s
}
}

/// `np.trapezoid(np.trapezoid(a, axis=0), axis=0)` of a row-major `rows x cols` array: the trapezoid rule with unit
/// spacing down the rows, then along the result, with NumPy's order of additions.
pub fn trapezoid2(a: &[f64], rows: usize, cols: usize) -> f64 {
    assert_eq!(a.len(), rows * cols);
    if rows < 2 || cols < 2 {
        return 0.0;
    }
    let mut column = vec![0.0; cols];
    for i in 0..rows - 1 {
        let (upper, lower) = (&a[i * cols..(i + 1) * cols], &a[(i + 1) * cols..(i + 2) * cols]);
        for j in 0..cols {
            column[j] += (lower[j] + upper[j]) / 2.0;
        }
    }
    let halves: Vec<f64> = (0..cols - 1).map(|j| (column[j + 1] + column[j]) / 2.0).collect();
    pairwise_sum(&halves)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn pairwise_matches_numpy_on_known_values() {
        // 0.1 added ten times: a loop gives 0.9999999999999999, NumPy's pairwise sum gives 1.0 (eight, then two).
        let a = vec![0.1; 10];
        assert_eq!(pairwise_sum(&a), 1.0);
        assert_eq!(pairwise_sum(&[]), 0.0);
        assert_eq!(pairwise_sum(&[1.0, 2.0, 3.0]), 6.0);
    }

    #[test]
    fn trapezoid_of_a_ramp() {
        let rows = 5;
        let cols = 4;
        let a: Vec<f64> = (0..rows * cols).map(|k| (k / cols) as f64 + 2.0 * (k % cols) as f64).collect();
        // integral over a 4 x 3 rectangle of x + 2 y = 3*3*... checked by hand: sum_x sum_y trapz weights
        let expected = 4.0 * 3.0 * (2.0 + 3.0); // mean of x is 2, mean of 2y is 3, area 12
        assert!((trapezoid2(&a, rows, cols) - expected).abs() < 1e-12);
    }
}
