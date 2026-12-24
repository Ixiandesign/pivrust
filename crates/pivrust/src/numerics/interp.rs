//! `numpy.interp` and `numpy.linspace`, operation for operation.

/// `np.linspace(start, stop, num)` (endpoint included): `arange(num) * step + start`, the last value set to `stop`.
pub fn linspace(start: f64, stop: f64, num: usize) -> Vec<f64> {
    match num {
        0 => Vec::new(),
        1 => vec![start],
        _ => {
            let step = (stop - start) / (num - 1) as f64;
            let mut out: Vec<f64> = (0..num).map(|i| i as f64 * step + start).collect();
            out[num - 1] = stop;
            out
        }
    }
}

/// `np.interp(x, xp, fp)` for increasing `xp`: linear interpolation, the end values outside. NaN in `x` gives NaN.
pub fn interp(x: f64, xp: &[f64], fp: &[f64]) -> f64 {
    let n = xp.len();
    debug_assert!(n >= 1 && fp.len() == n);
    if x.is_nan() {
        return x;
    }
    if x < xp[0] {
        return fp[0];
    }
    if x > xp[n - 1] {
        return fp[n - 1];
    }
    if n == 1 {
        return fp[0];
    }
    // the last j with xp[j] <= x, at most n - 2 (numpy's binary_search_with_guess for an in-range x)
    let (mut lo, mut hi) = (0usize, n - 1);
    while hi - lo > 1 {
        let mid = (lo + hi) / 2;
        if xp[mid] <= x {
            lo = mid;
        } else {
            hi = mid;
        }
    }
    let j = lo;
    if x == xp[n - 1] {
        return fp[n - 1];
    }
    if x == xp[j] {
        return fp[j]; // as NumPy does: a NaN or infinite next value does not reach a query on a node
    }
    let slope = (fp[j + 1] - fp[j]) / (xp[j + 1] - xp[j]);
    let mut result = slope * (x - xp[j]) + fp[j];
    if result.is_nan() {
        result = slope * (x - xp[j + 1]) + fp[j + 1];
        if result.is_nan() && fp[j] == fp[j + 1] {
            result = fp[j];
        }
    }
    result
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn linspace_has_exact_end_points() {
        let v = linspace(0.0, 1.0, 7);
        assert_eq!(v[0], 0.0);
        assert_eq!(v[6], 1.0);
        assert!((v[3] - 0.5).abs() < 1e-16);
    }

    #[test]
    fn interp_follows_numpy() {
        let xp = [0.0, 1.0, 3.0];
        let fp = [0.0, 2.0, 4.0];
        assert_eq!(interp(0.5, &xp, &fp), 1.0);
        assert_eq!(interp(2.0, &xp, &fp), 3.0);
        assert_eq!(interp(3.0, &xp, &fp), 4.0);
        assert_eq!(interp(-1.0, &xp, &fp), 0.0);
        assert_eq!(interp(9.0, &xp, &fp), 4.0);
    }
}
