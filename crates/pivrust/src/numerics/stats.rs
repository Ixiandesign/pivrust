//! Order statistics the way NumPy takes them: `np.median` and `np.quantile(..., method="hazen")`.

fn sorted(values: &[f64]) -> Vec<f64> {
    let mut v = values.to_vec();
    v.sort_by(|a, b| a.partial_cmp(b).expect("order statistics need numbers, not NaN"));
    v
}

/// `np.median` of finite values (the mean of the two middle values for an even count; NaN for none).
pub fn median(values: &[f64]) -> f64 {
    let n = values.len();
    if n == 0 {
        return f64::NAN;
    }
    let v = sorted(values);
    if n % 2 == 1 {
        v[n / 2]
    } else {
        (v[n / 2 - 1] + v[n / 2]) / 2.0
    }
}

/// `np.quantile(values, q, method="hazen")` of finite values: linear between order statistics at position `n q - 1/2`
/// (clamped to the ends), with NumPy's `_lerp` rounding.
pub fn quantile_hazen(values: &[f64], q: f64) -> f64 {
    let n = values.len();
    if n == 0 {
        return f64::NAN;
    }
    let v = sorted(values);
    let virtual_index = n as f64 * q + 0.5 - 1.0;
    let virtual_index = virtual_index.clamp(0.0, (n - 1) as f64);
    let previous = virtual_index.floor();
    let gamma = virtual_index - previous;
    let a = v[previous as usize];
    let b = v[(previous as usize + 1).min(n - 1)];
    let diff = b - a;
    if gamma >= 0.5 {
        b - diff * (1.0 - gamma)
    } else {
        a + diff * gamma
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn median_and_quantile() {
        assert_eq!(median(&[3.0, 1.0, 2.0]), 2.0);
        assert_eq!(median(&[4.0, 1.0, 2.0, 3.0]), 2.5);
        // np.quantile([1, 2, 3, 4], 0.5, method="hazen") == 2.5; q = 0.02 is clamped to the first value
        assert_eq!(quantile_hazen(&[4.0, 1.0, 2.0, 3.0], 0.5), 2.5);
        assert_eq!(quantile_hazen(&[4.0, 1.0, 2.0, 3.0], 0.02), 1.0);
        assert_eq!(quantile_hazen(&[4.0, 1.0, 2.0, 3.0], 0.99), 4.0);
    }
}
