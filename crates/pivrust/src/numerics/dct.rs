//! The orthonormal type-II discrete cosine transform of `scipy.fft.dctn(x, norm="ortho")` and its inverse `idctn`, on
//! dense matrices. The grids it is used on (vector fields of a few dozen points a side) are tiny, so the matrix form is
//! simple and exact to rounding; it agrees with pocketfft's fast transform to about 1e-15.

/// The `n x n` row-major DCT-II matrix: row `k` holds `sqrt(2/n) cos(pi (2j + 1) k / (2n))` (`sqrt(1/n)` for `k = 0`).
pub fn dct2_matrix(n: usize) -> Vec<f64> {
    let mut matrix = vec![0.0; n * n];
    let period = 4 * n; // cos(pi m / 2n) repeats every 4n steps of m; reducing m keeps the angle small
    for k in 0..n {
        let scale = if k == 0 { (1.0 / n as f64).sqrt() } else { (2.0 / n as f64).sqrt() };
        for j in 0..n {
            let m = ((2 * j + 1) * k) % period;
            matrix[k * n + j] = scale * (std::f64::consts::PI * m as f64 / (2 * n) as f64).cos();
        }
    }
    matrix
}

/// `dctn(values, norm="ortho")` of a row-major `rows x cols` array: `C_rows X C_cols^T`.
pub fn dctn(values: &[f64], rows: usize, cols: usize) -> Vec<f64> {
    assert_eq!(values.len(), rows * cols);
    let (cr, cc) = (dct2_matrix(rows), dct2_matrix(cols));
    // along the columns of X (index j) first: T = X C_cols^T, then C_rows T
    let mut half = vec![0.0; rows * cols];
    for i in 0..rows {
        for l in 0..cols {
            let mut total = 0.0;
            for j in 0..cols {
                total += values[i * cols + j] * cc[l * cols + j];
            }
            half[i * cols + l] = total;
        }
    }
    let mut out = vec![0.0; rows * cols];
    for k in 0..rows {
        for l in 0..cols {
            let mut total = 0.0;
            for i in 0..rows {
                total += cr[k * rows + i] * half[i * cols + l];
            }
            out[k * cols + l] = total;
        }
    }
    out
}

/// `idctn(coefficients, norm="ortho")`: `C_rows^T Y C_cols`.
pub fn idctn(coefficients: &[f64], rows: usize, cols: usize) -> Vec<f64> {
    assert_eq!(coefficients.len(), rows * cols);
    let (cr, cc) = (dct2_matrix(rows), dct2_matrix(cols));
    let mut half = vec![0.0; rows * cols];
    for i in 0..rows {
        for l in 0..cols {
            let mut total = 0.0;
            for k in 0..rows {
                total += cr[k * rows + i] * coefficients[k * cols + l];
            }
            half[i * cols + l] = total;
        }
    }
    let mut out = vec![0.0; rows * cols];
    for i in 0..rows {
        for j in 0..cols {
            let mut total = 0.0;
            for l in 0..cols {
                total += half[i * cols + l] * cc[l * cols + j];
            }
            out[i * cols + j] = total;
        }
    }
    out
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn matrix_is_orthonormal_and_transforms_invert() {
        for n in [1usize, 2, 5, 8, 13] {
            let c = dct2_matrix(n);
            for a in 0..n {
                for b in 0..n {
                    let dot: f64 = (0..n).map(|j| c[a * n + j] * c[b * n + j]).sum();
                    assert!((dot - if a == b { 1.0 } else { 0.0 }).abs() < 1e-14, "n={n} rows {a},{b}: {dot}");
                }
            }
        }
        let values: Vec<f64> = (0..5 * 7).map(|k| ((k * 37) % 11) as f64 - 4.5).collect();
        let back = idctn(&dctn(&values, 5, 7), 5, 7);
        for (a, b) in values.iter().zip(&back) {
            assert!((a - b).abs() < 1e-13);
        }
    }

    #[test]
    fn matches_the_known_two_point_transform() {
        // dct([1, 3], norm="ortho") = [4 / sqrt(2), -2 / sqrt(2)]
        let out = dctn(&[1.0, 3.0], 1, 2);
        assert!((out[0] - 4.0 / 2f64.sqrt()).abs() < 1e-15 && (out[1] + 2.0 / 2f64.sqrt()).abs() < 1e-15);
    }
}
