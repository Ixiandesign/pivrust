//! Two-dimensional complex FFTs (`scipy.fft.fft2` / `ifft2` over the last two axes) on `rustfft`.
//!
//! The one-dimensional transforms are `rustfft`'s, not pocketfft's, so results agree with SciPy to rounding level of the
//! precision used (about 1e-7 relative in `f32`), not bit for bit.

use std::sync::Arc;

pub use rustfft::num_complex::Complex;
use rustfft::{Fft, FftNum, FftPlanner};

/// Plans for the forward and inverse transforms of a `rows x cols` array, shared by any number of calls and threads.
pub struct Fft2<T: FftNum> {
    rows: usize,
    cols: usize,
    along_rows: [Arc<dyn Fft<T>>; 2],
    along_columns: [Arc<dyn Fft<T>>; 2],
}

impl<T: FftNum> Fft2<T> {
    pub fn new(rows: usize, cols: usize) -> Self {
        let mut planner = FftPlanner::<T>::new();
        Self {
            rows,
            cols,
            along_rows: [planner.plan_fft_forward(cols), planner.plan_fft_inverse(cols)],
            along_columns: [planner.plan_fft_forward(rows), planner.plan_fft_inverse(rows)],
        }
    }

    fn transform(&self, which: usize, data: &mut [Complex<T>]) {
        assert_eq!(data.len(), self.rows * self.cols);
        // the last axis first, as pocketfft does, then the other through a transposed copy
        self.along_rows[which].process(data);
        let mut transposed = vec![Complex::new(T::zero(), T::zero()); data.len()];
        for i in 0..self.rows {
            for j in 0..self.cols {
                transposed[j * self.rows + i] = data[i * self.cols + j];
            }
        }
        self.along_columns[which].process(&mut transposed);
        for i in 0..self.rows {
            for j in 0..self.cols {
                data[i * self.cols + j] = transposed[j * self.rows + i];
            }
        }
    }

    /// `fft2` in place, without scaling.
    pub fn forward(&self, data: &mut [Complex<T>]) {
        self.transform(0, data);
    }

    /// `fft2` of a real array (all imaginary parts zero) in place, built the way pocketfft's real transform builds it:
    /// the last axis first, the other axis for the first `cols / 2 + 1` columns only, and the rest of the columns by
    /// conjugate symmetry. The result is exactly Hermitian, which a complex transform of real data is only up to
    /// rounding; that keeps, for example, the correlation of a window with itself exactly symmetric.
    pub fn forward_real(&self, data: &mut [Complex<T>]) {
        assert_eq!(data.len(), self.rows * self.cols);
        let (rows, cols) = (self.rows, self.cols);
        let half = cols / 2 + 1;
        self.along_rows[0].process(data);
        // the zero and the Nyquist frequency of a real row are real
        for i in 0..rows {
            data[i * cols].im = T::zero();
            if cols % 2 == 0 {
                data[i * cols + cols / 2].im = T::zero();
            }
        }
        let mut transposed = vec![Complex::new(T::zero(), T::zero()); half * rows];
        for i in 0..rows {
            for j in 0..half {
                transposed[j * rows + i] = data[i * cols + j];
            }
        }
        self.along_columns[0].process(&mut transposed);
        for i in 0..rows {
            for j in 0..half {
                data[i * cols + j] = transposed[j * rows + i];
            }
        }
        // the columns that mirror onto themselves (the zero and the Nyquist frequency) take the second half of each pair
        // of rows from the first, as pocketfft's `c2c_sym` does
        for j in [0, cols / 2].into_iter().filter(|&j| (cols - j) % cols == j) {
            for i in 0..rows {
                let mirror = (rows - i) % rows;
                if mirror > i {
                    data[mirror * cols + j] = data[i * cols + j].conj();
                } else if mirror == i {
                    data[i * cols + j].im = T::zero();
                }
            }
        }
        for i in 0..rows {
            for j in half..cols {
                data[i * cols + j] = data[((rows - i) % rows) * cols + (cols - j)].conj();
            }
        }
    }

    /// The unscaled inverse transform in place: `ifft2` times `rows * cols`.
    pub fn inverse(&self, data: &mut [Complex<T>]) {
        self.transform(1, data);
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    /// The definition of the DFT, for a check of the plan on a size with prime factors.
    fn dft2(input: &[Complex<f64>], rows: usize, cols: usize, sign: f64) -> Vec<Complex<f64>> {
        let mut out = vec![Complex::new(0.0, 0.0); rows * cols];
        for k in 0..rows {
            for l in 0..cols {
                let mut total = Complex::new(0.0, 0.0);
                for i in 0..rows {
                    for j in 0..cols {
                        let angle = sign
                            * 2.0
                            * std::f64::consts::PI
                            * ((k * i) as f64 / rows as f64 + (l * j) as f64 / cols as f64);
                        total += input[i * cols + j] * Complex::new(angle.cos(), angle.sin());
                    }
                }
                out[k * cols + l] = total;
            }
        }
        out
    }

    #[test]
    fn the_real_transform_is_hermitian_and_matches_the_complex_one() {
        for &(rows, cols) in &[(8usize, 8usize), (9, 9), (6, 10), (17, 4), (1, 5), (5, 1)] {
            let input: Vec<Complex<f64>> =
                (0..rows * cols).map(|k| Complex::new(((k * 7919) % 13) as f64 - 6.0, 0.0)).collect();
            let plan = Fft2::<f64>::new(rows, cols);
            let mut full = input.clone();
            plan.forward(&mut full);
            let mut real = input.clone();
            plan.forward_real(&mut real);
            for (a, b) in real.iter().zip(&full) {
                assert!((a - b).norm() < 1e-9, "{rows}x{cols}: {a} against {b}");
            }
            for i in 0..rows {
                for j in 0..cols {
                    let mirrored = real[((rows - i) % rows) * cols + (cols - j) % cols].conj();
                    assert_eq!(real[i * cols + j], mirrored, "{rows}x{cols} at ({i}, {j})");
                }
            }
        }
    }

    #[test]
    fn two_dimensional_transforms_match_the_definition_and_invert_each_other() {
        for &(rows, cols) in &[(6usize, 10usize), (17, 4), (3, 3), (1, 5)] {
            let input: Vec<Complex<f64>> = (0..rows * cols)
                .map(|k| Complex::new(((k * 7919) % 13) as f64 - 6.0, ((k * 104729) % 11) as f64 - 5.0))
                .collect();
            let plan = Fft2::<f64>::new(rows, cols);
            let mut forward = input.clone();
            plan.forward(&mut forward);
            let expected = dft2(&input, rows, cols, -1.0);
            for (a, b) in forward.iter().zip(&expected) {
                assert!((a - b).norm() < 1e-9, "forward {rows}x{cols}: {a} against {b}");
            }
            plan.inverse(&mut forward);
            let n = (rows * cols) as f64;
            for (a, b) in forward.iter().zip(&input) {
                assert!((a / n - b).norm() < 1e-9);
            }
        }
    }
}
