//! Correlation of two interrogation windows and the search for the displacement peak.
//!
//! [`crate::piv`] uses these on every window of an image pair. They are public for work on single windows.

use std::sync::Arc;

use rustfft::num_complex::Complex32;
use rustfft::{Fft, FftPlanner};

/// How windows are correlated.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
#[cfg_attr(feature = "serde", derive(serde::Serialize, serde::Deserialize), serde(rename_all = "snake_case"))]
pub enum Correlation {
    /// The window is treated as periodic. Fast and robust; biased towards zero on the first pass, which the later
    /// passes of a multi-pass analysis correct.
    #[default]
    Circular,
    /// The window is padded with zeros and the result divided by the overlapping area, so that every displacement is
    /// weighted alike. About four times the work.
    Linear,
}

/// Filter applied to the correlation in Fourier space.
#[derive(Clone, Copy, Debug, Default, PartialEq)]
#[cfg_attr(feature = "serde", derive(serde::Serialize, serde::Deserialize), serde(rename_all = "snake_case"))]
pub enum PhaseFilter {
    /// Plain cross-correlation.
    #[default]
    Off,
    /// Robust phase correlation (Eckstein and Vlachos 2009): keep the phase only and weight it by the spectrum of
    /// particles of this image diameter in px. Helps against reflections and uneven light.
    Robust {
        /// Particle image diameter in px.
        diameter: f64,
    },
}

/// The fit that locates the correlation peak between whole pixels.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
#[cfg_attr(feature = "serde", derive(serde::Serialize, serde::Deserialize), serde(rename_all = "snake_case"))]
pub enum SubPixel {
    /// A Gaussian through three points along each axis. The usual choice.
    #[default]
    Gauss,
    /// A Gaussian with a slanted elliptic base through nine points (Nobach and Honkanen 2005). For stretched peaks.
    Gauss2d,
    /// A parabola through three points along each axis. Known to be biased; for comparisons.
    Parabola,
    /// Centre of mass of three points along each axis. Known to be biased; for comparisons.
    Centroid,
}

/// The displacement found in a correlation plane.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Peak {
    /// Displacement along x in px.
    pub u: f64,
    /// Displacement along y in px.
    pub v: f64,
    /// Correlation coefficient at the peak, 1 for identical windows.
    pub height: f32,
    /// Height over that of the second peak, at most 100.
    pub ratio: f32,
    /// Displacement of the second-highest peak, if there is one.
    pub second: Option<(f64, f64)>,
}

/// Correlation of a pair of windows, or the sum over many pairs, for displacements from `-size/2` to `size/2 - 1`.
#[derive(Clone, Debug)]
pub struct Plane {
    size: usize,
    /// Displacement `(dx, dy)` is at row `dy + size/2`, column `dx + size/2`.
    data: Vec<f32>,
    energy: f64,
}

impl Plane {
    /// An empty plane for windows of `size` px.
    pub fn new(size: usize) -> Self {
        Self { size, data: vec![0.0; size * size], energy: 0.0 }
    }

    /// Forget everything added so far.
    pub fn clear(&mut self) {
        self.data.fill(0.0);
        self.energy = 0.0;
    }

    /// Correlation coefficient at the whole-pixel displacement `(dx, dy)`.
    ///
    /// # Panics
    /// If the displacement is not between `-size/2` and `size/2 - 1`.
    pub fn at(&self, dx: i32, dy: i32) -> f32 {
        let half = (self.size / 2) as i32;
        let value = self.data[(dy + half) as usize * self.size + (dx + half) as usize];
        if self.energy > 0.0 {
            (f64::from(value) / self.energy) as f32
        } else {
            0.0
        }
    }

    /// Multiply with another plane point by point, for repeated correlation (Hart 2000): a peak survives only where
    /// both planes have one.
    pub fn multiply(&mut self, other: &Self) {
        for (a, b) in self.data.iter_mut().zip(&other.data) {
            *a = a.max(0.0) * b.max(0.0);
        }
        self.energy *= other.energy;
    }

    /// Take the `n`-th root of every value, which gives the product of `n` planes the scale of a correlation again.
    pub fn root(&mut self, n: u32) {
        if self.energy > 0.0 {
            let energy = self.energy;
            self.data.iter_mut().for_each(|v| *v = (f64::from(v.max(0.0)) / energy).powf(1.0 / f64::from(n)) as f32);
            self.energy = 1.0;
        }
    }

    /// Add the correlation in another plane of the same size.
    pub fn add(&mut self, other: &Self) {
        self.data.iter_mut().zip(&other.data).for_each(|(a, b)| *a += b);
        self.energy += other.energy;
    }

    /// Flatten everything within `radius` px of displacement `(dx, dy)`, to hide the peak of a stationary background.
    pub fn suppress(&mut self, dx: f64, dy: f64, radius: f64) {
        let half = (self.size / 2) as f64;
        for row in 0..self.size {
            for column in 0..self.size {
                if (column as f64 - half - dx).hypot(row as f64 - half - dy) <= radius {
                    self.data[row * self.size + column] = 0.0;
                }
            }
        }
    }

    /// The highest peak, no further than `limit` px along either axis. `None` if the windows had no contrast.
    pub fn peak(&self, fit: SubPixel, limit: Option<usize>) -> Option<Peak> {
        if self.energy <= 0.0 {
            return None;
        }
        let n = self.size;
        let half = n / 2;
        // the outermost points have no neighbours to fit through
        let reach = limit.unwrap_or(half).min(half - 1);
        let rows = (half - reach).max(1)..=(half + reach).min(n - 2);
        let mut best = (0, f32::NEG_INFINITY);
        for row in rows.clone() {
            for column in rows.clone() {
                let value = self.data[row * n + column];
                if value > best.1 {
                    best = (row * n + column, value);
                }
            }
        }
        let (top, height) = best;
        if height.is_nan() || height <= 0.0 {
            return None;
        }
        let (row, column) = (top / n, top % n);
        let mut next = (0, 0.0f32);
        for r in rows.clone() {
            for c in rows.clone() {
                let value = self.data[r * n + c];
                if value > next.1 && (r.abs_diff(row) > 2 || c.abs_diff(column) > 2) && self.is_summit(r, c) {
                    next = (r * n + c, value);
                }
            }
        }
        let place = |k: usize| {
            let (r, c) = (k / n, k % n);
            let around = std::array::from_fn(|i| self.data[(r + i / 3 - 1) * n + c + i % 3 - 1]);
            let (fx, fy) = subpixel_peak(&around, fit);
            (c as f64 - half as f64 + fx, r as f64 - half as f64 + fy)
        };
        let (u, v) = place(top);
        Some(Peak {
            u,
            v,
            height: (f64::from(height) / self.energy) as f32,
            ratio: (height / next.1.max(height / 100.0)).min(100.0),
            second: (next.1 > 0.0).then(|| place(next.0)),
        })
    }

    fn is_summit(&self, row: usize, column: usize) -> bool {
        let value = self.data[row * self.size + column];
        (row - 1..=row + 1).all(|r| (column - 1..=column + 1).all(|c| self.data[r * self.size + c] <= value))
    }
}

/// Offset of a peak from the middle of a 3 x 3 neighbourhood (row by row), in px along x and y.
///
/// Gaussian fits need positive values; where there are none, the parabola is used.
pub fn subpixel_peak(z: &[f32; 9], fit: SubPixel) -> (f64, f64) {
    let z: [f64; 9] = z.map(f64::from);
    let ok = |d: f64| d.is_finite() && d.abs() <= 1.0;
    let axis = |a: f64, b: f64, c: f64| {
        let parabola = |a: f64, b: f64, c: f64| {
            let d = (a - c) / (2.0 * (a - 2.0 * b + c));
            if ok(d) {
                d
            } else {
                0.0
            }
        };
        match fit {
            SubPixel::Centroid => {
                let d = (c - a) / (a + b + c);
                if ok(d) {
                    d
                } else {
                    0.0
                }
            }
            SubPixel::Parabola => parabola(a, b, c),
            SubPixel::Gauss | SubPixel::Gauss2d if a > 0.0 && b > 0.0 && c > 0.0 => parabola(a.ln(), b.ln(), c.ln()),
            SubPixel::Gauss | SubPixel::Gauss2d => parabola(a, b, c),
        }
    };
    if fit == SubPixel::Gauss2d && z.iter().all(|v| *v > 0.0) {
        let (mut c10, mut c01, mut c11, mut c20, mut c02) = (0.0, 0.0, 0.0, 0.0, 0.0);
        for (k, value) in z.iter().enumerate() {
            let (i, j, l) = ((k % 3) as f64 - 1.0, (k / 3) as f64 - 1.0, value.ln());
            c10 += i * l / 6.0;
            c01 += j * l / 6.0;
            c11 += i * j * l / 4.0;
            c20 += (3.0 * i * i - 2.0) * l / 6.0;
            c02 += (3.0 * j * j - 2.0) * l / 6.0;
        }
        let d = 4.0 * c20 * c02 - c11 * c11;
        let (u, v) = ((c11 * c01 - 2.0 * c10 * c02) / d, (c11 * c10 - 2.0 * c01 * c20) / d);
        if d > 0.0 && ok(u) && ok(v) {
            return (u, v);
        }
    }
    (axis(z[3], z[4], z[5]), axis(z[1], z[4], z[7]))
}

/// Correlates windows of one size. Keeps its buffers, so make one per thread and reuse it.
pub struct Correlator {
    size: usize,
    /// Side of the transform: `size`, or twice that with zero padding.
    side: usize,
    forward: Arc<dyn Fft<f32>>,
    inverse: Arc<dyn Fft<f32>>,
    buffer: Vec<Complex32>,
    turned: Vec<Complex32>,
    scratch: Vec<Complex32>,
    /// Spectral weights of the phase filter in the layout of `turned`, with sum 1.
    spectrum: Option<Vec<f32>>,
    weight: Option<Vec<f32>>,
}

impl Correlator {
    /// For windows of `size x size` px.
    ///
    /// # Panics
    /// If `size` is odd or below 4.
    pub fn new(size: usize, kind: Correlation, filter: PhaseFilter) -> Self {
        assert!(size >= 4 && size.is_multiple_of(2), "window size must be even and at least 4");
        let side = if kind == Correlation::Linear { 2 * size } else { size };
        let mut planner = FftPlanner::new();
        let (forward, inverse) = (planner.plan_fft_forward(side), planner.plan_fft_inverse(side));
        let scratch = forward.get_inplace_scratch_len().max(inverse.get_inplace_scratch_len());
        let spectrum = match filter {
            PhaseFilter::Off => None,
            PhaseFilter::Robust { diameter } => {
                let wave = |k: usize| {
                    let k = if k > side / 2 { k as f64 - side as f64 } else { k as f64 };
                    2.0 * std::f64::consts::PI * k / side as f64
                };
                let mut weights: Vec<f32> = (0..side * side)
                    .map(|k| {
                        let square = wave(k / side).powi(2) + wave(k % side).powi(2);
                        (-diameter * diameter * square / 16.0).exp() as f32
                    })
                    .collect();
                weights[0] = 0.0;
                let total: f32 = weights.iter().sum();
                weights.iter_mut().for_each(|w| *w /= total);
                Some(weights)
            }
        };
        let zero = Complex32::new(0.0, 0.0);
        Self {
            size,
            side,
            forward,
            inverse,
            buffer: vec![zero; side * side],
            turned: vec![zero; side * side],
            scratch: vec![zero; scratch],
            spectrum,
            weight: None,
        }
    }

    /// Multiply each window by these `size * size` weights after removing its mean.
    pub fn with_weights(mut self, weights: Vec<f32>) -> Self {
        assert_eq!(weights.len(), self.size * self.size, "one weight per pixel");
        self.weight = Some(weights);
        self
    }

    /// Add the correlation of window `b` with window `a` (both row by row) to `plane`.
    ///
    /// Added pairs count in proportion to their contrast, so empty windows do not dilute the sum.
    pub fn add(&mut self, a: &[f32], b: &[f32], plane: &mut Plane) {
        let (n, side) = (self.size, self.side);
        assert!(a.len() == n * n && b.len() == n * n && plane.size == n, "windows and plane must be {n} x {n}");
        let mean = |w: &[f32]| w.iter().map(|v| f64::from(*v)).sum::<f64>() / w.len() as f64;
        let (mean_a, mean_b) = (mean(a), mean(b));
        let (ma, mb) = (mean_a as f32, mean_b as f32);
        self.buffer.fill(Complex32::new(0.0, 0.0));
        let (mut energy_a, mut energy_b) = (0.0f64, 0.0f64);
        for row in 0..n {
            let (ra, rb) = (&a[row * n..(row + 1) * n], &b[row * n..(row + 1) * n]);
            let out = &mut self.buffer[row * side..row * side + n];
            for (z, (p, q)) in out.iter_mut().zip(ra.iter().zip(rb)) {
                *z = Complex32::new(p - ma, q - mb);
            }
            if let Some(weight) = &self.weight {
                out.iter_mut().zip(&weight[row * n..]).for_each(|(z, w)| *z *= *w);
            }
            let (mut sa, mut sb) = (0.0f32, 0.0f32);
            for z in out.iter() {
                sa += z.re * z.re;
                sb += z.im * z.im;
            }
            energy_a += f64::from(sa);
            energy_b += f64::from(sb);
        }
        let floor = |mean: f64| 1e-10 * (n * n) as f64 * mean * mean;
        if energy_a <= floor(mean_a) || energy_b <= floor(mean_b) {
            return;
        }
        // both windows go through one transform, as the real and the imaginary part
        self.forward.process_with_scratch(&mut self.buffer, &mut self.scratch);
        transpose(&self.buffer, &mut self.turned, side);
        self.forward.process_with_scratch(&mut self.turned, &mut self.scratch);
        self.cross_spectrum();
        self.inverse.process_with_scratch(&mut self.turned, &mut self.scratch);
        transpose(&self.turned, &mut self.buffer, side);
        self.inverse.process_with_scratch(&mut self.buffer, &mut self.scratch);
        let scale = if self.spectrum.is_some() { 1.0 } else { 1.0 / (side * side) as f32 };
        plane.energy += if self.spectrum.is_some() { 1.0 } else { (energy_a * energy_b).sqrt() };
        let half = n / 2;
        let padded = side > n;
        let share = |k: usize| if padded { 1.0 - k.abs_diff(half) as f32 / n as f32 } else { 1.0 };
        for row in 0..n {
            let from = (row + side - half) % side * side;
            let rescale = scale / share(row);
            let out = &mut plane.data[row * n..(row + 1) * n];
            for (column, value) in out.iter_mut().enumerate() {
                *value += self.buffer[from + (column + side - half) % side].re * rescale / share(column);
            }
        }
    }

    /// From the transform of `a + i b` to the transform of their correlation, in `turned`.
    fn cross_spectrum(&mut self) {
        let side = self.side;
        let negative = |k: usize| if k == 0 { 0 } else { side - k };
        for row in 0..=side / 2 {
            for column in 0..side {
                let (here, there) = (row * side + column, negative(row) * side + negative(column));
                if here > there {
                    continue;
                }
                let (z, w) = (self.turned[here], self.turned[there].conj());
                let a = (z + w) * 0.5;
                let b = (z - w) * Complex32::new(0.0, -0.5);
                let mut product = a.conj() * b;
                if let Some(spectrum) = &self.spectrum {
                    let length = product.norm();
                    product =
                        if length > 1e-12 { product * (spectrum[here] / length) } else { Complex32::new(0.0, 0.0) };
                }
                self.turned[here] = product;
                self.turned[there] = product.conj();
            }
        }
    }
}

fn transpose(from: &[Complex32], to: &mut [Complex32], side: usize) {
    const BLOCK: usize = 8;
    for r0 in (0..side).step_by(BLOCK) {
        for c0 in (0..side).step_by(BLOCK) {
            for r in r0..(r0 + BLOCK).min(side) {
                for c in c0..(c0 + BLOCK).min(side) {
                    to[c * side + r] = from[r * side + c];
                }
            }
        }
    }
}
