//! Sampling images and vector grids between their points.

use rayon::prelude::*;

use crate::Image;

/// How images are read between pixels when the windows are deformed.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
#[cfg_attr(feature = "serde", derive(serde::Serialize, serde::Deserialize), serde(rename_all = "snake_case"))]
pub enum Interpolation {
    /// Not at all: windows are shifted by whole pixels and not deformed.
    None,
    /// Between the four nearest pixels. Fast, with the largest error.
    Linear,
    /// Cubic B-spline over 4 x 4 pixels.
    Cubic,
    /// Windowed sinc over 8 x 8 pixels. The smallest error, and hardly slower.
    #[default]
    Sinc,
}

const PHASES: usize = 4096;

/// Weights of the pixels around a point for every fraction of a pixel, in steps of 1/4096.
struct Kernel {
    taps: usize,
    weights: Vec<f32>,
}

impl Kernel {
    fn new(kind: Interpolation) -> Self {
        let taps = match kind {
            Interpolation::None => 1,
            Interpolation::Linear => 2,
            Interpolation::Cubic => 4,
            Interpolation::Sinc => 8,
        };
        let shape = |d: f64| match kind {
            Interpolation::None => 1.0,
            Interpolation::Linear => (1.0 - d.abs()).max(0.0),
            Interpolation::Cubic => bspline(d),
            Interpolation::Sinc => {
                let sinc = |x: f64| {
                    if x.abs() < 1e-12 {
                        1.0
                    } else {
                        (std::f64::consts::PI * x).sin() / (std::f64::consts::PI * x)
                    }
                };
                sinc(d) * sinc((d / 4.0).clamp(-1.0, 1.0))
            }
        };
        let mut weights = Vec::with_capacity((PHASES + 1) * taps);
        for phase in 0..=PHASES {
            let fraction = phase as f64 / PHASES as f64;
            let row: Vec<f64> =
                (0..taps).map(|t| shape(fraction - (t as f64 - (taps as f64 / 2.0 - 1.0).max(0.0)))).collect();
            let sum: f64 = row.iter().sum();
            weights.extend(row.iter().map(|w| (w / sum) as f32));
        }
        Self { taps, weights }
    }

    /// First pixel and weights for position `x`.
    #[inline(always)]
    fn at<const N: usize>(&self, x: f32) -> (isize, &[f32; N]) {
        let whole = x.floor();
        let phase = ((x - whole) * PHASES as f32 + 0.5) as usize;
        let row = &self.weights[phase * N..phase * N + N];
        (whole as isize - (N as isize / 2 - 1).max(0), row.try_into().expect("the row has N weights"))
    }
}

/// The cubic B-spline.
fn bspline(d: f64) -> f64 {
    let d = d.abs();
    if d < 1.0 {
        2.0 / 3.0 - d * d + d * d * d / 2.0
    } else {
        (2.0 - d).max(0.0).powi(3) / 6.0
    }
}

/// B-spline coefficients of `data` along lines of `n` values spaced `stride` apart; `lanes` such lines lie side by side
/// at distance 1. Mirrored at both ends (Unser 1999).
fn prefilter(data: &mut [f32], n: usize, stride: usize, lanes: usize) {
    if n < 2 {
        return;
    }
    const POLE: f32 = -0.267_949_2;
    data.iter_mut().for_each(|v| *v *= 6.0);
    let reach = n.min(16);
    let mut first = data[..lanes].to_vec();
    let mut power = POLE;
    for k in 1..reach {
        for (f, v) in first.iter_mut().zip(&data[k * stride..k * stride + lanes]) {
            *f += power * v;
        }
        power *= POLE;
    }
    data[..lanes].copy_from_slice(&first);
    for k in 1..n {
        let (before, here) = data.split_at_mut(k * stride);
        for (v, p) in here[..lanes].iter_mut().zip(&before[(k - 1) * stride..(k - 1) * stride + lanes]) {
            *v += POLE * p;
        }
    }
    let scale = POLE / (POLE * POLE - 1.0);
    for lane in 0..lanes {
        let (last, before) = (data[(n - 1) * stride + lane], data[(n - 2) * stride + lane]);
        data[(n - 1) * stride + lane] = scale * (last + POLE * before);
    }
    for k in (0..n - 1).rev() {
        let (here, after) = data.split_at_mut((k + 1) * stride);
        for (v, p) in here[k * stride..k * stride + lanes].iter_mut().zip(&after[..lanes]) {
            *v = POLE * (p - *v);
        }
    }
}

/// An image ready to be read between pixels.
pub(crate) struct Sampler {
    width: usize,
    height: usize,
    /// Pixels, or spline coefficients, with a mirrored border so that no read needs a bounds check of its own.
    data: Vec<f32>,
    kernel: Kernel,
}

const BORDER: usize = 5;

impl Sampler {
    pub(crate) fn new(image: &Image, kind: Interpolation) -> Self {
        let (width, height) = (image.width(), image.height());
        let mut values = image.data().to_vec();
        if kind == Interpolation::Cubic {
            values.par_chunks_mut(width).for_each(|row| prefilter(row, width, 1, 1));
            prefilter(&mut values, height, width, width);
        }
        let mirror = |k: isize, n: usize| -> usize {
            let period = (2 * n as isize - 2).max(1);
            let k = k.rem_euclid(period);
            if k < n as isize {
                k as usize
            } else {
                (period - k) as usize
            }
        };
        let columns: Vec<usize> =
            (0..width + 2 * BORDER).map(|k| mirror(k as isize - BORDER as isize, width)).collect();
        let mut data = Vec::with_capacity((width + 2 * BORDER) * (height + 2 * BORDER));
        for row in 0..height + 2 * BORDER {
            let from = mirror(row as isize - BORDER as isize, height) * width;
            data.extend(columns.iter().map(|c| values[from + c]));
        }
        Self { width, height, data, kernel: Kernel::new(kind) }
    }

    /// The image with pixel `x` read at `x + scale * d(x)`. Reads beyond the image take the nearest edge point.
    pub(crate) fn warp(&self, du: &[f32], dv: &[f32], scale: f32) -> Vec<f32> {
        match self.kernel.taps {
            2 => self.warp_with::<2>(du, dv, scale),
            4 => self.warp_with::<4>(du, dv, scale),
            8 => self.warp_with::<8>(du, dv, scale),
            _ => self.warp_with::<1>(du, dv, scale),
        }
    }

    /// The value at a position, which must have been prepared for `Sinc`; `None` outside the image.
    pub(crate) fn read(&self, x: f64, y: f64) -> Option<f32> {
        let within = |v: f64, n: usize| (0.0..=(n - 1) as f64).contains(&v);
        (within(x, self.width) && within(y, self.height)).then(|| self.point::<8>(x as f32, y as f32))
    }

    #[inline(always)]
    fn point<const N: usize>(&self, x: f32, y: f32) -> f32 {
        let (c, wx) = self.kernel.at::<N>(x);
        let (r, wy) = self.kernel.at::<N>(y);
        let stride = self.width + 2 * BORDER;
        let corner = (r + BORDER as isize) as usize * stride + (c + BORDER as isize) as usize;
        let mut sum = 0.0;
        for (k, w) in wy.iter().enumerate() {
            let line: &[f32; N] = self.data[corner + k * stride..][..N].try_into().expect("N values");
            sum += w * line.iter().zip(wx).map(|(p, q)| p * q).sum::<f32>();
        }
        sum
    }

    fn warp_with<const N: usize>(&self, du: &[f32], dv: &[f32], scale: f32) -> Vec<f32> {
        let mut out = vec![0.0; self.width * self.height];
        let (right, bottom) = ((self.width - 1) as f32, (self.height - 1) as f32);
        out.par_chunks_mut(self.width).enumerate().for_each(|(y, row)| {
            let (du, dv) = (&du[y * self.width..][..self.width], &dv[y * self.width..][..self.width]);
            for (x, value) in row.iter_mut().enumerate() {
                let (x, y) = (x as f32 + scale * du[x], y as f32 + scale * dv[x]);
                *value = self.point::<N>(x.clamp(0.0, right), y.clamp(0.0, bottom));
            }
        });
        out
    }
}

/// A quantity known on a regular grid, as a cubic spline that continues in a straight line beyond the grid.
pub(crate) struct Surface {
    columns: usize,
    rows: usize,
    /// Extra points on each side, along x and y.
    extra: (usize, usize),
    origin: (f64, f64),
    /// Distance between columns and between rows.
    step: (f64, f64),
    coefficients: Vec<f32>,
}

impl Surface {
    /// `values` on `columns` x `rows` points `step` px apart, starting at `origin`; usable up to `beyond` px outside.
    /// The slope outside is taken over a length of `baseline` px, so that scatter is not magnified. Lengths are given
    /// along x and y.
    pub(crate) fn new(
        values: &[f64],
        columns: usize,
        origin: (f64, f64),
        step: (f64, f64),
        beyond: (f64, f64),
        baseline: (f64, f64),
    ) -> Self {
        let rows = values.len() / columns;
        // five points let the effect of the mirrored end die out
        let points = |beyond: f64, step: f64| (beyond / step).ceil() as usize + 5;
        let extra = (points(beyond.0, step.0), points(beyond.1, step.1));
        let (wide, tall) = (columns + 2 * extra.0, rows + 2 * extra.1);
        let extend = |line: &dyn Fn(usize) -> f64, n: usize, k: usize, extra: usize, baseline: f64| -> f64 {
            let base = (baseline.ceil() as usize).clamp(1, n.max(2) - 1).min(n - 1);
            let slope = |a: usize, b: usize| if base == 0 { 0.0 } else { (line(a) - line(b)) / base as f64 };
            if k < extra {
                line(0) + (extra - k) as f64 * slope(0, base)
            } else if k >= extra + n {
                line(n - 1) + (k - extra - n + 1) as f64 * slope(n - 1, n - 1 - base)
            } else {
                line(k - extra)
            }
        };
        let mut across = vec![0.0f64; wide * rows];
        for row in 0..rows {
            for k in 0..wide {
                across[row * wide + k] =
                    extend(&|i| values[row * columns + i], columns, k, extra.0, baseline.0 / step.0);
            }
        }
        let mut coefficients = vec![0.0f32; wide * tall];
        for k in 0..tall {
            for column in 0..wide {
                let line = |i: usize| across[i * wide + column];
                coefficients[k * wide + column] = extend(&line, rows, k, extra.1, baseline.1 / step.1) as f32;
            }
        }
        coefficients.chunks_mut(wide).for_each(|row| prefilter(row, wide, 1, 1));
        prefilter(&mut coefficients, tall, wide, wide);
        Self { columns: wide, rows: tall, extra, origin, step, coefficients }
    }

    /// First of the four points around position `place`, counted in grid points, of `n`, and their weights.
    fn weights(place: f64, n: usize) -> (usize, [f32; 4]) {
        let place = place.clamp(1.0, n as f64 - 2.000_001);
        let first = place.floor() as usize - 1;
        (first, std::array::from_fn(|k| bspline(place - (first + k) as f64) as f32))
    }

    /// Values at every combination of the given positions, row by row.
    pub(crate) fn grid(&self, xs: &[f64], ys: &[f64]) -> Vec<f32> {
        let place = |at: f64, origin: f64, step: f64, extra: usize| (at - origin) / step + extra as f64;
        let across = |x: f64| place(x, self.origin.0, self.step.0, self.extra.0);
        let down = |y: f64| place(y, self.origin.1, self.step.1, self.extra.1);
        let columns: Vec<(usize, [f32; 4])> = xs.iter().map(|&x| Self::weights(across(x), self.columns)).collect();
        let mut out = vec![0.0; xs.len() * ys.len()];
        out.par_chunks_mut(xs.len()).zip(ys).for_each(|(row, &y)| {
            let (first, w) = Self::weights(down(y), self.rows);
            let line: Vec<f32> = (0..self.columns)
                .map(|c| (0..4).map(|k| w[k] * self.coefficients[(first + k) * self.columns + c]).sum())
                .collect();
            for (value, (c, w)) in row.iter_mut().zip(&columns) {
                *value = (0..4).map(|k| w[k] * line[c + k]).sum();
            }
        });
        out
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn wave(x: f64, y: f64) -> f64 {
        0.5 + 0.2 * (0.9 * x).sin() * (0.7 * y + 0.3).cos()
    }

    #[test]
    fn every_kernel_returns_the_pixels_at_whole_positions() {
        let image = Image::from_fn(23, 17, |x, y| ((x * 7 + y * 13) % 11) as f32 / 11.0);
        let zero = vec![0.0; 23 * 17];
        for kind in [Interpolation::None, Interpolation::Linear, Interpolation::Cubic, Interpolation::Sinc] {
            let same = Sampler::new(&image, kind).warp(&zero, &zero, 1.0);
            assert!(same.iter().zip(image.data()).all(|(a, b)| (a - b).abs() < 2e-5), "{kind:?}");
        }
    }

    #[test]
    fn the_larger_kernels_are_accurate_between_pixels() {
        let image = Image::from_fn(48, 40, |x, y| wave(x as f64, y as f64) as f32);
        let (du, dv) = (vec![0.37; 48 * 40], vec![-0.42; 48 * 40]);
        let worst = |kind| {
            let warped = Sampler::new(&image, kind).warp(&du, &dv, 1.0);
            let error =
                |x: usize, y: usize| (f64::from(warped[y * 48 + x]) - wave(x as f64 + 0.37, y as f64 - 0.42)).abs();
            (6..34).flat_map(|y| (6..42).map(move |x| (x, y))).fold(0.0f64, |w, (x, y)| w.max(error(x, y)))
        };
        let (linear, cubic, sinc) =
            (worst(Interpolation::Linear), worst(Interpolation::Cubic), worst(Interpolation::Sinc));
        assert!(cubic < linear / 10.0 && sinc < linear / 10.0, "{linear} {cubic} {sinc}");
    }

    #[test]
    fn a_surface_goes_through_its_points_and_continues_straight() {
        let slope = |x: f64, y: f64| 0.3 * x - 0.1 * y + 2.0;
        let values: Vec<f64> =
            (0..5).flat_map(|r| (0..7).map(move |c| slope(15.5 + 16.0 * c as f64, 15.5 + 16.0 * r as f64))).collect();
        let surface = Surface::new(&values, 7, (15.5, 15.5), (16.0, 16.0), (40.0, 40.0), (32.0, 32.0));
        let (xs, ys) = ([-10.0, 0.0, 15.5, 40.0, 111.5, 140.0], [-5.0, 31.5, 79.5, 100.0]);
        for (k, value) in surface.grid(&xs, &ys).iter().enumerate() {
            assert!((f64::from(*value) - slope(xs[k % 6], ys[k / 6])).abs() < 1e-3, "{k}: {value}");
        }
    }

    #[test]
    fn rows_and_columns_may_lie_at_different_distances() {
        let slope = |x: f64, y: f64| 0.3 * x - 0.1 * y + 2.0;
        let values: Vec<f64> =
            (0..9).flat_map(|r| (0..4).map(move |c| slope(31.5 + 32.0 * c as f64, 7.5 + 8.0 * r as f64))).collect();
        let surface = Surface::new(&values, 4, (31.5, 7.5), (32.0, 8.0), (64.0, 16.0), (64.0, 16.0));
        let (xs, ys) = ([-10.0, 50.0, 150.0], [-5.0, 31.5, 79.5]);
        for (k, value) in surface.grid(&xs, &ys).iter().enumerate() {
            // the mirrored end is felt in proportion to the step, here twice that of the test above
            assert!((f64::from(*value) - slope(xs[k % 3], ys[k / 3])).abs() < 2e-3, "{k}: {value}");
        }
    }

    #[test]
    fn a_grid_of_one_point_is_constant() {
        let surface = Surface::new(&[2.5], 1, (31.5, 31.5), (32.0, 32.0), (32.0, 32.0), (64.0, 64.0));
        assert!(surface.grid(&[0.0, 31.5, 63.0], &[0.0, 63.0]).iter().all(|v| (v - 2.5).abs() < 1e-5));
    }
}
