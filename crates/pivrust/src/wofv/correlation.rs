//! PIVlab's FFT cross-correlation (`+piv/piv_FFTmulti.m`), the paths "Suggest settings" takes, ported from
//! `correlation`.
//!
//! No region of interest and no mask; the three-point Gaussian peak fit; either one pass with PIVlab's "repeated
//! correlation" (double precision), or a pass followed by one refining pass with image deformation (single precision).
//! The precision is that of the type parameter, and every step is in the type NumPy computes it in, so single precision
//! results are rounded where NumPy rounds them. The FFTs are `rustfft`'s, not pocketfft's: they agree to rounding of the
//! precision, so a correlation peak that ties with another to that level can fall on the other (see `peak`).

use crate::numerics::cubic_spline::CubicSpline;
use crate::numerics::fft::{Complex, Fft2};
use crate::numerics::interp::interp;
use crate::numerics::real::{mean, Real};
use crate::numerics::sum::pairwise_sum as pairwise_sum_f64;
use rayon::prelude::*;

use crate::post::vectors::{fill_holes_f32, smooth, validate_vectors};

/// The outlier limit between the passes.
pub const REFINE_STD_LIMIT: f32 = 4.0;

/// Starts the message of an error meaning "this input is not covered here": the bindings raise `NotImplementedError` and the
/// Python code decides.
pub const NOT_PORTED: &str = "not ported: ";

/// `fspecial('disk', radius)` for a whole radius: every pixel weighted by the part of it inside the circle. Row-major,
/// `(2 radius + 1)` pixels a side, summing to one.
pub fn disk(radius: usize) -> Vec<f64> {
    let side = 2 * radius + 1;
    let r = radius as f64;
    let square = r * r;
    let root = |value: f64| value.max(0.0).sqrt();
    let mut weights = vec![0.0; side * side];
    for row in 0..side {
        for column in 0..side {
            let (x, y) = ((column as f64 - r).abs(), (row as f64 - r).abs());
            let (far, near) = (x.max(y), x.min(y));
            let inner = (far + 0.5) * (far + 0.5) + (near - 0.5) * (near - 0.5);
            let start = if square < inner { near - 0.5 } else { root(square - (far + 0.5) * (far + 0.5)) };
            let outer = (far - 0.5) * (far - 0.5) + (near + 0.5) * (near + 0.5);
            let end = if square > outer { near + 0.5 } else { root(square - (far - 0.5) * (far - 0.5)) };
            let angle = |value: f64| (value / r).clamp(-1.0, 1.0).asin();
            let (a0, a1) = (angle(start), angle(end));
            let area = square * (0.5 * (a1 - a0) + 0.25 * ((2.0 * a1).sin() - (2.0 * a0).sin()))
                - (far - 0.5) * (end - start)
                + (start - near + 0.5);
            let far_corner = (far + 0.5) * (far + 0.5) + (near + 0.5) * (near + 0.5);
            let near_corner = (far - 0.5) * (far - 0.5) + (near - 0.5) * (near - 0.5);
            let crossed =
                (square < far_corner && square > near_corner) || (near == 0.0 && far - 0.5 < r && far + 0.5 >= r);
            let inside = far_corner <= square;
            weights[row * side + column] = area * (crossed as u8 as f64) + (inside as u8 as f64);
        }
    }
    weights[radius * side + radius] = (std::f64::consts::PI * square).min(std::f64::consts::PI / 2.0).min(1.0);
    let total = pairwise_sum_f64(&weights);
    weights.iter().map(|w| w / total).collect()
}

/// A padded (or deformed) image, row-major.
struct Image<T> {
    data: Vec<T>,
    rows: usize,
    cols: usize,
}

impl<T: Real> Image<T> {
    /// `np.pad(image, pad, constant_values=value)`.
    fn padded(image: &[T], rows: usize, cols: usize, pad: usize, value: T) -> Self {
        let (r, c) = (rows + 2 * pad, cols + 2 * pad);
        let mut data = vec![value; r * c];
        for i in 0..rows {
            data[(i + pad) * c + pad..(i + pad) * c + pad + cols].copy_from_slice(&image[i * cols..(i + 1) * cols]);
        }
        Self { data, rows: r, cols: c }
    }

    /// The `size x size` window with its corner at `(top, left)`, as complex numbers ready for the FFT.
    fn window(&self, top: usize, left: usize, size: usize) -> Vec<Complex<T>> {
        let mut out = Vec::with_capacity(size * size);
        for i in 0..size {
            let start = (top + i) * self.cols + left;
            out.extend(self.data[start..start + size].iter().map(|&v| Complex::new(v, T::ZERO)));
        }
        out
    }

    /// Whether every pixel of the window has one value.
    fn window_is_flat(&self, top: usize, left: usize, size: usize) -> bool {
        let value = self.data[top * self.cols + left];
        (0..size).all(|i| {
            let start = (top + i) * self.cols + left;
            self.data[start..start + size].iter().all(|&v| v == value)
        })
    }

    fn window_has_nan(&self, top: usize, left: usize, size: usize) -> bool {
        (0..size).any(|i| {
            let start = (top + i) * self.cols + left;
            self.data[start..start + size].iter().any(|v| v.is_nan())
        })
    }

    /// Whether every window of the corners `tops x lefts` lies inside the image.
    fn holds(&self, tops: &[i64], lefts: &[i64], size: usize, shift: (i64, i64)) -> bool {
        let (first_top, last_top) = (tops[0] + shift.0, tops[tops.len() - 1] + shift.0);
        let (first_left, last_left) = (lefts[0] + shift.1, lefts[lefts.len() - 1] + shift.1);
        first_top >= 0
            && first_left >= 0
            && last_top + size as i64 <= self.rows as i64
            && last_left + size as i64 <= self.cols as i64
    }
}

/// The circular correlation of two windows, zero shift in the middle: `fftshift(ifft2(conj(fft2(a)) * fft2(b)).real)`.
///
/// A window correlated with a bit-identical one (a static or saturated part of the frames) is point-symmetric about zero
/// shift, and pocketfft keeps it so on the samples beside the peak for the power-of-two sizes (up to 64) mostly used:
/// the displacement is exactly 0, a still square raises "no motion". `rustfft`'s inverse only keeps that symmetry up to
/// rounding, so it is restored here. For other sizes SciPy's own result for such a pair is rounding noise of about 1e-7 px.
fn correlate<T: Real>(plan: &Fft2<T>, mut first: Vec<Complex<T>>, mut second: Vec<Complex<T>>, size: usize) -> Vec<T> {
    let flat = |window: &[Complex<T>]| window.iter().all(|c| c.re == window[0].re);
    if flat(&first) || flat(&second) {
        // a constant window correlates to a constant, which pocketfft returns exactly (so there is no peak)
        let total = |window: &[Complex<T>]| window[0].re.as_f64() * window.len() as f64;
        return vec![T::of_f64(total(&first) * total(&second) / (size * size) as f64); size * size];
    }
    let identical = first.iter().zip(&second).all(|(a, b)| a.re == b.re);
    plan.forward_real(&mut first);
    plan.forward_real(&mut second);
    for (a, b) in first.iter_mut().zip(&second) {
        // conj(a) * b
        *a = Complex::new(a.re * b.re + a.im * b.im, a.re * b.im - a.im * b.re);
    }
    plan.inverse(&mut first);
    let scale = T::of_f64(1.0 / (size * size) as f64);
    let shift = size / 2;
    let mut out = vec![T::ZERO; size * size];
    for i in 0..size {
        for j in 0..size {
            out[((i + shift) % size) * size + (j + shift) % size] = first[i * size + j].re * scale;
        }
    }
    if identical {
        let mirror = |i: usize| (2 * shift + size - i) % size;
        let half = T::of_f64(0.5);
        for i in 0..size {
            for j in 0..size {
                let (here, there) = (i * size + j, mirror(i) * size + mirror(j));
                if there > here {
                    let value = (out[here] + out[there]) * half;
                    out[here] = value;
                    out[there] = value;
                }
            }
        }
    }
    out
}

/// The displacement `(u, v)` of one window's correlation: the first maximum in column order, refined by a Gaussian through
/// it and its two neighbours in each direction. NaN where the maximum lies on the border or there is none.
///
/// Where two samples of the correlation tie after scaling (`== 255`), the first in column order wins, as in NumPy, so a
/// tie that is only there in one FFT implementation's rounding can give a different peak. Nothing is done about that.
fn peak<T: Real>(correlation: &[T], size: usize) -> (f32, f32) {
    let mut low = correlation[0];
    let mut high = correlation[0];
    for &value in correlation {
        if value.is_nan() {
            return (f32::NAN, f32::NAN);
        }
        if value < low {
            low = value;
        }
        if value > high {
            high = value;
        }
    }
    let top = T::of_f64(255.0);
    let scaled = |row: usize, column: usize| (correlation[row * size + column] - low) / (high - low) * top;
    let mut found = None;
    'search: for column in 0..size {
        for row in 0..size {
            if scaled(row, column) == top {
                found = Some((column, row));
                break 'search;
            }
        }
    }
    let Some((x, y)) = found else { return (f32::NAN, f32::NAN) };
    if x < 1 || x + 2 > size || y < 1 || y + 2 > size {
        return (f32::NAN, f32::NAN);
    }
    let (two, four) = (T::of_f64(2.0), T::of_f64(4.0));
    let refined = |position: usize, before: (usize, usize), after: (usize, usize)| -> f64 {
        let f0 = scaled(y, x).ln();
        let f1 = scaled(before.0, before.1).ln();
        let f2 = scaled(after.0, after.1).ln();
        let ratio = (f1 - f2) / (two * f1 - four * f0 + two * f2);
        position as f64 + ratio.as_f64()
    };
    let half = (size / 2) as f64;
    let mut v = refined(y, (y - 1, x), (y + 1, x)) - half;
    let mut u = refined(x, (y, x - 1), (y, x + 1)) - half;
    for component in [&mut u, &mut v] {
        if *component > size as f64 / 2.0 {
            *component = f64::NAN;
        }
    }
    (u as f32, v as f32)
}

/// The first window's corner in the padded image (zero-based) and the number of windows, as PIVlab counts them with its
/// unsigned integers.
fn placement(length: i64, window: i64, step: i64, pad: i64) -> Result<(i64, i64), String> {
    if step < 1 || window < 1 {
        return Err(format!("{NOT_PORTED}a correlation window of {window} px with a step of {step} px"));
    }
    let first = 1 + pad;
    let last = (step * (length / step) - (window - 1)).max(0) + pad;
    if last < first {
        return Err(format!("A correlation window of {window} px does not fit into {length} px"));
    }
    let count = (last - first) / step + 1;
    let centring = ((length + 2 * pad - last - first - 2 * ((window + 1) / 2)).max(0) + 1) / 2;
    Ok((first + centring - 1, count))
}

/// The first pass cleaned up, smoothed and interpolated (cubic splines) onto the finer grid, single precision.
#[allow(clippy::too_many_arguments)]
fn predictor(
    u: &[f32],
    v: &[f32],
    rows: usize,
    cols: usize,
    x: &[f32],
    y: &[f32],
    new_x: &[f32],
    new_y: &[f32],
) -> Result<(Vec<f32>, Vec<f32>), String> {
    let (out_rows, out_cols) = (new_y.len(), new_x.len());
    if rows.min(cols) < 2 {
        // PIVlab cannot interpolate from a single row or column and starts from no motion
        return Ok((vec![0.0; out_rows * out_cols], vec![0.0; out_rows * out_cols]));
    }
    let (valid_u, valid_v) = validate_vectors(u, v, rows, cols, REFINE_STD_LIMIT)?;
    let xs: Vec<f64> = x.iter().map(|&a| a as f64).collect();
    let ys: Vec<f64> = y.iter().map(|&a| a as f64).collect();
    let mut results = Vec::new();
    for component in [valid_u, valid_v] {
        let filled = fill_holes_f32(&component, rows, cols, 4)?;
        let wide: Vec<f64> = filled.iter().map(|&a| a as f64).collect();
        let smoothed: Vec<f64> = smooth(&wide, rows, cols)?.iter().map(|&a| a as f32 as f64).collect();
        // along the columns (axis 1): one spline per row, evaluated at the new x
        let mut along = vec![0.0; rows * out_cols];
        for r in 0..rows {
            let spline = CubicSpline::new(&xs, &smoothed[r * cols..(r + 1) * cols])?;
            for (k, &position) in new_x.iter().enumerate() {
                along[r * out_cols + k] = spline.eval(position as f64);
            }
        }
        // then down the rows (axis 0): one spline per column, at the new y
        let mut out = vec![0.0f32; out_rows * out_cols];
        for k in 0..out_cols {
            let column: Vec<f64> = (0..rows).map(|r| along[r * out_cols + k]).collect();
            let spline = CubicSpline::new(&ys, &column)?;
            for (m, &position) in new_y.iter().enumerate() {
                out[m * out_cols + k] = spline.eval(position as f64) as f32;
            }
        }
        results.push(out);
    }
    let second = results.pop().expect("two components");
    let first = results.pop().expect("two components");
    Ok((first, second))
}

/// `[2 a0 - a1, a..., 2 a_last - a_before_last]` in single precision.
fn extended(axis: &[f32]) -> Vec<f64> {
    let n = axis.len();
    let mut out = Vec::with_capacity(n + 2);
    out.push((2.0 * axis[0] - axis[1]) as f64);
    out.extend(axis.iter().map(|&a| a as f64));
    out.push((2.0 * axis[n - 1] - axis[n - 2]) as f64);
    out
}

/// `np.arange(start, stop)` with unit step.
fn arange(start: f64, stop: f64) -> Vec<f64> {
    let count = (stop - start).ceil().max(0.0) as usize;
    (0..count).map(|k| start + k as f64).collect()
}

/// `everywhere` of `_deformed`: a component interpolated linearly (end values held outside) from the vector grid, with one
/// vector spacing more on each side, onto every pixel `to_y x to_x`.
fn spread(
    component: &[f32],
    rows: usize,
    cols: usize,
    columns: &[f64],
    line_rows: &[f64],
    to_x: &[f64],
    to_y: &[f64],
) -> Vec<f64> {
    // `np.pad(component, 1, mode="edge")`
    let (pr, pc) = (rows + 2, cols + 2);
    let mut padded = vec![0.0f64; pr * pc];
    for i in 0..pr {
        for j in 0..pc {
            padded[i * pc + j] =
                component[i.saturating_sub(1).min(rows - 1) * cols + j.saturating_sub(1).min(cols - 1)] as f64;
        }
    }
    let mut along = vec![0.0f64; pr * to_x.len()];
    for i in 0..pr {
        for (k, &position) in to_x.iter().enumerate() {
            along[i * to_x.len() + k] = interp(position, columns, &padded[i * pc..(i + 1) * pc]);
        }
    }
    let mut out = vec![0.0f64; to_y.len() * to_x.len()];
    for k in 0..to_x.len() {
        let column: Vec<f64> = (0..pr).map(|i| along[i * to_x.len() + k]).collect();
        for (m, &position) in to_y.iter().enumerate() {
            out[m * to_x.len() + k] = interp(position, line_rows, &column);
        }
    }
    out
}

/// The second image moved back by the predictor, sampled bilinearly from one vector spacing before the first window centre
/// to one after the last; NaN outside the image.
fn deformed<T: Real>(image: &Image<T>, u: &[f32], v: &[f32], x: &[f32], y: &[f32], pad: i64) -> Image<T> {
    let (rows, cols) = (y.len(), x.len());
    let (columns, line_rows) = (extended(x), extended(y));
    let to_x = arange(columns[0], columns[columns.len() - 1]);
    let to_y = arange(line_rows[0], line_rows[line_rows.len() - 1]);
    let across = spread(u, rows, cols, &columns, &line_rows, &to_x, &to_y);
    let down = spread(v, rows, cols, &columns, &line_rows, &to_x, &to_y);
    let (height, width) = (image.rows as i64, image.cols as i64);
    let mut data = vec![T::NAN; to_y.len() * to_x.len()];
    for (m, &row) in to_y.iter().enumerate() {
        for (k, &column) in to_x.iter().enumerate() {
            let at_x = across[m * to_x.len() + k] + column + pad as f64 - 1.0;
            let at_y = down[m * to_x.len() + k] + row + pad as f64 - 1.0;
            let inside = at_x >= 0.0 && at_x <= (width - 1) as f64 && at_y >= 0.0 && at_y <= (height - 1) as f64;
            if !inside {
                continue;
            }
            let left = (at_x.floor() as i64).clamp(0, width - 2) as usize;
            let top = (at_y.floor() as i64).clamp(0, height - 2) as usize;
            let (right, below) = (at_x - left as f64, at_y - top as f64);
            let pixel = |r: usize, c: usize| image.data[r * image.cols + c].as_f64();
            let value = (1.0 - below) * ((1.0 - right) * pixel(top, left) + right * pixel(top, left + 1))
                + below * ((1.0 - right) * pixel(top + 1, left) + right * pixel(top + 1, left + 1));
            data[m * to_x.len() + k] = T::of_f64(value);
        }
    }
    Image { data, rows: to_y.len(), cols: to_x.len() }
}

/// The displacement field of `cross_correlate`: the window centres (one-based pixels) along x and along y, and `u`, `v`
/// in px, `rows x cols` single precision, NaN where no peak was found.
pub struct Vectors {
    pub x: Vec<f32>,
    pub y: Vec<f32>,
    pub u: Vec<f32>,
    pub v: Vec<f32>,
    pub rows: usize,
    pub cols: usize,
}

/// Displacement of square windows between two images already scaled to `0..1` (`rows x cols`, row-major): the type `T` is
/// the precision of the whole computation (single, except for the repeated correlation, which works in double).
///
/// `refine` adds PIVlab's second pass: windows of that size at half overlap, on the second image deformed by the cleaned-up
/// first pass. `repeat` (single pass only) multiplies the correlation with those of four copies of the windows shifted by
/// a quarter step.
#[allow(clippy::too_many_arguments)]
pub fn cross_correlate<T: Real>(
    first: &[T],
    second: &[T],
    rows: usize,
    cols: usize,
    window: i64,
    step: i64,
    refine: Option<f64>,
    repeat: bool,
) -> Result<Vectors, String> {
    if repeat && refine.is_some() {
        return Err("The repeated correlation is only ported for a single pass".into());
    }
    assert_eq!(first.len(), rows * cols);
    assert_eq!(second.len(), rows * cols);
    if window < 1 {
        return Err(format!("{NOT_PORTED}a correlation window of {window} px"));
    }
    let pad = (window + 1) / 2;
    let mut background = first[0];
    for &value in first {
        if value.is_nan() || value < background {
            background = value;
            if value.is_nan() {
                break;
            }
        }
    }
    let padded_first = Image::padded(first, rows, cols, pad as usize, background);
    let padded_second = Image::padded(second, rows, cols, pad as usize, background);
    let mut passes = vec![(window, step)];
    if let Some(refine) = refine {
        let size = (refine / 2.0 + 0.5) as i64 * 2;
        passes.push((size, size / 2));
    }

    let (mut x, mut y): (Vec<f32>, Vec<f32>) = (Vec::new(), Vec::new());
    let (mut u, mut v): (Vec<f32>, Vec<f32>) = (Vec::new(), Vec::new());
    let (mut count_down, mut count_across) = (0usize, 0usize);
    for (number, &(size, spacing)) in passes.iter().enumerate() {
        let (top, down) = placement(rows as i64, size, spacing, pad)?;
        let (left, across) = placement(cols as i64, size, spacing, pad)?;
        let tops: Vec<i64> = (0..down).map(|i| top + spacing * i).collect();
        let lefts: Vec<i64> = (0..across).map(|j| left + spacing * j).collect();
        let new_x: Vec<f32> = lefts.iter().map(|&l| (l + 1 - pad + size / 2) as f32).collect();
        let new_y: Vec<f32> = tops.iter().map(|&t| (t + 1 - pad + size / 2) as f32).collect();
        let size_u = size as usize;
        let (moved, moved_tops, moved_lefts): (Option<Image<T>>, Vec<i64>, Vec<i64>);
        if number == 0 {
            u = vec![0.0; (down * across) as usize];
            v = vec![0.0; (down * across) as usize];
            moved = None;
            moved_tops = tops.clone();
            moved_lefts = lefts.clone();
        } else {
            let (predicted_u, predicted_v) = predictor(&u, &v, count_down, count_across, &x, &y, &new_x, &new_y)?;
            u = predicted_u;
            v = predicted_v;
            moved = Some(deformed(&padded_second, &u, &v, &new_x, &new_y, pad));
            moved_tops = tops.iter().map(|&t| t - tops[0]).collect();
            moved_lefts = lefts.iter().map(|&l| l - lefts[0]).collect();
        }
        count_down = down as usize;
        count_across = across as usize;
        x = new_x;
        y = new_y;

        let second_image = moved.as_ref().unwrap_or(&padded_second);
        let shift = (spacing as f64 / 4.0 + 0.5) as i64;
        let shifts = [(shift, -shift), (shift, shift), (-shift, -shift), (-shift, shift)];
        let fits = padded_first.holds(&tops, &lefts, size_u, (0, 0))
            && second_image.holds(&moved_tops, &moved_lefts, size_u, (0, 0))
            && (!repeat
                || shifts.iter().all(|&s| {
                    padded_first.holds(&tops, &lefts, size_u, s) && padded_second.holds(&tops, &lefts, size_u, s)
                }));
        if !fits {
            // NumPy would wrap a negative index around or raise IndexError
            return Err(format!("{NOT_PORTED}a correlation window lies outside the image"));
        }

        let plan = Fft2::<T>::new(size_u, size_u);
        let weight: Option<Vec<T>> = if number > 0 && size / 3 >= 3 {
            // later passes: trust peaks near the predictor
            let radius = (size / 3) as usize;
            let kernel = disk(radius);
            let mut weight = vec![T::ZERO; size_u * size_u];
            let offset = size_u / 2 - radius;
            let side = 2 * radius + 1;
            for i in 0..side {
                for j in 0..side {
                    weight[(offset + i) * size_u + offset + j] = T::of_f64(kernel[i * side + j]);
                }
            }
            let mut largest = weight[0];
            for &w in &weight {
                if w > largest {
                    largest = w;
                }
            }
            for w in weight.iter_mut() {
                *w = *w / largest;
            }
            Some(weight)
        } else {
            None
        };

        // The weighting of a later pass turns a constant correlation into its own rounding noise, so whether such a window
        // gets a vector (and which) hangs on the last bit of pocketfft's DC term.
        if weight.is_some() {
            for (i, &moved_top) in moved_tops.iter().enumerate() {
                for (j, &moved_left) in moved_lefts.iter().enumerate() {
                    let (second_top, second_left) = (moved_top as usize, moved_left as usize);
                    if !second_image.window_has_nan(second_top, second_left, size_u)
                        && (padded_first.window_is_flat(tops[i] as usize, lefts[j] as usize, size_u)
                            || second_image.window_is_flat(second_top, second_left, size_u))
                    {
                        return Err(format!("{NOT_PORTED}a constant window in a weighted pass"));
                    }
                }
            }
        }

        let moves: Vec<(f32, f32)> = (0..(down * across) as usize)
            .into_par_iter()
            .map(|k| {
                let (i, j) = (k / count_across, k % count_across);
                let (second_top, second_left) = (moved_tops[i] as usize, moved_lefts[j] as usize);
                if second_image.window_has_nan(second_top, second_left, size_u) {
                    return (f32::NAN, f32::NAN); // a NaN anywhere in a window makes its whole correlation NaN
                }
                let mut correlation = correlate(
                    &plan,
                    padded_first.window(tops[i] as usize, lefts[j] as usize, size_u),
                    second_image.window(second_top, second_left, size_u),
                    size_u,
                );
                if repeat {
                    for &(shift_down, shift_right) in &shifts {
                        let (t, l) = ((tops[i] + shift_down) as usize, (lefts[j] + shift_right) as usize);
                        let extra = correlate(
                            &plan,
                            padded_first.window(t, l, size_u),
                            padded_second.window(t, l, size_u),
                            size_u,
                        );
                        for (c, e) in correlation.iter_mut().zip(&extra) {
                            *c = *c * *e;
                        }
                    }
                }
                if let Some(weight) = &weight {
                    let average = mean(&correlation);
                    for (c, &w) in correlation.iter_mut().zip(weight) {
                        *c = *c * w + average * (T::ONE - w);
                    }
                }
                peak(&correlation, size_u)
            })
            .collect();
        for (k, &(moved_u, moved_v)) in moves.iter().enumerate() {
            u[k] += moved_u;
            v[k] += moved_v;
        }
    }
    Ok(Vectors { x, y, u, v, rows: count_down, cols: count_across })
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn the_disk_kernel_sums_to_one_and_is_symmetric() {
        for radius in [3usize, 5, 8] {
            let kernel = disk(radius);
            let side = 2 * radius + 1;
            assert!((kernel.iter().sum::<f64>() - 1.0).abs() < 1e-14);
            for i in 0..side {
                for j in 0..side {
                    assert!((kernel[i * side + j] - kernel[j * side + i]).abs() < 1e-15);
                    assert!((kernel[i * side + j] - kernel[(side - 1 - i) * side + j]).abs() < 1e-15);
                }
            }
            assert!(kernel[radius * side + radius] >= kernel[0]);
        }
    }

    #[test]
    fn windows_are_placed_as_pivlab_places_them() {
        // 128 px, window 32, step 8, pad 16: first window at 16 (zero-based), 13 of them
        assert_eq!(placement(128, 32, 8, 16).unwrap(), (16, 13));
        assert!(placement(10, 32, 8, 16).is_err());
        assert!(placement(128, 32, 0, 16).is_err());
    }

    /// A speckle pattern, and the same pattern moved by a whole number of pixels.
    fn speckle(side: usize, dx: i32, dy: i32) -> Vec<f64> {
        let hash = |x: i32, y: i32| {
            let mut h = (x.wrapping_mul(73856093) ^ y.wrapping_mul(19349663)) as u32;
            h ^= h >> 13;
            h = h.wrapping_mul(0x5bd1e995);
            h ^= h >> 15;
            (h % 1000) as f64 / 1000.0
        };
        let mut out = vec![0.0; side * side];
        for i in 0..side {
            for j in 0..side {
                // a blob of 3 x 3 hashed values smooths the noise into particles
                let mut total = 0.0;
                for a in -1..=1 {
                    for b in -1..=1 {
                        total += hash(j as i32 - dx + a, i as i32 - dy + b);
                    }
                }
                out[i * side + j] = total / 9.0;
            }
        }
        out
    }

    #[test]
    fn a_shifted_pattern_gives_that_shift_in_both_precisions() {
        let side = 64;
        let (first, second) = (speckle(side, 0, 0), speckle(side, 3, -2));
        let found = cross_correlate(&first, &second, side, side, 16, 6, None, true).unwrap();
        let middle = found.rows / 2 * found.cols + found.cols / 2;
        assert!(
            (found.u[middle] - 3.0).abs() < 0.2 && (found.v[middle] + 2.0).abs() < 0.2,
            "{} {}",
            found.u[middle],
            found.v[middle]
        );
        let (first32, second32): (Vec<f32>, Vec<f32>) =
            (first.iter().map(|&v| v as f32).collect(), second.iter().map(|&v| v as f32).collect());
        let found = cross_correlate(&first32, &second32, side, side, 32, 16, Some(16.0), false).unwrap();
        let middle = found.rows / 2 * found.cols + found.cols / 2;
        assert!(
            (found.u[middle] - 3.0).abs() < 0.3 && (found.v[middle] + 2.0).abs() < 0.3,
            "{} {}",
            found.u[middle],
            found.v[middle]
        );
        assert_eq!(found.x.len(), found.cols);
        assert_eq!(found.y.len(), found.rows);
    }

    #[test]
    fn a_blank_pair_has_no_peak() {
        let blank = vec![0.4f32; 64 * 64];
        let found = cross_correlate(&blank, &blank, 64, 64, 16, 8, None, false).unwrap();
        assert!(found.u.iter().all(|v| v.is_nan()) && found.v.iter().all(|v| v.is_nan()));
    }
}
