//! PIVlab's "Suggest settings" for wOFV: the smoothness and patch size for a square of a frame pair, ported from
//! `+piv/SuggestPIVsettings.m` (after its rectangle has been drawn).
//!
//! A cross-correlation sizes the interrogation window, a second one with that window gives a velocity field, and
//! `+wOFV/PredictSmoothnessCoefficient.m` weighs how rough that field is against how badly it maps one image onto the
//! other. Images are row-major 8-bit arrays; fields row-major.

use crate::numerics::cubic_spline::find_interval;
use crate::numerics::label::label;
use crate::numerics::linalg::{gemm, MatRef};
use crate::numerics::sum::{dot, trapezoid2};

use crate::post::vectors::{fill_holes_f32, median3, validate_vectors};
use crate::wofv::correlation::{cross_correlate, NOT_PORTED};
use crate::wofv::image::{self, Evaluator, SplineImage};
use crate::wofv::matrices;

const FINAL_STD_LIMIT: f32 = 6.0;
const PARTICLE_LEVEL: u8 = 80; // grey above this counts as a particle
const EXPERIENCE_WINDOW: f64 = 32.0; // PIVlab's "relatively universal" window size
const ROBUST_SCALE: f64 = 2.0; // sigma of the data term's penalty
/// How close, in decades, a term may come to a power of ten before the suggestion is left to Python: the slider counts
/// whole decades, and the two engines' FFTs round differently enough in single precision to move the regularisation term
/// by up to about 1 % (99 of 100 moving fields).
const DECADE_GUARD: f64 = 0.01;

/// The window sizes of `window_size`.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct WindowSizes {
    /// Four times the largest displacement.
    pub from_motion: f64,
    /// The window that holds eight particles.
    pub from_particles: f64,
    /// The median of the two and 32: the recommendation.
    pub window: f64,
}

/// MATLAB's `round` (halves away from zero), written the way `suggest.py` writes it.
pub fn half_up(value: f64) -> f64 {
    let sign = if value > 0.0 {
        1.0
    } else if value < 0.0 {
        -1.0
    } else if value == 0.0 {
        0.0
    } else {
        f64::NAN
    };
    sign * (value.abs() + 0.5).floor()
}

/// `half_up` in single precision, for a single precision magnitude (`np.floor(np.abs(value) + 0.5)` on a `np.float32`).
fn half_up_f32(value: f32) -> f32 {
    let sign = if value > 0.0 {
        1.0
    } else if value < 0.0 {
        -1.0
    } else if value == 0.0 {
        0.0
    } else {
        f32::NAN
    };
    sign * (value.abs() + 0.5).floor()
}

/// PIVlab's default preprocessing of one 8-bit image: contrast stretch to its own limits, then CLAHE.
pub fn preprocess(image: &[u8], rows: usize, cols: usize) -> Vec<u8> {
    assert_eq!(image.len(), rows * cols);
    let limits = image::stretch_limits(image.iter().map(|&p| p as u32), image.len(), 256, 0.01, 0.99);
    let adjusted: Vec<u8> = image.iter().map(|&p| image::adjust(p as u32, 255, limits[0], limits[1]) as u8).collect();
    image::clahe(&adjusted, rows, cols, 64, 0.01)
}

fn scaled_f64(image: &[u8]) -> Vec<f64> {
    image.iter().map(|&p| p as f64 / 255.0).collect()
}

fn scaled_f32(image: &[u8]) -> Vec<f32> {
    image.iter().map(|&p| p as f32 / 255.0).collect()
}

/// `np.hypot` of two single precision fields.
fn hypot32(a: &[f32], b: &[f32]) -> Vec<f32> {
    a.iter().zip(b).map(|(&x, &y)| (x as f64).hypot(y as f64) as f32).collect()
}

/// The interrogation window PIVlab recommends for a preprocessed pair of `rows x cols` images.
pub fn window_size(first: &[u8], second: &[u8], rows: usize, cols: usize) -> Result<WindowSizes, String> {
    let window = (half_up(rows.min(cols) as f64 / 4.0) as i64).min(128);
    let step = (half_up(window as f64 / 4.0) as i64).max(6);
    let found = cross_correlate(&scaled_f64(first), &scaled_f64(second), rows, cols, window, step, None, true)?;
    let u = fill_holes_f32(&median3(&found.u, found.rows, found.cols), found.rows, found.cols, 4)?;
    let v = fill_holes_f32(&median3(&found.v, found.rows, found.cols), found.rows, found.cols, 4)?;
    let mut largest = f32::NEG_INFINITY;
    for value in hypot32(&u, &v) {
        if value.is_nan() {
            largest = f32::NAN;
            break;
        }
        if value > largest {
            largest = value;
        }
    }
    let from_motion = ((4.0 * largest / 2.0).ceil() * 2.0) as f64;
    let particles = [first, second]
        .iter()
        .map(|image| {
            let mask: Vec<bool> = image.iter().map(|&p| p > PARTICLE_LEVEL).collect();
            label(&mask, rows, cols, true).1 as f64
        })
        .sum::<f64>()
        / 2.0;
    let from_particles = half_up((8.0 / (particles / (rows * cols) as f64)).sqrt() / 2.0) * 2.0;
    let mut three = [from_motion, from_particles, EXPERIENCE_WINDOW];
    three.sort_by(|a, b| a.partial_cmp(b).unwrap_or(std::cmp::Ordering::Equal));
    Ok(WindowSizes { from_motion, from_particles, window: three[1] })
}

/// `RegularGridInterpolator((x0, y0), field, bounds_error=False, fill_value=None)` evaluated at the pixel centres
/// `(i + 1, j + 1)` of a `side x side` image: bilinear, linear extrapolation beyond the grid.
fn spread_field(x0: &[f64], y0: &[f64], field: &[f64], side: usize) -> Vec<f64> {
    let cols = y0.len();
    let along: Vec<(usize, f64)> = (0..side)
        .map(|i| {
            let p = (i + 1) as f64;
            let k = find_interval(x0, p);
            (k, (p - x0[k]) / (x0[k + 1] - x0[k]))
        })
        .collect();
    let across: Vec<(usize, f64)> = (0..side)
        .map(|j| {
            let p = (j + 1) as f64;
            let k = find_interval(y0, p);
            (k, (p - y0[k]) / (y0[k + 1] - y0[k]))
        })
        .collect();
    let mut out = vec![0.0; side * side];
    for (i, &(i0, d0)) in along.iter().enumerate() {
        for (j, &(i1, d1)) in across.iter().enumerate() {
            let value = |r: usize, c: usize| field[r * cols + c];
            out[i * side + j] = value(i0, i1) * (1.0 - d0) * (1.0 - d1)
                + value(i0, i1 + 1) * (1.0 - d0) * d1
                + value(i0 + 1, i1) * d0 * (1.0 - d1)
                + value(i0 + 1, i1 + 1) * d0 * d1;
        }
    }
    out
}

/// `Reg.m`'s 'visc' terms: `(coefficient, left N, channel of theta, right N)` for the first and the second component.
const FIRST: [(f64, usize, usize, usize); 5] =
    [(16.0, 4, 0, 0), (25.0, 2, 0, 2), (9.0, 0, 0, 4), (8.0, 1, 1, 3), (6.0, 3, 1, 1)];
const SECOND: [(f64, usize, usize, usize); 5] =
    [(16.0, 0, 1, 4), (25.0, 2, 1, 2), (9.0, 4, 1, 0), (8.0, 3, 0, 1), (6.0, 1, 0, 3)];

/// `(regularisation, data)`: the wOFV regularisation of the velocity field `(u, v)` (`rows x cols`, on the grid whose axes
/// are `x0` (along the columns) and `y0` (along the rows)) and the robust difference between the two images warped towards
/// each other along it. The images are `side x side`, a power of two on a side, and the grid is square.
#[allow(clippy::too_many_arguments)]
pub fn prediction_terms(
    x0: &[f64],
    y0: &[f64],
    u: &[f64],
    v: &[f64],
    rows: usize,
    cols: usize,
    first: &[f64],
    second: &[f64],
    side: usize,
) -> Result<(f64, f64), String> {
    if first.len() != side * side || second.len() != side * side {
        return Err("The images must be square and of one size".into());
    }
    if u.len() != rows * cols || v.len() != rows * cols {
        return Err("u and v must be rows x cols".into());
    }
    // PIVlab gives the grid as (x, y) and looks it up as (row, column); on its square grid the two cancel
    if x0.len() != rows || y0.len() != cols {
        return Err(format!("There are {} points and {rows} values in dimension 0", x0.len()));
    }
    if rows < 2 || cols < 2 {
        return Err("The velocity grid needs at least two points along each axis".into());
    }
    let first: Vec<f64> = first.iter().map(|&p| p / 255.0).collect();
    let second: Vec<f64> = second.iter().map(|&p| p / 255.0).collect();
    let matrices = matrices::get(side)?;
    let half = side / 2;

    // flow[..., 0] moves rows (the v field), flow[..., 1] moves columns (the u field)
    let flow = [spread_field(x0, y0, v, side), spread_field(x0, y0, u, side)];

    // the regularisation of the wavelet-domain velocity
    let transform = MatRef::new(&matrices.fw, side, side).block(0, 0, half, side);
    let mut theta = [vec![0.0; half * half], vec![0.0; half * half]];
    let mut temporary = vec![0.0; half * side];
    for k in 0..2 {
        gemm(1.0, transform, MatRef::new(&flow[k], side, side), 0.0, &mut temporary, side);
        gemm(1.0, MatRef::new(&temporary, half, side), transform.t(), 0.0, &mut theta[k], half);
    }
    let mut gradient = [vec![0.0; half * half], vec![0.0; half * half]];
    let mut scaled = vec![0.0; half * half];
    let mut product = vec![0.0; half * half];
    for (which, terms) in [(0usize, &FIRST), (1usize, &SECOND)] {
        for (q, &(coefficient, left, channel, right)) in terms.iter().enumerate() {
            let left_block = MatRef::new(&matrices.ni[left], side, side).block(0, 0, half, half);
            for i in 0..half {
                for j in 0..half {
                    scaled[i * half + j] = coefficient * left_block.at(i, j);
                }
            }
            gemm(
                1.0,
                MatRef::new(&scaled, half, half),
                MatRef::new(&theta[channel], half, half),
                0.0,
                &mut product,
                half,
            );
            let right_block = MatRef::new(&matrices.ni[right], side, side).block(0, 0, half, half).t();
            gemm(
                1.0,
                MatRef::new(&product, half, half),
                right_block,
                if q == 0 { 0.0 } else { 1.0 },
                &mut gradient[which],
                half,
            );
        }
        gradient[which].iter_mut().for_each(|g| *g /= 9.0);
    }
    // both flattened column-major, theta and its regularisation gradient, channel after channel
    let flat = |planes: &[Vec<f64>; 2]| -> Vec<f64> {
        let mut out = Vec::with_capacity(2 * half * half);
        for plane in planes {
            for j in 0..half {
                for i in 0..half {
                    out.push(plane[i * half + j]);
                }
            }
        }
        out
    };
    let half_theta: Vec<f64> = flat(&theta).iter().map(|t| 0.5 * t).collect();
    let regularisation = dot(&half_theta, &flat(&gradient));

    // the data term: both images warped halfway towards each other, along the flow and against it
    let half_flow =
        [flow[0].iter().map(|f| f / 2.0).collect::<Vec<f64>>(), flow[1].iter().map(|f| f / 2.0).collect::<Vec<f64>>()];
    let forward_image = SplineImage::new(&first, side, side)?;
    let reverse_image = SplineImage::new(&second, side, side)?;
    let mut forward = vec![0.0; side * side];
    let mut reverse = vec![0.0; side * side];
    forward_image.warp(Evaluator::Fitpack, &half_flow[0], &half_flow[1], 1.0, side, side, &mut forward);
    reverse_image.warp(Evaluator::Fitpack, &half_flow[0], &half_flow[1], -1.0, side, side, &mut reverse);
    let penalty: Vec<f64> = forward
        .iter()
        .zip(&reverse)
        .map(|(a, b)| {
            let difference = a - b;
            (0.5 * (difference * difference) / (ROBUST_SCALE * ROBUST_SCALE)).ln_1p()
        })
        .collect();
    Ok((regularisation, trapezoid2(&penalty, side, side)))
}

/// `(smoothness slider, patch size)` PIVlab suggests for a square cut from two 8-bit frames (`side x side` pixels each, `side`
/// a power of two from 64 to 256). `Err` when the square gives nothing to base a suggestion on.
pub fn suggest(first: &[u8], second: &[u8], side: usize) -> Result<(i64, i64), String> {
    assert_eq!(first.len(), side * side);
    assert_eq!(second.len(), side * side);
    let first = preprocess(first, side, side);
    let second = preprocess(second, side, side);
    let window = window_size(&first, &second, side, side)?.window as i64;
    let found = cross_correlate(
        &scaled_f32(&first),
        &scaled_f32(&second),
        side,
        side,
        2 * window,
        window,
        Some(window as f64),
        false,
    )?;
    let nothing = |why: &str| format!("There is nothing to follow in this square: {why}");
    if !(found.u.iter().any(|v| v.is_finite()) && found.v.iter().any(|v| v.is_finite())) {
        return Err(nothing("the correlation found no vector"));
    }
    let (u, v) = validate_vectors(&found.u, &found.v, found.rows, found.cols, FINAL_STD_LIMIT)?;
    let u = fill_holes_f32(&u, found.rows, found.cols, 4)?;
    let v = fill_holes_f32(&v, found.rows, found.cols, 4)?;
    let wide = |field: &[f32]| field.iter().map(|&a| a as f64).collect::<Vec<f64>>();
    let (x0, y0): (Vec<f64>, Vec<f64>) =
        (found.x.iter().map(|&a| a as f64).collect(), found.y.iter().map(|&a| a as f64).collect());
    let (regularisation, data) = prediction_terms(
        &x0,
        &y0,
        &wide(&u),
        &wide(&v),
        found.rows,
        found.cols,
        &wide_u8(&first),
        &wide_u8(&second),
        side,
    )?;
    if !(regularisation.is_finite() && regularisation != 0.0 && data > 0.0) {
        return Err(nothing("no motion between the two frames"));
    }
    let near_power_of_ten = |value: f64| (value.log10() - value.log10().round()).abs() < DECADE_GUARD;
    if near_power_of_ten(data) || near_power_of_ten(regularisation.abs()) {
        return Err(format!("{NOT_PORTED}a term next to a power of ten"));
    }
    if found.x.len() < 2 {
        return Err(nothing("the velocity grid has a single column"));
    }
    let spacing = (found.x[1] - found.x[0]) as f64;
    // OrderOfMag.m takes the size of the number: the regularisation term can come out negative
    let order = data.log10().floor() - regularisation.abs().log10().floor() - spacing.log2();
    let eta = half_up(10.0 * (order + 5.0));
    if !eta.is_finite() {
        return Err(nothing("the smoothness coefficient is not a number"));
    }
    // the most common speed (the smallest of equally common ones), as np.unique(..., return_counts=True) and argmax find it
    let mut magnitudes = hypot32(&u, &v);
    magnitudes.sort_by(|a, b| a.partial_cmp(b).unwrap_or(std::cmp::Ordering::Equal));
    let (mut best, mut best_count, mut run_start) = (magnitudes[0], 0usize, 0usize);
    for k in 1..=magnitudes.len() {
        if k == magnitudes.len() || magnitudes[k] != magnitudes[run_start] {
            if k - run_start > best_count {
                best_count = k - run_start;
                best = magnitudes[run_start];
            }
            run_start = k;
        }
    }
    let patch: i64 = if half_up_f32(best) > 14.0 { 512 } else { 256 };
    Ok((eta as i64, (side as i64).min(patch)))
}

fn wide_u8(image: &[u8]) -> Vec<f64> {
    image.iter().map(|&p| p as f64).collect()
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn rounding_halves_away_from_zero_as_matlab_does() {
        assert_eq!(half_up(2.5), 3.0);
        assert_eq!(half_up(-2.5), -3.0);
        assert_eq!(half_up(0.49), 0.0);
        assert_eq!(half_up(0.0), 0.0);
        assert!(half_up(f64::INFINITY).is_infinite());
        assert_eq!(half_up_f32(14.5), 15.0);
    }

    #[test]
    fn the_regular_grid_interpolation_extrapolates_linearly() {
        // f(row, column) = 2 row + 3 column on a grid at 2, 4, 6: exact everywhere, also beyond the ends
        let axis = [2.0, 4.0, 6.0];
        let field: Vec<f64> = (0..9).map(|k| 2.0 * axis[k / 3] + 3.0 * axis[k % 3]).collect();
        let out = spread_field(&axis, &axis, &field, 8);
        for i in 0..8 {
            for j in 0..8 {
                let expected = 2.0 * (i + 1) as f64 + 3.0 * (j + 1) as f64;
                assert!((out[i * 8 + j] - expected).abs() < 1e-12);
            }
        }
    }
}
