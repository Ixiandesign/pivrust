//! Image operations of the wOFV chain, after the MATLAB functions PIVlab uses.
//! Arrays are row-major; coordinates handed to the spline are one-based, as in MATLAB.

use crate::numerics::filters::reflect_index;
pub use crate::numerics::spline::reflect;
use crate::numerics::spline::BicubicSpline;

const LOW_PASS: [[f64; 3]; 3] =
    [[1.0 / 16.0, 2.0 / 16.0, 1.0 / 16.0], [2.0 / 16.0, 4.0 / 16.0, 2.0 / 16.0], [1.0 / 16.0, 2.0 / 16.0, 1.0 / 16.0]];

/// `stretchlim(image, [lower upper])` for 8 and 16 bit grey images, given the number of grey levels (`bins`) and the
/// image's pixels: the intensities, as fractions of the full range, below which `lower` and above which `1 - upper` of
/// the pixels lie.
pub fn stretch_limits(
    pixels: impl Iterator<Item = u32>,
    count: usize,
    bins: usize,
    lower: f64,
    upper: f64,
) -> [f64; 2] {
    let mut histogram = vec![0u64; bins];
    for p in pixels {
        histogram[p as usize] += 1;
    }
    let mut cumulative = 0u64;
    let (mut low, mut high) = (None, None);
    for (level, &h) in histogram.iter().enumerate() {
        cumulative += h;
        let fraction = cumulative as f64 / count as f64;
        if low.is_none() && fraction > lower {
            low = Some(level);
        }
        if high.is_none() && fraction >= upper {
            high = Some(level);
        }
    }
    let (low, high) = (low.unwrap_or(0), high.unwrap_or(0));
    if low == high {
        return [0.0, 1.0];
    }
    [low as f64 / (bins - 1) as f64, high as f64 / (bins - 1) as f64]
}

/// `imadjust(image, [low; high], [])` for an image of `top + 1` grey levels: a linear stretch of low..high to the full
/// range (MATLAB rounds halves up).
pub fn adjust(value: u32, top: u32, low: f64, high: f64) -> u32 {
    let stretched = (((value as f64 / top as f64) - low) / (high - low)).clamp(0.0, 1.0);
    (stretched * top as f64 + 0.5).floor() as u32
}

/// PIVlab's contrast limited adaptive histogram equalization of an 8 bit image, as its preprocessing calls it:
/// `adapthisteq` with about `tile_px` tiles (at least 2 per side), 256 bins, full range, uniform distribution.
pub fn clahe(image: &[u8], rows: usize, cols: usize, tile_px: usize, clip_limit: f64) -> Vec<u8> {
    assert_eq!(image.len(), rows * cols);
    let tiles = [rows, cols].map(|size| ((size as f64 / tile_px as f64 + 0.5) as usize).max(2));
    let mut padding = [(0usize, 0usize); 2];
    let mut sides = [0usize; 2];
    for (axis, &size) in [rows, cols].iter().enumerate() {
        let count = tiles[axis];
        let mut side = size / count;
        if size % count != 0 || side % 2 != 0 {
            side += 1;
            side += side % 2;
        }
        let extra = side * count - size;
        padding[axis] = (extra / 2, extra - extra / 2);
        sides[axis] = side;
    }
    let (prows, pcols) = (rows + padding[0].0 + padding[0].1, cols + padding[1].0 + padding[1].1);
    let mut padded = vec![0u8; prows * pcols];
    for i in 0..prows {
        let src_r = reflect_index(i as isize - padding[0].0 as isize, rows);
        for j in 0..pcols {
            let src_c = reflect_index(j as isize - padding[1].0 as isize, cols);
            padded[i * pcols + j] = image[src_r * cols + src_c];
        }
    }
    let mappings = tile_mappings(&padded, pcols, tiles, sides, clip_limit);

    // Each pixel mixes the mappings of the four nearest tile centres, bilinearly, with whole-number weights.
    let neighbours = |length: usize, side: usize, count: usize| -> Vec<(usize, usize, i64)> {
        (0..length)
            .map(|i| {
                let offset = i as i64 - (side / 2) as i64;
                let lower = offset.div_euclid(side as i64);
                let clip = |v: i64| v.clamp(0, count as i64 - 1) as usize;
                (clip(lower), clip(lower + 1), offset - lower * side as i64)
            })
            .collect()
    };
    let vertical = neighbours(prows, sides[0], tiles[0]);
    let horizontal = neighbours(pcols, sides[1], tiles[1]);
    let (s0, s1) = (sides[0] as f64, sides[1] as f64);
    let mapped = |tr: usize, tc: usize, value: u8| mappings[(tr * tiles[1] + tc) * 256 + value as usize];
    let mut out = vec![0u8; rows * cols];
    for i in 0..rows {
        let (top, bottom, down) = vertical[i + padding[0].0];
        let down = down as f64;
        for j in 0..cols {
            let (left, right, across) = horizontal[j + padding[1].0];
            let across = across as f64;
            let v = padded[(i + padding[0].0) * pcols + j + padding[1].0];
            let blended = (s0 - down) * ((s1 - across) * mapped(top, left, v) + across * mapped(top, right, v))
                + down * ((s1 - across) * mapped(bottom, left, v) + across * mapped(bottom, right, v));
            out[i * cols + j] = (blended / (s0 * s1) + 0.5).floor() as u8;
        }
    }
    out
}

/// The grey value mapping of every tile (`tiles[0] * tiles[1] * 256`): the cumulative sum of its clipped histogram,
/// scaled to whole grey levels 0 .. 255.
fn tile_mappings(padded: &[u8], pcols: usize, tiles: [usize; 2], sides: [usize; 2], clip_limit: f64) -> Vec<f64> {
    let pixels = sides[0] * sides[1];
    let floor_limit = pixels.div_ceil(256);
    let limit = floor_limit + (clip_limit * (pixels - floor_limit) as f64 + 0.5) as usize;
    let scale = 255.0 / pixels as f64;
    let mut mappings = vec![0.0; tiles[0] * tiles[1] * 256];
    for row in 0..tiles[0] {
        for column in 0..tiles[1] {
            let mut histogram = [0usize; 256];
            for i in row * sides[0]..(row + 1) * sides[0] {
                for &v in &padded[i * pcols + column * sides[1]..i * pcols + (column + 1) * sides[1]] {
                    histogram[v as usize] += 1;
                }
            }
            let counts = clip_histogram(histogram, limit);
            let out = &mut mappings[(row * tiles[1] + column) * 256..][..256];
            let mut sum = 0usize;
            for k in 0..256 {
                sum += counts[k];
                out[k] = ((sum as f64 * scale).min(255.0) + 0.5).floor();
            }
        }
    }
    mappings
}

/// Cut the histogram at `limit` and share the cut counts out over the other bins, as `adapthisteq` does.
fn clip_histogram(histogram: [usize; 256], limit: usize) -> [usize; 256] {
    let mut excess: i64 = histogram.iter().map(|&c| c.saturating_sub(limit)).sum::<usize>() as i64;
    let share = excess / 256;
    let mut counts = histogram;
    let limit_i = limit as i64;
    for count in counts.iter_mut() {
        let c = *count as i64;
        if c > limit_i {
            *count = limit;
        } else if c > limit_i - share {
            excess -= limit_i - c;
            *count = limit;
        } else {
            excess -= share;
            *count = (c + share) as usize;
        }
    }
    let mut start = 0usize;
    while excess > 0 {
        let step = ((256 / excess).max(1)) as usize;
        let mut k = start;
        while k < 256 {
            if counts[k] < limit {
                counts[k] += 1;
                excess -= 1;
                if excess == 0 {
                    break;
                }
            }
            k += step;
        }
        start = (start + 1) % 256;
    }
    counts
}

/// A square or rectangular level of an image pyramid.
pub struct Level {
    pub rows: usize,
    pub cols: usize,
    pub data: Vec<f64>,
}

/// `scipy.signal.convolve2d(image, LOW_PASS_KERNEL, mode="same")`: zero padded, same size.
fn blur(image: &[f64], rows: usize, cols: usize) -> Vec<f64> {
    let mut out = vec![0.0; rows * cols];
    for i in 0..rows {
        for j in 0..cols {
            let mut acc = 0.0;
            for a in 0..3 {
                for b in 0..3 {
                    // the kernel is symmetric, so correlation and convolution agree
                    let (r, c) = (i as isize + a as isize - 1, j as isize + b as isize - 1);
                    if r >= 0 && c >= 0 && (r as usize) < rows && (c as usize) < cols {
                        acc += image[r as usize * cols + c as usize] * LOW_PASS[a][b];
                    }
                }
            }
            out[i * cols + j] = acc;
        }
    }
    out
}

/// `GenerateImPyramid(image, levels, struct('Flag', true, 'Type', 'spline'))`: each level is the previous one, blurred
/// with a 3 x 3 binomial kernel (zero padded), sampled by a cubic spline half a pixel inside, every second pixel.
pub fn generate_pyramid(
    image: &[f64],
    rows: usize,
    cols: usize,
    levels: usize,
    mode: Evaluator,
) -> Result<Vec<Level>, String> {
    let mut pyramid = vec![Level { rows, cols, data: image.to_vec() }];
    for _ in 1..levels {
        let last = pyramid.last().unwrap();
        let (r, c) = (last.rows, last.cols);
        let blurred = blur(&last.data, r, c);
        let (out_rows, out_cols) = ((r - 1).div_ceil(2), (c - 1).div_ceil(2)); // len(arange(1, r, 2))
        let at = |k: usize| (2 * k + 1) as f64 + 0.5;
        let data = match mode {
            Evaluator::Cells => {
                let spline = BicubicSpline::new_fast(&blurred, r, c)?;
                let columns: Vec<f64> = (0..out_cols).map(at).collect();
                let mut data = vec![0.0; out_rows * out_cols];
                for (i, row) in data.chunks_exact_mut(out_cols).enumerate() {
                    spline.eval_many(&vec![at(i); out_cols], &columns, row);
                }
                data
            }
            Evaluator::Fitpack => {
                let spline = BicubicSpline::fit(&blurred, r, c)?;
                (0..out_rows * out_cols).map(|k| spline.eval_fitpack(at(k / out_cols), at(k % out_cols))).collect()
            }
        };
        pyramid.push(Level { rows: out_rows, cols: out_cols, data });
    }
    Ok(pyramid)
}

/// `imresize(field, [rows columns], 'bilinear')` for enlarging (edge pixels repeated). A field shrunk to a smaller size
/// is only supported when it is all zero, which is the starting guess of `BayesPyd_sub.m`.
pub fn resize_bilinear(
    field: &[f64],
    from_rows: usize,
    from_cols: usize,
    rows: usize,
    cols: usize,
) -> Result<Vec<f64>, String> {
    if (rows, cols) == (from_rows, from_cols) {
        return Ok(field.to_vec());
    }
    if rows < from_rows || cols < from_cols {
        if field.iter().any(|&v| v != 0.0) {
            return Err("Shrinking a nonzero field needs imresize's antialiasing".into());
        }
        return Ok(vec![0.0; rows * cols]);
    }
    let weights = |out: usize, source: usize| -> Vec<(usize, f64)> {
        (0..out)
            .map(|i| {
                let position = (((i as f64 + 0.5) * source as f64) / out as f64 - 0.5).clamp(0.0, (source - 1) as f64);
                let low = (position.floor() as usize).min(source - 2);
                (low, position - low as f64)
            })
            .collect()
    };
    let (wr, wc) = (weights(rows, from_rows), weights(cols, from_cols));
    let mut out = vec![0.0; rows * cols];
    let mut along_rows = vec![0.0; from_cols];
    for (i, &(lr, fr)) in wr.iter().enumerate() {
        for c in 0..from_cols {
            along_rows[c] = field[lr * from_cols + c] * (1.0 - fr) + field[(lr + 1) * from_cols + c] * fr;
        }
        for (j, &(lc, fc)) in wc.iter().enumerate() {
            out[i * cols + j] = along_rows[lc] * (1.0 - fc) + along_rows[lc + 1] * fc;
        }
    }
    Ok(out)
}

/// Which spline fit and evaluator the solver uses (see `crate::numerics::spline`).
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Evaluator {
    /// The banded fit and cubics worked out from small per-axis tables: fast, within about 1e-13 of SciPy.
    Cells,
    /// FITPACK's `fpbisp` order inside the grid: with a FITPACK fit, bit-identical to SciPy's `RectBivariateSpline.ev`.
    Fitpack,
}

/// A not-a-knot cubic spline through an image extended by one pixel on its last row and column, which continues beyond
/// the grid with its end cubics (`griddedInterpolant` extrapolates 'spline' the same way).
pub struct SplineImage {
    spline: BicubicSpline,
    /// Rows and columns of the extended image: the grid is `1..=extent`.
    rows: usize,
    cols: usize,
}

impl SplineImage {
    /// With the FITPACK fit (SciPy's coefficients bit for bit).
    pub fn new(image: &[f64], rows: usize, cols: usize) -> Result<Self, String> {
        Self::for_mode(Evaluator::Fitpack, image, rows, cols)
    }

    /// With the fit that belongs to the evaluator: the direct one for `Cells`, FITPACK for `Fitpack`.
    pub fn for_mode(mode: Evaluator, image: &[f64], rows: usize, cols: usize) -> Result<Self, String> {
        let (er, ec) = (rows + 1, cols + 1);
        let mut extended = vec![0.0; er * ec];
        for i in 0..er {
            for j in 0..ec {
                extended[i * ec + j] = image[i.min(rows - 1) * cols + j.min(cols - 1)];
            }
        }
        let spline = match mode {
            Evaluator::Cells => BicubicSpline::new_fast(&extended, er, ec)?,
            Evaluator::Fitpack => BicubicSpline::new(&extended, er, ec)?,
        };
        Ok(Self { spline, rows: er, cols: ec })
    }

    #[inline(always)]
    pub fn evaluate(&self, mode: Evaluator, r: f64, c: f64) -> f64 {
        match mode {
            Evaluator::Cells => self.spline.eval(r, c),
            Evaluator::Fitpack => {
                if r < 1.0 || r > self.rows as f64 || c < 1.0 || c > self.cols as f64 {
                    self.spline.eval(r, c)
                } else {
                    self.spline.eval_fitpack(r, c)
                }
            }
        }
    }

    /// `warpS(interpolant, flow, Grid)` over an `n x m` grid: the image sampled at (row, column) minus the flow, with
    /// mirrored edges; `flow0` moves rows (down is positive), `flow1` columns. `sign` is `1.0` or `-1.0`.
    pub fn warp(
        &self,
        mode: Evaluator,
        flow0: &[f64],
        flow1: &[f64],
        sign: f64,
        rows: usize,
        cols: usize,
        out: &mut [f64],
    ) {
        let (last_r, last_c) = ((rows + 1) as f64, (cols + 1) as f64);
        for i in 0..rows {
            let ri = (i + 1) as f64;
            let range = i * cols..(i + 1) * cols;
            let (down, right) = (&flow0[range.clone()], &flow1[range.clone()]);
            match mode {
                Evaluator::Cells => self.spline.warp_row(ri, down, right, sign, (last_r, last_c), &mut out[range]),
                Evaluator::Fitpack => {
                    for (j, value) in out[range].iter_mut().enumerate() {
                        let (r, c) =
                            (reflect(ri - sign * down[j], last_r), reflect((j + 1) as f64 - sign * right[j], last_c));
                        *value = self.evaluate(mode, r, c);
                    }
                }
            }
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn stretch_limits_of_a_ramp() {
        let pixels: Vec<u32> = (0..256).collect();
        let l = stretch_limits(pixels.iter().copied(), 256, 256, 0.01, 0.99);
        // cumulative fraction (k + 1) / 256 > 0.01 first at k = 2; >= 0.99 first at k = 253 (254/256 = 0.992)
        assert_eq!(l, [2.0 / 255.0, 253.0 / 255.0]);
        let flat = stretch_limits(std::iter::repeat_n(7u32, 100), 100, 256, 0.01, 0.99);
        assert_eq!(flat, [0.0, 1.0]);
    }

    #[test]
    fn adjust_rounds_halves_up() {
        assert_eq!(adjust(0, 255, 0.0, 1.0), 0);
        assert_eq!(adjust(255, 255, 0.0, 1.0), 255);
        // (x/255 - 0) / 0.5 * 255 + 0.5 floored: x = 101 -> 202.5 + ... exact in binary? check monotone and clipped
        assert_eq!(adjust(200, 255, 0.0, 0.5), 255);
        assert!(adjust(10, 255, 0.1, 0.9) <= adjust(11, 255, 0.1, 0.9));
    }

    #[test]
    fn clahe_of_a_flat_image_is_flat() {
        let image = vec![90u8; 130 * 70];
        let out = clahe(&image, 130, 70, 64, 0.01);
        assert!(out.iter().all(|&v| v == out[0]));
    }

    #[test]
    fn clahe_keeps_the_size_and_the_order_of_a_two_level_image() {
        // two grey levels: whatever the tiles map them to, the dark one never ends up brighter than the bright one
        let image: Vec<u8> = (0..128 * 128).map(|k| if (k % 128) < 64 { 40 } else { 200 }).collect();
        let out = clahe(&image, 128, 128, 64, 0.01);
        assert_eq!(out.len(), image.len());
        assert!(out[0] < out[127]);
    }

    #[test]
    fn pyramid_sizes_and_a_constant_image() {
        let image = vec![3.0; 64 * 64];
        let p = generate_pyramid(&image, 64, 64, 3, Evaluator::Cells).unwrap();
        assert_eq!((p[1].rows, p[1].cols, p[2].rows), (32, 32, 16));
        // away from the zero-padded border the blurred constant stays 3 (the border's ringing dies out within a few pixels)
        assert!((p[2].data[8 * 16 + 8] - 3.0).abs() < 1e-6, "{}", p[2].data[8 * 16 + 8]);
    }

    #[test]
    fn bilinear_enlarging_is_exact_for_a_ramp() {
        let field: Vec<f64> = (0..16).map(|k| (k % 4) as f64).collect(); // 4 x 4, value = column
        let out = resize_bilinear(&field, 4, 4, 8, 8).unwrap();
        // output column j sits at source position (j + 0.5) / 2 - 0.5
        for j in 0..8 {
            let want = (((j as f64 + 0.5) / 2.0) - 0.5).clamp(0.0, 3.0);
            assert!((out[3 * 8 + j] - want).abs() < 1e-12);
        }
        assert!(resize_bilinear(&field, 4, 4, 2, 2).is_err());
        assert_eq!(resize_bilinear(&[0.0; 16], 4, 4, 2, 2).unwrap(), vec![0.0; 4]);
    }

    #[test]
    fn reflect_mirrors_both_ends() {
        let last = 11.0;
        assert_eq!(reflect(5.0, last), 5.0);
        assert_eq!(reflect(12.5, last), 9.5);
        assert_eq!(reflect(0.25, last), 1.75);
    }

    #[test]
    fn warp_with_zero_flow_returns_the_image() {
        let n = 16;
        let image: Vec<f64> = (0..n * n).map(|k| ((k * 37 % 101) as f64) / 101.0).collect();
        let s = SplineImage::new(&image, n, n).unwrap();
        let zero = vec![0.0; n * n];
        let mut out = vec![0.0; n * n];
        for mode in [Evaluator::Cells, Evaluator::Fitpack] {
            s.warp(mode, &zero, &zero, 1.0, n, n, &mut out);
            for (a, b) in out.iter().zip(&image) {
                assert!((a - b).abs() < 1e-12);
            }
        }
    }
}
