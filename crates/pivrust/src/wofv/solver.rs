//! Wavelet optical flow velocimetry (wOFV), a port of PIVlab's `+wOFV` code (with
//! viscosity regularization): `run_main` (`RunMain_DatasetProc.m`), `solve_patch` (`BayesPyd_sub.m`), `Objective`
//! (`Bayes_min.m` and `Reg.m`), `nuttall` (`nuttall.m`) and the overlap arithmetic of `upsample.m`.
//!
//! Matrices are row-major; every flattening that reaches the optimizer is column-major, as in MATLAB. The arithmetic
//! follows the numpy code's order of operations so that the two engines differ by rounding only.

use crate::numerics::filters::{binary_dilation_cross, median_filter_reflect};
use crate::numerics::linalg::{gemm, MatRef};
use crate::numerics::simd::vectorized;
use crate::numerics::sum::{dot, trapezoid2};

use crate::wofv::image::{generate_pyramid, resize_bilinear, Evaluator, SplineImage};
use crate::wofv::matrices::{self, Matrices};
use crate::wofv::minfunc::{minfunc, MinResult, Options};
use std::cell::RefCell;

pub const SIGMA: f64 = 2.0;

/// The optimizer settings `BayesPyd_sub.m` passes to minFunc.
pub fn minfunc_options() -> Options {
    Options { max_iter: 100, max_fun_evals: 300, corrections: 8, prog_tol: 1e-5, opt_tol: 1e-5, c1: 1e-4 }
}

/// `nuttall.m`: a Nuttall window narrowed by 32 points, with 16 points of its end values on each side.
pub fn nuttall(length: usize) -> Vec<f64> {
    let (a0, a1, a2, a3) = (0.355768, 0.487396, 0.144232, 0.012604);
    let length = length as i64 - 32;
    assert!(length >= 2, "nuttall window too short");
    let m = (length as f64 / 2.0).ceil() as usize;
    let denominator = (length - 1) as f64;
    let pi = std::f64::consts::PI;
    let half: Vec<f64> = (0..m)
        .map(|k| {
            let n = k as f64;
            a0 - a1 * (2.0 * pi * n / denominator).cos() + a2 * (4.0 * pi * n / denominator).cos()
                - a3 * (6.0 * pi * n / denominator).cos()
        })
        .collect();
    let mut w = half.clone();
    if length % 2 == 0 {
        w.extend(half.iter().rev());
    } else {
        w.extend(half[..m - 1].iter().rev());
    }
    let mut window = vec![w[0]; 16];
    window.extend(&w);
    window.extend(std::iter::repeat_n(*w.last().unwrap(), 16));
    window
}

/// Scratch arrays of one objective evaluation (all `n x n` unless noted). Each thread keeps one and hands it from one
/// objective to the next, so that a solve does not allocate and free them over and over; every array is written before
/// it is read.
#[derive(Default)]
struct Workspace {
    tmp_nw: Vec<f64>,
    flow: [Vec<f64>; 2],
    forward: Vec<f64>,
    reverse: Vec<f64>,
    data: Vec<f64>,
    weight: Vec<f64>,
    grad_image: [Vec<f64>; 2],
    /// Four rows: `D F` and `D R` along the rows, then along the columns.
    differences: Vec<f64>,
    tmp_wn: Vec<f64>,
    gradient_w: [Vec<f64>; 2],
    /// The ten left matrices of the regularization times their coefficients (`10 x w x w`), set once per objective.
    scaled: Vec<f64>,
    tmp_ww: Vec<f64>,
    regularization: [Vec<f64>; 2],
    regularization_flat: Vec<f64>,
}

thread_local! {
    static SPARE: RefCell<Option<Workspace>> = const { RefCell::new(None) };
}

impl Workspace {
    fn take(n: usize, w: usize) -> Self {
        let mut ws = SPARE.with(|spare| spare.borrow_mut().take()).unwrap_or_default();
        let size = |v: &mut Vec<f64>, length: usize| v.resize(length, 0.0);
        let [g0, g1] = &mut ws.grad_image;
        let [f0, f1] = &mut ws.flow;
        for v in [&mut ws.forward, &mut ws.reverse, &mut ws.data, &mut ws.weight, g0, g1, f0, f1] {
            size(v, n * n);
        }
        let [a, b] = &mut ws.gradient_w;
        let [c, d] = &mut ws.regularization;
        for v in [a, b, c, d, &mut ws.tmp_ww] {
            size(v, w * w);
        }
        size(&mut ws.tmp_nw, n * w);
        size(&mut ws.tmp_wn, w * n);
        size(&mut ws.differences, 4 * n);
        size(&mut ws.scaled, 10 * w * w);
        size(&mut ws.regularization_flat, 2 * w * w);
        ws
    }
}

vectorized! {
    /// The per-pixel terms from the two warped images: the data penalty `d^2 / alpha`, and the weight
    /// `-d / (alpha (2 sigma^2 + d^2))` that [`image_gradient`] gives the image gradient.
    fn pointwise(
        eta: f64, forward: &[f64], reverse: &[f64], mask: &[f64], vartheta: &[f64], data: &mut [f64], weight: &mut [f64],
    ) {
        let count = data.len();
        let (forward, reverse) = (&forward[..count], &reverse[..count]);
        let (mask, vartheta) = (&mask[..count], &vartheta[..count]);
        let weight = &mut weight[..count];
        let (half_eta, quarter) = (eta / 2.0, eta * eta / 4.0);
        let denominator_constant = 2.0 * SIGMA * SIGMA;
        for k in 0..count {
            let difference = (forward[k] - reverse[k]) * mask[k];
            let squared = difference * difference;
            let alpha = vartheta[k] * (half_eta + (quarter + squared / (2.0 * vartheta[k])).sqrt());
            data[k] = squared / alpha;
            weight[k] = -difference / (alpha * (denominator_constant + squared));
        }
    }
}

vectorized! {
    /// The image gradient, `0.5 * (D F + D R)` along the rows and `0.5 * ((D F^T)^T + (D R^T)^T)` along the columns,
    /// each scaled by `-2 d / alpha / (2 sigma^2 + d^2)`: here `(D F + D R)` times the weight of [`pointwise`].
    /// `differences` is four rows of scratch.
    fn image_gradient(
        matrices: &Matrices, forward: &[f64], reverse: &[f64], weight: &[f64], differences: &mut [f64],
        along_rows: &mut [f64], along_columns: &mut [f64],
    ) {
        let (n, d, interior) = (matrices.n, &matrices.dmat, &matrices.interior);
        let (low, high) = (interior.rows.start, interior.rows.end);
        let (rows_f, rest) = differences.split_at_mut(n);
        let (rows_r, rest) = rest.split_at_mut(n);
        let (columns_f, columns_r) = rest.split_at_mut(n);
        for i in 0..n {
            rows_f.fill(0.0);
            rows_r.fill(0.0);
            for p in d.indptr[i]..d.indptr[i + 1] {
                let (k, v) = (d.indices[p], d.data[p]);
                let (frow, rrow) = (&forward[k * n..(k + 1) * n], &reverse[k * n..(k + 1) * n]);
                for (out, &x) in rows_f.iter_mut().zip(frow) {
                    *out += v * x;
                }
                for (out, &x) in rows_r.iter_mut().zip(rrow) {
                    *out += v * x;
                }
            }
            let (frow, rrow) = (&forward[i * n..(i + 1) * n], &reverse[i * n..(i + 1) * n]);
            columns_f.fill(0.0);
            columns_r.fill(0.0);
            for (&offset, &v) in interior.offsets.iter().zip(&interior.values) {
                let from = (low as isize + offset) as usize..(high as isize + offset) as usize;
                for (out, &x) in columns_f[low..high].iter_mut().zip(&frow[from.clone()]) {
                    *out += v * x;
                }
                for (out, &x) in columns_r[low..high].iter_mut().zip(&rrow[from]) {
                    *out += v * x;
                }
            }
            for j in (0..low).chain(high..n) {
                let (mut f, mut r) = (0.0, 0.0);
                for p in d.indptr[j]..d.indptr[j + 1] {
                    let (k, v) = (d.indices[p], d.data[p]);
                    f += v * frow[k];
                    r += v * rrow[k];
                }
                columns_f[j] = f;
                columns_r[j] = r;
            }
            let weight = &weight[i * n..(i + 1) * n];
            let (out_rows, out_columns) = (&mut along_rows[i * n..(i + 1) * n], &mut along_columns[i * n..(i + 1) * n]);
            for j in 0..n {
                out_rows[j] = (rows_f[j] + rows_r[j]) * weight[j];
                out_columns[j] = (columns_f[j] + columns_r[j]) * weight[j];
            }
        }
    }
}

/// `Reg.m` 'visc' terms: (coefficient, left matrix, theta channel, right matrix), matrices as indices into `N0..N4`.
/// `first = (16 N4 t1 N0' + 25 N2 t1 N2' + 9 N0 t1 N4' + 8 N1 t2 N3' + 6 N3 t2 N1') / 9`, and `second` likewise.
const FIRST: [(f64, usize, usize, usize); 5] =
    [(16.0, 4, 0, 0), (25.0, 2, 0, 2), (9.0, 0, 0, 4), (8.0, 1, 1, 3), (6.0, 3, 1, 1)];
const SECOND: [(f64, usize, usize, usize); 5] =
    [(16.0, 0, 1, 4), (25.0, 2, 1, 2), (9.0, 4, 1, 0), (8.0, 3, 0, 1), (6.0, 1, 0, 3)];

/// The objective of one pyramid level: value and gradient of the data term plus regularization for the wavelet
/// coefficients of scale `scale` (`2^scale x 2^scale x 2`, flattened column-major).
pub struct Objective<'a> {
    n: usize,
    w: usize,
    eta: f64,
    matrices: &'a Matrices,
    image0: &'a SplineImage,
    image1: &'a SplineImage,
    mask: &'a [f64],
    vartheta: &'a [f64],
    mode: Evaluator,
    ws: Workspace,
}

impl<'a> Objective<'a> {
    #[allow(clippy::too_many_arguments)]
    pub fn new(
        n: usize,
        scale: usize,
        eta: f64,
        matrices: &'a Matrices,
        image0: &'a SplineImage,
        image1: &'a SplineImage,
        mask: &'a [f64],
        vartheta: &'a [f64],
        mode: Evaluator,
    ) -> Self {
        let w = 1usize << scale;
        assert!(w <= n && matrices.n == n && mask.len() == n * n && vartheta.len() == n * n);
        let mut ws = Workspace::take(n, w);
        for (block, &(coefficient, left, _, _)) in ws.scaled.chunks_exact_mut(w * w).zip(FIRST.iter().chain(&SECOND)) {
            let left = MatRef::new(&matrices.ni[left], n, n).block(0, 0, w, w);
            for i in 0..w {
                for j in 0..w {
                    block[i * w + j] = coefficient * left.at(i, j);
                }
            }
        }
        Self { n, w, eta, matrices, image0, image1, mask, vartheta, mode, ws }
    }

    /// Value of the objective; the gradient goes to `grad` (length `2 w^2`).
    pub fn evaluate(&mut self, theta: &[f64], grad: &mut [f64]) -> f64 {
        let (n, w) = (self.n, self.w);
        let ww = w * w;
        assert_eq!(theta.len(), 2 * ww);
        assert_eq!(grad.len(), 2 * ww);
        let m = self.matrices;
        let ws = &mut self.ws;
        let fw_inv = MatRef::new(&m.fw_inv, n, n).block(0, 0, n, w);
        let fw = MatRef::new(&m.fw, n, n).block(0, 0, w, n);

        // flow_k = fw_inv theta_k fw_inv^T
        for k in 0..2 {
            let theta_k = MatRef::col_major(&theta[k * ww..(k + 1) * ww], w, w);
            gemm(1.0, fw_inv, theta_k, 0.0, &mut ws.tmp_nw, w);
            gemm(1.0, MatRef::new(&ws.tmp_nw, n, w), fw_inv.t(), 0.0, &mut ws.flow[k], n);
        }

        // warp both images: forward = warp(i0, flow / 2), reverse = warp(i1, -flow / 2)
        let [flow0, flow1] = &ws.flow;
        self.image0.warp(self.mode, flow0, flow1, 0.5, n, n, &mut ws.forward);
        self.image1.warp(self.mode, flow0, flow1, -0.5, n, n, &mut ws.reverse);

        // pointwise terms
        pointwise(self.eta, &ws.forward, &ws.reverse, self.mask, self.vartheta, &mut ws.data, &mut ws.weight);

        // image gradient, scaled by -2 d / alpha / (2 sigma^2 + d^2)
        let [along_rows, along_columns] = &mut ws.grad_image;
        image_gradient(m, &ws.forward, &ws.reverse, &ws.weight, &mut ws.differences, along_rows, along_columns);

        // gradient_k = fw G_k fw^T
        for k in 0..2 {
            gemm(1.0, fw, MatRef::new(&ws.grad_image[k], n, n), 0.0, &mut ws.tmp_wn, n);
            gemm(1.0, MatRef::new(&ws.tmp_wn, w, n), fw.t(), 0.0, &mut ws.gradient_w[k], w);
        }

        // regularization gradient (Reg.m, 'visc')
        for (which, terms) in [(0usize, &FIRST), (1usize, &SECOND)] {
            for (q, &(_, _, channel, right)) in terms.iter().enumerate() {
                let scaled = MatRef::new(&ws.scaled[(5 * which + q) * ww..(5 * which + q + 1) * ww], w, w);
                let theta_c = MatRef::col_major(&theta[channel * ww..(channel + 1) * ww], w, w);
                gemm(1.0, scaled, theta_c, 0.0, &mut ws.tmp_ww, w);
                let right_block = MatRef::new(&m.ni[right], n, n).block(0, 0, w, w).t();
                gemm(
                    1.0,
                    MatRef::new(&ws.tmp_ww, w, w),
                    right_block,
                    if q == 0 { 0.0 } else { 1.0 },
                    &mut ws.regularization[which],
                    w,
                );
            }
            ws.regularization[which].iter_mut().for_each(|v| *v /= 9.0);
        }

        // assemble: gradient + regularization (column-major flat), penalty, trapezoid value
        let regularization_flat = &mut ws.regularization_flat;
        for k in 0..2 {
            for i in 0..w {
                for j in 0..w {
                    let flat = i + j * w + k * ww;
                    let r = ws.regularization[k][i * w + j];
                    regularization_flat[flat] = r;
                    grad[flat] = ws.gradient_w[k][i * w + j] + r;
                }
            }
        }
        let penalty = 0.5 * dot(theta, regularization_flat);
        trapezoid2(&ws.data, n, n) + penalty
    }
}

impl Drop for Objective<'_> {
    fn drop(&mut self) {
        let ws = std::mem::take(&mut self.ws);
        SPARE.with(|spare| *spare.borrow_mut() = Some(ws));
    }
}

/// `velocity` (`rows x cols x 2` as two planes) continued under the mask from the nearest pixel outside it, one where
/// `mask` is above 0.99. Of equally near pixels the first in column-major order is taken, as MATLAB's `bwdist` takes it.
pub fn fill_under_mask(velocity: &mut [Vec<f64>; 2], mask: &[f64], rows: usize, cols: usize) {
    let valid: Vec<bool> = mask.iter().map(|&m| m > 0.99).collect();
    if valid.iter().all(|&v| v) || !valid.iter().any(|&v| v) {
        return;
    }
    let hidden: Vec<bool> = valid.iter().map(|&v| !v).collect();
    let dilated = binary_dilation_cross(&hidden, rows, cols);
    // valid pixels next to a hidden one, in column-major order
    let mut edge: Vec<(usize, usize)> = Vec::new();
    for j in 0..cols {
        for i in 0..rows {
            if valid[i * cols + j] && dilated[i * cols + j] {
                edge.push((i, j));
            }
        }
    }
    let copy = [velocity[0].clone(), velocity[1].clone()];
    for i in 0..rows {
        for j in 0..cols {
            if valid[i * cols + j] {
                continue;
            }
            let (mut best, mut best_distance) = (0usize, i64::MAX);
            for (e, &(er, ec)) in edge.iter().enumerate() {
                let (dr, dc) = (i as i64 - er as i64, j as i64 - ec as i64);
                let distance = dr * dr + dc * dc;
                if distance < best_distance {
                    best = e;
                    best_distance = distance;
                }
            }
            let (er, ec) = edge[best];
            for k in 0..2 {
                velocity[k][i * cols + j] = copy[k][er * cols + ec];
            }
        }
    }
}

/// What `solve_patch` returns: velocity as two `n x n` planes (rows first, then columns), and `alpha`.
pub struct PatchResult {
    pub velocity: [Vec<f64>; 2],
    pub alpha: Vec<f64>,
    pub iterations: usize,
    pub func_count: usize,
}

/// `BayesPyd_sub.m` with the 'visc' scheme and a zero starting guess: coarse-to-fine over the image pyramid, and within
/// each level over wavelet scales from the coarsest to the finest, each solved by L-BFGS. `size` is the side of the
/// (square) patch. PIVlab zeroes the velocity under the mask after every level; with `fill` the levels before the last
/// are left unmasked and continued under the mask from outside it instead.
#[allow(clippy::too_many_arguments)]
pub fn solve_patch(
    i0: &[f64],
    i1: &[f64],
    eta: f64,
    vartheta: &[f64],
    mask: &[f64],
    size: usize,
    levels: usize,
    median: Option<(usize, usize)>,
    fill: bool,
    mode: Evaluator,
) -> Result<PatchResult, String> {
    let pyramids = [i0, i1, mask, vartheta]
        .iter()
        .map(|a| generate_pyramid(a, size, size, levels, mode))
        .collect::<Result<Vec<_>, _>>()?;
    let mut velocity: [Vec<f64>; 2] = [vec![0.0; size * size], vec![0.0; size * size]];
    let mut vsize = size;
    let mut coarsest = 0usize;
    let mut minimization: Option<MinResult> = None;
    let mut last_level: Option<(SplineImage, SplineImage, usize)> = None;
    for level in (1..=levels).rev() {
        let (image0, image1, level_mask, level_vartheta) =
            (&pyramids[0][level - 1], &pyramids[1][level - 1], &pyramids[2][level - 1], &pyramids[3][level - 1]);
        let n = image0.rows;
        let m = matrices::get(n)?;
        let s0 = SplineImage::for_mode(mode, &image0.data, n, n)?;
        let s1 = SplineImage::for_mode(mode, &image1.data, n, n)?;
        let start: Vec<Vec<f64>> = (0..2)
            .map(|k| {
                resize_bilinear(&velocity[k], vsize, vsize, n, n)
                    .map(|v| v.into_iter().map(|x| (x * n as f64) / vsize as f64).collect())
            })
            .collect::<Result<_, _>>()?;
        let head_rows = 1usize << coarsest;
        let head = MatRef::new(&m.fw, n, n).block(0, 0, head_rows, n);
        let mut theta: Vec<Vec<f64>> = Vec::new(); // channel planes, head_rows x head_rows row-major
        for k in 0..2 {
            let mut tmp = vec![0.0; head_rows * n];
            gemm(1.0, head, MatRef::new(&start[k], n, n), 0.0, &mut tmp, n);
            let mut out = vec![0.0; head_rows * head_rows];
            gemm(1.0, MatRef::new(&tmp, head_rows, n), head.t(), 0.0, &mut out, head_rows);
            theta.push(out);
        }
        let finest = n.trailing_zeros() as usize - 1;
        let options = minfunc_options();
        for scale in coarsest..=finest {
            let width = 1usize << scale;
            // x0 = theta.ravel(order="F"): channel after channel, each column-major
            let mut x0 = vec![0.0; 2 * width * width];
            for k in 0..2 {
                for i in 0..width {
                    for j in 0..width {
                        x0[k * width * width + i + j * width] = theta[k][i * width + j];
                    }
                }
            }
            let mut objective =
                Objective::new(n, scale, eta, &m, &s0, &s1, &level_mask.data, &level_vartheta.data, mode);
            let mut function = |x: &[f64], g: &mut [f64]| objective.evaluate(x, g);
            let result = minfunc(&mut function, &x0, &options)?;
            let padded = 2 * width;
            let mut next: Vec<Vec<f64>> = vec![vec![0.0; padded * padded]; 2];
            for k in 0..2 {
                for i in 0..width {
                    for j in 0..width {
                        next[k][i * padded + j] = result.x[k * width * width + i + j * width];
                    }
                }
            }
            theta = next;
            minimization = Some(result);
        }
        let inverse = MatRef::new(&m.fw_inv, n, n);
        for k in 0..2 {
            let mut tmp = vec![0.0; n * n];
            gemm(1.0, inverse, MatRef::new(&theta[k], n, n), 0.0, &mut tmp, n);
            let mut out = vec![0.0; n * n];
            gemm(1.0, MatRef::new(&tmp, n, n), inverse.t(), 0.0, &mut out, n);
            if !(fill && level > 1) {
                for (v, &mk) in out.iter_mut().zip(&level_mask.data) {
                    *v *= mk;
                }
            }
            velocity[k] = out;
        }
        if let Some((a, b)) = median {
            for k in 0..2 {
                velocity[k] = median_filter_reflect(&velocity[k], n, n, a, b);
            }
        }
        if fill && level > 1 {
            fill_under_mask(&mut velocity, &level_mask.data, n, n);
        }
        coarsest = finest;
        vsize = n;
        last_level = Some((s0, s1, n));
    }
    let (s0, s1, n) = last_level.ok_or("no pyramid level")?;
    let (level_mask, level_vartheta) = (&pyramids[2][0], &pyramids[3][0]);
    let half: Vec<Vec<f64>> = (0..2).map(|k| velocity[k].iter().map(|v| v / 2.0).collect()).collect();
    let (mut forward, mut reverse) = (vec![0.0; n * n], vec![0.0; n * n]);
    s0.warp(mode, &half[0], &half[1], 1.0, n, n, &mut forward);
    s1.warp(mode, &half[0], &half[1], -1.0, n, n, &mut reverse);
    let eta_squared = eta * eta;
    let alpha: Vec<f64> = (0..n * n)
        .map(|idx| {
            let residual = (forward[idx] - reverse[idx]) * level_mask.data[idx];
            let vartheta = level_vartheta.data[idx];
            vartheta * (eta / 2.0 + (eta_squared / 4.0 + residual * residual / (2.0 * vartheta)).sqrt())
        })
        .collect();
    let minimization = minimization.ok_or("no minimization ran")?;
    Ok(PatchResult { velocity, alpha, iterations: minimization.iterations, func_count: minimization.func_count })
}

fn upsample2(values: &[f64]) -> Vec<f64> {
    let mut result = vec![0.0; 2 * values.len()];
    for (k, &v) in values.iter().enumerate() {
        result[2 * k] = v;
    }
    result
}

/// The overlap between neighbouring patches, spread as evenly as possible (`upsample` lines of RunMain).
fn overlaps(count: usize, total: usize) -> Vec<f64> {
    if count == 1 {
        return vec![0.0];
    }
    let remainder = total % (count - 1);
    let base = (total - remainder) as f64 / (count - 1) as f64;
    let mut overlap: Vec<f64> = vec![base; count - 1];
    for v in overlap.iter_mut().take(remainder) {
        *v += 1.0;
    }
    let half = (count - 1).div_ceil(2); // ceil((count - 1) / 2)
    let first = upsample2(&overlap[..half]);
    let mut second = vec![0.0];
    second.extend(upsample2(&overlap[half - 1..]));
    let mut out: Vec<f64> = (0..count - 1).map(|k| first[k] + second[k]).collect();
    out.push(0.0);
    out
}

fn patch_count(length: usize, patch: usize) -> usize {
    let mut count = length.div_ceil(patch);
    let threshold = (0.15 * patch as f64).max(34.0);
    while count > 1 && ((count * patch - length) as f64 / (count - 1) as f64) < threshold {
        count += 1;
    }
    count
}

pub struct RunMainOutput {
    /// Horizontal velocity `u` and vertical velocity `v` (px per frame, positive right and down), `height x width`.
    pub u: Vec<f64>,
    pub v: Vec<f64>,
    /// 1 where the pixel is valid, 0 where masked (`height x width`).
    pub typevector: Vec<f64>,
    pub warnings: Vec<String>,
    /// (iterations, function evaluations) of each patch's last scale, in the order the patches were solved: what the
    /// optimizer's discrete decisions came to, for comparing two engines.
    pub patch_stats: Vec<(usize, usize)>,
}

/// `RunMain_DatasetProc.m`: wOFV over a region of interest, split in overlapping square patches of `patch_size` that
/// are blended with a Nuttall window. `i0_org`/`i1_org` are `rows x cols` images scaled to 0..1, `mask` is true where
/// no vectors are wanted (PIVlab's convention) and has the size of the images, `roirect` is (x, y, width, height),
/// one-based. `vartheta` is `vartheta_shape` (height x width) and, as in the Python port, is indexed with the patch's
/// position inside the cropped region.
#[allow(clippy::too_many_arguments)]
pub fn run_main(
    i0_org: &[f64],
    i1_org: &[f64],
    mask: &[bool],
    rows_total: usize,
    cols_total: usize,
    roirect: (usize, usize, usize, usize),
    eta: f64,
    vartheta: &[f64],
    vartheta_cols: usize,
    median: Option<(usize, usize)>,
    pyramid_levels: usize,
    patch_size: usize,
    fill: bool,
    mode: Evaluator,
) -> Result<RunMainOutput, String> {
    let patch = patch_size.min(2048);
    let (x0, y0, width, height) = roirect;
    if x0 < 1 || y0 < 1 || y0 - 1 + height > rows_total || x0 - 1 + width > cols_total {
        return Err("The region of interest is outside the images".into());
    }
    let crop_region = |source: &[f64]| -> Vec<f64> {
        let mut out = Vec::with_capacity(height * width);
        for i in 0..height {
            let start = (y0 - 1 + i) * cols_total + x0 - 1;
            out.extend_from_slice(&source[start..start + width]);
        }
        out
    };
    let i0 = crop_region(i0_org);
    let i1 = crop_region(i1_org);
    let mut valid = Vec::with_capacity(height * width);
    for i in 0..height {
        let start = (y0 - 1 + i) * cols_total + x0 - 1;
        valid.extend(mask[start..start + width].iter().map(|&m| !m));
    }
    let typevector: Vec<f64> = valid.iter().map(|&v| if v { 1.0 } else { 0.0 }).collect();
    let valid_rows: Vec<usize> =
        (0..height).filter(|&i| valid[i * width..(i + 1) * width].iter().any(|&v| v)).map(|i| i + 1).collect();
    let valid_columns: Vec<usize> =
        (0..width).filter(|&j| (0..height).any(|i| valid[i * width + j])).map(|j| j + 1).collect();
    if valid_rows.is_empty() {
        return Err("The mask leaves no pixel to analyse".into());
    }
    let mut xlims = [valid_rows[0] as i64, *valid_rows.last().unwrap() as i64];
    let mut ylims = [valid_columns[0] as i64, *valid_columns.last().unwrap() as i64];
    let (rows_n, columns_n) = (height, width);
    let patch_i = patch as i64;

    let count_x = patch_count(rows_n, patch);
    let count_y = patch_count(columns_n, patch);
    if xlims[1] - xlims[0] + 1 < patch_i {
        if xlims[0] > rows_n as i64 - patch_i + 1 {
            xlims = [rows_n as i64 - patch_i + 1, rows_n as i64];
        } else if xlims[1] < patch_i {
            xlims = [1, patch_i];
        } else {
            let center = ((xlims[0] + xlims[1]) as f64 / 2.0).floor() as i64;
            xlims = [center - patch_i / 2 + 1, center + patch_i / 2];
        }
        if ylims[0] > columns_n as i64 - patch_i + 1 {
            ylims = [columns_n as i64 - patch_i + 1, columns_n as i64];
        } else if ylims[1] < patch_i {
            ylims = [1, patch_i];
        } else {
            let center = ((ylims[0] + ylims[1]) as f64 / 2.0).floor() as i64;
            ylims = [center - patch_i / 2 + 1, center + patch_i / 2];
        }
    }
    if xlims[0] < 1 || ylims[0] < 1 || xlims[1] > rows_n as i64 || ylims[1] > columns_n as i64 {
        return Err("The patch does not fit the region of interest".into());
    }

    let (crop_rows, crop_cols) = ((xlims[1] - xlims[0] + 1) as usize, (ylims[1] - ylims[0] + 1) as usize);
    let crop = |source: &[f64]| -> Vec<f64> {
        let mut out = Vec::with_capacity(crop_rows * crop_cols);
        for i in 0..crop_rows {
            let start = (xlims[0] as usize - 1 + i) * columns_n + ylims[0] as usize - 1;
            out.extend_from_slice(&source[start..start + crop_cols]);
        }
        out
    };
    let (i0, i1) = (crop(&i0), crop(&i1));
    let valid_f: Vec<f64> = {
        let mut out = Vec::with_capacity(crop_rows * crop_cols);
        for i in 0..crop_rows {
            let start = (xlims[0] as usize - 1 + i) * columns_n + ylims[0] as usize - 1;
            out.extend(valid[start..start + crop_cols].iter().map(|&v| if v { 1.0 } else { 0.0 }));
        }
        out
    };
    let total_x = (count_x * patch) as i64 - crop_rows as i64;
    let total_y = (count_y * patch) as i64 - crop_cols as i64;
    if total_x < 0 || total_y < 0 {
        return Err("The specified subdomains do not cover the entire domain".into());
    }
    let mut warnings = Vec::new();
    let threshold = (0.15 * patch as f64).max(34.0);
    for (total, count, axis) in [(total_x, count_x, "x"), (total_y, count_y, "y")] {
        if count > 1 && (total as f64 / (count - 1) as f64) < threshold {
            warnings.push(format!(
                "There may not be enough subdomains in the {axis}-direction. Artifacts from edges may be visible."
            ));
        }
    }
    let overlap_x = overlaps(count_x, total_x as usize);
    let overlap_y = overlaps(count_y, total_y as usize);

    let nut = nuttall(patch);
    let mut inverse_window = vec![0.0; crop_rows * crop_cols];
    let mut flow = [vec![0.0; crop_rows * crop_cols], vec![0.0; crop_rows * crop_cols]];
    let mut upper = [1.0f64, 1.0f64];
    let mut patch_stats = Vec::with_capacity(count_x * count_y);
    for k in 0..count_x {
        upper[1] = 1.0;
        for j in 0..count_y {
            let (r0, c0) = (upper[0] as usize - 1, upper[1] as usize - 1);
            if r0 + patch > crop_rows || c0 + patch > crop_cols {
                return Err("A patch falls outside the cropped region".into());
            }
            let take = |source: &[f64], cols: usize| -> Vec<f64> {
                let mut out = Vec::with_capacity(patch * patch);
                for a in 0..patch {
                    out.extend_from_slice(&source[(r0 + a) * cols + c0..(r0 + a) * cols + c0 + patch]);
                }
                out
            };
            let (p0, p1, pm) = (take(&i0, crop_cols), take(&i1, crop_cols), take(&valid_f, crop_cols));
            if r0 + patch > vartheta.len() / vartheta_cols || c0 + patch > vartheta_cols {
                return Err("vartheta is smaller than a patch".into());
            }
            let pv = take(vartheta, vartheta_cols);
            let result = solve_patch(&p0, &p1, eta, &pv, &pm, patch, pyramid_levels, median, fill, mode)?;
            patch_stats.push((result.iterations, result.func_count));
            for a in 0..patch {
                for b in 0..patch {
                    let wgt = nut[a] * nut[b];
                    let idx = (r0 + a) * crop_cols + c0 + b;
                    flow[0][idx] += result.velocity[0][a * patch + b] * wgt;
                    flow[1][idx] += result.velocity[1][a * patch + b] * wgt;
                    inverse_window[idx] += wgt;
                }
            }
            upper[1] += patch as f64 - overlap_y[j];
        }
        upper[0] += patch as f64 - overlap_x[k];
    }
    for k in 0..2 {
        for (v, w) in flow[k].iter_mut().zip(&inverse_window) {
            *v /= w;
        }
    }
    // pad back to the region of interest with zeros
    let mut u = vec![0.0; height * width];
    let mut v = vec![0.0; height * width];
    for i in 0..crop_rows {
        for j in 0..crop_cols {
            let dst = (xlims[0] as usize - 1 + i) * width + ylims[0] as usize - 1 + j;
            v[dst] = flow[0][i * crop_cols + j];
            u[dst] = flow[1][i * crop_cols + j];
        }
    }
    Ok(RunMainOutput { u, v, typevector, warnings, patch_stats })
}
