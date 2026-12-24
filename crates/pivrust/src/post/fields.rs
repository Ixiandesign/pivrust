//! Post-PIV fields: temporal statistics, the derived spatial maps, the MAD outlier mask
//! for the shear-rate field and the per-pair statistics of a whole stack.
//!
//! Matrices are row-major `rows x cols`. The arithmetic keeps the NumPy expressions' order.

use crate::numerics::filters::median_filter_reflect;
use crate::numerics::stats::{median, quantile_hazen};
use rayon::prelude::*;

/// Welford's running mean, variance sum and count over a stack, the same updates as `_welford_stack`.
pub struct Welford {
    pub count: Vec<i64>,
    pub mean: Vec<f64>,
    pub m2: Vec<f64>,
}

impl Welford {
    pub fn new(size: usize) -> Self {
        Self { count: vec![0; size], mean: vec![0.0; size], m2: vec![0.0; size] }
    }

    /// Add one frame (non-finite values are skipped).
    pub fn add(&mut self, frame: &[f64]) {
        for (k, &x) in frame.iter().enumerate() {
            if !x.is_finite() {
                continue;
            }
            let c_new = self.count[k] + 1;
            let delta = x - self.mean[k];
            let mean_new = self.mean[k] + delta / c_new as f64;
            let delta2 = x - mean_new;
            self.mean[k] = mean_new;
            self.m2[k] += delta * delta2;
            self.count[k] = c_new;
        }
    }

    /// (mean, variance, count) with NaN where fewer than `at_least` values were seen.
    pub fn finish(&self, at_least: i64, ddof: i64) -> (Vec<f64>, Vec<f64>) {
        let n = self.count.len();
        let mut mean = vec![f64::NAN; n];
        let mut var = vec![f64::NAN; n];
        for k in 0..n {
            if self.count[k] >= at_least {
                mean[k] = self.mean[k];
                let denominator = (self.count[k] - ddof).max(1);
                var[k] = if self.count[k] > ddof { self.m2[k] / denominator as f64 } else { 0.0 };
            }
        }
        (mean, var)
    }
}

/// `np.gradient(a, dy, dx)` of a `rows x cols` array: central differences inside, one-sided at the edges. Returns
/// (d/dy, d/dx). An axis of length one gives zeros (NumPy refuses; the Python port never gets there).
pub fn gradient(a: &[f64], rows: usize, cols: usize, dy: f64, dx: f64) -> (Vec<f64>, Vec<f64>) {
    let mut d_dy = vec![0.0; rows * cols];
    let mut d_dx = vec![0.0; rows * cols];
    gradient_into(a, rows, cols, dy, dx, &mut d_dy, &mut d_dx);
    (d_dy, d_dx)
}

/// [`gradient`] into zeroed buffers of the same length.
fn gradient_into(a: &[f64], rows: usize, cols: usize, dy: f64, dx: f64, d_dy: &mut [f64], d_dx: &mut [f64]) {
    if rows >= 2 {
        for j in 0..cols {
            d_dy[j] = (a[cols + j] - a[j]) / dy;
            d_dy[(rows - 1) * cols + j] = (a[(rows - 1) * cols + j] - a[(rows - 2) * cols + j]) / dy;
        }
        for i in 1..rows.saturating_sub(1) {
            for j in 0..cols {
                d_dy[i * cols + j] = (a[(i + 1) * cols + j] - a[(i - 1) * cols + j]) / (2.0 * dy);
            }
        }
    }
    if cols >= 2 {
        for i in 0..rows {
            let row = &a[i * cols..(i + 1) * cols];
            d_dx[i * cols] = (row[1] - row[0]) / dx;
            d_dx[i * cols + cols - 1] = (row[cols - 1] - row[cols - 2]) / dx;
            for j in 1..cols.saturating_sub(1) {
                d_dx[i * cols + j] = (row[j + 1] - row[j - 1]) / (2.0 * dx);
            }
        }
    }
}

/// The maps `derived_fields` returns, each `rows x cols`.
pub struct Derived {
    pub u: Vec<f64>,
    pub v: Vec<f64>,
    pub speed: Vec<f64>,
    pub shear_rate: Vec<f64>,
    pub strain_rate: Vec<f64>,
    pub vorticity: Vec<f64>,
    pub divergence: Vec<f64>,
    pub q_criterion: Vec<f64>,
    pub angle_deg: Vec<f64>,
}

/// `derived_fields` without nearest-neighbour filling (`fill_under_mask=False`) and with `u`, `v` already inpainted and
/// smoothed if those were asked for. `u`, `v` are in px/frame.
#[allow(clippy::too_many_arguments)]
pub fn derived_fields(
    u: &[f64],
    v: &[f64],
    rows: usize,
    cols: usize,
    fps: f64,
    pixel_size_m: f64,
    subtr_u: f64,
    subtr_v: f64,
    dx_px: f64,
    dy_px: f64,
) -> Derived {
    let to_m_s = pixel_size_m * fps;
    let u_cal: Vec<f64> = u.iter().map(|&x| x * to_m_s - subtr_u).collect();
    let v_cal: Vec<f64> = v.iter().map(|&x| x * to_m_s - subtr_v).collect();
    let dx = dx_px * pixel_size_m;
    let dy = dy_px * pixel_size_m;
    let (du_dy, du_dx) = gradient(&u_cal, rows, cols, dy, dx);
    let (dv_dy, dv_dx) = gradient(&v_cal, rows, cols, dy, dx);
    let n = rows * cols;
    let mut out = Derived {
        u: Vec::new(),
        v: Vec::new(),
        speed: Vec::with_capacity(n),
        shear_rate: Vec::with_capacity(n),
        strain_rate: Vec::with_capacity(n),
        vorticity: Vec::with_capacity(n),
        divergence: Vec::with_capacity(n),
        q_criterion: Vec::with_capacity(n),
        angle_deg: Vec::with_capacity(n),
    };
    for k in 0..n {
        let (dxx, dyy) = (du_dx[k], dv_dy[k]);
        let dxy = 0.5 * (du_dy[k] + dv_dx[k]);
        out.shear_rate.push((2.0 * (dxx * dxx + dyy * dyy + 2.0 * dxy * dxy)).sqrt());
        out.strain_rate.push(du_dx[k] - dv_dy[k]);
        out.vorticity.push(du_dy[k] - dv_dx[k]);
        out.divergence.push(du_dx[k] + dv_dy[k]);
        let rotation = dv_dx[k] - du_dy[k];
        out.q_criterion
            .push(0.5 * (0.5 * rotation * rotation - du_dx[k] * du_dx[k] - dv_dy[k] * dv_dy[k] - 2.0 * dxy * dxy));
        out.speed.push(u_cal[k].hypot(v_cal[k]));
        out.angle_deg.push(v_cal[k].atan2(u_cal[k]).to_degrees());
    }
    out.u = u_cal;
    out.v = v_cal;
    out
}

/// `sr_outlier_mask`: cells whose residual from a `window x window` symmetric median exceeds `k` robust standard
/// deviations of the residuals; non-finite cells are never flagged.
pub fn sr_outlier_mask(field: &[f64], rows: usize, cols: usize, k: f64, window: usize) -> Vec<bool> {
    let boundary_nan: Vec<bool> = field.iter().map(|v| !v.is_finite()).collect();
    if boundary_nan.iter().all(|&b| b) {
        return vec![false; field.len()];
    }
    let finite: Vec<f64> = field.iter().copied().filter(|v| v.is_finite()).collect();
    let fill = median(&finite);
    let filled: Vec<f64> = field.iter().zip(&boundary_nan).map(|(&v, &b)| if b { fill } else { v }).collect();
    let smooth = median_filter_reflect(&filled, rows, cols, window, window);
    let residual: Vec<f64> = filled.iter().zip(&smooth).map(|(a, b)| (a - b).abs()).collect();
    let field_range = (quantile_hazen(&finite, 0.98) - quantile_hazen(&finite, 0.02)).max(1.0);
    let res_scale = (median(&residual) * 1.4826).max(0.02 * field_range);
    residual.iter().zip(&boundary_nan).map(|(&r, &b)| !b && r > k * res_scale).collect()
}

/// What `batch_derived_stats` returns, each `rows x cols`.
pub struct BatchStats {
    pub mean_u_px: Vec<f64>,
    pub mean_v_px: Vec<f64>,
    pub std_u_px: Vec<f64>,
    pub std_v_px: Vec<f64>,
    pub true_speed_mean: Vec<f64>,
    pub true_speed_std: Vec<f64>,
    pub true_sr_mean: Vec<f64>,
    pub true_sr_std: Vec<f64>,
    pub true_strain_mean: Vec<f64>,
    pub true_vort_mean: Vec<f64>,
    pub valid_count: Vec<i64>,
}

struct Running {
    mean: Vec<f64>,
    m2: Vec<f64>,
}

impl Running {
    fn new(n: usize) -> Self {
        Self { mean: vec![0.0; n], m2: vec![0.0; n] }
    }

    /// The CPU path's `_cpu_welford`: the count each value is added with is the *shared* running count `count`, which the
    /// caller advances for the first quantity of a group only (as the reference implementation does).
    fn add(&mut self, values: &[f64], count: &[i64], with_m2: bool) {
        for (k, &x) in values.iter().enumerate() {
            if !x.is_finite() {
                continue;
            }
            let c_new = count[k] + 1;
            let delta = x - self.mean[k];
            let m_new = self.mean[k] + delta / c_new as f64;
            self.mean[k] = m_new;
            if with_m2 {
                self.m2[k] += delta * (x - m_new);
            }
        }
    }
}

fn advance(count: &mut [i64], values: &[f64]) {
    for (c, &x) in count.iter_mut().zip(values) {
        if x.is_finite() {
            *c += 1;
        }
    }
}

/// Rows of one band of [`batch_derived_stats`]: its buffers and running sums stay in a core's cache.
const BAND: usize = 16;

/// `batch_derived_stats` on the CPU: temporal velocity statistics and the statistics of the *true* per-pair derived
/// quantities (speed, shear rate, strain rate, vorticity) of a stack of `pairs` fields.
///
/// The statistics of a pixel depend only on its own history, so bands of rows are accumulated in parallel; the result
/// does not depend on the number of threads.
#[allow(clippy::too_many_arguments)]
pub fn batch_derived_stats<T: Copy + Into<f64> + Sync>(
    u_stack: &[T],
    v_stack: &[T],
    pairs: usize,
    rows: usize,
    cols: usize,
    fps: f64,
    pixel_size_m: f64,
    subtr_u: f64,
    subtr_v: f64,
    dx_px: f64,
    dy_px: f64,
    at_least: Option<usize>,
) -> BatchStats {
    let at_least = at_least.unwrap_or(pairs.div_ceil(2)) as i64;
    let to_m_s = pixel_size_m * fps;
    let dx = dx_px * pixel_size_m;
    let dy = dy_px * pixel_size_m;
    let band = |first: usize| -> BatchStats {
        let last = (first + BAND).min(rows);
        // the rows a gradient inside the band reads
        let (low, high) = (first.saturating_sub(1), (last + 1).min(rows));
        let (n, wide, held) = ((last - first) * cols, (high - low) * cols, (first - low) * cols);
        let mut vel_count = vec![0i64; n];
        let mut grad_count = vec![0i64; n];
        let (mut u_run, mut v_run, mut s_run) = (Running::new(n), Running::new(n), Running::new(n));
        let (mut sr_run, mut strain_run, mut vort_run) = (Running::new(n), Running::new(n), Running::new(n));
        let (mut u_wide, mut v_wide) = (vec![0.0; wide], vec![0.0; wide]);
        let (mut du_dy, mut du_dx, mut dv_dy, mut dv_dx) =
            (vec![0.0; wide], vec![0.0; wide], vec![0.0; wide], vec![0.0; wide]);
        let (mut speed, mut sr, mut strain, mut vort) = (vec![0.0; n], vec![0.0; n], vec![0.0; n], vec![0.0; n]);
        for p in 0..pairs {
            let at = p * rows * cols + low * cols;
            for (out, &x) in u_wide.iter_mut().zip(&u_stack[at..at + wide]) {
                *out = x.into() * to_m_s - subtr_u;
            }
            for (out, &x) in v_wide.iter_mut().zip(&v_stack[at..at + wide]) {
                *out = x.into() * to_m_s - subtr_v;
            }
            let (ub, vb) = (&u_wide[held..held + n], &v_wide[held..held + n]);
            for ((s, a), b) in speed.iter_mut().zip(ub).zip(vb) {
                *s = a.hypot(*b);
            }
            gradient_into(&u_wide, high - low, cols, dy, dx, &mut du_dy, &mut du_dx);
            gradient_into(&v_wide, high - low, cols, dy, dx, &mut dv_dy, &mut dv_dx);
            for k in 0..n {
                let w = held + k;
                let dxy = 0.5 * (du_dy[w] + dv_dx[w]);
                sr[k] = (2.0 * (du_dx[w] * du_dx[w] + dv_dy[w] * dv_dy[w] + 2.0 * dxy * dxy)).sqrt();
                strain[k] = du_dx[w] - dv_dy[w];
                vort[k] = du_dy[w] - dv_dx[w];
            }
            u_run.add(ub, &vel_count, true);
            v_run.add(vb, &vel_count, true);
            s_run.add(&speed, &vel_count, true);
            advance(&mut vel_count, ub);
            sr_run.add(&sr, &grad_count, true);
            strain_run.add(&strain, &grad_count, false);
            vort_run.add(&vort, &grad_count, false);
            advance(&mut grad_count, &sr);
        }
        let finish = |run: &Running, count: &[i64], with_std: bool| -> (Vec<f64>, Vec<f64>) {
            let mut mean = vec![f64::NAN; n];
            let mut std = vec![f64::NAN; n];
            for k in 0..n {
                if count[k] >= at_least {
                    mean[k] = run.mean[k];
                    if with_std {
                        let denominator = (count[k] - 1).max(1);
                        let var = if count[k] > 1 { run.m2[k] / denominator as f64 } else { 0.0 };
                        std[k] = var.sqrt();
                    }
                }
            }
            (mean, std)
        };
        let (mean_u, std_u) = finish(&u_run, &vel_count, true);
        let (mean_v, std_v) = finish(&v_run, &vel_count, true);
        let (spd_mean, spd_std) = finish(&s_run, &vel_count, true);
        let (sr_mean, sr_std) = finish(&sr_run, &grad_count, true);
        let (strain_mean, _) = finish(&strain_run, &grad_count, false);
        let (vort_mean, _) = finish(&vort_run, &grad_count, false);
        let scale = |a: &[f64], offset: f64| -> Vec<f64> {
            a.iter().map(|&x| if to_m_s != 0.0 { (x + offset) / to_m_s } else { x }).collect()
        };
        BatchStats {
            mean_u_px: scale(&mean_u, subtr_u),
            mean_v_px: scale(&mean_v, subtr_v),
            std_u_px: scale(&std_u, 0.0),
            std_v_px: scale(&std_v, 0.0),
            true_speed_mean: spd_mean,
            true_speed_std: spd_std,
            true_sr_mean: sr_mean,
            true_sr_std: sr_std,
            true_strain_mean: strain_mean,
            true_vort_mean: vort_mean,
            valid_count: grad_count,
        }
    };
    let bands: Vec<BatchStats> = (0..rows.div_ceil(BAND)).into_par_iter().map(|b| band(b * BAND)).collect();
    let join = |of: fn(&BatchStats) -> &[f64]| -> Vec<f64> { bands.iter().flat_map(of).copied().collect() };
    BatchStats {
        mean_u_px: join(|b| &b.mean_u_px),
        mean_v_px: join(|b| &b.mean_v_px),
        std_u_px: join(|b| &b.std_u_px),
        std_v_px: join(|b| &b.std_v_px),
        true_speed_mean: join(|b| &b.true_speed_mean),
        true_speed_std: join(|b| &b.true_speed_std),
        true_sr_mean: join(|b| &b.true_sr_mean),
        true_sr_std: join(|b| &b.true_sr_std),
        true_strain_mean: join(|b| &b.true_strain_mean),
        true_vort_mean: join(|b| &b.true_vort_mean),
        valid_count: bands.iter().flat_map(|b| b.valid_count.iter().copied()).collect(),
    }
}

/// `temporal_mean_stdev` / `temporal_tke`: (mean, variance) of one component over a stack, NaN below the coverage.
pub fn temporal_statistics<T: Copy + Into<f64>>(
    stack: &[T],
    pairs: usize,
    size: usize,
    at_least: Option<usize>,
    ddof: i64,
) -> (Vec<f64>, Vec<f64>) {
    let at_least = at_least.unwrap_or(pairs.div_ceil(2)) as i64;
    let mut welford = Welford::new(size);
    let mut frame = vec![0.0f64; size];
    for p in 0..pairs {
        for (dst, &src) in frame.iter_mut().zip(&stack[p * size..(p + 1) * size]) {
            *dst = src.into();
        }
        welford.add(&frame);
    }
    welford.finish(at_least, ddof)
}

/// Apply [`sr_outlier_mask`] to many fields at once (one per thread).
pub fn sr_outlier_masks(fields: &[Vec<f64>], rows: usize, cols: usize, k: f64, window: usize) -> Vec<Vec<bool>> {
    fields.par_iter().map(|f| sr_outlier_mask(f, rows, cols, k, window)).collect()
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn gradient_matches_numpy_rules() {
        // f(i, j) = 2 i + 3 j + i j on a 3 x 4 grid
        let (rows, cols) = (3, 4);
        let a: Vec<f64> = (0..rows * cols)
            .map(|k| {
                let (i, j) = ((k / cols) as f64, (k % cols) as f64);
                2.0 * i + 3.0 * j + i * j
            })
            .collect();
        let (dy, dx) = gradient(&a, rows, cols, 1.0, 1.0);
        // d/dy = 2 + j everywhere (linear in i), d/dx = 3 + i
        for i in 0..rows {
            for j in 0..cols {
                assert!((dy[i * cols + j] - (2.0 + j as f64)).abs() < 1e-12);
                assert!((dx[i * cols + j] - (3.0 + i as f64)).abs() < 1e-12);
            }
        }
    }

    #[test]
    fn welford_mean_and_variance() {
        let mut w = Welford::new(1);
        for x in [1.0, 3.0, 5.0, 7.0] {
            w.add(&[x]);
        }
        let (mean, var) = w.finish(2, 1);
        assert_eq!(mean[0], 4.0);
        assert!((var[0] - 20.0 / 3.0).abs() < 1e-12);
    }

    #[test]
    fn mask_flags_a_spike() {
        let (rows, cols) = (20, 20);
        let mut f = vec![5.0; rows * cols]; // flat: every residual is zero but the spike's
        f[10 * cols + 10] = 500.0;
        let mask = sr_outlier_mask(&f, rows, cols, 3.0, 9);
        assert!(mask[10 * cols + 10]);
        assert_eq!(mask.iter().filter(|&&m| m).count(), 1);
    }
}
