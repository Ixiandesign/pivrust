//! Shear-zone integration: the change-point dynamic program, the Gaussian
//! shear-rate fits (on the SciPy-compatible trust-region least squares of `crate::numerics::trf`), the Merchant scalars, the
//! adiabatic and conductive thermal state, the per-path strain and temperature integration, Single Polyline, bilinear
//! `interp2`, the concave hull by Delaunay edge peeling and Field Analysis.
//!
//! The arithmetic keeps the order of the NumPy expressions, so the deterministic functions agree with Python to the
//! last bits (they differ only where a library function such as `exp` or `hypot` differs between NumPy and the C
//! runtime). The fits agree with SciPy to the tolerance of its own stopping tests; see `crate::numerics::trf`.
//! Where Python raises, the functions return `Err(message)`; the Python wrapper decides between `ValueError` and
//! falling back to the reference implementation.

use std::cmp::Ordering;
use std::collections::{BTreeSet, BinaryHeap, HashMap};

use crate::numerics::delaunay::{Delaunay, KdTree, OUTSIDE};
use crate::numerics::interp::interp;
use crate::numerics::sum::pairwise_sum;
use crate::numerics::trf::{self, Jac, LsqResult, Options, XScale};
use rayon::prelude::*;

use crate::post::extract::points_in_polygon;

/// Smallest divisor; keeps ratios finite.
pub const EPS: f64 = f64::EPSILON;
const SQRT2: f64 = std::f64::consts::SQRT_2;

// --- Python / NumPy scalar semantics -------------------------------------------------------------------------------------

/// Python's `max(a, b)`: `b` only if `b > a`.
#[inline]
fn py_max(a: f64, b: f64) -> f64 {
    if b > a {
        b
    } else {
        a
    }
}

/// Python's `min(a, b)`: `b` only if `b < a`.
#[inline]
fn py_min(a: f64, b: f64) -> f64 {
    if b < a {
        b
    } else {
        a
    }
}

/// `np.maximum(a, b)`: NaN propagates.
#[inline]
fn np_max(a: f64, b: f64) -> f64 {
    if a.is_nan() || b.is_nan() {
        f64::NAN
    } else if a >= b {
        a
    } else {
        b
    }
}

/// `int(np.floor(val + 0.5))`.
pub fn matlab_round(val: f64) -> i64 {
    (val + 0.5).floor() as i64
}

/// Properties of the workpiece. Density, heat capacity and conductivity vary linearly with the temperature in K: `slope
/// * T + int`.
#[derive(Clone, Debug)]
pub struct Material {
    /// Change of the density per K, in kg/(m³ K).
    pub rho_slope: f64,
    /// Density at 0 K, in kg/m³.
    pub rho_int: f64,
    /// Change of the heat capacity per K, in J/(kg K²).
    pub cp_slope: f64,
    /// Heat capacity at 0 K, in J/(kg K).
    pub cp_int: f64,
    /// Change of the conductivity per K, in W/(m K²).
    pub k_slope: f64,
    /// Conductivity at 0 K, in W/(m K).
    pub k_int: f64,
    /// Melting temperature in K.
    pub t_melt: f64,
    /// Temperature before the cut in K.
    pub t_init: f64,
}

impl Material {
    fn rho(&self, t: f64) -> f64 {
        self.rho_slope * t + self.rho_int
    }
    fn cp(&self, t: f64) -> f64 {
        self.cp_slope * t + self.cp_int
    }
    fn k(&self, t: f64) -> f64 {
        self.k_slope * t + self.k_int
    }
}

// --- find_changepoints -----------------------------------------------------------------------------------------------

/// `np.argmin` of a slice: the first NaN, else the first smallest value.
fn argmin(values: &[f64]) -> usize {
    let mut best = 0;
    for (i, &v) in values.iter().enumerate() {
        if v.is_nan() {
            return i;
        }
        if v < values[best] {
            best = i;
        }
    }
    best
}

/// `find_changepoints`: the exact L2 piecewise-constant-mean dynamic program with at most `max_changes` changes; the
/// 0-based start indices of the new segments.
pub fn find_changepoints(signal: &[f64], max_changes: i64) -> Vec<usize> {
    let mut y: Vec<f64> = signal.to_vec();
    if !y.iter().all(|v| v.is_finite()) {
        let idx: Vec<usize> = (0..y.len()).filter(|&i| y[i].is_finite()).collect();
        if idx.len() < 3 {
            return Vec::new();
        }
        let xp: Vec<f64> = idx.iter().map(|&i| i as f64).collect();
        let fp: Vec<f64> = idx.iter().map(|&i| y[i]).collect();
        y = (0..y.len()).map(|i| interp(i as f64, &xp, &fp)).collect();
    }
    let n = y.len();
    if max_changes < 1 || (n as i64) < max_changes + 1 {
        return Vec::new();
    }
    let max_changes = max_changes as usize;

    let mut p1 = vec![0.0; n + 1];
    let mut p2 = vec![0.0; n + 1];
    let (mut c1, mut c2) = (0.0, 0.0);
    for i in 0..n {
        c1 += y[i];
        c2 += y[i] * y[i];
        p1[i + 1] = c1;
        p2[i + 1] = c2;
    }
    // SSE of y[a:b], bit for bit the NumPy expression
    let sse = |a: usize, b: usize| -> f64 {
        if b <= a {
            return f64::INFINITY;
        }
        let len = (b - a) as f64;
        let s = p1[b] - p1[a];
        (p2[b] - p2[a]) - (s * s) / len.max(1.0)
    };

    let k_seg = max_changes + 1;
    let mut dp = vec![vec![f64::INFINITY; n + 1]; k_seg];
    let mut back = vec![vec![0usize; n + 1]; k_seg];
    for b in 1..=n {
        dp[0][b] = sse(0, b);
    }
    for m in 1..k_seg {
        for end in m + 1..=n {
            let costs: Vec<f64> = (m..end).map(|s| dp[m - 1][s] + sse(s, end)).collect();
            let best = argmin(&costs);
            dp[m][end] = costs[best];
            back[m][end] = m + best;
        }
    }
    let last: Vec<f64> = (0..k_seg).map(|m| dp[m][n]).collect();
    let best_m = argmin(&last);
    let mut pts = Vec::new();
    let mut cur = n;
    for m in (1..=best_m).rev() {
        let split = back[m][cur];
        pts.push(split);
        cur = split;
    }
    pts.reverse();
    pts
}

// --- Gaussian models ---------------------------------------------------------------------------------------------------

#[inline]
fn gauss1(x: f64, a1: f64, b1: f64, c1: f64) -> f64 {
    let z = (x - b1) / np_max(c1, 1e-15);
    a1 * (-(z * z)).exp()
}

#[inline]
fn skewgauss(x: f64, a: f64, b: f64, c1: f64, c2: f64) -> f64 {
    let c = if x <= b { np_max(c1, 1e-15) } else { np_max(c2, 1e-15) };
    let z = (x - b) / c;
    a * (-(z * z)).exp()
}

/// One row of `_gauss1_jac`.
#[inline]
fn gauss1_jac_row(x: f64, a1: f64, b1: f64, c1: f64) -> [f64; 3] {
    let c = py_max(c1, 1e-15);
    let z = (x - b1) / c;
    let e = (-z * z).exp();
    [e, a1 * e * (2.0 * z / c), a1 * e * (2.0 * z * z / c)]
}

/// A Gaussian fitted to a profile of the shear rate.
#[derive(Clone, Debug)]
pub struct FitResult {
    /// Centre.
    pub mu: f64,
    /// Mean standard deviation of the two sides.
    pub sigma: f64,
    /// Standard deviation before the centre.
    pub sigma_lo: f64,
    /// Standard deviation after the centre.
    pub sigma_hi: f64,
    /// All fitted parameters, in the order of the model.
    pub params: Vec<f64>,
}

/// What one `least_squares` call of a fit reported (for comparing with SciPy's `nfev`, `njev` and iterations).
#[derive(Clone, Debug)]
pub struct LsqSummary {
    /// Evaluations of the model.
    pub nfev: usize,
    /// Evaluations of its Jacobian.
    pub njev: usize,
    /// Iterations.
    pub nit: usize,
    /// Why it stopped, with the codes of SciPy.
    pub status: i32,
    /// Half the sum of squares at the end.
    pub cost: f64,
    /// The solution.
    pub x: Vec<f64>,
}

fn summarize(r: &LsqResult) -> LsqSummary {
    LsqSummary { nfev: r.nfev, njev: r.njev, nit: r.nit, status: r.status, cost: r.cost, x: r.x.clone() }
}

fn lsq_options(max_nfev: usize) -> Options {
    Options { x_scale: XScale::Jac, max_nfev: Some(max_nfev), ..Options::default() }
}

/// `fit_shear_profile(distance, sr_adj, mode=...)`: NaN pairs are dropped; the three modes `gauss1`, `gauss2`,
/// `skewgauss`.
pub fn fit_shear_profile(distance: &[f64], sr_adj: &[f64], mode: &str) -> Result<FitResult, String> {
    fit_shear_profile_traced(distance, sr_adj, mode).map(|r| r.0)
}

/// [`fit_shear_profile`] and the summary of every `least_squares` call it made, in order.
pub fn fit_shear_profile_traced(
    distance: &[f64],
    sr_adj: &[f64],
    mode: &str,
) -> Result<(FitResult, Vec<LsqSummary>), String> {
    if distance.len() != sr_adj.len() {
        return Err("fallback: distance and shear rate need the same length".into());
    }
    let (mut d, mut y) = (Vec::new(), Vec::new());
    for (&a, &b) in distance.iter().zip(sr_adj) {
        if a.is_finite() && b.is_finite() {
            d.push(a);
            y.push(b);
        }
    }
    if d.len() < 6 {
        return Err("Too few finite points to fit shear-rate profile.".into());
    }
    let m = d.len();
    let span = py_max(d[m - 1] - d[0], 1e-9);
    let mut i_max = 0;
    for i in 1..m {
        if y[i] > y[i_max] {
            i_max = i;
        }
    }
    let a0 = py_max(y[i_max], 1e-6);
    let b0 = d[i_max];
    let mode_l = mode.to_lowercase();
    let mut trace = Vec::new();

    if mode_l == "skewgauss" {
        let p0 = [a0, np_min_clip(b0, d[0], d[m - 1]), span / 6.0, span / 6.0];
        let lb = [0.0, d[0], 1e-12, 1e-12];
        let ub = [f64::INFINITY, d[m - 1], span, span];
        let mut fun = |p: &[f64], f: &mut [f64]| {
            for i in 0..m {
                f[i] = skewgauss(d[i], p[0], p[1], p[2], p[3]) - y[i];
            }
        };
        let res = trf::least_squares(&mut fun, Jac::TwoPoint, &p0, &lb, &ub, m, &lsq_options(400))?;
        trace.push(summarize(&res));
        let (c1, c2) = (res.x[2], res.x[3]);
        let s_lo = c1 / SQRT2;
        let s_hi = c2 / SQRT2;
        let fit = FitResult {
            mu: res.x[1],
            sigma: 0.5 * (s_lo + s_hi),
            sigma_lo: s_lo,
            sigma_hi: s_hi,
            params: res.x.clone(),
        };
        return Ok((fit, trace));
    }

    // the half-maximum width estimate shared by gauss1 and gauss2
    let half_width = |floor_div: f64| -> f64 {
        let first = (0..m).find(|&i| y[i] >= 0.5 * a0);
        let last = (0..m).rev().find(|&i| y[i] >= 0.5 * a0);
        let w = match (first, last) {
            (Some(f), Some(l)) => d[l] - d[f],
            _ => span / 8.0,
        };
        py_max(w, span / floor_div)
    };

    if mode_l == "gauss1" {
        let w_est = half_width(50.0);
        let p0 = [a0, b0, w_est / 1.665];
        let lb = [0.0, d[0] - span, 1e-12];
        let ub = [f64::INFINITY, d[m - 1] + span, 5.0 * span];
        let res = fit_gauss1(&d, &y, &p0, &lb, &ub, 300)?;
        trace.push(summarize(&res));
        let sig = res.x[2] / SQRT2;
        let fit = FitResult { mu: res.x[1], sigma: sig, sigma_lo: sig, sigma_hi: sig, params: res.x.clone() };
        return Ok((fit, trace));
    }

    if mode_l == "gauss2" {
        let w_est = half_width(40.0);
        let c_est = py_max(w_est / 1.665, span / 60.0);
        let r1 = fit_gauss1(
            &d,
            &y,
            &[a0, b0, c_est],
            &[0.0, d[0] - span, 1e-12],
            &[f64::INFINITY, d[m - 1] + span, 5.0 * span],
            200,
        )?;
        trace.push(summarize(&r1));
        let resid1: Vec<f64> = (0..m).map(|i| y[i] - gauss1(d[i], r1.x[0], r1.x[1], r1.x[2])).collect();
        let mut i_res = 0;
        for i in 1..m {
            if resid1[i] > resid1[i_res] {
                i_res = i;
            }
        }
        let a2_seed = py_max(resid1[i_res], 0.2 * a0);
        let b2_seed = d[i_res];

        let starts = [
            [r1.x[0], r1.x[1], r1.x[2], a2_seed, b2_seed, c_est],
            [0.6 * a0, b0 - 0.35 * c_est, c_est, 0.6 * a0, b0 + 0.35 * c_est, c_est],
            [0.8 * a0, b0, 0.6 * c_est, 0.3 * a0, b0, 1.8 * c_est],
        ];
        let lb = [0.0, d[0] - span, 1e-12, 0.0, d[0] - span, 1e-12];
        let ub = [f64::INFINITY, d[m - 1] + span, 5.0 * span, f64::INFINITY, d[m - 1] + span, 5.0 * span];
        let mut best: Option<LsqResult> = None;
        for p0 in starts {
            let mut p0_c = p0;
            for k in 0..6 {
                // np.clip(p0, lb + 1e-15, ub - 1e-15)
                let lo = lb[k] + 1e-15;
                let hi = ub[k] - 1e-15;
                let v = np_max(p0[k], lo);
                p0_c[k] = if v.is_nan() || hi.is_nan() {
                    f64::NAN
                } else if hi < v {
                    hi
                } else {
                    v
                };
            }
            let mut fun = |p: &[f64], f: &mut [f64]| {
                for i in 0..m {
                    f[i] = gauss1(d[i], p[0], p[1], p[2]) + gauss1(d[i], p[3], p[4], p[5]) - y[i];
                }
            };
            let mut jac = |p: &[f64], j: &mut [f64]| {
                for i in 0..m {
                    let r1 = gauss1_jac_row(d[i], p[0], p[1], p[2]);
                    let r2 = gauss1_jac_row(d[i], p[3], p[4], p[5]);
                    j[i * 6..i * 6 + 3].copy_from_slice(&r1);
                    j[i * 6 + 3..i * 6 + 6].copy_from_slice(&r2);
                }
            };
            let cand = trf::least_squares(&mut fun, Jac::Analytic(&mut jac), &p0_c, &lb, &ub, m, &lsq_options(300))?;
            trace.push(summarize(&cand));
            if best.as_ref().is_none_or(|b| cand.cost < b.cost) {
                best = Some(cand);
            }
        }
        let best = best.expect("three starts");
        let (a1, b1, c1, a2, b2, c2) = (best.x[0], best.x[1], best.x[2], best.x[3], best.x[4], best.x[5]);
        let (w1, w2) = (a1.abs(), a2.abs());
        let wg = w1 + w2;
        if wg <= 0.0 {
            return Err("Gauss2 fit collapsed to zero amplitude.".into());
        }
        let mu = (w1 * b1 + w2 * b2) / wg;
        let s1 = c1 / SQRT2;
        let s2 = c2 / SQRT2;
        let db1 = b1 - mu;
        let db2 = b2 - mu;
        let sigma = ((w1 * (s1 * s1 + db1 * db1) + w2 * (s2 * s2 + db2 * db2)) / wg).sqrt();
        let fit = FitResult { mu, sigma, sigma_lo: sigma, sigma_hi: sigma, params: best.x.clone() };
        return Ok((fit, trace));
    }

    Err(format!("Unsupported fit mode '{mode}'"))
}

/// `np.clip(v, lo, hi)`.
fn np_min_clip(v: f64, lo: f64, hi: f64) -> f64 {
    let a = np_max(v, lo);
    if a.is_nan() || hi.is_nan() {
        f64::NAN
    } else if hi < a {
        hi
    } else {
        a
    }
}

fn fit_gauss1(
    d: &[f64],
    y: &[f64],
    p0: &[f64; 3],
    lb: &[f64; 3],
    ub: &[f64; 3],
    max_nfev: usize,
) -> Result<LsqResult, String> {
    let m = d.len();
    let mut fun = |p: &[f64], f: &mut [f64]| {
        for i in 0..m {
            f[i] = gauss1(d[i], p[0], p[1], p[2]) - y[i];
        }
    };
    let mut jac = |p: &[f64], j: &mut [f64]| {
        for i in 0..m {
            let row = gauss1_jac_row(d[i], p[0], p[1], p[2]);
            j[i * 3..i * 3 + 3].copy_from_slice(&row);
        }
    };
    trf::least_squares(&mut fun, Jac::Analytic(&mut jac), p0, lb, ub, m, &lsq_options(max_nfev))
}

/// A single `least_squares` fit of one model from a given start (a test hook: the same call SciPy gets in Python).
/// `model` is `gauss1`, `gauss2` or `skewgauss` (finite differences for the last, the analytic Jacobian otherwise).
pub fn lsq_fit(
    model: &str,
    d: &[f64],
    y: &[f64],
    p0: &[f64],
    lb: &[f64],
    ub: &[f64],
    max_nfev: usize,
) -> Result<LsqSummary, String> {
    let m = d.len();
    let res = match model {
        "gauss1" => {
            let (p0, lb, ub) = ([p0[0], p0[1], p0[2]], [lb[0], lb[1], lb[2]], [ub[0], ub[1], ub[2]]);
            fit_gauss1(d, y, &p0, &lb, &ub, max_nfev)?
        }
        "gauss2" => {
            let mut fun = |p: &[f64], f: &mut [f64]| {
                for i in 0..m {
                    f[i] = gauss1(d[i], p[0], p[1], p[2]) + gauss1(d[i], p[3], p[4], p[5]) - y[i];
                }
            };
            let mut jac = |p: &[f64], j: &mut [f64]| {
                for i in 0..m {
                    let r1 = gauss1_jac_row(d[i], p[0], p[1], p[2]);
                    let r2 = gauss1_jac_row(d[i], p[3], p[4], p[5]);
                    j[i * 6..i * 6 + 3].copy_from_slice(&r1);
                    j[i * 6 + 3..i * 6 + 6].copy_from_slice(&r2);
                }
            };
            trf::least_squares(&mut fun, Jac::Analytic(&mut jac), p0, lb, ub, m, &lsq_options(max_nfev))?
        }
        "skewgauss" => {
            let mut fun = |p: &[f64], f: &mut [f64]| {
                for i in 0..m {
                    f[i] = skewgauss(d[i], p[0], p[1], p[2], p[3]) - y[i];
                }
            };
            trf::least_squares(&mut fun, Jac::TwoPoint, p0, lb, ub, m, &lsq_options(max_nfev))?
        }
        other => return Err(format!("unknown model {other}")),
    };
    Ok(summarize(&res))
}

// --- Merchant scalars and thermal state -----------------------------------------------------------------------------------

/// Mean forces and stresses on a single shear plane (Merchant 1945).
#[derive(Clone, Debug)]
pub struct MerchantScalars {
    /// Force along the shear plane in N.
    pub fs: f64,
    /// Area of the shear plane in m².
    pub area_s: f64,
    /// Shear stress in Pa.
    pub tau: f64,
    /// Mean shear strain.
    pub shear_strain: f64,
    /// Plastic work per volume in J/m³.
    pub plastic_work: f64,
    /// Shear force per uncut chip area in MPa.
    pub specific_shear_force: f64,
    /// Shear stress over shear rate in Pa s.
    pub dyn_viscosity: f64,
}

/// Mean forces and stresses on the shear plane: cutting force `fc` and feed force `ff` in N, shear angle `phi_deg`,
/// width of cut `w_m`, uncut chip thickness `h_m`, mean speed `v_avg` in m/s, thickness of the shear zone `ls_m` in m
/// and mean shear rate `gamma_dot_avg` in 1/s.
#[allow(clippy::too_many_arguments)]
pub fn compute_merchant_scalars(
    fc: f64,
    ff: f64,
    phi_deg: f64,
    w_m: f64,
    h_m: f64,
    v_avg: f64,
    ls_m: f64,
    gamma_dot_avg: f64,
) -> MerchantScalars {
    let phi_rad = phi_deg * (std::f64::consts::PI / 180.0);
    let fs = fc * phi_rad.cos() - ff * phi_rad.sin();
    let area_s = w_m * h_m / phi_rad.sin();
    let tau = fs / area_s;
    let shear_strain = gamma_dot_avg * ls_m / py_max(v_avg, EPS);
    let plastic_work = shear_strain * tau;
    let specific_shear_force = fs / py_max(w_m * h_m, EPS) * 1e-6;
    let dyn_viscosity = tau / py_max(gamma_dot_avg, EPS);
    MerchantScalars { fs, area_s, tau, shear_strain, plastic_work, specific_shear_force, dyn_viscosity }
}

/// `solve_thermal_state`: `(Tr, Ti, Pe)`.
pub fn solve_thermal_state(
    v_avg: f64,
    ls_m: f64,
    plastic_work: f64,
    material: &Material,
    tqc: f64,
    t_init: Option<f64>,
) -> (f64, f64, f64) {
    let t0 = t_init.unwrap_or(material.t_init);
    let mut t_iter = t0;
    let mut ti = t0;
    let mut tr = 0.0;
    let mut pe = 0.0;
    for it in 0..11 {
        let rho_i = material.rho(t_iter);
        let cp_i = material.cp(t_iter);
        let k_i = material.k(t_iter);
        pe = py_max(v_avg * ls_m * rho_i * cp_i / (4.0 * k_i), 1e-10);
        let ax = py_max(py_min(-0.151 * pe.ln() + 0.4617, 0.9), -0.9);
        let aw = (tqc * plastic_work) / (rho_i * cp_i) * (1.0 + ax);
        let ay = if pe >= 0.5 { (ax / (1.0 - ax)) * aw } else { 0.0 };
        if it == 0 {
            ti = py_max(ay, t0);
        }
        tr = aw;
        t_iter = aw + ay;
    }
    (tr, ti, pe)
}

// --- integrate_along_path --------------------------------------------------------------------------------------------------

/// `_resolve_mask_bounds`: `(start, end, mu)`.
fn resolve_mask_bounds(
    distance: &[f64],
    sr_adj: &[f64],
    mask_method: &str,
) -> Result<(usize, usize, Option<f64>), String> {
    let n = distance.len();
    let method = mask_method.to_lowercase();
    if method == "all" || n < 3 {
        return Ok((0, n - 1, None));
    }
    if method == "changepoints" {
        let ipts = find_changepoints(sr_adj, 2);
        if ipts.len() >= 2 {
            return Ok((ipts[0], ipts[1], None));
        }
        if ipts.len() == 1 {
            return Ok((ipts[0], n - 1, None));
        }
        return Ok((0, n - 1, None));
    }
    let n_std = match method.as_str() {
        "gauss2_1s" => 1.0,
        "gauss2_2s" => 2.0,
        "gauss2_3s" => 3.0,
        _ => return Err(format!("Unknown mask_method '{mask_method}'")),
    };
    match fit_shear_profile(distance, sr_adj, "gauss2") {
        Ok(fit) => {
            let (mu, sig) = (fit.mu, fit.sigma);
            let inside: Vec<usize> =
                (0..n).filter(|&i| distance[i] >= mu - n_std * sig && distance[i] <= mu + n_std * sig).collect();
            if let (Some(&first), Some(&last)) = (inside.first(), inside.last()) {
                Ok((first, last, Some(mu)))
            } else {
                Ok((0, n - 1, Some(mu)))
            }
        }
        Err(_) => Ok((0, n - 1, None)),
    }
}

/// Strain and temperature along one path.
#[derive(Clone, Debug)]
pub struct Integration {
    /// Shear rate without its baseline, in 1/s.
    pub shear_rate_adj: Vec<f64>,
    /// The baseline: mean over the first and last 15 % of the path.
    pub sr_baseline: f64,
    /// First point of the shear zone.
    pub mask_start: usize,
    /// Last point of the shear zone.
    pub mask_end: usize,
    /// Centre of the fitted Gaussian, if the zone was found that way.
    pub mu_gauss2: Option<f64>,
    /// Strain added at each point.
    pub strain_increment: Vec<f64>,
    /// Strain up to each point.
    pub strain_integrated: Vec<f64>,
    /// Rise of the temperature at each point in K.
    pub dt: Vec<f64>,
    /// Temperature at each point in K, at most the melting temperature.
    pub t_integrated: Vec<f64>,
    /// The same as a share of the melting temperature.
    pub pct_tm: Vec<f64>,
}

/// `integrate_along_path`: baseline removal, shear-zone mask, strain and temperature integration along one path.
#[allow(clippy::too_many_arguments)]
pub fn integrate_along_path(
    dist: &[f64],
    sr: &[f64],
    vmag: &[f64],
    material: &Material,
    tau: f64,
    tr: f64,
    ti: f64,
    mask_method: &str,
    tqc: f64,
    t_melt: Option<f64>,
    t_init: Option<f64>,
) -> Result<Integration, String> {
    let n = dist.len();
    if sr.len() != n || vmag.len() != n {
        return Err("fallback: distance, shear rate and speed need the same length".into());
    }
    if n < 3 {
        return Err("Path must have at least 3 points for integration.".into());
    }

    let n_tail = (matlab_round(0.15 * n as f64)).max(3) as usize;
    let mut tail_vals: Vec<f64> = sr[..n_tail.min(n)].to_vec();
    tail_vals.extend_from_slice(&sr[n.saturating_sub(n_tail)..]);
    let sr_base = if tail_vals.iter().any(|v| v.is_finite()) {
        // np.nanmean: the sum with NaN set to zero over the count of non-NaN
        let count = tail_vals.iter().filter(|v| !v.is_nan()).count();
        let zeroed: Vec<f64> = tail_vals.iter().map(|&v| if v.is_nan() { 0.0 } else { v }).collect();
        pairwise_sum(&zeroed) / count as f64
    } else {
        0.0
    };
    let sr_adj: Vec<f64> = sr.iter().map(|&v| v - sr_base).collect();

    let (mask_start, mask_end, mu_g2) = resolve_mask_bounds(dist, &sr_adj, mask_method)?;
    let mut sr_integ = sr_adj.clone();
    if mask_start > 0 {
        for v in sr_integ[..mask_start].iter_mut() {
            *v = 0.0;
        }
    }
    if mask_end < n - 1 {
        for v in sr_integ[mask_end + 1..].iter_mut() {
            *v = 0.0;
        }
    }

    let mut strain_inc = vec![0.0; n];
    for i in 0..n {
        let d_dist = if i == 0 { 0.0 } else { dist[i] - dist[i - 1] };
        if vmag[i].is_finite() && sr_integ[i].is_finite() {
            strain_inc[i] = np_max((sr_integ[i] / np_max(vmag[i], EPS)) * d_dist, 0.0);
        }
    }
    let mut strain_cum = vec![0.0; n];
    let mut acc = 0.0;
    for i in 0..n {
        acc += strain_inc[i];
        strain_cum[i] = acc;
    }

    let melt = t_melt.unwrap_or(material.t_melt);
    let t0 = t_init.unwrap_or(material.t_init);
    let mut dt_arr = vec![0.0; n];
    let mut t_arr = vec![0.0; n];
    let mut t_prev = py_max(ti, t0);
    let (rho_b, rho_s) = (material.rho_int, material.rho_slope);
    let (cp_b, cp_s) = (material.cp_int, material.cp_slope);
    for i in 0..n {
        let t_eval = tr + t_prev;
        let rho_cp = (rho_s * t_eval + rho_b) * (cp_s * t_eval + cp_b);
        let dt = (tqc / rho_cp) * py_max(strain_inc[i], 0.0) * tau;
        dt_arr[i] = dt;
        t_arr[i] = py_min(t_prev + dt, melt);
        t_prev = t_arr[i];
    }
    let pct_tm = t_arr.iter().map(|&t| t / melt).collect();

    Ok(Integration {
        shear_rate_adj: sr_adj,
        sr_baseline: sr_base,
        mask_start,
        mask_end,
        mu_gauss2: mu_g2,
        strain_increment: strain_inc,
        strain_integrated: strain_cum,
        dt: dt_arr,
        t_integrated: t_arr,
        pct_tm,
    })
}

// --- run_single_polyline ------------------------------------------------------------------------------------------------------

/// What [`run_single_polyline`] returns.
#[derive(Clone, Debug)]
pub struct SinglePolyline {
    /// Forces and stresses on the shear plane.
    pub scalars: MerchantScalars,
    /// Rise of the temperature by plastic work in K.
    pub tr: f64,
    /// Temperature of the material that enters the zone in K.
    pub ti: f64,
    /// Péclet number.
    pub pe: f64,
    /// Strain and temperature along the path.
    pub integration: Integration,
    /// Origin for a plot, as a distance along the path in m.
    pub x_shift_m: f64,
}

/// Strain and temperature along one path across the shear zone, from the mean shear rate and speed on it. `x_origin`
/// puts the origin of a plot at the `mean` or the `peak` of the shear rate, or leaves it at the start.
#[allow(clippy::too_many_arguments)]
pub fn run_single_polyline(
    dist: &[f64],
    sr_mean: &[f64],
    vmag_mean: &[f64],
    fc: f64,
    ff: f64,
    phi_deg: f64,
    w_m: f64,
    h_m: f64,
    v_avg: f64,
    ls_m: f64,
    gamma_dot_avg: f64,
    material: &Material,
    tqc: f64,
    t_melt: Option<f64>,
    t_init: Option<f64>,
    mask_method: &str,
    x_origin: &str,
) -> Result<SinglePolyline, String> {
    let scalars = compute_merchant_scalars(fc, ff, phi_deg, w_m, h_m, v_avg, ls_m, gamma_dot_avg);
    let (tr, ti, pe) = solve_thermal_state(v_avg, ls_m, scalars.plastic_work, material, tqc, t_init);
    let integration = integrate_along_path(
        dist,
        sr_mean,
        vmag_mean,
        material,
        scalars.tau,
        tr,
        ti,
        mask_method,
        tqc,
        t_melt,
        t_init,
    )?;

    let mut x_shift_m = 0.0;
    if x_origin == "mean" {
        let mu = match integration.mu_gauss2 {
            Some(mu) => mu,
            None => fit_shear_profile(dist, &integration.shear_rate_adj, "gauss2").map(|f| f.mu).unwrap_or(0.0),
        };
        x_shift_m = mu;
    } else if x_origin == "peak" {
        // np.nanargmax: NaN counts as -inf (so it can win over -inf values), and an all-NaN array is an error
        let sr = &integration.shear_rate_adj;
        if sr.iter().all(|v| v.is_nan()) {
            return Err("All-NaN slice encountered".into());
        }
        let value = |i: usize| if sr[i].is_nan() { f64::NEG_INFINITY } else { sr[i] };
        let mut best = 0;
        for i in 1..sr.len() {
            if value(i) > value(best) {
                best = i;
            }
        }
        x_shift_m = dist[best];
    }
    Ok(SinglePolyline { scalars, tr, ti, pe, integration, x_shift_m })
}

// --- interp2_linear ---------------------------------------------------------------------------------------------------------------

/// `interp2_linear` for a field of `rows x cols` samples (row-major) on the axes `x0..x1` (columns) and `y0..y1` (rows).
/// Errors where NumPy would raise an `IndexError` (a NaN query coordinate, or a single row or column).
#[allow(clippy::too_many_arguments)]
pub fn interp2_linear(
    field: &[f64],
    rows: usize,
    cols: usize,
    x0: f64,
    x1: f64,
    y0: f64,
    y1: f64,
    xq: &[f64],
    yq: &[f64],
) -> Result<Vec<f64>, String> {
    if field.len() != rows * cols {
        return Err("fallback: field size does not match its shape".into());
    }
    if xq.len() != yq.len() {
        return Err("fallback: xs and ys need the same length".into());
    }
    if rows < 2 || cols < 2 {
        return Err("fallback: index out of bounds for a field with a single row or column".into());
    }
    let dx = (x1 - x0) / (cols - 1).max(1) as f64;
    let dy = (y1 - y0) / (rows - 1).max(1) as f64;
    let (cmax, rmax) = ((cols - 1) as f64, (rows - 1) as f64);
    let mut out = Vec::with_capacity(xq.len());
    for k in 0..xq.len() {
        let fx = (xq[k] - x0) / dx;
        let fy = (yq[k] - y0) / dy;
        if fx.is_nan() || fy.is_nan() {
            return Err("fallback: index out of bounds (a query coordinate is NaN)".into());
        }
        let in_b = fx >= 0.0 && fx <= cmax && fy >= 0.0 && fy <= rmax && fx.is_finite() && fy.is_finite();
        let fx_c = fx.clamp(0.0, cmax);
        let fy_c = fy.clamp(0.0, rmax);
        let ix = (fx_c.floor() as usize).min(cols.saturating_sub(2));
        let iy = (fy_c.floor() as usize).min(rows.saturating_sub(2));
        let tx = fx_c - ix as f64;
        let ty = fy_c - iy as f64;
        let a = |r: usize, c: usize| field[r * cols + c];
        let v = (1.0 - ty) * ((1.0 - tx) * a(iy, ix) + tx * a(iy, ix + 1))
            + ty * ((1.0 - tx) * a(iy + 1, ix) + tx * a(iy + 1, ix + 1));
        out.push(if in_b { v } else { f64::NAN });
    }
    Ok(out)
}

// --- concave hull -------------------------------------------------------------------------------------------------------------------

#[derive(PartialEq)]
struct HeapItem {
    neg_len: f64,
    edge: (usize, usize),
}

impl Eq for HeapItem {}

impl Ord for HeapItem {
    /// `BinaryHeap` pops the greatest; Python's `heapq` pops the smallest `(neg_len, edge)`, so the order is reversed.
    fn cmp(&self, other: &Self) -> Ordering {
        other.neg_len.partial_cmp(&self.neg_len).unwrap_or(Ordering::Equal).then_with(|| other.edge.cmp(&self.edge))
    }
}

impl PartialOrd for HeapItem {
    fn partial_cmp(&self, other: &Self) -> Option<Ordering> {
        Some(self.cmp(other))
    }
}

fn edge_key(a: usize, b: usize) -> (usize, usize) {
    if a < b {
        (a, b)
    } else {
        (b, a)
    }
}

/// `concave_hull_polygon`: the vertex indices (into the triangulated points) of the polygon left after peeling the
/// longest boundary edges of the Delaunay triangulation, by the same rules as the reference implementation. The polygon starts at
/// the smallest boundary vertex index (Python's start depends on the iteration order of a `set`).
pub fn concave_hull_order(tri: &Delaunay, shrink: f64) -> Result<Vec<usize>, String> {
    let simplices = &tri.triangles;
    let length = |e: (usize, usize)| -> f64 { (tri.x[e.0] - tri.x[e.1]).hypot(tri.y[e.0] - tri.y[e.1]) };

    // boundary edge -> the one triangle left on it
    let mut owner: HashMap<(usize, usize), usize> = HashMap::new();
    for (t_idx, (t, across)) in simplices.iter().zip(&tri.neighbors).enumerate() {
        for k in 0..3 {
            if across[k] == OUTSIDE {
                owner.insert(edge_key(t[k], t[(k + 1) % 3]), t_idx);
            }
        }
    }
    let mut boundary_edges: BTreeSet<(usize, usize)> = owner.keys().copied().collect();
    let mut boundary_verts: BTreeSet<usize> = boundary_edges.iter().flat_map(|&(a, b)| [a, b]).collect();
    if boundary_edges.is_empty() {
        return Err("fallback: the triangulation has no boundary edges".into());
    }

    let lengths: Vec<f64> = boundary_edges.iter().map(|&e| length(e)).collect();
    let l_max = lengths.iter().cloned().fold(f64::NEG_INFINITY, f64::max);
    let l_min = lengths.iter().cloned().fold(f64::INFINITY, f64::min);
    let thresh = l_max - shrink * (l_max - l_min);

    let mut heap: BinaryHeap<HeapItem> = BinaryHeap::new();
    for (&e, &len) in boundary_edges.iter().zip(&lengths) {
        if len > thresh {
            heap.push(HeapItem { neg_len: -len, edge: e });
        }
    }

    while let Some(HeapItem { edge: e, .. }) = heap.pop() {
        let Some(&t_idx) = owner.get(&e) else {
            continue; // no longer on the boundary
        };
        let t = simplices[t_idx];
        let w = *t.iter().find(|&&v| v != e.0 && v != e.1).expect("a triangle has a third vertex");
        if boundary_verts.contains(&w) {
            continue; // peeling this triangle would pinch the boundary into a non-manifold vertex
        }
        owner.remove(&e);
        boundary_edges.remove(&e);
        boundary_verts.insert(w);
        for u in [e.0, e.1] {
            let ne = edge_key(u, w);
            // `w` was inside, so the triangle across this side of `t` is still there
            let side = (0..3).find(|&k| edge_key(t[k], t[(k + 1) % 3]) == ne).expect("a side of the triangle");
            owner.insert(ne, tri.neighbors[t_idx][side]);
            boundary_edges.insert(ne);
            let len = length(ne);
            if len > thresh {
                heap.push(HeapItem { neg_len: -len, edge: ne });
            }
        }
    }

    // Walk the boundary edges into an ordered loop.
    let mut adj: HashMap<usize, Vec<usize>> = HashMap::new();
    let mut first: Option<usize> = None;
    for &(u, v) in &boundary_edges {
        adj.entry(u).or_default().push(v);
        adj.entry(v).or_default().push(u);
        if first.is_none() {
            first = Some(u);
        }
    }
    let start = first.expect("boundary edges exist");
    let mut order = vec![start];
    let mut prev = usize::MAX;
    let mut cur = start;
    loop {
        let nbrs = &adj[&cur];
        let nxt = if nbrs[0] != prev {
            nbrs[0]
        } else if nbrs.len() > 1 {
            nbrs[1]
        } else {
            usize::MAX
        };
        if nxt == usize::MAX || nxt == start || order.len() > boundary_edges.len() + 1 {
            break;
        }
        order.push(nxt);
        prev = cur;
        cur = nxt;
    }
    Ok(order)
}

// --- run_field_analysis ----------------------------------------------------------------------------------------------------------------

/// What [`run_field_analysis`] needs.
pub struct FieldInputs<'a> {
    /// Paths as flattened `x0, y0, x1, y1, ...`.
    pub paths: &'a [&'a [f64]],
    /// Grid coordinates and fields, row-major `rows x cols`.
    pub rows: usize,
    /// Columns of the grid.
    pub cols: usize,
    /// Horizontal position of every grid point in px.
    pub x_grid: &'a [f64],
    /// Vertical position of every grid point in px.
    pub y_grid: &'a [f64],
    /// Shear rate in 1/s.
    pub sr_field: &'a [f64],
    /// Speed in m/s.
    pub speed_field: &'a [f64],
    /// Which grid points lie in the material.
    pub valid_mask: &'a [bool],
    /// Cutting force in N.
    pub fc: f64,
    /// Feed force in N.
    pub ff: f64,
    /// Shear angle in degrees.
    pub phi_deg: f64,
    /// Width of cut in m.
    pub w_m: f64,
    /// Uncut chip thickness in m.
    pub h_m: f64,
    /// Mean speed in m/s.
    pub v_avg: f64,
    /// Thickness of the shear zone in m.
    pub ls_m: f64,
    /// Mean shear rate in 1/s.
    pub gamma_dot_avg: f64,
    /// Workpiece.
    pub material: &'a Material,
    /// Share of the plastic work that turns into heat (Taylor–Quinney).
    pub tqc: f64,
    /// Melting temperature in K, instead of that of the material.
    pub t_melt: Option<f64>,
    /// Temperature before the cut in K, instead of that of the material.
    pub t_init: Option<f64>,
    /// How to bound the shear zone: `all`, `changepoints`, `gauss2_1s`, `gauss2_2s` or `gauss2_3s`.
    pub mask_method: &'a str,
    /// How to spread the results over the grid: `nearest` or linear between the points.
    pub grid_interp: &'a str,
    /// Size of a pixel in m.
    pub pixel_size_m: f64,
    /// Threads.
    pub workers: usize,
}

/// Strain and temperature over the whole shear zone.
pub struct FieldResult {
    /// Forces and stresses on the shear plane.
    pub scalars: MerchantScalars,
    /// Rise of the temperature by plastic work in K.
    pub tr: f64,
    /// Temperature of the material that enters the zone in K.
    pub ti: f64,
    /// Péclet number.
    pub pe: f64,
    /// Streamlines that were used.
    pub n_streamlines: usize,
    /// `None` when no streamline was usable (Python then returns no `hull_polygon` either).
    pub hull_polygon: Option<Vec<[f64; 2]>>,
    /// Strain on the grid.
    pub strain_field: Vec<f64>,
    /// Temperature on the grid in K.
    pub temp_field: Vec<f64>,
}

struct PathResult {
    xs: Vec<f64>,
    ys: Vec<f64>,
    strain: Vec<f64>,
    temp: Vec<f64>,
}

/// Run `f` over `items`, on a pool of `workers` threads when there are several; the order of the results is the order of
/// the items, whatever the thread count.
fn map_ordered<T: Sync, R: Send>(items: &[T], workers: usize, f: impl Fn(&T) -> R + Sync + Send) -> Vec<R> {
    if workers <= 1 || items.len() < 2 {
        return items.iter().map(f).collect();
    }
    match rayon::ThreadPoolBuilder::new().num_threads(workers.min(items.len())).build() {
        Ok(pool) => pool.install(|| items.par_iter().map(&f).collect()),
        Err(_) => items.iter().map(f).collect(),
    }
}

/// `run_field_analysis`: per-streamline integration, the concave hull of all streamline points and scattered
/// interpolation of strain and temperature onto the PIV grid.
pub fn run_field_analysis(inp: &FieldInputs) -> Result<FieldResult, String> {
    let scalars =
        compute_merchant_scalars(inp.fc, inp.ff, inp.phi_deg, inp.w_m, inp.h_m, inp.v_avg, inp.ls_m, inp.gamma_dot_avg);
    let (tr, ti, pe) =
        solve_thermal_state(inp.v_avg, inp.ls_m, scalars.plastic_work, inp.material, inp.tqc, inp.t_init);
    let (rows, cols) = (inp.rows, inp.cols);
    let size = rows * cols;
    if inp.x_grid.len() != size
        || inp.y_grid.len() != size
        || inp.sr_field.len() != size
        || inp.speed_field.len() != size
        || inp.valid_mask.len() != size
    {
        return Err("fallback: the grids, fields and mask need one shape".into());
    }
    // interp2_linear takes the axes from the first row of x_grid and the first column of y_grid
    let (gx0, gx1) = (inp.x_grid[0], inp.x_grid[cols - 1]);
    let (gy0, gy1) = (inp.y_grid[0], inp.y_grid[(rows - 1) * cols]);

    let usable: Vec<&[f64]> = inp.paths.iter().copied().filter(|p| p.len() / 2 >= 5).collect();
    let per_path = |p: &&[f64]| -> Result<Option<PathResult>, String> {
        let n = p.len() / 2;
        let xs: Vec<f64> = (0..n).map(|i| p[2 * i]).collect();
        let ys: Vec<f64> = (0..n).map(|i| p[2 * i + 1]).collect();
        let sr = interp2_linear(inp.sr_field, rows, cols, gx0, gx1, gy0, gy1, &xs, &ys)?;
        let spd = interp2_linear(inp.speed_field, rows, cols, gx0, gx1, gy0, gy1, &xs, &ys)?;
        if sr.iter().all(|&v| v.is_nan() || v == 0.0) {
            return Ok(None);
        }
        let mut dist = vec![0.0; n];
        let mut arc = 0.0;
        for i in 1..n {
            arc += (xs[i] - xs[i - 1]).hypot(ys[i] - ys[i - 1]);
            dist[i] = arc * inp.pixel_size_m;
        }
        let integ = integrate_along_path(
            &dist,
            &sr,
            &spd,
            inp.material,
            scalars.tau,
            tr,
            ti,
            inp.mask_method,
            inp.tqc,
            inp.t_melt,
            inp.t_init,
        )?;
        Ok(Some(PathResult { xs, ys, strain: integ.strain_integrated, temp: integ.t_integrated }))
    };
    let outcomes = map_ordered(&usable, inp.workers, per_path);
    let mut results = Vec::new();
    for outcome in outcomes {
        if let Some(r) = outcome? {
            results.push(r);
        }
    }

    let n_ok = results.len();
    let mut strain_field = vec![f64::NAN; size];
    let mut temp_field = vec![f64::NAN; size];
    if n_ok == 0 {
        return Ok(FieldResult { scalars, tr, ti, pe, n_streamlines: 0, hull_polygon: None, strain_field, temp_field });
    }

    let all_x: Vec<f64> = results.iter().flat_map(|r| r.xs.iter().copied()).collect();
    let all_y: Vec<f64> = results.iter().flat_map(|r| r.ys.iter().copied()).collect();
    let all_s: Vec<f64> = results.iter().flat_map(|r| r.strain.iter().copied()).collect();
    let all_t: Vec<f64> = results.iter().flat_map(|r| r.temp.iter().copied()).collect();
    if all_x.iter().chain(&all_y).any(|v| v.is_nan()) {
        return Err("fallback: NaN coordinates in the streamlines".into());
    }

    // np.unique(coords[::-1], axis=0, return_index=True): keep the last occurrence of every (x, y), in original order
    let mut by_coord: Vec<usize> = (0..all_x.len()).collect();
    by_coord.sort_by(|&a, &b| {
        all_x[a].partial_cmp(&all_x[b]).unwrap().then_with(|| all_y[a].partial_cmp(&all_y[b]).unwrap())
    });
    let mut keep = Vec::new();
    for w in 0..by_coord.len() {
        let i = by_coord[w];
        let last_of_group = w + 1 == by_coord.len() || {
            let j = by_coord[w + 1];
            all_x[i] != all_x[j] || all_y[i] != all_y[j]
        };
        if last_of_group {
            keep.push(i);
        }
    }
    keep.sort_unstable();
    let ux: Vec<f64> = keep.iter().map(|&i| all_x[i]).collect();
    let uy: Vec<f64> = keep.iter().map(|&i| all_y[i]).collect();
    let us: Vec<f64> = keep.iter().map(|&i| all_s[i]).collect();
    let ut: Vec<f64> = keep.iter().map(|&i| all_t[i]).collect();

    if ux.len() < 3 {
        return Err("fallback: fewer than three distinct streamline points".into());
    }
    let tri = Delaunay::new(&ux, &uy).map_err(|e| format!("fallback: {e}"))?;
    let order = concave_hull_order(&tri, 0.5)?;
    let hull_poly: Vec<[f64; 2]> = order.iter().map(|&i| [ux[i], uy[i]]).collect();

    let mut qi: Vec<bool> = inp.valid_mask.to_vec();
    if hull_poly.len() >= 3 {
        let hx: Vec<f64> = hull_poly.iter().map(|p| p[0]).collect();
        let hy: Vec<f64> = hull_poly.iter().map(|p| p[1]).collect();
        let inside = points_in_polygon(inp.x_grid, inp.y_grid, &hx, &hy);
        for i in 0..size {
            qi[i] = qi[i] && inside[i];
        }
    }

    let nearest = inp.grid_interp == "nearest" || n_ok < 3;
    let query: Vec<usize> = (0..size).filter(|&i| qi[i]).collect();
    if !query.is_empty() {
        if nearest {
            let tree = KdTree::new(&ux, &uy);
            let found = map_ordered(&query, inp.workers, |&i| tree.nearest(inp.x_grid[i], inp.y_grid[i]));
            for (&i, &k) in query.iter().zip(&found) {
                strain_field[i] = us[k];
                temp_field[i] = ut[k];
            }
        } else {
            let (qx, qy): (Vec<f64>, Vec<f64>) = query.iter().map(|&i| (inp.x_grid[i], inp.y_grid[i])).unzip();
            let found = tri.locate(&qx, &qy);
            for (k, &i) in query.iter().enumerate() {
                strain_field[i] = tri.value(&us, found[k], qx[k], qy[k]);
                temp_field[i] = tri.value(&ut, found[k], qx[k], qy[k]);
            }
        }
    }

    Ok(FieldResult {
        scalars,
        tr,
        ti,
        pe,
        n_streamlines: n_ok,
        hull_polygon: Some(hull_poly),
        strain_field,
        temp_field,
    })
}

#[cfg(test)]
mod tests {
    use super::*;

    const COPPER: Material = Material {
        rho_slope: -0.5317,
        rho_int: 8947.3,
        cp_slope: 0.0973,
        cp_int: 388.02,
        k_slope: -0.0685,
        k_int: 402.04,
        t_melt: 1083.0,
        t_init: 20.0,
    };

    #[test]
    fn changepoints_of_a_step_signal() {
        let mut y = vec![0.0; 10];
        y.extend(vec![5.0; 10]);
        y.extend(vec![1.0; 10]);
        assert_eq!(find_changepoints(&y, 2), vec![10, 20]);
        assert!(find_changepoints(&y, 0).is_empty());
        assert!(find_changepoints(&[1.0, 2.0], 2).is_empty());
    }

    #[test]
    fn low_peclet_skips_the_preheat() {
        let (tr, ti, pe) = solve_thermal_state(0.05, 10e-6, 1e8, &COPPER, 0.95, Some(20.0));
        assert!(pe < 0.5 && ti == 20.0 && tr > 0.0);
    }

    #[test]
    fn merchant_scalars_for_a_right_angle() {
        let s = compute_merchant_scalars(100.0, 0.0, 90.0, 1e-3, 1e-4, 0.5, 1e-5, 1e4);
        assert!((s.fs - 100.0 * (90.0f64 * std::f64::consts::PI / 180.0).cos()).abs() < 1e-12);
        assert!((s.area_s - 1e-7).abs() < 1e-19);
    }

    #[test]
    fn bilinear_interpolation_of_a_plane() {
        let (rows, cols) = (4, 5);
        let field: Vec<f64> = (0..rows * cols).map(|i| 2.0 * (i % cols) as f64 + 3.0 * (i / cols) as f64).collect();
        let out =
            interp2_linear(&field, rows, cols, 10.0, 14.0, 0.0, 3.0, &[10.5, 14.0, 9.0, 12.0], &[1.25, 3.0, 1.0, 5.0])
                .unwrap();
        assert!((out[0] - (2.0 * 0.5 + 3.0 * 1.25)).abs() < 1e-14);
        assert!((out[1] - (2.0 * 4.0 + 9.0)).abs() < 1e-14);
        assert!(out[2].is_nan() && out[3].is_nan());
        assert!(interp2_linear(&field, rows, cols, 10.0, 14.0, 0.0, 3.0, &[f64::NAN], &[1.0]).is_err());
    }

    #[test]
    fn hull_of_a_square_with_a_dent_peels_the_long_edge() {
        // a comb-shaped cloud: the hull has a long edge across the notch that peeling should cut into
        let mut x = Vec::new();
        let mut y = Vec::new();
        for i in 0..8 {
            for j in 0..2 {
                x.push(i as f64 + 0.01 * ((i * 3 + j) % 5) as f64);
                y.push(j as f64 * 1.0 + 0.013 * ((i * 7 + j) % 3) as f64);
            }
        }
        x.push(3.5);
        y.push(5.0); // a far apex makes long boundary edges
        let tri = Delaunay::new(&x, &y).unwrap();
        let order = concave_hull_order(&tri, 0.5).unwrap();
        assert!(order.len() >= 3);
        let mut seen = std::collections::HashSet::new();
        assert!(order.iter().all(|&i| seen.insert(i)));
    }

    #[test]
    fn gauss1_fit_recovers_a_noiseless_profile() {
        let d: Vec<f64> = (0..60).map(|i| i as f64 * 1e-6).collect();
        let y: Vec<f64> = d.iter().map(|&x| 4e3 * (-((x - 2.5e-5) / 6e-6).powi(2)).exp()).collect();
        let fit = fit_shear_profile(&d, &y, "gauss1").unwrap();
        assert!((fit.mu - 2.5e-5).abs() < 1e-9, "{:?}", fit);
        assert!((fit.sigma - 6e-6 / SQRT2).abs() < 1e-9);
    }
}
