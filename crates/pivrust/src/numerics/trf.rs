//! A port of `scipy.optimize.least_squares(method='trf')` with bounds: the Trust Region Reflective algorithm of
//! SciPy 1.18's `scipy/optimize/_lsq/trf.py` (`trf_bounds`) and `common.py`, step for step: the Coleman-Li scaling of the
//! variables, `x_scale='jac'` (or a fixed scale), the "exact" trust-region subproblem solved by the SVD of the scaled
//! Jacobian (More's iteration, `solve_lsq_trust_region`), the choice among the trust-region step, its reflection and the
//! Cauchy step (`select_step`), `update_tr_radius`, `check_termination`, `make_strictly_feasible`, the robust loss
//! functions and the 2-point finite-difference Jacobian with bounds (`approx_derivative`).
//!
//! The one deliberate difference is the SVD: LAPACK's `gesdd` is replaced by one-sided Jacobi rotations
//! ([`crate::numerics::svd`]), so every singular value, step and cost agrees with SciPy to rounding, and the iteration and
//! function counts are those of SciPy unless a discrete test (a trust-region ratio, a termination test) sits within
//! rounding of its threshold. `nfev` counts the evaluations of the residuals made by the algorithm itself (SciPy's
//! `OptimizeResult.nfev`), not the ones of the finite-difference Jacobian.
//!
//! Not ported: `method='dogbox'` and `'lm'`, `tr_solver='lsmr'`, sparse Jacobians, the callback, and the
//! unbounded variant `trf_no_bounds` (a problem with all bounds infinite returns an error).

use crate::numerics::sum::pairwise_sum;
use crate::numerics::svd::Svd;

pub const EPS: f64 = f64::EPSILON;

/// The robust loss `rho` of `least_squares(loss=...)`; the cost is `0.5 * f_scale^2 * sum(rho(z))`, `z = (f / f_scale)^2`.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Loss {
    Linear,
    SoftL1,
    Huber,
    Cauchy,
    Arctan,
}

/// `x_scale`: `'jac'` (the inverse column norms of the Jacobian, updated as the largest seen), 1.0 for every variable
/// (SciPy's default for `trf`), or fixed values.
#[derive(Clone, Debug)]
pub enum XScale {
    Jac,
    Unit,
    Fixed(Vec<f64>),
}

#[derive(Clone, Debug)]
pub struct Options {
    pub ftol: f64,
    pub xtol: f64,
    pub gtol: f64,
    pub x_scale: XScale,
    pub loss: Loss,
    pub f_scale: f64,
    /// `None`: `100 * n`.
    pub max_nfev: Option<usize>,
}

impl Default for Options {
    fn default() -> Self {
        Self {
            ftol: 1e-8,
            xtol: 1e-8,
            gtol: 1e-8,
            x_scale: XScale::Unit,
            loss: Loss::Linear,
            f_scale: 1.0,
            max_nfev: None,
        }
    }
}

/// How the Jacobian is obtained: a function filling a row-major `m x n` matrix, or SciPy's `jac='2-point'` (forward
/// differences with the step adjusted to the bounds).
pub enum Jac<'a> {
    Analytic(&'a mut dyn FnMut(&[f64], &mut [f64])),
    TwoPoint,
}

/// `scipy.optimize.OptimizeResult` of `least_squares` (plus `nit`, the number of iterations of the main loop).
#[derive(Clone, Debug)]
pub struct LsqResult {
    pub x: Vec<f64>,
    pub cost: f64,
    /// The residuals at `x` (unscaled by the loss).
    pub fun: Vec<f64>,
    /// Row-major `m x n`, as scaled for the robust loss.
    pub jac: Vec<f64>,
    pub grad: Vec<f64>,
    pub optimality: f64,
    pub active_mask: Vec<i8>,
    pub nfev: usize,
    pub njev: usize,
    pub nit: usize,
    /// `0` maximum nfev, `1` gtol, `2` ftol, `3` xtol, `4` ftol and xtol.
    pub status: i32,
}

fn dot(a: &[f64], b: &[f64]) -> f64 {
    let mut acc = 0.0;
    for i in 0..a.len() {
        acc += a[i] * b[i];
    }
    acc
}

fn norm(a: &[f64]) -> f64 {
    dot(a, a).sqrt()
}

fn norm_inf(a: &[f64]) -> f64 {
    let mut out = 0.0f64;
    for &x in a {
        if x.is_nan() {
            return f64::NAN;
        }
        out = out.max(x.abs());
    }
    out
}

fn all_finite(a: &[f64]) -> bool {
    a.iter().all(|x| x.is_finite())
}

/// `J @ v` for a row-major `m x n` matrix.
fn matvec(j: &[f64], m: usize, n: usize, v: &[f64]) -> Vec<f64> {
    (0..m).map(|i| dot(&j[i * n..i * n + n], v)).collect()
}

/// `J.T @ f`.
fn compute_grad(j: &[f64], m: usize, n: usize, f: &[f64]) -> Vec<f64> {
    let mut g = vec![0.0; n];
    for i in 0..m {
        let fi = f[i];
        for k in 0..n {
            g[k] += j[i * n + k] * fi;
        }
    }
    g
}

/// `compute_jac_scale`: `(1 / scale_inv, scale_inv)` with `scale_inv` the column norms (at least the previous ones).
fn compute_jac_scale(j: &[f64], m: usize, n: usize, scale_inv_old: Option<&[f64]>) -> (Vec<f64>, Vec<f64>) {
    let mut sq = vec![0.0; n];
    for i in 0..m {
        for k in 0..n {
            sq[k] += j[i * n + k] * j[i * n + k];
        }
    }
    let mut scale_inv: Vec<f64> = sq.iter().map(|v| v.sqrt()).collect();
    match scale_inv_old {
        None => {
            for v in scale_inv.iter_mut() {
                if *v == 0.0 {
                    *v = 1.0;
                }
            }
        }
        Some(old) => {
            for k in 0..n {
                // np.maximum propagates NaN
                scale_inv[k] =
                    if scale_inv[k].is_nan() || old[k].is_nan() { f64::NAN } else { scale_inv[k].max(old[k]) };
            }
        }
    }
    (scale_inv.iter().map(|v| 1.0 / v).collect(), scale_inv)
}

// --- robust loss ---------------------------------------------------------------------------------------------------

struct Rho {
    r0: Vec<f64>,
    r1: Vec<f64>,
    r2: Vec<f64>,
}

impl Loss {
    /// `construct_loss_function`: `rho[0..3]` of the residuals (`rho[0]` and `rho[2]` scaled by `f_scale`), or only the
    /// cost `0.5 * f_scale^2 * sum(rho0)` when `cost_only`.
    fn eval(self, f: &[f64], f_scale: f64, cost_only: bool) -> (f64, Option<Rho>) {
        let m = f.len();
        let mut r0 = vec![0.0; m];
        let mut r1 = vec![0.0; if cost_only { 0 } else { m }];
        let mut r2 = vec![0.0; if cost_only { 0 } else { m }];
        for i in 0..m {
            let q = f[i] / f_scale;
            let z = q * q;
            let (a, b, c) = match self {
                Loss::Linear => (z, 1.0, 0.0),
                Loss::Huber => {
                    if z <= 1.0 {
                        (z, 1.0, 0.0)
                    } else {
                        (2.0 * z.sqrt() - 1.0, z.powf(-0.5), -0.5 * z.powf(-1.5))
                    }
                }
                Loss::SoftL1 => {
                    let t = 1.0 + z;
                    (2.0 * (t.sqrt() - 1.0), t.powf(-0.5), -0.5 * t.powf(-1.5))
                }
                Loss::Cauchy => {
                    let t = 1.0 + z;
                    (z.ln_1p(), 1.0 / t, -1.0 / (t * t))
                }
                Loss::Arctan => {
                    let t = 1.0 + z * z;
                    (z.atan(), 1.0 / t, -2.0 * z / (t * t))
                }
            };
            r0[i] = a;
            if !cost_only {
                r1[i] = b;
                r2[i] = c;
            }
        }
        if cost_only {
            return (0.5 * f_scale * f_scale * pairwise_sum(&r0), None);
        }
        for v in r0.iter_mut() {
            *v *= f_scale * f_scale;
        }
        for v in r2.iter_mut() {
            *v /= f_scale * f_scale;
        }
        (0.0, Some(Rho { r0, r1, r2 }))
    }
}

/// `scale_for_robust_loss_function`: scales `j` (row-major `m x n`) and `f` in place.
fn scale_for_robust_loss(j: &mut [f64], f: &mut [f64], n: usize, rho: &Rho) {
    for i in 0..f.len() {
        let mut js = rho.r1[i] + 2.0 * rho.r2[i] * (f[i] * f[i]);
        if js < EPS {
            js = EPS;
        }
        let js = js.sqrt();
        f[i] *= rho.r1[i] / js;
        for k in 0..n {
            j[i * n + k] *= js;
        }
    }
}

// --- bounds --------------------------------------------------------------------------------------------------------

fn in_bounds(x: &[f64], lb: &[f64], ub: &[f64]) -> bool {
    x.iter().zip(lb).zip(ub).all(|((&x, &l), &u)| x >= l && x <= u)
}

/// `step_size_to_bound`: the smallest `t > 0` with `x + s * t` on a bound, and which bound each variable hits
/// (`-1` lower, `1` upper, `0` none).
fn step_size_to_bound(x: &[f64], s: &[f64], lb: &[f64], ub: &[f64]) -> (f64, Vec<i8>) {
    let n = x.len();
    let mut steps = vec![f64::INFINITY; n];
    for i in 0..n {
        if s[i] != 0.0 {
            let a = (lb[i] - x[i]) / s[i];
            let b = (ub[i] - x[i]) / s[i];
            steps[i] = if a.is_nan() || b.is_nan() { f64::NAN } else { a.max(b) };
        }
    }
    // np.min propagates NaN
    let mut min_step = f64::INFINITY;
    for &v in &steps {
        if v.is_nan() {
            min_step = f64::NAN;
            break;
        }
        if v < min_step {
            min_step = v;
        }
    }
    let hits = (0..n)
        .map(|i| {
            if steps[i] == min_step {
                if s[i] > 0.0 {
                    1
                } else if s[i] < 0.0 {
                    -1
                } else {
                    0
                }
            } else {
                0
            }
        })
        .collect();
    (min_step, hits)
}

/// `find_active_constraints`.
fn find_active_constraints(x: &[f64], lb: &[f64], ub: &[f64], rtol: f64) -> Vec<i8> {
    let n = x.len();
    let mut active = vec![0i8; n];
    if rtol == 0.0 {
        for i in 0..n {
            if x[i] <= lb[i] {
                active[i] = -1;
            }
            if x[i] >= ub[i] {
                active[i] = 1;
            }
        }
        return active;
    }
    for i in 0..n {
        let lower_dist = x[i] - lb[i];
        let upper_dist = ub[i] - x[i];
        let lower_threshold = rtol * 1.0f64.max(lb[i].abs());
        let upper_threshold = rtol * 1.0f64.max(ub[i].abs());
        if lb[i].is_finite() && lower_dist <= upper_dist.min(lower_threshold) {
            active[i] = -1;
        }
        if ub[i].is_finite() && upper_dist <= lower_dist.min(upper_threshold) {
            active[i] = 1;
        }
    }
    active
}

/// `make_strictly_feasible` (`rstep = 0` uses `nextafter`).
fn make_strictly_feasible(x: &[f64], lb: &[f64], ub: &[f64], rstep: f64) -> Vec<f64> {
    let mut out = x.to_vec();
    let active = find_active_constraints(x, lb, ub, rstep);
    for i in 0..x.len() {
        if active[i] == -1 {
            out[i] = if rstep == 0.0 { next_toward(lb[i], ub[i]) } else { lb[i] + rstep * 1.0f64.max(lb[i].abs()) };
        } else if active[i] == 1 {
            out[i] = if rstep == 0.0 { next_toward(ub[i], lb[i]) } else { ub[i] - rstep * 1.0f64.max(ub[i].abs()) };
        }
        if out[i] < lb[i] || out[i] > ub[i] {
            out[i] = 0.5 * (lb[i] + ub[i]);
        }
    }
    out
}

/// `np.nextafter(from, toward)`.
fn next_toward(from: f64, toward: f64) -> f64 {
    if from == toward || from.is_nan() || toward.is_nan() {
        from + toward
    } else if toward > from {
        from.next_up()
    } else {
        from.next_down()
    }
}

/// `CL_scaling_vector`: Coleman-Li `v` and its derivatives `dv`.
fn cl_scaling_vector(x: &[f64], g: &[f64], lb: &[f64], ub: &[f64]) -> (Vec<f64>, Vec<f64>) {
    let n = x.len();
    let mut v = vec![1.0; n];
    let mut dv = vec![0.0; n];
    for i in 0..n {
        if g[i] < 0.0 && ub[i].is_finite() {
            v[i] = ub[i] - x[i];
            dv[i] = -1.0;
        }
        if g[i] > 0.0 && lb[i].is_finite() {
            v[i] = x[i] - lb[i];
            dv[i] = 1.0;
        }
    }
    (v, dv)
}

// --- trust-region pieces ---------------------------------------------------------------------------------------------

/// `intersect_trust_region(x, s, Delta)`: the negative and positive roots of `||x + s t|| = Delta`.
fn intersect_trust_region(x: &[f64], s: &[f64], delta: f64) -> Result<(f64, f64), String> {
    let a = dot(s, s);
    if a == 0.0 {
        return Err("`s` is zero.".into());
    }
    let b = dot(x, s);
    let c = dot(x, x) - delta * delta;
    if c > 0.0 {
        return Err("`x` is not within the trust region.".into());
    }
    let d = (b * b - a * c).sqrt();
    let q = -(b + d.copysign(b));
    let t1 = q / a;
    let t2 = c / q;
    Ok(if t1 < t2 { (t1, t2) } else { (t2, t1) })
}

struct TrustRegion {
    p: Vec<f64>,
    alpha: f64,
}

/// `solve_lsq_trust_region(n, m, uf, s, V, Delta, initial_alpha)` with `rtol = 0.01`, `max_iter = 10`; `v` is the
/// row-major `n x n` matrix of right singular vectors (columns).
fn solve_lsq_trust_region(
    n: usize,
    m: usize,
    uf: &[f64],
    s: &[f64],
    v: &[f64],
    delta: f64,
    initial_alpha: f64,
) -> TrustRegion {
    let (rtol, max_iter) = (0.01, 10);
    let phi_and_derivative = |alpha: f64, suf: &[f64]| -> (f64, f64) {
        let denom: Vec<f64> = s.iter().map(|&si| si * si + alpha).collect();
        let ratio: Vec<f64> = suf.iter().zip(&denom).map(|(&a, &d)| a / d).collect();
        let p_norm = norm(&ratio);
        let phi = p_norm - delta;
        let terms: Vec<f64> = suf.iter().zip(&denom).map(|(&a, &d)| (a * a) / d.powf(3.0)).collect();
        let phi_prime = -pairwise_sum(&terms) / p_norm;
        (phi, phi_prime)
    };
    let v_dot = |w: &[f64]| -> Vec<f64> { (0..n).map(|i| dot(&v[i * n..i * n + n], w)).collect() };

    let suf: Vec<f64> = s.iter().zip(uf).map(|(&a, &b)| a * b).collect();

    let full_rank = if m >= n {
        let threshold = EPS * m as f64 * s[0];
        s[n - 1] > threshold
    } else {
        false
    };

    if full_rank {
        let w: Vec<f64> = uf.iter().zip(s).map(|(&a, &b)| a / b).collect();
        let p: Vec<f64> = v_dot(&w).into_iter().map(|x| -x).collect();
        if norm(&p) <= delta {
            return TrustRegion { p, alpha: 0.0 };
        }
    }

    let mut alpha_upper = norm(&suf) / delta;
    let mut alpha_lower = if full_rank {
        let (phi, phi_prime) = phi_and_derivative(0.0, &suf);
        -phi / phi_prime
    } else {
        0.0
    };

    // `initial_alpha is None or not full_rank and initial_alpha == 0`; it is never None here
    let mut alpha = if !full_rank && initial_alpha == 0.0 {
        (0.001 * alpha_upper).max((alpha_lower * alpha_upper).sqrt())
    } else {
        initial_alpha
    };

    for _ in 0..max_iter {
        if alpha < alpha_lower || alpha > alpha_upper {
            alpha = (0.001 * alpha_upper).max((alpha_lower * alpha_upper).sqrt());
        }
        let (phi, phi_prime) = phi_and_derivative(alpha, &suf);
        if phi < 0.0 {
            alpha_upper = alpha;
        }
        let ratio = phi / phi_prime;
        alpha_lower = alpha_lower.max(alpha - ratio);
        alpha -= (phi + delta) * ratio / delta;
        if phi.abs() < rtol * delta {
            break;
        }
    }

    let w: Vec<f64> = suf.iter().zip(s).map(|(&a, &si)| a / (si * si + alpha)).collect();
    let mut p: Vec<f64> = v_dot(&w).into_iter().map(|x| -x).collect();
    let k = delta / norm(&p);
    for x in p.iter_mut() {
        *x *= k;
    }
    TrustRegion { p, alpha }
}

fn update_tr_radius(
    delta: f64,
    actual_reduction: f64,
    predicted_reduction: f64,
    step_norm: f64,
    bound_hit: bool,
) -> (f64, f64) {
    let ratio = if predicted_reduction > 0.0 {
        actual_reduction / predicted_reduction
    } else if predicted_reduction == 0.0 && actual_reduction == 0.0 {
        1.0
    } else {
        0.0
    };
    let mut delta = delta;
    if ratio < 0.25 {
        delta = 0.25 * step_norm;
    } else if ratio > 0.75 && bound_hit {
        delta *= 2.0;
    }
    (delta, ratio)
}

fn check_termination(d_f: f64, f: f64, dx_norm: f64, x_norm: f64, ratio: f64, ftol: f64, xtol: f64) -> Option<i32> {
    let ftol_satisfied = d_f < ftol * f && ratio > 0.25;
    let xtol_satisfied = dx_norm < xtol * (xtol + x_norm);
    if ftol_satisfied && xtol_satisfied {
        Some(4)
    } else if ftol_satisfied {
        Some(2)
    } else if xtol_satisfied {
        Some(3)
    } else {
        None
    }
}

/// The scaled Jacobian and the vectors that define the quadratic model of one iteration.
struct Model<'a> {
    jh: &'a [f64],
    m: usize,
    n: usize,
    gh: &'a [f64],
    diag_h: &'a [f64],
}

impl Model<'_> {
    /// `evaluate_quadratic(J_h, g_h, s, diag=diag_h)`.
    fn evaluate(&self, s: &[f64]) -> f64 {
        let js = matvec(self.jh, self.m, self.n, s);
        let mut q = dot(&js, &js);
        let sd: Vec<f64> = s.iter().zip(self.diag_h).map(|(&a, &b)| a * b).collect();
        q += dot(&sd, s);
        0.5 * q + dot(s, self.gh)
    }

    /// `build_quadratic_1d(J_h, g_h, s, diag=diag_h)`: `(a, b)` of `f(t) = a t^2 + b t` along `s`.
    fn build_1d(&self, s: &[f64]) -> (f64, f64) {
        let v = matvec(self.jh, self.m, self.n, s);
        let mut a = dot(&v, &v);
        let sd: Vec<f64> = s.iter().zip(self.diag_h).map(|(&a, &b)| a * b).collect();
        a += dot(&sd, s);
        a *= 0.5;
        (a, dot(self.gh, s))
    }

    /// `build_quadratic_1d(..., s0=s0)`: `(a, b, c)` of `f(t)` along `s0 + s t`.
    fn build_1d_from(&self, s: &[f64], s0: &[f64]) -> (f64, f64, f64) {
        let (a, mut b) = self.build_1d(s);
        let v = matvec(self.jh, self.m, self.n, s);
        let u = matvec(self.jh, self.m, self.n, s0);
        b += dot(&u, &v);
        let mut c = 0.5 * dot(&u, &u) + dot(self.gh, s0);
        let s0d: Vec<f64> = s0.iter().zip(self.diag_h).map(|(&a, &b)| a * b).collect();
        b += dot(&s0d, s);
        c += 0.5 * dot(&s0d, s0);
        (a, b, c)
    }
}

/// `minimize_quadratic_1d(a, b, lb, ub, c)`: the minimizer of `a t^2 + b t + c` on `[lb, ub]` and its value.
fn minimize_quadratic_1d(a: f64, b: f64, lb: f64, ub: f64, c: f64) -> (f64, f64) {
    let mut t = vec![lb, ub];
    if a != 0.0 {
        let extremum = -0.5 * b / a;
        if lb < extremum && extremum < ub {
            t.push(extremum);
        }
    }
    let y: Vec<f64> = t.iter().map(|&t| t * (a * t + b) + c).collect();
    // np.argmin: the first NaN, else the first minimum
    let mut best = 0;
    for i in 0..y.len() {
        if y[i].is_nan() {
            best = i;
            break;
        }
        if y[i] < y[best] {
            best = i;
        }
    }
    (t[best], y[best])
}

fn scaled(a: &[f64], k: f64) -> Vec<f64> {
    a.iter().map(|&x| x * k).collect()
}

/// `select_step`: the best of the trust-region step, its reflection and the Cauchy step; returns `(step, step_h,
/// predicted_reduction)`.
#[allow(clippy::too_many_arguments)]
fn select_step(
    x: &[f64],
    model: &Model,
    p: Vec<f64>,
    p_h: Vec<f64>,
    d: &[f64],
    delta: f64,
    lb: &[f64],
    ub: &[f64],
    theta: f64,
) -> Result<(Vec<f64>, Vec<f64>, f64), String> {
    let n = x.len();
    let xp: Vec<f64> = x.iter().zip(&p).map(|(&a, &b)| a + b).collect();
    if in_bounds(&xp, lb, ub) {
        let p_value = model.evaluate(&p_h);
        return Ok((p, p_h, -p_value));
    }

    let (p_stride, hits) = step_size_to_bound(x, &p, lb, ub);

    // The reflected direction.
    let mut r_h = p_h.clone();
    for i in 0..n {
        if hits[i] != 0 {
            r_h[i] *= -1.0;
        }
    }
    let mut r: Vec<f64> = d.iter().zip(&r_h).map(|(&a, &b)| a * b).collect();

    // Restrict the trust-region step so that it hits the bound.
    let p = scaled(&p, p_stride);
    let p_h = scaled(&p_h, p_stride);
    let x_on_bound: Vec<f64> = x.iter().zip(&p).map(|(&a, &b)| a + b).collect();

    // The reflected direction crosses first either the feasible region or the trust-region boundary.
    let (_, to_tr) = intersect_trust_region(&p_h, &r_h, delta)?;
    let (to_bound, _) = step_size_to_bound(&x_on_bound, &r, lb, ub);

    let r_stride = py_min(to_bound, to_tr);
    let (r_stride_l, r_stride_u);
    if r_stride > 0.0 {
        r_stride_l = (1.0 - theta) * p_stride / r_stride;
        r_stride_u = if r_stride == to_bound { theta * to_bound } else { to_tr };
    } else {
        r_stride_l = 0.0;
        r_stride_u = -1.0;
    }

    let r_value;
    if r_stride_l <= r_stride_u {
        let (a, b, c) = model.build_1d_from(&r_h, &p_h);
        let (stride, value) = minimize_quadratic_1d(a, b, r_stride_l, r_stride_u, c);
        r_value = value;
        for i in 0..n {
            r_h[i] = r_h[i] * stride + p_h[i];
        }
        r = r_h.iter().zip(d).map(|(&a, &b)| a * b).collect();
    } else {
        r_value = f64::INFINITY;
    }

    // Make p_h strictly interior.
    let p = scaled(&p, theta);
    let p_h = scaled(&p_h, theta);
    let p_value = model.evaluate(&p_h);

    let mut ag_h: Vec<f64> = model.gh.iter().map(|&g| -g).collect();
    let mut ag: Vec<f64> = d.iter().zip(&ag_h).map(|(&a, &b)| a * b).collect();

    let to_tr = delta / norm(&ag_h);
    let (to_bound, _) = step_size_to_bound(x, &ag, lb, ub);
    let ag_stride = if to_bound < to_tr { theta * to_bound } else { to_tr };

    let (a, b) = model.build_1d(&ag_h);
    let (ag_stride, ag_value) = minimize_quadratic_1d(a, b, 0.0, ag_stride, 0.0);
    for v in ag_h.iter_mut() {
        *v *= ag_stride;
    }
    for v in ag.iter_mut() {
        *v *= ag_stride;
    }

    if p_value < r_value && p_value < ag_value {
        Ok((p, p_h, -p_value))
    } else if r_value < p_value && r_value < ag_value {
        Ok((r, r_h, -r_value))
    } else {
        Ok((ag, ag_h, -ag_value))
    }
}

/// Python's `min(a, b)`: `a` unless `b < a`.
fn py_min(a: f64, b: f64) -> f64 {
    if b < a {
        b
    } else {
        a
    }
}

// --- finite differences ----------------------------------------------------------------------------------------------

/// `approx_derivative(fun, x0, method='2-point', f0=f0, bounds=(lb, ub))` into a row-major `m x n` matrix.
fn approx_derivative_2point(
    fun: &mut dyn FnMut(&[f64], &mut [f64]),
    x0: &[f64],
    f0: &[f64],
    lb: &[f64],
    ub: &[f64],
    out: &mut [f64],
) {
    let n = x0.len();
    let m = f0.len();
    let rstep = EPS.sqrt();
    let mut h: Vec<f64> = x0
        .iter()
        .map(|&x| {
            let sign = if x >= 0.0 { 1.0 } else { -1.0 };
            rstep * sign * 1.0f64.max(x.abs())
        })
        .collect();
    let unbounded = lb.iter().all(|&l| l == f64::NEG_INFINITY) && ub.iter().all(|&u| u == f64::INFINITY);
    if !unbounded {
        // _adjust_scheme_to_bounds(x0, h, 1, '1-sided', lb, ub)
        for i in 0..n {
            let h_total = h[i];
            let lower_dist = x0[i] - lb[i];
            let upper_dist = ub[i] - x0[i];
            let x = x0[i] + h_total;
            let violated = x < lb[i] || x > ub[i];
            let fitting = h_total.abs() <= lower_dist.max(upper_dist);
            let mut adjusted = h[i];
            if violated && fitting {
                adjusted *= -1.0;
            }
            if upper_dist >= lower_dist && !fitting {
                adjusted = upper_dist / 1.0;
            }
            if upper_dist < lower_dist && !fitting {
                adjusted = -lower_dist / 1.0;
            }
            h[i] = adjusted;
        }
    }
    let mut x1 = x0.to_vec();
    let mut f1 = vec![0.0; m];
    for i in 0..n {
        x1[i] = x0[i] + h[i];
        fun(&x1, &mut f1);
        let dx = (x0[i] + h[i]) - x0[i];
        for r in 0..m {
            out[r * n + i] = (f1[r] - f0[r]) / dx;
        }
        x1[i] = x0[i];
    }
}

// --- the algorithm -----------------------------------------------------------------------------------------------------

/// `scipy.optimize.least_squares(fun, x0, jac=..., bounds=(lb, ub), method='trf', ...)` for `m` residuals.
///
/// `fun(x, f)` fills the `m` residuals; `Jac::Analytic` fills a row-major `m x n` Jacobian. Errors carry SciPy's
/// `ValueError` messages.
pub fn least_squares(
    fun: &mut dyn FnMut(&[f64], &mut [f64]),
    jac: Jac,
    x0: &[f64],
    lb: &[f64],
    ub: &[f64],
    m: usize,
    opts: &Options,
) -> Result<LsqResult, String> {
    let n = x0.len();
    if lb.len() != n || ub.len() != n {
        return Err("Inconsistent shapes between bounds and `x0`.".into());
    }
    if lb.iter().zip(ub).any(|(&l, &u)| l >= u) {
        return Err("Each lower bound must be strictly less than each upper bound.".into());
    }
    if !in_bounds(x0, lb, ub) {
        return Err("Initial guess is outside of provided bounds".into());
    }
    let x_scale = match &opts.x_scale {
        XScale::Jac => None,
        XScale::Unit => Some(vec![1.0; n]),
        XScale::Fixed(v) => {
            if v.len() != n || !v.iter().all(|&s| s.is_finite() && s > 0.0) {
                return Err("`x_scale` must be 'jac' or array_like with positive numbers.".into());
            }
            Some(v.clone())
        }
    };
    if opts.ftol < EPS && opts.xtol < EPS && opts.gtol < EPS {
        return Err(format!("At least one of the tolerances must be higher than machine epsilon ({EPS:.2e})."));
    }
    if lb.iter().all(|&l| l == f64::NEG_INFINITY) && ub.iter().all(|&u| u == f64::INFINITY) {
        return Err("fallback: least_squares without bounds (trf_no_bounds) is not ported".into());
    }
    let x0 = make_strictly_feasible(x0, lb, ub, 1e-10);

    let mut jac = jac;
    let mut jacobian = |fun: &mut dyn FnMut(&[f64], &mut [f64]), x: &[f64], f: &[f64], out: &mut [f64]| match &mut jac {
        Jac::Analytic(j) => j(x, out),
        Jac::TwoPoint => approx_derivative_2point(fun, x, f, lb, ub, out),
    };

    let mut f0 = vec![0.0; m];
    fun(&x0, &mut f0);
    let mut j0 = vec![0.0; m * n];
    jacobian(fun, &x0, &f0, &mut j0);
    if !all_finite(&f0) {
        return Err("Residuals are not finite in the initial point.".into());
    }
    trf_bounds(fun, &mut jacobian, x0, f0, j0, lb, ub, m, n, opts, x_scale)
}

#[allow(clippy::too_many_arguments, clippy::type_complexity)]
fn trf_bounds(
    fun: &mut dyn FnMut(&[f64], &mut [f64]),
    jacobian: &mut dyn FnMut(&mut dyn FnMut(&[f64], &mut [f64]), &[f64], &[f64], &mut [f64]),
    x0: Vec<f64>,
    f0: Vec<f64>,
    j0: Vec<f64>,
    lb: &[f64],
    ub: &[f64],
    m: usize,
    n: usize,
    opts: &Options,
    x_scale: Option<Vec<f64>>,
) -> Result<LsqResult, String> {
    let (ftol, xtol, gtol) = (opts.ftol, opts.xtol, opts.gtol);
    let loss = opts.loss;
    let f_scale = opts.f_scale;
    let mut x = x0.clone();

    let mut f = f0;
    let mut f_true = f.clone();
    let mut nfev = 1usize;

    let mut j = j0;
    let mut njev = 1usize;

    let mut cost;
    if loss != Loss::Linear {
        let (_, rho) = loss.eval(&f, f_scale, false);
        let rho = rho.expect("rho");
        cost = 0.5 * pairwise_sum(&rho.r0);
        scale_for_robust_loss(&mut j, &mut f, n, &rho);
    } else {
        cost = 0.5 * dot(&f, &f);
    }

    let mut g = compute_grad(&j, m, n, &f);

    let jac_scale = x_scale.is_none();
    let (mut scale, mut scale_inv) = match &x_scale {
        None => compute_jac_scale(&j, m, n, None),
        Some(s) => (s.clone(), s.iter().map(|v| 1.0 / v).collect()),
    };

    let (mut v, dv) = cl_scaling_vector(&x, &g, lb, ub);
    for i in 0..n {
        if dv[i] != 0.0 {
            v[i] *= scale_inv[i];
        }
    }
    let ratio: Vec<f64> = (0..n).map(|i| x0[i] * scale_inv[i] / v[i].sqrt()).collect();
    let mut delta = norm(&ratio);
    if delta == 0.0 {
        delta = 1.0;
    }

    let mut g_norm: f64;

    let max_nfev = opts.max_nfev.unwrap_or(n * 100);

    // kept across iterations: one decomposition of the augmented Jacobian per iteration
    let mut j_aug = vec![0.0; (m + n) * n];
    let mut svd = Svd::default();

    let mut alpha = 0.0;
    let mut termination_status: Option<i32> = None;
    let mut iteration = 0usize;
    let mut actual_reduction: f64;

    loop {
        let (mut v, dv) = cl_scaling_vector(&x, &g, lb, ub);

        g_norm = {
            let gv: Vec<f64> = (0..n).map(|i| g[i] * v[i]).collect();
            norm_inf(&gv)
        };
        if g_norm < gtol {
            termination_status = Some(1);
        }

        if termination_status.is_some() || nfev == max_nfev {
            break;
        }

        for i in 0..n {
            if dv[i] != 0.0 {
                v[i] *= scale_inv[i];
            }
        }
        let d: Vec<f64> = (0..n).map(|i| v[i].sqrt() * scale[i]).collect();
        let diag_h: Vec<f64> = (0..n).map(|i| g[i] * dv[i] * scale[i]).collect();
        let g_h: Vec<f64> = (0..n).map(|i| d[i] * g[i]).collect();

        // J_h = J * d, augmented with diag(sqrt(diag_h)) for the SVD; `j_aug` holds both, `jh` is its first `m` rows
        for (out, row) in j_aug.chunks_exact_mut(n).zip(j.chunks_exact(n)) {
            for ((out, &a), &scale) in out.iter_mut().zip(row).zip(&d) {
                *out = a * scale;
            }
        }
        j_aug[m * n..].fill(0.0);
        for k in 0..n {
            j_aug[(m + k) * n + k] = diag_h[k].sqrt();
        }
        svd.compute(&j_aug, m + n, n);
        let jh = &j_aug[..m * n];
        // uf = U^T f_augmented, with f_augmented = [f, 0, ..., 0]
        let mut uf = vec![0.0; n];
        for (row, &r) in svd.av.chunks_exact(n).zip(&f) {
            for (acc, &a) in uf.iter_mut().zip(row) {
                *acc += a * r;
            }
        }
        for (v, &s) in uf.iter_mut().zip(&svd.s) {
            *v = if s > 0.0 { *v / s } else { 0.0 };
        }

        let theta = 0.995f64.max(1.0 - g_norm);

        actual_reduction = -1.0;
        let mut x_new = x.clone();
        let mut f_new = vec![0.0; m];
        let mut cost_new = cost;
        let model = Model { jh, m, n, gh: &g_h, diag_h: &diag_h };
        while actual_reduction <= 0.0 && nfev < max_nfev {
            let tr = solve_lsq_trust_region(n, m, &uf, &svd.s, &svd.v, delta, alpha);
            alpha = tr.alpha;
            let p_h = tr.p;
            let p: Vec<f64> = (0..n).map(|i| d[i] * p_h[i]).collect();
            let (step, step_h, predicted_reduction) = select_step(&x, &model, p, p_h, &d, delta, lb, ub, theta)?;

            let xs: Vec<f64> = (0..n).map(|i| x[i] + step[i]).collect();
            x_new = make_strictly_feasible(&xs, lb, ub, 0.0);
            fun(&x_new, &mut f_new);
            nfev += 1;

            let step_h_norm = norm(&step_h);

            if !all_finite(&f_new) {
                delta = 0.25 * step_h_norm;
                continue;
            }

            cost_new =
                if loss != Loss::Linear { loss.eval(&f_new, f_scale, true).0 } else { 0.5 * dot(&f_new, &f_new) };
            actual_reduction = cost - cost_new;
            let (delta_new, ratio) =
                update_tr_radius(delta, actual_reduction, predicted_reduction, step_h_norm, step_h_norm > 0.95 * delta);

            let step_norm = norm(&step);
            termination_status = check_termination(actual_reduction, cost, step_norm, norm(&x), ratio, ftol, xtol);
            if termination_status.is_some() {
                break;
            }

            alpha *= delta / delta_new;
            delta = delta_new;
        }

        if actual_reduction > 0.0 {
            x = x_new;
            f = f_new;
            f_true = f.clone();
            cost = cost_new;

            jacobian(fun, &x, &f, &mut j);
            njev += 1;

            if loss != Loss::Linear {
                let (_, rho) = loss.eval(&f, f_scale, false);
                scale_for_robust_loss(&mut j, &mut f, n, &rho.expect("rho"));
            }

            g = compute_grad(&j, m, n, &f);

            if jac_scale {
                let (s, si) = compute_jac_scale(&j, m, n, Some(&scale_inv));
                scale = s;
                scale_inv = si;
            }
        }
        iteration += 1;
    }

    let status = termination_status.unwrap_or(0);
    let active_mask = find_active_constraints(&x, lb, ub, xtol);
    Ok(LsqResult {
        x,
        cost,
        fun: f_true,
        jac: j,
        grad: g,
        optimality: g_norm,
        active_mask,
        nfev,
        njev,
        nit: iteration,
        status,
    })
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn step_to_bound_and_active_constraints() {
        let (lb, ub) = ([0.0, -1.0], [1.0, f64::INFINITY]);
        let (t, hits) = step_size_to_bound(&[0.5, 0.0], &[1.0, -2.0], &lb, &ub);
        assert_eq!(t, 0.5);
        assert_eq!(hits, vec![1, -1]); // both variables reach a bound at t = 0.5
        let (t, hits) = step_size_to_bound(&[0.5, 0.0], &[0.0, 0.0], &lb, &ub);
        assert!(t.is_infinite() && hits == vec![0, 0]);
        let x = make_strictly_feasible(&[0.0, 5.0], &lb, &ub, 1e-10);
        assert_eq!(x, vec![1e-10, 5.0]);
        assert_eq!(find_active_constraints(&[0.0, 5.0], &lb, &ub, 1e-8), vec![-1, 0]);
    }

    #[test]
    fn minimize_quadratic_picks_the_interior_extremum() {
        // t^2 - 2 t on [0, 3]: minimum at 1, value -1
        assert_eq!(minimize_quadratic_1d(1.0, -2.0, 0.0, 3.0, 0.0), (1.0, -1.0));
        // concave: an end point
        assert_eq!(minimize_quadratic_1d(-1.0, 0.0, 0.0, 2.0, 0.0), (2.0, -4.0));
    }

    /// A Rosenbrock-like fit with a bound that is active, against SciPy 1.18.1:
    ///   least_squares(lambda p: [10*(p[1]-p[0]**2), 1-p[0]], [-2, 2], jac=..., bounds=([-3,-3],[0.5,3]), x_scale='jac')
    #[test]
    fn rosenbrock_with_an_active_bound_matches_scipy() {
        let mut fun = |p: &[f64], f: &mut [f64]| {
            f[0] = 10.0 * (p[1] - p[0] * p[0]);
            f[1] = 1.0 - p[0];
        };
        let mut jac = |p: &[f64], j: &mut [f64]| {
            j[0] = -20.0 * p[0];
            j[1] = 10.0;
            j[2] = -1.0;
            j[3] = 0.0;
        };
        let opts = Options { x_scale: XScale::Jac, ..Options::default() };
        let r = least_squares(&mut fun, Jac::Analytic(&mut jac), &[-2.0, 2.0], &[-3.0, -3.0], &[0.5, 3.0], 2, &opts)
            .unwrap();
        // the minimum on the box is at x0 = 0.5, x1 = 0.25 (cost 0.125)
        assert!((r.x[0] - 0.5).abs() < 1e-6 && (r.x[1] - 0.25).abs() < 1e-6, "{:?}", r.x);
        assert!(r.status > 0);
        assert!((r.cost - 0.125).abs() < 1e-9);
    }
}
