//! The part of minFunc (Mark Schmidt, 2005) that PIVlab's wOFV uses: limited-memory BFGS with Armijo backtracking.
//! It follows `+wOFV/OptimizationSolvers/minFunc/minFunc/` step for step (`minFunc.m`
//! with method 'lbfgs' and `LS_type` 0, `lbfgsAdd.m`, `lbfgsProd.m`, `ArmijoBacktrack.m` with `LS_interp` 2 and
//! `LS_multi` 0, and `polyinterp.m`). No other method, line search or option of minFunc is implemented.

use crate::numerics::sum::{add_scaled, dot, pairwise_sum};

#[derive(Clone, Debug)]
pub struct Options {
    pub max_iter: usize,
    pub max_fun_evals: usize,
    pub corrections: usize,
    pub prog_tol: f64,
    pub opt_tol: f64,
    pub c1: f64,
}

impl Default for Options {
    fn default() -> Self {
        Self { max_iter: 100, max_fun_evals: 300, corrections: 8, prog_tol: 1e-5, opt_tol: 1e-5, c1: 1e-4 }
    }
}

#[derive(Clone, Debug)]
pub struct MinResult {
    pub x: Vec<f64>,
    pub f: f64,
    pub iterations: usize,
    pub func_count: usize,
    pub message: &'static str,
    pub fval: Vec<f64>,
    pub func_count_trace: Vec<usize>,
}

#[inline]
fn is_legal(value: f64) -> bool {
    value.is_finite()
}

fn all_legal(values: &[f64]) -> bool {
    values.iter().all(|v| v.is_finite())
}

fn max_abs(values: impl Iterator<Item = f64>) -> f64 {
    values.fold(0.0, |m, v| if v.abs() > m || v.is_nan() { v.abs() } else { m })
}

/// `polyinterp.m` for two points with values and slopes: the minimizer of the cubic through them, kept between `lower`
/// and `upper`; the middle of the bounds when the cubic has no minimum.
pub fn poly_interp_cubic(x1: f64, f1: f64, g1: f64, x2: f64, f2: f64, g2: f64, lower: f64, upper: f64) -> f64 {
    let ((xl, fl, gl), (xh, fh, gh)) =
        if x1 <= x2 { ((x1, f1, g1), (x2, f2, g2)) } else { ((x2, f2, g2), (x1, f1, g1)) };
    let d1 = gl + gh - 3.0 * (fl - fh) / (xl - xh);
    let root = d1 * d1 - gl * gh;
    if root < 0.0 || root.is_nan() {
        return (upper + lower) / 2.0;
    }
    let d2 = root.sqrt();
    let position = xh - (xh - xl) * ((gh + d2 - d1) / (gh - gl + 2.0 * d2));
    position.max(lower).min(upper)
}

/// `polyinterp.m` for the two constraints `ArmijoBacktrack.m` uses when the gradient at the new point is not finite: the
/// value and slope at 0 (`f`, `gtd`) and the value at `t` (`f_new`), a quadratic. The best of the bounds, the sample
/// points and the critical point of the quadratic that lie inside `[0, t]`.
fn poly_interp_quadratic(f: f64, gtd: f64, t: f64, f_new: f64) -> f64 {
    let (lower, upper) = (0.0, t);
    // p(x) = a x^2 + b x + c through p(0) = f, p'(0) = gtd, p(t) = f_new
    let c = f;
    let b = gtd;
    let a = (f_new - c - b * t) / (t * t);
    let derivative = [2.0 * a, b];
    let mut candidates = vec![lower, upper, 0.0, t];
    if !derivative.iter().any(|v| v.is_infinite()) && derivative[0] != 0.0 {
        candidates.push(-derivative[1] / derivative[0]);
    }
    let (mut best, mut position) = (f64::INFINITY, (lower + upper) / 2.0);
    for candidate in candidates {
        if lower <= candidate && candidate <= upper {
            let value = (a * candidate + b) * candidate + c;
            if value < best {
                position = candidate;
                best = value;
            }
        }
    }
    position
}

/// `ArmijoBacktrack.m` with `LS_interp` 2 and `LS_multi` 0. Returns step, new point, value, gradient, evaluations.
#[allow(clippy::too_many_arguments)]
fn armijo_backtrack<F>(
    function: &mut F,
    x: &[f64],
    mut t: f64,
    d: &[f64],
    f: f64,
    g: &[f64],
    gtd: f64,
    c1: f64,
    prog_tol: f64,
) -> (f64, Vec<f64>, f64, Vec<f64>, usize)
where
    F: FnMut(&[f64], &mut [f64]) -> f64,
{
    let n = x.len();
    let mut trial = vec![0.0; n];
    let mut g_new = vec![0.0; n];
    let point = |trial: &mut Vec<f64>, t: f64| {
        for i in 0..n {
            trial[i] = x[i] + t * d[i];
        }
    };
    point(&mut trial, t);
    let mut f_new = function(&trial, &mut g_new);
    let mut evaluations = 1;
    while f_new > f + c1 * t * gtd || !is_legal(f_new) {
        let previous = t;
        if !is_legal(f_new) {
            t *= 0.5;
        } else if !all_legal(&g_new) {
            t = poly_interp_quadratic(f, gtd, t, f_new);
        } else {
            t = poly_interp_cubic(0.0, f, gtd, t, f_new, dot(&g_new, d), 0.0, t);
        }
        if t < previous * 1e-3 {
            t = previous * 1e-3;
        } else if t > previous * 0.6 {
            t = previous * 0.6;
        }
        point(&mut trial, t);
        f_new = function(&trial, &mut g_new);
        evaluations += 1;
        if max_abs(d.iter().map(|v| t * v)) <= prog_tol {
            t = 0.0;
            f_new = f;
            g_new.copy_from_slice(g);
            break;
        }
    }
    point(&mut trial, t);
    (t, trial, f_new, g_new, evaluations)
}

/// lbfgsAdd.m and lbfgsProd.m: the stored steps and gradient changes, as a ring buffer addressed from one.
struct History {
    s: Vec<Vec<f64>>,
    y: Vec<Vec<f64>>,
    ys: Vec<f64>,
    start: usize,
    end: usize,
    hdiag: f64,
}

impl History {
    fn new(size: usize, corrections: usize) -> Self {
        Self {
            s: vec![vec![0.0; size]; corrections],
            y: vec![vec![0.0; size]; corrections],
            ys: vec![0.0; corrections],
            start: 1,
            end: 0,
            hdiag: 1.0,
        }
    }

    fn add(&mut self, y: &[f64], s: &[f64]) {
        let ys = dot(y, s);
        if ys <= 1e-10 {
            return;
        }
        let corrections = self.s.len();
        if self.end < corrections {
            self.end += 1;
            if self.start != 1 {
                self.start = if self.start == corrections { 1 } else { self.start + 1 };
            }
        } else {
            self.start = 2.min(corrections);
            self.end = 1;
        }
        self.s[self.end - 1].copy_from_slice(s);
        self.y[self.end - 1].copy_from_slice(y);
        self.ys[self.end - 1] = ys;
        self.hdiag = ys / dot(y, y);
    }

    fn direction(&self, g: &[f64]) -> Vec<f64> {
        let corrections = self.s.len();
        let order: Vec<usize> = if self.start == 1 {
            (1..=self.end).collect()
        } else {
            (self.start..=corrections).chain(1..=self.end).collect()
        };
        let (mut alpha, mut beta) = (vec![0.0; corrections], vec![0.0; corrections]);
        let mut d: Vec<f64> = g.iter().map(|v| -v).collect();
        for &i in order.iter().rev() {
            alpha[i - 1] = dot(&self.s[i - 1], &d) / self.ys[i - 1];
            add_scaled(&mut d, -alpha[i - 1], &self.y[i - 1]);
        }
        for dk in d.iter_mut() {
            *dk *= self.hdiag;
        }
        for &i in &order {
            beta[i - 1] = dot(&self.y[i - 1], &d) / self.ys[i - 1];
            let factor = alpha[i - 1] - beta[i - 1];
            add_scaled(&mut d, factor, &self.s[i - 1]);
        }
        d
    }
}

/// Minimize `function(x, gradient_out) -> value` from `x0` like `minFunc(..., struct('METHOD', 'lbfgs', 'LS_type', 0))`.
pub fn minfunc<F>(function: &mut F, x0: &[f64], options: &Options) -> Result<MinResult, String>
where
    F: FnMut(&[f64], &mut [f64]) -> f64,
{
    let n = x0.len();
    let (max_iter, max_evals, prog_tol, opt_tol) =
        (options.max_iter, options.max_fun_evals, options.prog_tol, options.opt_tol);
    let mut x = x0.to_vec();
    let mut g = vec![0.0; n];
    let mut f = function(&x, &mut g);
    let mut func_evals = 1usize;
    let (mut fval, mut counts) = (vec![f], vec![func_evals]);
    if max_abs(g.iter().copied()) <= opt_tol {
        return Ok(MinResult {
            x,
            f,
            iterations: 0,
            func_count: 1,
            message: "Optimality Condition below optTol",
            fval,
            func_count_trace: counts,
        });
    }
    let mut history = History::new(n, options.corrections);
    let (mut t, mut d, mut g_old) = (1.0, vec![0.0; n], g.clone());
    let mut message = "Reached Maximum Number of Iterations";
    let mut i = 0;
    for iteration in 1..=max_iter {
        i = iteration;
        if i == 1 {
            d = g.iter().map(|v| -v).collect();
        } else {
            let y: Vec<f64> = g.iter().zip(&g_old).map(|(a, b)| a - b).collect();
            let s: Vec<f64> = d.iter().map(|v| t * v).collect();
            history.add(&y, &s);
            d = history.direction(&g);
        }
        g_old.copy_from_slice(&g);
        if !all_legal(&d) {
            return Err("Step direction is illegal".into());
        }
        let gtd = dot(&g, &d);
        if gtd > -prog_tol {
            message = "Directional Derivative below progTol";
            break;
        }
        t = if i == 1 {
            let absolute: Vec<f64> = g.iter().map(|v| v.abs()).collect();
            1.0f64.min(1.0 / pairwise_sum(&absolute))
        } else {
            1.0
        };
        let f_old = f;
        let (t_new, x_new, f_new, g_new, evaluations) =
            armijo_backtrack(function, &x, t, &d, f, &g, gtd, options.c1, prog_tol);
        t = t_new;
        x = x_new;
        f = f_new;
        g = g_new;
        func_evals += evaluations;
        fval.push(f);
        counts.push(func_evals);
        if max_abs(g.iter().copied()) <= opt_tol {
            message = "Optimality Condition below optTol";
            break;
        }
        if max_abs(d.iter().map(|v| t * v)) <= prog_tol {
            message = "Step Size below progTol";
            break;
        }
        if (f - f_old).abs() < prog_tol {
            message = "Function Value changing by less than progTol";
            break;
        }
        if func_evals >= max_evals {
            message = "Reached Maximum Number of Function Evaluations";
            break;
        }
        if i == max_iter {
            message = "Reached Maximum Number of Iterations";
            break;
        }
    }
    Ok(MinResult { x, f, iterations: i, func_count: func_evals, message, fval, func_count_trace: counts })
}

#[cfg(test)]
mod tests {
    use super::*;

    fn rosen(x: &[f64], g: &mut [f64]) -> f64 {
        let n = x.len();
        let mut value = 0.0;
        g.iter_mut().for_each(|v| *v = 0.0);
        for i in 0..n - 1 {
            value += 100.0 * (x[i + 1] - x[i] * x[i]).powi(2) + (1.0 - x[i]).powi(2);
            g[i] += -400.0 * x[i] * (x[i + 1] - x[i] * x[i]) - 2.0 * (1.0 - x[i]);
            g[i + 1] += 200.0 * (x[i + 1] - x[i] * x[i]);
        }
        value
    }

    #[test]
    fn minimizes_rosenbrock_to_its_optimum() {
        let mut f = rosen;
        let result = minfunc(
            &mut f,
            &[-1.2, 1.0, -0.5, 0.8],
            &Options { max_iter: 500, max_fun_evals: 2000, ..Options::default() },
        )
        .unwrap();
        assert!(result.f < 1e-4, "{result:?}"); // progTol 1e-5 stops it near, not at, the optimum
        assert!(result.x.iter().all(|v| (v - 1.0).abs() < 1e-2), "{:?}", result.x);
        assert_eq!(result.func_count_trace.len(), result.fval.len());
    }

    #[test]
    fn cubic_interpolation_finds_the_cubic_minimum() {
        // f(t) = (t - 1)^2 (t + 3), as tests/test_piv_minfunc.py
        let f = |t: f64| (t - 1.0).powi(2) * (t + 3.0);
        let g = |t: f64| 2.0 * (t - 1.0) * (t + 3.0) + (t - 1.0).powi(2);
        let step = poly_interp_cubic(0.0, f(0.0), g(0.0), 2.0, f(2.0), g(2.0), 0.0, 2.0);
        assert!((step - 1.0).abs() < 1e-12);
        let step = poly_interp_cubic(0.0, 0.0, -1.0, 1.0, 5.0, 8.0, 0.0, 1.0);
        assert!((0.0..=1.0).contains(&step));
    }

    #[test]
    fn stops_at_once_when_the_gradient_is_already_small() {
        let mut f = |x: &[f64], g: &mut [f64]| {
            g[0] = 1e-7 * x[0];
            0.5e-7 * x[0] * x[0]
        };
        let result = minfunc(&mut f, &[1.0], &Options::default()).unwrap();
        assert_eq!((result.iterations, result.func_count), (0, 1));
    }

    #[test]
    fn quadratic_interpolation_respects_the_bounds() {
        // p(0) = 1, p'(0) = -2, p(1) = 3: a = 4, minimum of 4x^2 - 2x + 1 at x = 0.25 inside [0, 1]
        assert!((poly_interp_quadratic(1.0, -2.0, 1.0, 3.0) - 0.25).abs() < 1e-15);
    }
}
