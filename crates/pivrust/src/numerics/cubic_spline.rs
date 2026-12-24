//! `scipy.interpolate.CubicSpline(x, y)` with its default not-a-knot ends, for one data column, extrapolating with the
//! end polynomials as SciPy does.
//!
//! The derivatives at the knots come from the same tridiagonal system SciPy builds, solved by a port of LAPACK's `dgtsv`
//! (Gaussian elimination with row interchanges), so the coefficients agree with SciPy to rounding. The three-point case
//! (a parabola) solves its 3 x 3 system by LU with partial pivoting as `scipy.linalg.solve` does.

/// The interval `i` with `x[i] <= v < x[i + 1]` that SciPy's `PPoly` and `RegularGridInterpolator` pick: the first or the
/// last interval for a `v` beyond the ends (extrapolation), the last for `v == x[n - 1]`. `x` is increasing with at
/// least two entries and `v` is not NaN.
pub fn find_interval(x: &[f64], v: f64) -> usize {
    let n = x.len();
    debug_assert!(n >= 2);
    if !(x[0] <= v && v <= x[n - 1]) {
        return if v < x[0] { 0 } else { n - 2 };
    }
    if v == x[n - 1] {
        return n - 2;
    }
    // the last i <= n - 2 with x[i] <= v
    let (mut low, mut high) = (0usize, n - 2);
    while low < high {
        let mid = (low + high).div_ceil(2);
        if x[mid] <= v {
            low = mid;
        } else {
            high = mid - 1;
        }
    }
    low
}

/// LAPACK `dgtsv` for one right-hand side: solves the tridiagonal system with sub-diagonal `dl`, diagonal `d` and
/// super-diagonal `du` (destroyed), the solution replacing `b`.
fn gtsv(dl: &mut [f64], d: &mut [f64], du: &mut [f64], b: &mut [f64]) -> Result<(), String> {
    let n = d.len();
    let singular = || "singular matrix".to_string();
    if n == 0 {
        return Ok(());
    }
    if n == 1 {
        if d[0] == 0.0 {
            return Err(singular());
        }
        b[0] /= d[0];
        return Ok(());
    }
    for i in 0..n - 2 {
        if d[i].abs() >= dl[i].abs() {
            if d[i] == 0.0 {
                return Err(singular());
            }
            let fact = dl[i] / d[i];
            d[i + 1] -= fact * du[i];
            b[i + 1] -= fact * b[i];
            dl[i] = 0.0;
        } else {
            let fact = d[i] / dl[i];
            d[i] = dl[i];
            let temp = d[i + 1];
            d[i + 1] = du[i] - fact * temp;
            dl[i] = du[i + 1];
            du[i + 1] = -fact * dl[i];
            du[i] = temp;
            let temp = b[i];
            b[i] = b[i + 1];
            b[i + 1] = temp - fact * b[i + 1];
        }
    }
    let i = n - 2;
    if d[i].abs() >= dl[i].abs() {
        if d[i] == 0.0 {
            return Err(singular());
        }
        let fact = dl[i] / d[i];
        d[i + 1] -= fact * du[i];
        b[i + 1] -= fact * b[i];
    } else {
        let fact = d[i] / dl[i];
        d[i] = dl[i];
        let temp = d[i + 1];
        d[i + 1] = du[i] - fact * temp;
        du[i] = temp;
        let temp = b[i];
        b[i] = b[i + 1];
        b[i + 1] = temp - fact * b[i + 1];
    }
    if d[n - 1] == 0.0 {
        return Err(singular());
    }
    b[n - 1] /= d[n - 1];
    b[n - 2] = (b[n - 2] - du[n - 2] * b[n - 1]) / d[n - 2];
    for i in (0..n - 2).rev() {
        b[i] = (b[i] - du[i] * b[i + 1] - dl[i] * b[i + 2]) / d[i];
    }
    Ok(())
}

/// Solve a dense 3 x 3 system by LU with partial pivoting.
fn solve3(mut a: [[f64; 3]; 3], mut b: [f64; 3]) -> Result<[f64; 3], String> {
    for k in 0..3 {
        let mut pivot = k;
        for i in k + 1..3 {
            if a[i][k].abs() > a[pivot][k].abs() {
                pivot = i;
            }
        }
        if a[pivot][k] == 0.0 {
            return Err("singular matrix".into());
        }
        a.swap(k, pivot);
        b.swap(k, pivot);
        for i in k + 1..3 {
            let factor = a[i][k] / a[k][k];
            for j in k..3 {
                a[i][j] -= factor * a[k][j];
            }
            b[i] -= factor * b[k];
        }
    }
    let mut x = [0.0; 3];
    for i in (0..3).rev() {
        let mut total = b[i];
        for j in i + 1..3 {
            total -= a[i][j] * x[j];
        }
        x[i] = total / a[i][i];
    }
    Ok(x)
}

/// A not-a-knot cubic spline through `(x, y)`.
pub struct CubicSpline {
    x: Vec<f64>,
    /// Per interval `[c3, c2, c1, c0]` as SciPy stores them: `c[0] (t)^3 + c[1] t^2 + c[2] t + c[3]` with `t = v - x[i]`.
    c: Vec<[f64; 4]>,
}

impl CubicSpline {
    /// `x` strictly increasing, at least two points, `y` finite and of the same length.
    pub fn new(x: &[f64], y: &[f64]) -> Result<Self, String> {
        let n = x.len();
        if n < 2 {
            return Err("`x` must contain at least 2 elements.".into());
        }
        if y.len() != n {
            return Err("The length of `y` along `axis` doesn't match the length of `x`".into());
        }
        if !x.iter().all(|v| v.is_finite()) {
            return Err("`x` must contain only finite values.".into());
        }
        if !y.iter().all(|v| v.is_finite()) {
            return Err("`y` must contain only finite values.".into());
        }
        let dx: Vec<f64> = x.windows(2).map(|w| w[1] - w[0]).collect();
        if dx.iter().any(|&d| d <= 0.0) {
            return Err("`x` must be strictly increasing sequence.".into());
        }
        let slope: Vec<f64> = (0..n - 1).map(|i| (y[i + 1] - y[i]) / dx[i]).collect();
        let s: Vec<f64> = if n == 2 {
            // not-a-knot is a convention here: both end slopes are the chord's
            vec![slope[0], slope[0]]
        } else if n == 3 {
            // a parabola through the three points
            let a = [[1.0, 1.0, 0.0], [dx[1], 2.0 * (dx[0] + dx[1]), dx[0]], [0.0, 1.0, 1.0]];
            let b = [2.0 * slope[0], 3.0 * (dx[0] * slope[1] + dx[1] * slope[0]), 2.0 * slope[1]];
            solve3(a, b)?.to_vec()
        } else {
            let mut d = vec![0.0; n];
            let mut du = vec![0.0; n - 1];
            let mut dl = vec![0.0; n - 1];
            let mut b = vec![0.0; n];
            for i in 1..n - 1 {
                d[i] = 2.0 * (dx[i - 1] + dx[i]);
                b[i] = 3.0 * (dx[i] * slope[i - 1] + dx[i - 1] * slope[i]);
            }
            for i in 1..n - 1 {
                du[i] = dx[i - 1]; // A[0, i + 1]
            }
            for i in 0..n - 2 {
                dl[i] = dx[i + 1]; // A[2, i]
            }
            // not-a-knot at the start
            d[0] = dx[1];
            let span = x[2] - x[0];
            du[0] = span;
            b[0] = (((dx[0] + 2.0 * span) * dx[1]) * slope[0] + (dx[0] * dx[0]) * slope[1]) / span;
            // and at the end
            d[n - 1] = dx[n - 3];
            let span = x[n - 1] - x[n - 3];
            dl[n - 2] = span;
            b[n - 1] =
                ((dx[n - 2] * dx[n - 2]) * slope[n - 3] + ((2.0 * span + dx[n - 2]) * dx[n - 3]) * slope[n - 2]) / span;
            gtsv(&mut dl, &mut d, &mut du, &mut b)?;
            b
        };
        let c = (0..n - 1)
            .map(|i| {
                let t = (s[i] + s[i + 1] - 2.0 * slope[i]) / dx[i];
                [t / dx[i], (slope[i] - s[i]) / dx[i] - t, s[i], y[i]]
            })
            .collect();
        Ok(Self { x: x.to_vec(), c })
    }

    /// The spline at `v` (NaN for NaN), extrapolating with the first or last polynomial.
    pub fn eval(&self, v: f64) -> f64 {
        if v.is_nan() {
            return f64::NAN;
        }
        let interval = find_interval(&self.x, v);
        let t = v - self.x[interval];
        let c = &self.c[interval];
        // SciPy's `evaluate_poly1`: the constant term first, the power of t built up by repeated multiplication
        let mut result = 0.0;
        let mut power = 1.0;
        for k in 0..4 {
            result += c[3 - k] * power * 1.0;
            if k < 3 {
                power *= t;
            }
        }
        result
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn interpolates_the_data_and_reproduces_a_cubic_exactly() {
        // not-a-knot spline through samples of a cubic is that cubic, also outside the data
        let f = |x: f64| 0.5 * x * x * x - 2.0 * x * x + x + 3.0;
        for n in [2usize, 3, 4, 5, 9] {
            let x: Vec<f64> = (0..n).map(|k| 16.0 * k as f64 + 3.0).collect();
            let y: Vec<f64> = x.iter().map(|&v| if n <= 3 { 0.5 * v + 1.0 } else { f(v / 16.0) }).collect();
            let spline = CubicSpline::new(&x, &y).unwrap();
            for (xi, yi) in x.iter().zip(&y) {
                assert!((spline.eval(*xi) - yi).abs() < 1e-9 * (1.0 + yi.abs()), "n={n} at {xi}");
            }
            if n >= 4 {
                for probe in [-10.0, 7.5, 20.0, 16.0 * (n - 1) as f64 + 30.0] {
                    let expected = f(probe / 16.0);
                    assert!((spline.eval(probe) - expected).abs() < 1e-8 * (1.0 + expected.abs()), "n={n} at {probe}");
                }
            }
        }
    }

    #[test]
    fn the_interval_search_follows_scipy() {
        let x = [0.0, 1.0, 3.0, 4.0];
        assert_eq!(find_interval(&x, -5.0), 0);
        assert_eq!(find_interval(&x, 0.0), 0);
        assert_eq!(find_interval(&x, 1.0), 1);
        assert_eq!(find_interval(&x, 2.9), 1);
        assert_eq!(find_interval(&x, 3.0), 2);
        assert_eq!(find_interval(&x, 4.0), 2);
        assert_eq!(find_interval(&x, 9.0), 2);
    }
}
