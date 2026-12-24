//! `scipy.optimize.minimize_scalar(method="bounded")`: Brent's bounded scalar minimizer (SciPy's `_minimize_scalar_bounded`,
//! after Forsythe, Malcolm and Moler), operation for operation.

/// What `minimize_scalar(..., method="bounded")` returns that callers use.
#[derive(Clone, Copy, Debug)]
pub struct Bounded {
    /// The minimizer.
    pub x: f64,
    /// The function value there.
    pub fun: f64,
    /// Function evaluations.
    pub nfev: usize,
    /// 0 solved, 1 the evaluation limit was reached, 2 a NaN occurred.
    pub status: u8,
}

/// `np.sign(x)` (0 for 0 and NaN for NaN).
fn sign(x: f64) -> f64 {
    if x > 0.0 {
        1.0
    } else if x < 0.0 {
        -1.0
    } else if x == 0.0 {
        0.0
    } else {
        f64::NAN
    }
}

/// `np.maximum` (NaN wins).
fn maximum(a: f64, b: f64) -> f64 {
    if a.is_nan() || b.is_nan() {
        f64::NAN
    } else if a >= b {
        a
    } else {
        b
    }
}

/// Minimize `func` over `[x1, x2]` to `xatol` in x, with at most `maxiter` evaluations (SciPy's default is 500).
pub fn minimize_scalar_bounded(
    mut func: impl FnMut(f64) -> f64,
    x1: f64,
    x2: f64,
    xatol: f64,
    maxiter: usize,
) -> Result<Bounded, String> {
    if !(x1.is_finite() && x2.is_finite()) {
        return Err("Optimization bounds must be finite scalars.".into());
    }
    if x1 > x2 {
        return Err("The lower bound exceeds the upper bound.".into());
    }
    let mut flag = 0u8;
    let sqrt_eps = 2.2e-16f64.sqrt();
    let golden_mean = 0.5 * (3.0 - 5.0f64.sqrt());
    let (mut a, mut b) = (x1, x2);
    let mut fulc = a + golden_mean * (b - a);
    let (mut nfc, mut xf) = (fulc, fulc);
    let (mut rat, mut e) = (0.0f64, 0.0f64);
    let mut x = xf;
    let mut fx = func(x);
    let mut num = 1usize;
    let mut fu = f64::INFINITY;

    let (mut ffulc, mut fnfc) = (fx, fx);
    let mut xm = 0.5 * (a + b);
    let mut tol1 = sqrt_eps * xf.abs() + xatol / 3.0;
    let mut tol2 = 2.0 * tol1;

    while (xf - xm).abs() > (tol2 - 0.5 * (b - a)) {
        let mut golden = true;
        // check for a parabolic fit
        if e.abs() > tol1 {
            golden = false;
            let mut r = (xf - nfc) * (fx - ffulc);
            let mut q = (xf - fulc) * (fx - fnfc);
            let mut p = (xf - fulc) * q - (xf - nfc) * r;
            q = 2.0 * (q - r);
            if q > 0.0 {
                p = -p;
            }
            q = q.abs();
            r = e;
            e = rat;

            // check for acceptability of the parabola
            if p.abs() < (0.5 * q * r).abs() && p > q * (a - xf) && p < q * (b - xf) {
                rat = (p + 0.0) / q;
                x = xf + rat;
                if (x - a) < tol2 || (b - x) < tol2 {
                    let si = sign(xm - xf) + if xm - xf == 0.0 { 1.0 } else { 0.0 };
                    rat = tol1 * si;
                }
            } else {
                golden = true;
            }
        }

        if golden {
            e = if xf >= xm { a - xf } else { b - xf };
            rat = golden_mean * e;
        }

        let si = sign(rat) + if rat == 0.0 { 1.0 } else { 0.0 };
        x = xf + si * maximum(rat.abs(), tol1);
        fu = func(x);
        num += 1;

        if fu <= fx {
            if x >= xf {
                a = xf;
            } else {
                b = xf;
            }
            fulc = nfc;
            ffulc = fnfc;
            nfc = xf;
            fnfc = fx;
            xf = x;
            fx = fu;
        } else {
            if x < xf {
                a = x;
            } else {
                b = x;
            }
            if fu <= fnfc || nfc == xf {
                fulc = nfc;
                ffulc = fnfc;
                nfc = x;
                fnfc = fu;
            } else if fu <= ffulc || fulc == xf || fulc == nfc {
                fulc = x;
                ffulc = fu;
            }
        }

        xm = 0.5 * (a + b);
        tol1 = sqrt_eps * xf.abs() + xatol / 3.0;
        tol2 = 2.0 * tol1;

        if num >= maxiter {
            flag = 1;
            break;
        }
    }

    if xf.is_nan() || fx.is_nan() || fu.is_nan() {
        flag = 2;
    }
    Ok(Bounded { x: xf, fun: fx, nfev: num, status: flag })
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn finds_the_minimum_of_scipys_documentation_example() {
        // f(x) = (x - 2) x (x + 2)^2 on (-3, -1): SciPy gives x = -2.0000002026, f = 3.28365179850e-13
        let result = minimize_scalar_bounded(|x| (x - 2.0) * x * (x + 2.0) * (x + 2.0), -3.0, -1.0, 1e-5, 500).unwrap();
        assert_eq!(result.status, 0);
        assert!((result.x + 2.0000002026).abs() < 1e-9, "{}", result.x);
        assert!((result.fun - 3.28365179850e-13).abs() < 1e-18, "{}", result.fun);
    }

    #[test]
    fn a_quadratic_is_found_within_the_tolerance() {
        let result = minimize_scalar_bounded(|x| (x - 0.3) * (x - 0.3), -1.0, 2.0, 0.1, 500).unwrap();
        assert!((result.x - 0.3).abs() < 0.1);
    }
}
