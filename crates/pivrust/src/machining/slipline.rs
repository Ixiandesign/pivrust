//! Slip-line field (XX'/YY' curves) and the Merchant/Mohr traction extrapolation
//! (`compute_slipline_field`, `compute_slipline_traction`, `_slipline_fit_worker`).
//!
//! The per-streamline Gaussian fit of the shear-rate profile is `shear_integration.fit_shear_profile`, which lives in
//! [`crate::machining::shear`] (a bounded trust-region least squares on [`crate::numerics::trf`]); [`default_fit`] adapts it.
//! [`compute_slipline_field`] takes the fit as a parameter. The shear-rate interpolation is
//! [`crate::machining::shear::interp2_linear`].
//!
//! Streamlines run in parallel on a thread pool of `workers` threads; each fit is sequential and independent of the
//! others, so the result does not depend on the number of threads.

use rayon::prelude::*;

use crate::numerics::interp::{interp, linspace};
use crate::numerics::sum::pairwise_sum;

use crate::machining::shear::{self, matlab_round};

/// What the slip-line code takes from `fit_shear_profile`: the centre and the two widths (`sigma_lo`, `sigma_hi`).
#[derive(Clone, Copy, Debug)]
pub struct ShearFit {
    /// Centre.
    pub mu: f64,
    /// Standard deviation before the centre.
    pub sigma_lo: f64,
    /// Standard deviation after the centre.
    pub sigma_hi: f64,
}

/// A fit of one shear-rate profile `(distance, shear rate, mode)`; the error is the message of the exception the
/// Python function would raise.
pub type FitFn = dyn Fn(&[f64], &[f64], &str) -> Result<ShearFit, String> + Sync;

/// The fit of `shear_integration.fit_shear_profile` ([`crate::machining::shear::fit_shear_profile`]) as the slip-line code uses it.
pub fn default_fit(distance: &[f64], sr_adj: &[f64], mode: &str) -> Result<ShearFit, String> {
    shear::fit_shear_profile(distance, sr_adj, mode).map(|f| ShearFit {
        mu: f.mu,
        sigma_lo: f.sigma_lo,
        sigma_hi: f.sigma_hi,
    })
}

/// Python's `max(a, b)` of two floats (`a` unless `b > a`).
#[inline]
fn pmax(a: f64, b: f64) -> f64 {
    if b > a {
        b
    } else {
        a
    }
}

// --- the field -------------------------------------------------------------------------------------------------------------

/// A streamline with a valid fit (`_slipline_fit_worker`'s record).
#[derive(Clone, Debug)]
pub struct Record {
    /// Centre of the shear zone, as a distance along the streamline in m.
    pub mu: f64,
    /// Mean standard deviation of the two sides in m.
    pub sigma: f64,
    /// Standard deviation before the centre in m.
    pub sigma_lo: f64,
    /// Standard deviation after the centre in m.
    pub sigma_hi: f64,
    /// Start of the shear zone: three standard deviations before the centre.
    pub lo: f64,
    /// End of the shear zone: three standard deviations after the centre.
    pub hi: f64,
    /// Distance along the streamline in m.
    pub d: Vec<f64>,
    /// Horizontal positions in px.
    pub xs: Vec<f64>,
    /// Vertical positions in px.
    pub ys: Vec<f64>,
}

/// `np.nanmean` of the values (NaN skipped), for at least one number.
fn nanmean(values: &[f64]) -> f64 {
    let kept: Vec<f64> = values.iter().map(|&v| if v.is_nan() { 0.0 } else { v }).collect();
    let count = values.iter().filter(|v| !v.is_nan()).count();
    pairwise_sum(&kept) / count as f64
}

/// `_slipline_fit_worker`: the fit record of one streamline (`d` the distance along it, `sr` the shear rate on it), or
/// `None` when the profile has too few points, the fit fails or its widths are not usable.
pub fn slipline_fit_worker(
    xs: &[f64],
    ys: &[f64],
    d: &[f64],
    sr: &[f64],
    fit_mode: &str,
    fit: &FitFn,
) -> Option<Record> {
    let n = d.len();
    let n_tail = 3.max(matlab_round(0.15 * n as f64)) as usize;
    // tail = concat(sr[:n_tail], sr[max(n - n_tail, 0):])
    let mut tail: Vec<f64> = sr[..n_tail.min(n)].to_vec();
    tail.extend_from_slice(&sr[n.saturating_sub(n_tail)..]);
    let sr_base = if tail.iter().any(|v| v.is_finite()) { nanmean(&tail) } else { 0.0 };
    let sr_adj: Vec<f64> = sr.iter().map(|v| v - sr_base).collect();
    let fit_pt: Vec<usize> = (0..n).filter(|&i| d[i].is_finite() && sr_adj[i].is_finite()).collect();
    if fit_pt.len() < 10 {
        return None;
    }
    let dd: Vec<f64> = fit_pt.iter().map(|&i| d[i]).collect();
    let yy: Vec<f64> = fit_pt.iter().map(|&i| sr_adj[i]).collect();
    let fitted = fit(&dd, &yy, fit_mode).ok()?;

    let (mut mu, s_lo, s_hi) = (fitted.mu, fitted.sigma_lo, fitted.sigma_hi);
    if !(mu.is_finite() && s_lo.is_finite() && s_hi.is_finite() && s_lo > 0.0 && s_hi > 0.0) {
        return None;
    }
    let lo = pmax(mu - 3.0 * s_lo, d[0]);
    let hi = if mu + 3.0 * s_hi < d[n - 1] { mu + 3.0 * s_hi } else { d[n - 1] }; // Python's min(a, b): a unless b < a
    if !(hi > lo) {
        return None;
    }
    mu = if hi < pmax(mu, lo) { hi } else { pmax(mu, lo) }; // min(max(mu, lo), hi)
    Some(Record {
        mu,
        sigma: 0.5 * (s_lo + s_hi),
        sigma_lo: s_lo,
        sigma_hi: s_hi,
        lo,
        hi,
        d: d.to_vec(),
        xs: xs.to_vec(),
        ys: ys.to_vec(),
    })
}

/// `_interp1_extrap`: `np.interp` with linear extrapolation beyond both ends (MATLAB `interp1(..., "extrap")`).
fn interp1_extrap(x: &[f64], y: &[f64], xq: f64) -> f64 {
    let n = x.len();
    if xq < x[0] {
        let dx = x[1] - x[0];
        return if dx != 0.0 { y[0] + (xq - x[0]) * (y[1] - y[0]) / dx } else { y[0] };
    }
    if xq > x[n - 1] {
        let dx = x[n - 1] - x[n - 2];
        return if dx != 0.0 { y[n - 1] + (xq - x[n - 1]) * (y[n - 1] - y[n - 2]) / dx } else { y[n - 1] };
    }
    interp(xq, x, y)
}

/// `np.gradient(v)` of at least two samples, unit spacing, first-order edges.
fn gradient(v: &[f64]) -> Vec<f64> {
    let n = v.len();
    let mut out = vec![0.0; n];
    out[0] = (v[1] - v[0]) / 1.0;
    out[n - 1] = (v[n - 1] - v[n - 2]) / 1.0;
    for i in 1..n - 1 {
        out[i] = (v[i + 1] - v[i - 1]) / 2.0;
    }
    out
}

/// NumPy's `a % b` for floats with `b > 0` (`npy_divmod`: the sign of the result follows `b`).
fn remainder(a: f64, b: f64) -> f64 {
    let mut m = a % b; // fmod
    if m != 0.0 {
        if (b < 0.0) != (m < 0.0) {
            m += b;
        }
    } else {
        m = 0.0f64.copysign(b);
    }
    m
}

/// One YY' curve: the point at fraction `p` of every streamline's fitted band, and the angle of the curve there.
#[derive(Clone, Debug)]
pub struct YyCurve {
    /// Place across the shear zone, from 0 at its start to 1 at its end.
    pub p: f64,
    /// Horizontal positions in px, one per streamline.
    pub x: Vec<f64>,
    /// Vertical positions in px, one per streamline.
    pub y: Vec<f64>,
    /// Direction of the curve in degrees, 0 to 180.
    pub angle_deg: Vec<f64>,
}

/// Slip lines in the shear zone.
#[derive(Clone, Debug)]
pub struct SliplineField {
    /// Each curve as `[x, y]` rows.
    pub xx_curves: Vec<Vec<[f64; 2]>>,
    /// Curves along the shear zone, across the streamlines.
    pub yy_curves: Vec<YyCurve>,
    /// Place of each of these curves across the zone, from 0 to 1.
    pub percentages: Vec<f64>,
    /// Streamlines with a usable fit.
    pub valid_idx: Vec<usize>,
    /// Streamlines without.
    pub failed_idx: Vec<usize>,
    /// The fits.
    pub records: Vec<Record>,
}

/// Why [`compute_slipline_field`] gives no field.
#[derive(Clone, Debug, PartialEq, Eq)]
pub enum FieldError {
    /// The `ValueError` of the Python function: fewer than two streamlines have a valid fit.
    TooFewFits(&'static str),
    /// A case NumPy turns into an `IndexError` (NaN coordinates, a one-row grid): the caller falls back to Python.
    Unsupported(String),
}

/// `compute_slipline_field` for streamlines given as `(original index, x, y)`; `pre_failed` lists the streamlines the
/// caller dropped already (too short, not 2-D). The shear rate is interpolated from `field` (`rows x cols`, on the
/// regular axes `x_ax` and `y_ax`).
#[allow(clippy::too_many_arguments)]
pub fn compute_slipline_field(
    paths: &[(usize, Vec<f64>, Vec<f64>)],
    pre_failed: &[usize],
    x_ax: &[f64],
    y_ax: &[f64],
    field: &[f64],
    pixel_size_m: f64,
    fit_mode: &str,
    workers: usize,
    fit: &FitFn,
) -> Result<SliplineField, FieldError> {
    let (rows, cols) = (y_ax.len(), x_ax.len());
    let (x0, x1, y0, y1) = (x_ax[0], x_ax[cols - 1], y_ax[0], y_ax[rows - 1]);
    // d (cumulative length in metres) and the shear rate along every streamline
    struct Task {
        k: usize,
        xs: Vec<f64>,
        ys: Vec<f64>,
        d: Vec<f64>,
        sr: Vec<f64>,
    }
    let mut tasks: Vec<Task> = Vec::new();
    let mut failed_idx: Vec<usize> = pre_failed.to_vec();
    for (k, xs, ys) in paths {
        let mut d = Vec::with_capacity(xs.len());
        let mut cumulative = 0.0;
        d.push(0.0 * pixel_size_m);
        for i in 1..xs.len() {
            cumulative += (xs[i] - xs[i - 1]).hypot(ys[i] - ys[i - 1]);
            d.push(cumulative * pixel_size_m);
        }
        let sr = shear::interp2_linear(field, rows, cols, x0, x1, y0, y1, xs, ys).map_err(FieldError::Unsupported)?;
        if sr.iter().all(|v| v.is_nan()) {
            failed_idx.push(*k);
            continue;
        }
        tasks.push(Task { k: *k, xs: xs.clone(), ys: ys.clone(), d, sr });
    }

    let work = |t: &Task| slipline_fit_worker(&t.xs, &t.ys, &t.d, &t.sr, fit_mode, fit);
    let fitted: Vec<Option<Record>> = if workers > 1 && tasks.len() >= 8 {
        match rayon::ThreadPoolBuilder::new().num_threads(workers).build() {
            Ok(pool) => pool.install(|| tasks.par_iter().map(work).collect()),
            Err(_) => tasks.iter().map(work).collect(),
        }
    } else {
        tasks.iter().map(work).collect()
    };

    let mut valid_idx = Vec::new();
    let mut records = Vec::new();
    for (task, rec) in tasks.iter().zip(fitted) {
        match rec {
            Some(r) => {
                valid_idx.push(task.k);
                records.push(r);
            }
            None => failed_idx.push(task.k),
        }
    }
    failed_idx.sort_unstable();

    let n_ok = records.len();
    if n_ok < 2 {
        return Err(FieldError::TooFewFits("Fewer than 2 streamlines produced a valid Gaussian shear-rate fit."));
    }

    let mut xx_curves = Vec::with_capacity(n_ok);
    for rec in &records {
        let mut curve: Vec<[f64; 2]> = Vec::new();
        curve.push([interp(rec.lo, &rec.d, &rec.xs), interp(rec.lo, &rec.d, &rec.ys)]);
        for i in 0..rec.d.len() {
            if rec.d[i] >= rec.lo && rec.d[i] <= rec.hi {
                curve.push([rec.xs[i], rec.ys[i]]);
            }
        }
        curve.push([interp(rec.hi, &rec.d, &rec.xs), interp(rec.hi, &rec.d, &rec.ys)]);
        xx_curves.push(curve);
    }

    let n_yy = if n_ok % 2 == 1 { n_ok } else { n_ok - 1 };
    let percentages = linspace(0.0, 1.0, n_yy);
    let degrees = 180.0 / std::f64::consts::PI;
    let mut yy_curves = Vec::with_capacity(n_yy);
    for &p in &percentages {
        let mut xc = vec![0.0; n_ok];
        let mut yc = vec![0.0; n_ok];
        for (ii, rec) in records.iter().enumerate() {
            let (lo, mu, hi) = (rec.lo, rec.mu, rec.hi);
            let s = if p <= 0.5 { lo + (p / 0.5) * (mu - lo) } else { mu + ((p - 0.5) / 0.5) * (hi - mu) };
            xc[ii] = interp1_extrap(&rec.d, &rec.xs, s);
            yc[ii] = interp1_extrap(&rec.d, &rec.ys, s);
        }
        let dx = gradient(&xc);
        let dy = gradient(&yc);
        let angle_deg: Vec<f64> = dy.iter().zip(&dx).map(|(&y, &x)| remainder(y.atan2(x) * degrees, 180.0)).collect();
        yy_curves.push(YyCurve { p, x: xc, y: yc, angle_deg });
    }
    Ok(SliplineField { xx_curves, yy_curves, percentages, valid_idx, failed_idx, records })
}

// --- traction ----------------------------------------------------------------------------------------------------------------

/// Stresses extrapolated from the shear plane into the shear zone.
#[derive(Clone, Debug)]
pub struct Traction {
    /// Mean direction of the middle curve in degrees.
    pub phi_deg: f64,
    /// Force along the shear plane in N.
    pub fs: f64,
    /// Force normal to it in N.
    pub fn_: f64,
    /// Length of the shear plane in m.
    pub l_m: f64,
    /// Its area in m².
    pub area_m2: f64,
    /// Shear stress on the plane in MPa.
    pub tau_max_mpa: f64,
    /// Normal stress on the plane in MPa.
    pub sigma_mean_mpa: f64,
    /// `n_streamlines x n_yy` row-major.
    pub psi_field_deg: Vec<f64>,
    /// Normal stress in MPa, laid out alike.
    pub sigma_field_mpa: Vec<f64>,
    /// Shear stress in MPa, laid out alike.
    pub tau_field_mpa: Vec<f64>,
}

/// `compute_slipline_traction` for the YY' curves given as `(x, y, angle_deg)` triples, each as long as
/// `n_streamlines`.
pub fn compute_slipline_traction(
    n_streamlines: usize,
    curves: &[(&[f64], &[f64], &[f64])],
    fc: f64,
    ff: f64,
    w_m: f64,
    pixel_size_m: f64,
) -> Traction {
    let n_yy = curves.len();
    let mid = n_yy / 2;
    let (xc, yc, ang_mid) = curves[mid];
    let phi_deg = nanmean(ang_mid);
    let phi = phi_deg * (std::f64::consts::PI / 180.0);
    let fs = fc * phi.cos() - ff * phi.sin();
    let fnn = fc * phi.sin() + ff * phi.cos();

    let ok: Vec<usize> = (0..xc.len()).filter(|&i| xc[i].is_finite() && yc[i].is_finite()).collect();
    let segments: Vec<f64> = ok.windows(2).map(|w| (xc[w[1]] - xc[w[0]]).hypot(yc[w[1]] - yc[w[0]])).collect();
    let l_px = pairwise_sum(&segments);
    let l_m = l_px * pixel_size_m;
    let area_m2 = l_m * w_m;
    let tau_max_mpa = (fs / area_m2) / 1e6;
    let sigma_mean_mpa = (fnn / area_m2) / 1e6;

    let mut psi_field = vec![f64::NAN; n_streamlines * n_yy];
    let mut sigma_field = vec![f64::NAN; n_streamlines * n_yy];
    let mut tau_field = vec![f64::NAN; n_streamlines * n_yy];
    let (to_rad, to_deg) = (std::f64::consts::PI / 180.0, 180.0 / std::f64::consts::PI);
    for (pj, (_, _, angle)) in curves.iter().enumerate() {
        for i in 0..n_streamlines {
            let psi = (ang_mid[i] - angle[i]) * to_rad;
            psi_field[i * n_yy + pj] = psi * to_deg;
            sigma_field[i * n_yy + pj] = sigma_mean_mpa + tau_max_mpa * (2.0 * psi).sin();
            tau_field[i * n_yy + pj] = tau_max_mpa * (2.0 * psi).cos();
        }
    }
    Traction {
        phi_deg,
        fs,
        fn_: fnn,
        l_m,
        area_m2,
        tau_max_mpa,
        sigma_mean_mpa,
        psi_field_deg: psi_field,
        sigma_field_mpa: sigma_field,
        tau_field_mpa: tau_field,
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    /// A shear-rate profile with one Gaussian of amplitude `a` at `b` and width parameter `c` (`exp(-((x-b)/c)^2)`).
    fn profile(n: usize, a: f64, b: f64, c: f64, floor: f64) -> (Vec<f64>, Vec<f64>) {
        let d: Vec<f64> = (0..n).map(|i| i as f64 * 1e-6).collect();
        let y: Vec<f64> = d.iter().map(|&x| floor + a * (-(((x - b) / c).powi(2))).exp()).collect();
        (d, y)
    }

    #[test]
    fn each_mode_finds_the_shape_it_is_made_for() {
        let (d, one) = profile(120, 5000.0, 55e-6, 12e-6, 0.0);
        let g1 = default_fit(&d, &one, "gauss1").unwrap();
        assert!((g1.mu - 55e-6).abs() < 1e-12 && (g1.sigma_lo - 12e-6 / 2.0f64.sqrt()).abs() < 1e-12);
        let skew = default_fit(&d, &one, "skewgauss").unwrap();
        assert!((skew.mu - 55e-6).abs() < 1e-11);

        // Two peaks: centre and variance of the mixture, weighted by height. A single peak would leave the second Gaussian
        // free, and rounding would decide where it ends up.
        let (_, other) = profile(120, 2000.0, 90e-6, 9e-6, 0.0);
        let two: Vec<f64> = one.iter().zip(&other).map(|(a, b)| a + b).collect();
        let g2 = default_fit(&d, &two, "gauss2").unwrap();
        let mu = (5.0 * 55e-6 + 2.0 * 90e-6) / 7.0;
        let part = |weight: f64, b: f64, c: f64| weight / 7.0 * (c * c / 2.0 + (b - mu).powi(2));
        let sigma = (part(5.0, 55e-6, 12e-6) + part(2.0, 90e-6, 9e-6)).sqrt();
        assert!((g2.mu / mu - 1.0).abs() < 1e-6, "{} {mu}", g2.mu);
        assert!((g2.sigma_lo / sigma - 1.0).abs() < 1e-6, "{} {sigma}", g2.sigma_lo);

        assert!(default_fit(&d, &one, "nonsense").is_err());
        assert!(default_fit(&d[..4], &one[..4], "gauss1").is_err());
    }

    #[test]
    fn remainder_follows_numpy() {
        assert_eq!(remainder(-30.0, 180.0), 150.0);
        assert_eq!(remainder(190.0, 180.0), 10.0);
        assert_eq!(remainder(-180.0, 180.0), 0.0);
        assert!(remainder(-0.0, 180.0).is_sign_positive());
        assert_eq!(gradient(&[1.0, 4.0, 9.0, 16.0]), vec![3.0, 4.0, 6.0, 7.0]);
    }

    #[test]
    fn field_of_parallel_streamlines_has_straight_curves() {
        // twelve horizontal streamlines at different heights crossing a vertical shear band centred at x = 60
        let (rows, cols) = (40usize, 120usize);
        let x_ax: Vec<f64> = (0..cols).map(|j| j as f64 + 1.0).collect();
        let y_ax: Vec<f64> = (0..rows).map(|i| i as f64 + 1.0).collect();
        let mut field = vec![0.0; rows * cols];
        for i in 0..rows {
            for j in 0..cols {
                field[i * cols + j] = 2000.0 * (-(((j as f64 - 59.0) / 8.0).powi(2))).exp();
            }
        }
        let paths: Vec<(usize, Vec<f64>, Vec<f64>)> = (0..12)
            .map(|k| {
                let xs: Vec<f64> = (0..100).map(|i| 5.0 + i as f64).collect();
                (k, xs.clone(), vec![5.0 + 2.0 * k as f64; xs.len()])
            })
            .collect();
        let fit: &FitFn = &default_fit;
        let slf = compute_slipline_field(&paths, &[], &x_ax, &y_ax, &field, 1e-6, "gauss1", 1, fit).unwrap();
        assert_eq!(slf.records.len(), 12);
        assert_eq!(slf.yy_curves.len(), 11);
        for rec in &slf.records {
            assert!((rec.mu / 1e-6 + 5.0 - 60.0).abs() < 0.2, "{}", rec.mu); // d is the offset from the first point (x = 5)
        }
        // streamlines are horizontal, the YY' curves vertical: angle 90 degrees on the interior
        let mid = &slf.yy_curves[5];
        assert!(mid.angle_deg.iter().all(|a| (a - 90.0).abs() < 1e-6), "{:?}", mid.angle_deg);
        let tr = compute_slipline_traction(
            12,
            &slf.yy_curves.iter().map(|c| (&c.x[..], &c.y[..], &c.angle_deg[..])).collect::<Vec<_>>(),
            100.0,
            40.0,
            3e-3,
            1e-6,
        );
        assert!((tr.phi_deg - 90.0).abs() < 1e-6);
        assert!((tr.fs - (-40.0)).abs() < 1e-6 && (tr.fn_ - 100.0).abs() < 1e-6);
    }
}
