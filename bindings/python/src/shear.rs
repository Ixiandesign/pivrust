//! Python bindings of the shear-integration numerics (`pivrust::machining::shear`). Arrays must be C-contiguous float64 (the wrapper
//! The caller makes them so). A material is passed as the tuple `(rho_slope, rho_int, cp_slope, cp_int,
//! k_slope, k_int, t_melt, t_init)`. A Rust error whose message starts with `fallback: ` becomes `NotImplementedError`
//! (the Python function then runs and raises what it raises); any other becomes `ValueError`, as in Python.

use numpy::{PyArray1, PyArray2, PyArrayMethods, PyReadonlyArray1, PyReadonlyArray2, PyUntypedArrayMethods};
use pyo3::exceptions::{PyNotImplementedError, PyValueError};
use pyo3::prelude::*;

use ::pivrust::machining::shear::{self, FieldInputs, Integration, Material, MerchantScalars};

type MaterialTuple = (f64, f64, f64, f64, f64, f64, f64, f64);

fn material(t: MaterialTuple) -> Material {
    Material {
        rho_slope: t.0,
        rho_int: t.1,
        cp_slope: t.2,
        cp_int: t.3,
        k_slope: t.4,
        k_int: t.5,
        t_melt: t.6,
        t_init: t.7,
    }
}

fn to_err(message: String) -> PyErr {
    match message.strip_prefix("fallback: ") {
        Some(rest) => PyNotImplementedError::new_err(rest.to_string()),
        None => PyValueError::new_err(message),
    }
}

fn slice1<'a>(a: &'a PyReadonlyArray1<'_, f64>) -> PyResult<&'a [f64]> {
    a.as_slice().map_err(|_| PyValueError::new_err("array must be C-contiguous"))
}

fn slice2<'a, T: numpy::Element>(a: &'a PyReadonlyArray2<'_, T>) -> PyResult<&'a [T]> {
    a.as_slice().map_err(|_| PyValueError::new_err("array must be C-contiguous"))
}

fn merchant_tuple(s: &MerchantScalars) -> (f64, f64, f64, f64, f64, f64, f64) {
    (s.fs, s.area_s, s.tau, s.shear_strain, s.plastic_work, s.specific_shear_force, s.dyn_viscosity)
}

type IntegrationTuple<'py> = (
    Bound<'py, PyArray1<f64>>,
    f64,
    usize,
    usize,
    Option<f64>,
    Bound<'py, PyArray1<f64>>,
    Bound<'py, PyArray1<f64>>,
    Bound<'py, PyArray1<f64>>,
    Bound<'py, PyArray1<f64>>,
    Bound<'py, PyArray1<f64>>,
);

fn integration_tuple(py: Python<'_>, i: Integration) -> IntegrationTuple<'_> {
    (
        PyArray1::from_vec(py, i.shear_rate_adj),
        i.sr_baseline,
        i.mask_start,
        i.mask_end,
        i.mu_gauss2,
        PyArray1::from_vec(py, i.strain_increment),
        PyArray1::from_vec(py, i.strain_integrated),
        PyArray1::from_vec(py, i.dt),
        PyArray1::from_vec(py, i.t_integrated),
        PyArray1::from_vec(py, i.pct_tm),
    )
}

/// `find_changepoints`: 0-based segment starts.
#[pyfunction]
#[pyo3(signature = (signal, max_changes=2))]
fn find_changepoints<'py>(
    py: Python<'py>,
    signal: PyReadonlyArray1<'py, f64>,
    max_changes: i64,
) -> PyResult<Bound<'py, PyArray1<i64>>> {
    let data = slice1(&signal)?;
    let out = py.detach(|| shear::find_changepoints(data, max_changes));
    Ok(PyArray1::from_vec(py, out.into_iter().map(|v| v as i64).collect()))
}

/// `fit_shear_profile`: `(mu, sigma, sigma_lo, sigma_hi, params)`.
#[pyfunction]
#[pyo3(signature = (distance, sr_adj, mode="gauss2"))]
fn fit_shear_profile<'py>(
    py: Python<'py>,
    distance: PyReadonlyArray1<'py, f64>,
    sr_adj: PyReadonlyArray1<'py, f64>,
    mode: &str,
) -> PyResult<(f64, f64, f64, f64, Bound<'py, PyArray1<f64>>)> {
    let (d, y) = (slice1(&distance)?, slice1(&sr_adj)?);
    let fit = py.detach(|| shear::fit_shear_profile(d, y, mode)).map_err(to_err)?;
    Ok((fit.mu, fit.sigma, fit.sigma_lo, fit.sigma_hi, PyArray1::from_vec(py, fit.params)))
}

/// `fit_shear_profile` plus one `(nfev, njev, nit, status, cost, x)` tuple per `least_squares` call.
#[pyfunction]
#[pyo3(signature = (distance, sr_adj, mode="gauss2"))]
#[allow(clippy::type_complexity)]
fn fit_shear_profile_traced<'py>(
    py: Python<'py>,
    distance: PyReadonlyArray1<'py, f64>,
    sr_adj: PyReadonlyArray1<'py, f64>,
    mode: &str,
) -> PyResult<(
    (f64, f64, f64, f64, Bound<'py, PyArray1<f64>>),
    Vec<(usize, usize, usize, i32, f64, Bound<'py, PyArray1<f64>>)>,
)> {
    let (d, y) = (slice1(&distance)?, slice1(&sr_adj)?);
    let (fit, trace) = py.detach(|| shear::fit_shear_profile_traced(d, y, mode)).map_err(to_err)?;
    let trace =
        trace.into_iter().map(|t| (t.nfev, t.njev, t.nit, t.status, t.cost, PyArray1::from_vec(py, t.x))).collect();
    Ok(((fit.mu, fit.sigma, fit.sigma_lo, fit.sigma_hi, PyArray1::from_vec(py, fit.params)), trace))
}

/// One `least_squares` fit of a model from a given start, `(nfev, njev, nit, status, cost, x)` (a test hook).
#[pyfunction]
#[allow(clippy::type_complexity)]
fn lsq_fit<'py>(
    py: Python<'py>,
    model: &str,
    d: PyReadonlyArray1<'py, f64>,
    y: PyReadonlyArray1<'py, f64>,
    p0: PyReadonlyArray1<'py, f64>,
    lb: PyReadonlyArray1<'py, f64>,
    ub: PyReadonlyArray1<'py, f64>,
    max_nfev: usize,
) -> PyResult<(usize, usize, usize, i32, f64, Bound<'py, PyArray1<f64>>)> {
    let (d, y, p0, lb, ub) = (slice1(&d)?, slice1(&y)?, slice1(&p0)?, slice1(&lb)?, slice1(&ub)?);
    let t = py.detach(|| shear::lsq_fit(model, d, y, p0, lb, ub, max_nfev)).map_err(to_err)?;
    Ok((t.nfev, t.njev, t.nit, t.status, t.cost, PyArray1::from_vec(py, t.x)))
}

/// `compute_merchant_scalars`:`(Fs, As, tau, shear_strain, plastic_work, specific_shear_force, dyn_viscosity)`.
#[pyfunction]
#[allow(clippy::too_many_arguments)]
fn compute_merchant_scalars(
    fc: f64,
    ff: f64,
    phi_deg: f64,
    w_m: f64,
    h_m: f64,
    v_avg: f64,
    ls_m: f64,
    gamma_dot_avg: f64,
) -> (f64, f64, f64, f64, f64, f64, f64) {
    merchant_tuple(&shear::compute_merchant_scalars(fc, ff, phi_deg, w_m, h_m, v_avg, ls_m, gamma_dot_avg))
}

/// `solve_thermal_state`: `(Tr, Ti, Pe)`.
#[pyfunction]
#[pyo3(signature = (v_avg, ls_m, plastic_work, mat, tqc=0.95, t_init=None))]
fn solve_thermal_state(
    v_avg: f64,
    ls_m: f64,
    plastic_work: f64,
    mat: MaterialTuple,
    tqc: f64,
    t_init: Option<f64>,
) -> (f64, f64, f64) {
    shear::solve_thermal_state(v_avg, ls_m, plastic_work, &material(mat), tqc, t_init)
}

/// `integrate_along_path`.
#[pyfunction]
#[pyo3(signature = (distance_m, shear_rate, v_mag, mat, tau, tr, ti, mask_method="all", tqc=0.95, t_melt=None, t_init=None))]
#[allow(clippy::too_many_arguments)]
fn integrate_along_path<'py>(
    py: Python<'py>,
    distance_m: PyReadonlyArray1<'py, f64>,
    shear_rate: PyReadonlyArray1<'py, f64>,
    v_mag: PyReadonlyArray1<'py, f64>,
    mat: MaterialTuple,
    tau: f64,
    tr: f64,
    ti: f64,
    mask_method: &str,
    tqc: f64,
    t_melt: Option<f64>,
    t_init: Option<f64>,
) -> PyResult<IntegrationTuple<'py>> {
    let (d, s, v) = (slice1(&distance_m)?, slice1(&shear_rate)?, slice1(&v_mag)?);
    let m = material(mat);
    let out = py
        .detach(|| shear::integrate_along_path(d, s, v, &m, tau, tr, ti, mask_method, tqc, t_melt, t_init))
        .map_err(to_err)?;
    Ok(integration_tuple(py, out))
}

/// `run_single_polyline` without the dictionary: `(scalars, Tr, Ti, Pe, integration, x_shift_m)`.
#[pyfunction]
#[pyo3(signature = (distance_m, shear_rate_mean, v_mag_mean, fc, ff, phi_deg, w_m, h_m, v_avg, ls_m, gamma_dot_avg, mat, tqc=0.95, t_melt=None, t_init=None, mask_method="all", x_origin="polyline"))]
#[allow(clippy::too_many_arguments, clippy::type_complexity)]
fn run_single_polyline<'py>(
    py: Python<'py>,
    distance_m: PyReadonlyArray1<'py, f64>,
    shear_rate_mean: PyReadonlyArray1<'py, f64>,
    v_mag_mean: PyReadonlyArray1<'py, f64>,
    fc: f64,
    ff: f64,
    phi_deg: f64,
    w_m: f64,
    h_m: f64,
    v_avg: f64,
    ls_m: f64,
    gamma_dot_avg: f64,
    mat: MaterialTuple,
    tqc: f64,
    t_melt: Option<f64>,
    t_init: Option<f64>,
    mask_method: &str,
    x_origin: &str,
) -> PyResult<((f64, f64, f64, f64, f64, f64, f64), f64, f64, f64, IntegrationTuple<'py>, f64)> {
    let (d, s, v) = (slice1(&distance_m)?, slice1(&shear_rate_mean)?, slice1(&v_mag_mean)?);
    let m = material(mat);
    let out = py
        .detach(|| {
            shear::run_single_polyline(
                d,
                s,
                v,
                fc,
                ff,
                phi_deg,
                w_m,
                h_m,
                v_avg,
                ls_m,
                gamma_dot_avg,
                &m,
                tqc,
                t_melt,
                t_init,
                mask_method,
                x_origin,
            )
        })
        .map_err(to_err)?;
    Ok((merchant_tuple(&out.scalars), out.tr, out.ti, out.pe, integration_tuple(py, out.integration), out.x_shift_m))
}

/// `interp2_linear` of a field with the axis end points `x0..x1` (columns) and `y0..y1` (rows).
#[pyfunction]
#[allow(clippy::too_many_arguments)]
fn interp2_linear<'py>(
    py: Python<'py>,
    field: PyReadonlyArray2<'py, f64>,
    x0: f64,
    x1: f64,
    y0: f64,
    y1: f64,
    xq: PyReadonlyArray1<'py, f64>,
    yq: PyReadonlyArray1<'py, f64>,
) -> PyResult<Bound<'py, PyArray1<f64>>> {
    let (rows, cols) = (field.shape()[0], field.shape()[1]);
    let (f, x, y) = (slice2(&field)?, slice1(&xq)?, slice1(&yq)?);
    let out = py.detach(|| shear::interp2_linear(f, rows, cols, x0, x1, y0, y1, x, y)).map_err(to_err)?;
    Ok(PyArray1::from_vec(py, out))
}

/// `concave_hull_polygon`: the vertex order (indices into `ux`, `uy`) of the hull after peeling.
#[pyfunction]
#[pyo3(signature = (ux, uy, shrink=0.5))]
fn concave_hull_order<'py>(
    py: Python<'py>,
    ux: PyReadonlyArray1<'py, f64>,
    uy: PyReadonlyArray1<'py, f64>,
    shrink: f64,
) -> PyResult<Bound<'py, PyArray1<i64>>> {
    let (x, y) = (slice1(&ux)?, slice1(&uy)?);
    let order = py
        .detach(|| {
            let tri = pivrust::numerics::delaunay::Delaunay::new(x, y).map_err(|e| format!("fallback: {e}"))?;
            shear::concave_hull_order(&tri, shrink)
        })
        .map_err(to_err)?;
    Ok(PyArray1::from_vec(py, order.into_iter().map(|v| v as i64).collect()))
}

/// `run_field_analysis`: `(scalars, Tr, Ti, Pe, n_streamlines, hull_polygon or None, strain_field, temp_field)`.
#[pyfunction]
#[pyo3(signature = (xy_paths, x_grid, y_grid, sr_field, speed_field, valid_mask, fc, ff, phi_deg, w_m, h_m, v_avg, ls_m, gamma_dot_avg, mat, tqc=0.95, t_melt=None, t_init=None, mask_method="all", grid_interp="linear", pixel_size_m=1e-6, workers=1))]
#[allow(clippy::too_many_arguments, clippy::type_complexity)]
fn run_field_analysis<'py>(
    py: Python<'py>,
    xy_paths: Vec<PyReadonlyArray2<'py, f64>>,
    x_grid: PyReadonlyArray2<'py, f64>,
    y_grid: PyReadonlyArray2<'py, f64>,
    sr_field: PyReadonlyArray2<'py, f64>,
    speed_field: PyReadonlyArray2<'py, f64>,
    valid_mask: PyReadonlyArray2<'py, bool>,
    fc: f64,
    ff: f64,
    phi_deg: f64,
    w_m: f64,
    h_m: f64,
    v_avg: f64,
    ls_m: f64,
    gamma_dot_avg: f64,
    mat: MaterialTuple,
    tqc: f64,
    t_melt: Option<f64>,
    t_init: Option<f64>,
    mask_method: &str,
    grid_interp: &str,
    pixel_size_m: f64,
    workers: usize,
) -> PyResult<(
    (f64, f64, f64, f64, f64, f64, f64),
    f64,
    f64,
    f64,
    usize,
    Option<Bound<'py, PyArray2<f64>>>,
    Bound<'py, PyArray2<f64>>,
    Bound<'py, PyArray2<f64>>,
)> {
    let (rows, cols) = (x_grid.shape()[0], x_grid.shape()[1]);
    for other in [&y_grid, &sr_field, &speed_field] {
        if other.shape() != x_grid.shape() {
            return Err(PyNotImplementedError::new_err("the grids and fields need one shape"));
        }
    }
    if valid_mask.shape() != x_grid.shape() || rows == 0 || cols == 0 {
        return Err(PyNotImplementedError::new_err("the mask needs the shape of the grid"));
    }
    let mut paths: Vec<&[f64]> = Vec::with_capacity(xy_paths.len());
    for p in &xy_paths {
        if p.shape()[1] != 2 {
            return Err(PyNotImplementedError::new_err("paths need two columns"));
        }
        paths.push(slice2(p)?);
    }
    let m = material(mat);
    let (xg, yg, sr, spd, mask) =
        (slice2(&x_grid)?, slice2(&y_grid)?, slice2(&sr_field)?, slice2(&speed_field)?, slice2(&valid_mask)?);
    let result = py
        .detach(|| {
            let inputs = FieldInputs {
                paths: &paths,
                rows,
                cols,
                x_grid: xg,
                y_grid: yg,
                sr_field: sr,
                speed_field: spd,
                valid_mask: mask,
                fc,
                ff,
                phi_deg,
                w_m,
                h_m,
                v_avg,
                ls_m,
                gamma_dot_avg,
                material: &m,
                tqc,
                t_melt,
                t_init,
                mask_method,
                grid_interp,
                pixel_size_m,
                workers,
            };
            shear::run_field_analysis(&inputs)
        })
        .map_err(to_err)?;
    let hull = match result.hull_polygon {
        Some(poly) => {
            let n = poly.len();
            Some(PyArray1::from_vec(py, poly.into_iter().flatten().collect()).reshape([n, 2])?)
        }
        None => None,
    };
    Ok((
        merchant_tuple(&result.scalars),
        result.tr,
        result.ti,
        result.pe,
        result.n_streamlines,
        hull,
        PyArray1::from_vec(py, result.strain_field).reshape([rows, cols])?,
        PyArray1::from_vec(py, result.temp_field).reshape([rows, cols])?,
    ))
}

pub fn register(m: &Bound<'_, PyModule>) -> PyResult<()> {
    m.add_function(wrap_pyfunction!(find_changepoints, m)?)?;
    m.add_function(wrap_pyfunction!(fit_shear_profile, m)?)?;
    m.add_function(wrap_pyfunction!(fit_shear_profile_traced, m)?)?;
    m.add_function(wrap_pyfunction!(lsq_fit, m)?)?;
    m.add_function(wrap_pyfunction!(compute_merchant_scalars, m)?)?;
    m.add_function(wrap_pyfunction!(solve_thermal_state, m)?)?;
    m.add_function(wrap_pyfunction!(integrate_along_path, m)?)?;
    m.add_function(wrap_pyfunction!(run_single_polyline, m)?)?;
    m.add_function(wrap_pyfunction!(interp2_linear, m)?)?;
    m.add_function(wrap_pyfunction!(concave_hull_order, m)?)?;
    m.add_function(wrap_pyfunction!(run_field_analysis, m)?)?;
    Ok(())
}
