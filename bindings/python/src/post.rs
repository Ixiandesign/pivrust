//! Python bindings of the post-PIV numerics (`pivrust::post::fields`, `pivrust::post::extract`). Arrays must be C-contiguous float64
//! (or, for the velocity stacks, float32 or float64); The caller makes them so.

use numpy::{
    PyArray1, PyArray2, PyArrayMethods, PyReadonlyArray1, PyReadonlyArray2, PyReadonlyArray3, PyUntypedArrayMethods,
};
use pyo3::exceptions::PyValueError;
use pyo3::prelude::*;
use pyo3::types::PyAny;

use ::pivrust::post::{extract, fields};

fn slice1<'a>(a: &'a PyReadonlyArray1<'_, f64>) -> PyResult<&'a [f64]> {
    a.as_slice().map_err(|_| PyValueError::new_err("array must be C-contiguous"))
}

fn slice2<'a, T: numpy::Element>(a: &'a PyReadonlyArray2<'_, T>) -> PyResult<&'a [T]> {
    a.as_slice().map_err(|_| PyValueError::new_err("array must be C-contiguous"))
}

fn matrix<'py>(py: Python<'py>, data: Vec<f64>, rows: usize, cols: usize) -> PyResult<Bound<'py, PyArray2<f64>>> {
    PyArray1::from_vec(py, data).reshape([rows, cols])
}

fn paths<'py>(py: Python<'py>, paths: Vec<Vec<[f64; 2]>>) -> PyResult<Vec<Bound<'py, PyArray2<f64>>>> {
    paths
        .into_iter()
        .map(|p| {
            let n = p.len();
            matrix(py, p.into_iter().flatten().collect(), n, 2)
        })
        .collect()
}

/// MATLAB `inpolygon` of the points `(xq, yq)` against the polygon `(xv, yv)`.
#[pyfunction]
fn points_in_polygon<'py>(
    py: Python<'py>,
    xq: PyReadonlyArray1<'py, f64>,
    yq: PyReadonlyArray1<'py, f64>,
    xv: PyReadonlyArray1<'py, f64>,
    yv: PyReadonlyArray1<'py, f64>,
) -> PyResult<Bound<'py, PyArray1<bool>>> {
    let (x, y, px, py_) = (slice1(&xq)?, slice1(&yq)?, slice1(&xv)?, slice1(&yv)?);
    if x.len() != y.len() || px.len() != py_.len() {
        return Err(PyValueError::new_err("x and y need the same length"));
    }
    Ok(PyArray1::from_vec(py, py.detach(|| extract::points_in_polygon(x, y, px, py_))))
}

/// `(angle_deg, major, minor, cx, cy)` of the polygon's equivalent ellipse.
#[pyfunction]
fn compute_equivalent_ellipse(
    xv: PyReadonlyArray1<f64>,
    yv: PyReadonlyArray1<f64>,
) -> PyResult<(f64, f64, f64, f64, f64)> {
    Ok(extract::compute_equivalent_ellipse(slice1(&xv)?, slice1(&yv)?))
}

/// Keys' bicubic sampling of `field` along a polyline: `(x, y, values, distance_m)`.
#[pyfunction]
#[pyo3(signature = (field, x_axis, y_axis, poly_x, poly_y, n_points=None, pixel_size_m=1e-6))]
#[allow(clippy::too_many_arguments, clippy::type_complexity)]
fn sample_polyline_bicubic<'py>(
    py: Python<'py>,
    field: PyReadonlyArray2<'py, f64>,
    x_axis: PyReadonlyArray1<'py, f64>,
    y_axis: PyReadonlyArray1<'py, f64>,
    poly_x: PyReadonlyArray1<'py, f64>,
    poly_y: PyReadonlyArray1<'py, f64>,
    n_points: Option<usize>,
    pixel_size_m: f64,
) -> PyResult<(
    Bound<'py, PyArray1<f64>>,
    Bound<'py, PyArray1<f64>>,
    Bound<'py, PyArray1<f64>>,
    Bound<'py, PyArray1<f64>>,
)> {
    let (rows, cols) = (field.shape()[0], field.shape()[1]);
    let (cx, cy, values, distance) = extract::sample_polyline_bicubic(
        slice2(&field)?,
        rows,
        cols,
        slice1(&x_axis)?,
        slice1(&y_axis)?,
        slice1(&poly_x)?,
        slice1(&poly_y)?,
        n_points,
        pixel_size_m,
    )
    .map_err(PyValueError::new_err)?;
    Ok((
        PyArray1::from_vec(py, cx),
        PyArray1::from_vec(py, cy),
        PyArray1::from_vec(py, values),
        PyArray1::from_vec(py, distance),
    ))
}

/// `+plot/mmstream2.m`: Heun streamlines of `(u, v)` on the axes `x_vec`, `y_vec` from the starts `(x0, y0)`.
#[pyfunction]
#[pyo3(signature = (x_vec, y_vec, u, v, x0, y0, mark="on", step=0.1))]
#[allow(clippy::too_many_arguments)]
fn integrate_mmstream2<'py>(
    py: Python<'py>,
    x_vec: PyReadonlyArray1<'py, f64>,
    y_vec: PyReadonlyArray1<'py, f64>,
    u: PyReadonlyArray2<'py, f64>,
    v: PyReadonlyArray2<'py, f64>,
    x0: PyReadonlyArray1<'py, f64>,
    y0: PyReadonlyArray1<'py, f64>,
    mark: &str,
    step: f64,
) -> PyResult<Vec<Bound<'py, PyArray2<f64>>>> {
    let letter = mark
        .chars()
        .next()
        .map(|c| c.to_ascii_lowercase())
        .ok_or_else(|| PyValueError::new_err("mark must be 'start', 'end', or 'on'"))?;
    let (xs, ys, us, vs, sx, sy) =
        (slice1(&x_vec)?, slice1(&y_vec)?, slice2(&u)?, slice2(&v)?, slice1(&x0)?, slice1(&y0)?);
    if us.len() != xs.len() * ys.len() || vs.len() != us.len() {
        return Err(PyValueError::new_err("u and v must be len(y_vec) x len(x_vec)"));
    }
    let result = py
        .detach(|| extract::integrate_mmstream2(xs, ys, us, vs, sx, sy, letter, step))
        .map_err(PyValueError::new_err)?;
    paths(py, result)
}

/// Forward-Euler streamlines (MATLAB `stream2`) from the starts `(x0, y0)`, optionally traced both ways.
#[pyfunction]
#[pyo3(signature = (x_vec, y_vec, u, v, x0, y0, bidirectional=true, step=0.1, max_steps=10000))]
#[allow(clippy::too_many_arguments)]
fn integrate_stream2<'py>(
    py: Python<'py>,
    x_vec: PyReadonlyArray1<'py, f64>,
    y_vec: PyReadonlyArray1<'py, f64>,
    u: PyReadonlyArray2<'py, f64>,
    v: PyReadonlyArray2<'py, f64>,
    x0: PyReadonlyArray1<'py, f64>,
    y0: PyReadonlyArray1<'py, f64>,
    bidirectional: bool,
    step: f64,
    max_steps: usize,
) -> PyResult<Vec<Bound<'py, PyArray2<f64>>>> {
    let (xs, ys, us, vs, sx, sy) =
        (slice1(&x_vec)?, slice1(&y_vec)?, slice2(&u)?, slice2(&v)?, slice1(&x0)?, slice1(&y0)?);
    if us.len() != xs.len() * ys.len() || vs.len() != us.len() {
        return Err(PyValueError::new_err("u and v must be len(y_vec) x len(x_vec)"));
    }
    paths(py, py.detach(|| extract::integrate_stream2(xs, ys, us, vs, sx, sy, bidirectional, step, max_steps)))
}

/// `trim_streamline` of an `n x 2` path.
#[pyfunction]
#[pyo3(signature = (xy, left_pct=0.0, right_pct=0.0, max_vertices=None))]
fn trim_streamline<'py>(
    py: Python<'py>,
    xy: PyReadonlyArray2<'py, f64>,
    left_pct: f64,
    right_pct: f64,
    max_vertices: Option<usize>,
) -> PyResult<Bound<'py, PyArray2<f64>>> {
    let data = slice2(&xy)?;
    let points: Vec<[f64; 2]> = data.chunks_exact(2).map(|c| [c[0], c[1]]).collect();
    let out = extract::trim_streamline(&points, left_pct, right_pct, max_vertices);
    let n = out.len();
    matrix(py, out.into_iter().flatten().collect(), n, 2)
}

/// `derived_fields` (no nearest-neighbour filling): u, v, speed, shear rate, strain rate, vorticity, divergence,
/// Q criterion and flow angle, each `rows x cols`.
#[pyfunction]
#[pyo3(signature = (u, v, fps, pixel_size_m=1e-6, subtr_u=0.0, subtr_v=0.0, dx_px=1.0, dy_px=1.0))]
#[allow(clippy::too_many_arguments, clippy::type_complexity)]
fn derived_fields<'py>(
    py: Python<'py>,
    u: PyReadonlyArray2<'py, f64>,
    v: PyReadonlyArray2<'py, f64>,
    fps: f64,
    pixel_size_m: f64,
    subtr_u: f64,
    subtr_v: f64,
    dx_px: f64,
    dy_px: f64,
) -> PyResult<Vec<Bound<'py, PyArray2<f64>>>> {
    let (rows, cols) = (u.shape()[0], u.shape()[1]);
    let (us, vs) = (slice2(&u)?, slice2(&v)?);
    let d = fields::derived_fields(us, vs, rows, cols, fps, pixel_size_m, subtr_u, subtr_v, dx_px, dy_px);
    [d.u, d.v, d.speed, d.shear_rate, d.strain_rate, d.vorticity, d.divergence, d.q_criterion, d.angle_deg]
        .into_iter()
        .map(|a| matrix(py, a, rows, cols))
        .collect()
}

/// The MAD outlier mask of a shear-rate field.
#[pyfunction]
#[pyo3(signature = (field, k=3.0, window=9))]
fn sr_outlier_mask<'py>(
    py: Python<'py>,
    field: PyReadonlyArray2<'py, f64>,
    k: f64,
    window: usize,
) -> PyResult<Bound<'py, PyArray2<bool>>> {
    let (rows, cols) = (field.shape()[0], field.shape()[1]);
    let data = slice2(&field)?;
    let mask = py.detach(|| fields::sr_outlier_mask(data, rows, cols, k, window));
    PyArray1::from_vec(py, mask).reshape([rows, cols])
}

/// Run `body` on a float32 or float64 stack (`pairs x rows x cols`).
macro_rules! with_stack {
    ($stack:expr, $name:ident, $body:expr) => {{
        if let Ok($name) = $stack.extract::<PyReadonlyArray3<f32>>() {
            $body
        } else if let Ok($name) = $stack.extract::<PyReadonlyArray3<f64>>() {
            $body
        } else {
            Err(PyValueError::new_err("the velocity stack must be a C-contiguous float32 or float64 array"))
        }
    }};
}

/// (mean, variance) over a stack with NaN where fewer than `at_least` values were seen (`_welford_stack`).
#[pyfunction]
#[pyo3(signature = (stack, at_least=None, ddof=1))]
fn temporal_statistics<'py>(
    py: Python<'py>,
    stack: &Bound<'py, PyAny>,
    at_least: Option<usize>,
    ddof: i64,
) -> PyResult<(Bound<'py, PyArray2<f64>>, Bound<'py, PyArray2<f64>>)> {
    with_stack!(stack, s, {
        let (pairs, rows, cols) = (s.shape()[0], s.shape()[1], s.shape()[2]);
        if pairs == 0 {
            return Err(PyValueError::new_err("Velocity stack must contain at least one pair."));
        }
        let data = s.as_slice().map_err(|_| PyValueError::new_err("array must be C-contiguous"))?;
        let (mean, var) = py.detach(|| fields::temporal_statistics(data, pairs, rows * cols, at_least, ddof));
        Ok((matrix(py, mean, rows, cols)?, matrix(py, var, rows, cols)?))
    })
}

/// `batch_derived_stats` on the CPU: ten maps (mean_u_px, mean_v_px, std_u_px, std_v_px, true_speed_mean,
/// true_speed_std, true_sr_mean, true_sr_std, true_strain_mean, true_vort_mean) and the valid count.
#[pyfunction]
#[pyo3(signature = (u_stack, v_stack, fps, pixel_size_m=1e-6, subtr_u=0.0, subtr_v=0.0, dx_px=1.0, dy_px=1.0, at_least=None))]
#[allow(clippy::too_many_arguments, clippy::type_complexity)]
fn batch_derived_stats<'py>(
    py: Python<'py>,
    u_stack: &Bound<'py, PyAny>,
    v_stack: &Bound<'py, PyAny>,
    fps: f64,
    pixel_size_m: f64,
    subtr_u: f64,
    subtr_v: f64,
    dx_px: f64,
    dy_px: f64,
    at_least: Option<usize>,
) -> PyResult<(Vec<Bound<'py, PyArray2<f64>>>, Bound<'py, PyArray2<i64>>)> {
    macro_rules! run {
        ($us:ident, $vs:ident) => {{
            let (pairs, rows, cols) = ($us.shape()[0], $us.shape()[1], $us.shape()[2]);
            if pairs == 0 {
                return Err(PyValueError::new_err("Velocity stack must contain at least one pair."));
            }
            let (a, b) = (
                $us.as_slice().map_err(|_| PyValueError::new_err("array must be C-contiguous"))?,
                $vs.as_slice().map_err(|_| PyValueError::new_err("array must be C-contiguous"))?,
            );
            let r = py.detach(|| {
                fields::batch_derived_stats(
                    a,
                    b,
                    pairs,
                    rows,
                    cols,
                    fps,
                    pixel_size_m,
                    subtr_u,
                    subtr_v,
                    dx_px,
                    dy_px,
                    at_least,
                )
            });
            let maps = [
                r.mean_u_px,
                r.mean_v_px,
                r.std_u_px,
                r.std_v_px,
                r.true_speed_mean,
                r.true_speed_std,
                r.true_sr_mean,
                r.true_sr_std,
                r.true_strain_mean,
                r.true_vort_mean,
            ]
            .into_iter()
            .map(|m| matrix(py, m, rows, cols))
            .collect::<PyResult<Vec<_>>>()?;
            Ok((maps, PyArray1::from_vec(py, r.valid_count).reshape([rows, cols])?))
        }};
    }
    if let (Ok(us), Ok(vs)) = (u_stack.extract::<PyReadonlyArray3<f32>>(), v_stack.extract::<PyReadonlyArray3<f32>>()) {
        run!(us, vs)
    } else if let (Ok(us), Ok(vs)) =
        (u_stack.extract::<PyReadonlyArray3<f64>>(), v_stack.extract::<PyReadonlyArray3<f64>>())
    {
        run!(us, vs)
    } else {
        Err(PyValueError::new_err("the velocity stacks must be C-contiguous float32 or float64 arrays of one type"))
    }
}

pub fn register(m: &Bound<'_, PyModule>) -> PyResult<()> {
    m.add_function(wrap_pyfunction!(points_in_polygon, m)?)?;
    m.add_function(wrap_pyfunction!(compute_equivalent_ellipse, m)?)?;
    m.add_function(wrap_pyfunction!(sample_polyline_bicubic, m)?)?;
    m.add_function(wrap_pyfunction!(integrate_mmstream2, m)?)?;
    m.add_function(wrap_pyfunction!(integrate_stream2, m)?)?;
    m.add_function(wrap_pyfunction!(trim_streamline, m)?)?;
    m.add_function(wrap_pyfunction!(derived_fields, m)?)?;
    m.add_function(wrap_pyfunction!(sr_outlier_mask, m)?)?;
    m.add_function(wrap_pyfunction!(temporal_statistics, m)?)?;
    m.add_function(wrap_pyfunction!(batch_derived_stats, m)?)?;
    Ok(())
}
