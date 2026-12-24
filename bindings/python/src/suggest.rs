//! Python bindings of "Suggest settings" (`pivrust::wofv::correlation`, `pivrust::post::vectors`, `pivrust::wofv::suggest`). Arrays must be
//! C-contiguous (The caller makes them so); the functions carry the prefix `suggest_` in the module
//! `pivrust`, and the Python wrappers give them back the names and signatures of `wofv.correlation`,
//! `vectors.py` and `suggest.py`.

use numpy::{Element, PyArray1, PyArray2, PyArrayMethods, PyReadonlyArray1, PyReadonlyArray2, PyUntypedArrayMethods};
use pyo3::exceptions::{PyNotImplementedError, PyTypeError, PyValueError};
use pyo3::prelude::*;
use pyo3::types::PyAny;

use ::pivrust::numerics::real::Real;
use ::pivrust::post::vectors;
use ::pivrust::wofv::{correlation, suggest};

type Matrix<'py, T> = Bound<'py, PyArray2<T>>;

fn value_error(message: String) -> PyErr {
    if message.starts_with(correlation::NOT_PORTED) {
        return PyNotImplementedError::new_err(message);
    }
    PyValueError::new_err(message)
}

fn flat<'a, T: Element>(array: &'a PyReadonlyArray2<'_, T>) -> PyResult<&'a [T]> {
    array.as_slice().map_err(|_| PyValueError::new_err("array must be C-contiguous"))
}

fn flat1<'a, T: Element>(array: &'a PyReadonlyArray1<'_, T>) -> PyResult<&'a [T]> {
    array.as_slice().map_err(|_| PyValueError::new_err("array must be C-contiguous"))
}

fn matrix<'py, T: Element>(py: Python<'py>, data: Vec<T>, rows: usize, cols: usize) -> PyResult<Matrix<'py, T>> {
    PyArray1::from_vec(py, data).reshape([rows, cols])
}

/// `fspecial('disk', radius)` for a whole radius.
#[pyfunction]
fn suggest_disk(py: Python<'_>, radius: usize) -> PyResult<Matrix<'_, f64>> {
    let side = 2 * radius + 1;
    matrix(py, correlation::disk(radius), side, side)
}

type Found<'py> = (Bound<'py, PyArray1<f32>>, Bound<'py, PyArray1<f32>>, Matrix<'py, f32>, Matrix<'py, f32>);

fn correlate<'py, T: Real + Element>(
    py: Python<'py>,
    first: &PyReadonlyArray2<'py, T>,
    second: &PyReadonlyArray2<'py, T>,
    window: i64,
    step: i64,
    refine: Option<f64>,
    repeat: bool,
) -> PyResult<Found<'py>> {
    let (rows, cols) = (first.shape()[0], first.shape()[1]);
    if second.shape()[0] != rows || second.shape()[1] != cols {
        return Err(PyValueError::new_err("the two images must have the same shape"));
    }
    let (a, b) = (flat(first)?, flat(second)?);
    let found = py
        .detach(|| correlation::cross_correlate(a, b, rows, cols, window, step, refine, repeat))
        .map_err(value_error)?;
    Ok((
        PyArray1::from_vec(py, found.x),
        PyArray1::from_vec(py, found.y),
        matrix(py, found.u, found.rows, found.cols)?,
        matrix(py, found.v, found.rows, found.cols)?,
    ))
}

/// `cross_correlate(first, second, window, step, refine=None, repeat=False)` of two images already scaled to `0..1`, in
/// double precision for the repeated correlation and in single precision otherwise: `(x, y, u, v)` with the window centres
/// as vectors and `u`, `v` single precision.
#[pyfunction]
#[pyo3(signature = (first, second, window, step, refine=None, repeat=false))]
fn suggest_cross_correlate<'py>(
    py: Python<'py>,
    first: &Bound<'py, PyAny>,
    second: &Bound<'py, PyAny>,
    window: i64,
    step: i64,
    refine: Option<f64>,
    repeat: bool,
) -> PyResult<Found<'py>> {
    if repeat {
        let (a, b) = (first.extract::<PyReadonlyArray2<f64>>()?, second.extract::<PyReadonlyArray2<f64>>()?);
        correlate(py, &a, &b, window, step, refine, repeat)
    } else {
        let (a, b) = (first.extract::<PyReadonlyArray2<f32>>()?, second.extract::<PyReadonlyArray2<f32>>()?);
        correlate(py, &a, &b, window, step, refine, repeat)
    }
}

/// `fill_holes(field, method)` of a double precision field.
#[pyfunction]
fn suggest_fill_holes<'py>(
    py: Python<'py>,
    field: PyReadonlyArray2<'py, f64>,
    method: i64,
) -> PyResult<Matrix<'py, f64>> {
    let (rows, cols) = (field.shape()[0], field.shape()[1]);
    let data = flat(&field)?;
    let filled = py.detach(|| vectors::fill_holes(data, rows, cols, method)).map_err(value_error)?;
    matrix(py, filled, rows, cols)
}

/// `median3(field)` of a single or double precision field, in its own precision.
#[pyfunction]
fn suggest_median3<'py>(py: Python<'py>, field: &Bound<'py, PyAny>) -> PyResult<Bound<'py, PyAny>> {
    if let Ok(a) = field.extract::<PyReadonlyArray2<f32>>() {
        let (rows, cols) = (a.shape()[0], a.shape()[1]);
        let data = flat(&a)?;
        return Ok(matrix(py, py.detach(|| vectors::median3(data, rows, cols)), rows, cols)?.into_any());
    }
    if let Ok(a) = field.extract::<PyReadonlyArray2<f64>>() {
        let (rows, cols) = (a.shape()[0], a.shape()[1]);
        let data = flat(&a)?;
        return Ok(matrix(py, py.detach(|| vectors::median3(data, rows, cols)), rows, cols)?.into_any());
    }
    Err(PyTypeError::new_err("median3 needs a C-contiguous float32 or float64 field"))
}

/// `validate_vectors(u, v, std_limit=...)` of single precision fields.
#[pyfunction]
fn suggest_validate_vectors<'py>(
    py: Python<'py>,
    u: PyReadonlyArray2<'py, f32>,
    v: PyReadonlyArray2<'py, f32>,
    std_limit: f64,
) -> PyResult<(Matrix<'py, f32>, Matrix<'py, f32>)> {
    let (rows, cols) = (u.shape()[0], u.shape()[1]);
    if v.shape()[0] != rows || v.shape()[1] != cols {
        return Err(PyValueError::new_err("u and v must have the same shape"));
    }
    let (a, b) = (flat(&u)?, flat(&v)?);
    let (ou, ov) = py.detach(|| vectors::validate_vectors(a, b, rows, cols, std_limit as f32)).map_err(value_error)?;
    Ok((matrix(py, ou, rows, cols)?, matrix(py, ov, rows, cols)?))
}

/// `smooth(field)` of a finite double precision field.
#[pyfunction]
fn suggest_smooth<'py>(py: Python<'py>, field: PyReadonlyArray2<'py, f64>) -> PyResult<Matrix<'py, f64>> {
    let (rows, cols) = (field.shape()[0], field.shape()[1]);
    let data = flat(&field)?;
    let smoothed = py.detach(|| vectors::smooth(data, rows, cols)).map_err(value_error)?;
    matrix(py, smoothed, rows, cols)
}

/// `preprocess(image)` of an 8-bit image.
#[pyfunction]
fn suggest_preprocess<'py>(py: Python<'py>, image: PyReadonlyArray2<'py, u8>) -> PyResult<Matrix<'py, u8>> {
    let (rows, cols) = (image.shape()[0], image.shape()[1]);
    let data = flat(&image)?;
    matrix(py, py.detach(|| suggest::preprocess(data, rows, cols)), rows, cols)
}

/// `window_size(first, second)` of two preprocessed 8-bit images: `(from_motion, from_particles, window)`.
#[pyfunction]
fn suggest_window_size<'py>(
    py: Python<'py>,
    first: PyReadonlyArray2<'py, u8>,
    second: PyReadonlyArray2<'py, u8>,
) -> PyResult<(f64, f64, f64)> {
    let (rows, cols) = (first.shape()[0], first.shape()[1]);
    if second.shape()[0] != rows || second.shape()[1] != cols {
        return Err(PyValueError::new_err("the two images must have the same shape"));
    }
    let (a, b) = (flat(&first)?, flat(&second)?);
    let sizes = py.detach(|| suggest::window_size(a, b, rows, cols)).map_err(value_error)?;
    Ok((sizes.from_motion, sizes.from_particles, sizes.window))
}

/// `prediction_terms(x, y, u, v, first, second)` with the grid given by its axes `x[0]` and `y[:, 0]`; the images are
/// float64 with the grey values (not yet divided by 255).
#[pyfunction]
#[allow(clippy::too_many_arguments)]
fn suggest_prediction_terms<'py>(
    py: Python<'py>,
    x0: PyReadonlyArray1<'py, f64>,
    y0: PyReadonlyArray1<'py, f64>,
    u: PyReadonlyArray2<'py, f64>,
    v: PyReadonlyArray2<'py, f64>,
    first: PyReadonlyArray2<'py, f64>,
    second: PyReadonlyArray2<'py, f64>,
) -> PyResult<(f64, f64)> {
    let (rows, cols) = (u.shape()[0], u.shape()[1]);
    if v.shape()[0] != rows || v.shape()[1] != cols {
        return Err(PyValueError::new_err("u and v must have the same shape"));
    }
    let side = first.shape()[0];
    if first.shape()[1] != side || second.shape()[0] != side || second.shape()[1] != side {
        return Err(PyValueError::new_err("the images must be square and of one size"));
    }
    let (xs, ys, us, vs, a, b) = (flat1(&x0)?, flat1(&y0)?, flat(&u)?, flat(&v)?, flat(&first)?, flat(&second)?);
    py.detach(|| suggest::prediction_terms(xs, ys, us, vs, rows, cols, a, b, side)).map_err(value_error)
}

/// `suggest(first, second, square)` for two 8-bit squares (`side x side`) already cut from the frames: `(eta, patch)`.
#[pyfunction]
fn suggest_suggest<'py>(
    py: Python<'py>,
    first: PyReadonlyArray2<'py, u8>,
    second: PyReadonlyArray2<'py, u8>,
) -> PyResult<(i64, i64)> {
    let side = first.shape()[0];
    if first.shape()[1] != side || second.shape()[0] != side || second.shape()[1] != side {
        return Err(PyValueError::new_err("the squares must be square and of one size"));
    }
    let (a, b) = (flat(&first)?, flat(&second)?);
    py.detach(|| suggest::suggest(a, b, side)).map_err(value_error)
}

pub fn register(m: &Bound<'_, PyModule>) -> PyResult<()> {
    m.add_function(wrap_pyfunction!(suggest_disk, m)?)?;
    m.add_function(wrap_pyfunction!(suggest_cross_correlate, m)?)?;
    m.add_function(wrap_pyfunction!(suggest_fill_holes, m)?)?;
    m.add_function(wrap_pyfunction!(suggest_median3, m)?)?;
    m.add_function(wrap_pyfunction!(suggest_validate_vectors, m)?)?;
    m.add_function(wrap_pyfunction!(suggest_smooth, m)?)?;
    m.add_function(wrap_pyfunction!(suggest_preprocess, m)?)?;
    m.add_function(wrap_pyfunction!(suggest_window_size, m)?)?;
    m.add_function(wrap_pyfunction!(suggest_prediction_terms, m)?)?;
    m.add_function(wrap_pyfunction!(suggest_suggest, m)?)?;
    Ok(())
}
