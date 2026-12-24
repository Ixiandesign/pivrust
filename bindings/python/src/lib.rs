//! Python bindings of the `pivrust` crate.
//!
//! Coarse functions (`run_pairs`, `analyze_pair`, `run_main`, `solve_patch`) hold the GIL only to hand arrays over; every
//! block the reference implementation has (`stretch_limits`, `adjust`, `clahe`, `generate_pyramid`, `objective`, `minfunc`, ...) is
//! exposed too, so that they can be compared one by one. Arrays must be C-contiguous.
#![allow(clippy::too_many_arguments, clippy::type_complexity)]

use std::sync::atomic::{AtomicBool, AtomicUsize, Ordering};
use std::time::Duration;

use numpy::{
    PyArray1, PyArray2, PyArray3, PyArrayMethods, PyReadonlyArray1, PyReadonlyArray2, PyReadonlyArray3,
    PyUntypedArrayMethods,
};
use pyo3::exceptions::{PyKeyboardInterrupt, PyRuntimeError, PyTypeError, PyValueError};
use pyo3::prelude::*;
use pyo3::types::PyAny;

mod post;
mod shear;
mod slip;
mod suggest;

use ::pivrust::wofv::image::{self, Evaluator, SplineImage};
use ::pivrust::wofv::matrices;
use ::pivrust::wofv::minfunc::{self as lbfgs, Options};
use ::pivrust::wofv::solver as wofv;
use ::pivrust::wofv::stage::{self, PairInputs, PairSettings};

fn value_error(message: String) -> PyErr {
    PyValueError::new_err(message)
}

fn parse_evaluator(name: &str) -> PyResult<Evaluator> {
    match name {
        "cells" => Ok(Evaluator::Cells),
        "fitpack" => Ok(Evaluator::Fitpack),
        other => Err(PyValueError::new_err(format!("unknown spline evaluator {other:?}; use 'cells' or 'fitpack'"))),
    }
}

fn contiguous<'a, T: numpy::Element>(array: &'a PyReadonlyArray2<'_, T>) -> PyResult<&'a [T]> {
    array.as_slice().map_err(|_| PyValueError::new_err("array must be C-contiguous"))
}

fn flat<'a, T: numpy::Element>(array: &'a PyReadonlyArray3<'_, T>) -> PyResult<&'a [T]> {
    array.as_slice().map_err(|_| PyValueError::new_err("array must be C-contiguous"))
}

/// Version of the compiled crate.
#[pyfunction]
fn version() -> &'static str {
    env!("CARGO_PKG_VERSION")
}

/// Make the wOFV matrices of one size available to the solvers (they are computed when none are registered).
#[pyfunction]
#[allow(clippy::too_many_arguments)]
fn register_matrices(
    size: usize,
    fw: PyReadonlyArray2<f64>,
    fw_inv: PyReadonlyArray2<f64>,
    n0: PyReadonlyArray2<f64>,
    n1: PyReadonlyArray2<f64>,
    n2: PyReadonlyArray2<f64>,
    n3: PyReadonlyArray2<f64>,
    n4: PyReadonlyArray2<f64>,
    dmat: PyReadonlyArray2<f64>,
) -> PyResult<()> {
    let own = |a: &PyReadonlyArray2<f64>| -> PyResult<Vec<f64>> { Ok(contiguous(a)?.to_vec()) };
    matrices::register(
        size,
        own(&fw)?,
        own(&fw_inv)?,
        [own(&n0)?, own(&n1)?, own(&n2)?, own(&n3)?, own(&n4)?],
        contiguous(&dmat)?,
    )
    .map_err(value_error)
}

/// `stretchlim(image, [lower upper])` of an 8 or 16 bit image.
#[pyfunction]
#[pyo3(signature = (image, lower=0.01, upper=0.99))]
fn stretch_limits<'py>(py: Python<'py>, image: &Bound<'py, PyAny>, lower: f64, upper: f64) -> PyResult<[f64; 2]> {
    if let Ok(a) = image.extract::<PyReadonlyArray2<u8>>() {
        let data = contiguous(&a)?;
        return Ok(py.detach(|| image::stretch_limits(data.iter().map(|&p| p as u32), data.len(), 256, lower, upper)));
    }
    if let Ok(a) = image.extract::<PyReadonlyArray2<u16>>() {
        let data = contiguous(&a)?;
        return Ok(py.detach(|| image::stretch_limits(data.iter().map(|&p| p as u32), data.len(), 65536, lower, upper)));
    }
    Err(PyTypeError::new_err("stretch_limits needs an 8 or 16 bit image"))
}

/// `imadjust(image, [low; high], [])`: a linear stretch of the range low..high to the full range, same class.
#[pyfunction]
fn adjust<'py>(py: Python<'py>, image: &Bound<'py, PyAny>, low: f64, high: f64) -> PyResult<Bound<'py, PyAny>> {
    if let Ok(a) = image.extract::<PyReadonlyArray2<u8>>() {
        let shape = [a.shape()[0], a.shape()[1]];
        let out: Vec<u8> = contiguous(&a)?.iter().map(|&p| image::adjust(p as u32, 255, low, high) as u8).collect();
        return Ok(PyArray1::from_vec(py, out).reshape(shape)?.into_any());
    }
    if let Ok(a) = image.extract::<PyReadonlyArray2<u16>>() {
        let shape = [a.shape()[0], a.shape()[1]];
        let out: Vec<u16> = contiguous(&a)?.iter().map(|&p| image::adjust(p as u32, 65535, low, high) as u16).collect();
        return Ok(PyArray1::from_vec(py, out).reshape(shape)?.into_any());
    }
    Err(PyTypeError::new_err("adjust needs an 8 or 16 bit image"))
}

/// PIVlab's CLAHE of an 8 bit image.
#[pyfunction]
#[pyo3(signature = (image, tile_px=64, clip_limit=0.01))]
fn clahe<'py>(
    py: Python<'py>,
    image: PyReadonlyArray2<'py, u8>,
    tile_px: usize,
    clip_limit: f64,
) -> PyResult<Bound<'py, PyArray2<u8>>> {
    let (rows, cols) = (image.shape()[0], image.shape()[1]);
    let data = contiguous(&image)?;
    let out = py.detach(|| image::clahe(data, rows, cols, tile_px, clip_limit));
    PyArray1::from_vec(py, out).reshape([rows, cols])
}

/// `GenerateImPyramid(image, levels, struct('Flag', true, 'Type', 'spline'))`.
#[pyfunction]
fn generate_pyramid<'py>(
    py: Python<'py>,
    image: PyReadonlyArray2<'py, f64>,
    levels: usize,
) -> PyResult<Vec<Bound<'py, PyArray2<f64>>>> {
    let (rows, cols) = (image.shape()[0], image.shape()[1]);
    let data = contiguous(&image)?;
    let pyramid =
        py.detach(|| image::generate_pyramid(data, rows, cols, levels, Evaluator::Fitpack)).map_err(value_error)?;
    pyramid.into_iter().map(|level| PyArray1::from_vec(py, level.data).reshape([level.rows, level.cols])).collect()
}

/// `imresize(field, [rows columns], 'bilinear')` for enlarging.
#[pyfunction]
fn resize_bilinear<'py>(
    py: Python<'py>,
    field: PyReadonlyArray2<'py, f64>,
    rows: usize,
    columns: usize,
) -> PyResult<Bound<'py, PyArray2<f64>>> {
    let (r, c) = (field.shape()[0], field.shape()[1]);
    let out = image::resize_bilinear(contiguous(&field)?, r, c, rows, columns).map_err(PyValueError::new_err)?;
    PyArray1::from_vec(py, out).reshape([rows, columns])
}

/// The interpolant as a Python object. Built by `spline_interpolant`.
#[pyclass(frozen, name = "SplineImage")]
struct PySplineImage {
    inner: SplineImage,
    mode: Evaluator,
    rows: usize,
    cols: usize,
}

#[pymethods]
impl PySplineImage {
    #[new]
    #[pyo3(signature = (image, evaluator="cells"))]
    fn new(image: PyReadonlyArray2<'_, f64>, evaluator: &str) -> PyResult<Self> {
        let mode = parse_evaluator(evaluator)?;
        let (rows, cols) = (image.shape()[0], image.shape()[1]);
        let inner = SplineImage::new(contiguous(&image)?, rows, cols).map_err(value_error)?;
        Ok(Self { inner, mode, rows, cols })
    }

    /// The image sampled at `(row, column)` minus the flow (`warpS.m`), mirrored at the edges; `flow` is
    /// `rows x cols x 2` (rows first).
    fn warp<'py>(&self, py: Python<'py>, flow: PyReadonlyArray3<'py, f64>) -> PyResult<Bound<'py, PyArray2<f64>>> {
        let shape = flow.shape();
        if shape[0] != self.rows || shape[1] != self.cols || shape[2] != 2 {
            return Err(PyValueError::new_err("the flow must be rows x columns x 2 of the image's size"));
        }
        let data = flat(&flow)?;
        let n = self.rows * self.cols;
        let (f0, f1): (Vec<f64>, Vec<f64>) = (0..n).map(|k| (data[2 * k], data[2 * k + 1])).unzip();
        let mut out = vec![0.0; n];
        py.detach(|| self.inner.warp(self.mode, &f0, &f1, 1.0, self.rows, self.cols, &mut out));
        PyArray1::from_vec(py, out).reshape([self.rows, self.cols])
    }

    /// The spline at the given one-based positions (arrays of one shape).
    fn evaluate<'py>(
        &self,
        py: Python<'py>,
        row: PyReadonlyArray2<'py, f64>,
        column: PyReadonlyArray2<'py, f64>,
    ) -> PyResult<Bound<'py, PyArray2<f64>>> {
        let shape = [row.shape()[0], row.shape()[1]];
        let (r, c) = (contiguous(&row)?, contiguous(&column)?);
        if r.len() != c.len() {
            return Err(PyValueError::new_err("row and column positions must have one shape"));
        }
        let out: Vec<f64> = r.iter().zip(c).map(|(&a, &b)| self.inner.evaluate(self.mode, a, b)).collect();
        PyArray1::from_vec(py, out).reshape(shape)
    }
}

/// `Bayes_min.m`: value and gradient of the objective at the wavelet coefficients `theta` (column-major vector).
#[pyfunction]
#[pyo3(signature = (theta, image0, image1, scale, eta, vartheta, mask, evaluator="cells"))]
#[allow(clippy::too_many_arguments)]
fn objective<'py>(
    py: Python<'py>,
    theta: PyReadonlyArray1<'py, f64>,
    image0: PyReadonlyArray2<'py, f64>,
    image1: PyReadonlyArray2<'py, f64>,
    scale: usize,
    eta: f64,
    vartheta: PyReadonlyArray2<'py, f64>,
    mask: PyReadonlyArray2<'py, f64>,
    evaluator: &str,
) -> PyResult<(f64, Bound<'py, PyArray1<f64>>)> {
    let mode = parse_evaluator(evaluator)?;
    let n = image0.shape()[0];
    let m = matrices::get(n).map_err(value_error)?;
    let (s0, s1) = (
        SplineImage::for_mode(mode, contiguous(&image0)?, n, n).map_err(value_error)?,
        SplineImage::for_mode(mode, contiguous(&image1)?, n, n).map_err(value_error)?,
    );
    let theta = theta.as_slice().map_err(|_| PyValueError::new_err("theta must be contiguous"))?;
    let (mask, vartheta) = (contiguous(&mask)?, contiguous(&vartheta)?);
    let mut gradient = vec![0.0; theta.len()];
    let value = py.detach(|| {
        let mut objective = wofv::Objective::new(n, scale, eta, &m, &s0, &s1, mask, vartheta, mode);
        objective.evaluate(theta, &mut gradient)
    });
    Ok((value, PyArray1::from_vec(py, gradient)))
}

/// minFunc's L-BFGS on a Python function `function(x) -> (value, gradient)`.
#[pyfunction]
#[pyo3(signature = (function, x0, max_iter=100, max_fun_evals=300, corrections=8, prog_tol=1e-5, opt_tol=1e-5, c1=1e-4))]
#[allow(clippy::too_many_arguments, clippy::type_complexity)]
fn minfunc<'py>(
    py: Python<'py>,
    function: &Bound<'py, PyAny>,
    x0: PyReadonlyArray1<'py, f64>,
    max_iter: usize,
    max_fun_evals: usize,
    corrections: usize,
    prog_tol: f64,
    opt_tol: f64,
    c1: f64,
) -> PyResult<(
    Bound<'py, PyArray1<f64>>,
    f64,
    usize,
    usize,
    String,
    Bound<'py, PyArray1<f64>>,
    Bound<'py, PyArray1<i64>>,
)> {
    let options = Options { max_iter, max_fun_evals, corrections, prog_tol, opt_tol, c1 };
    let x0 = x0.as_slice().map_err(|_| PyValueError::new_err("x0 must be contiguous"))?.to_vec();
    let mut failure: Option<PyErr> = None;
    let mut callback = |x: &[f64], g: &mut [f64]| -> f64 {
        if failure.is_some() {
            g.iter_mut().for_each(|v| *v = f64::NAN);
            return f64::NAN;
        }
        let call = function.call1((PyArray1::from_slice(py, x),)).and_then(|result| {
            let (value, gradient): (f64, PyReadonlyArray1<f64>) = result.extract()?;
            let gradient = gradient.as_slice().map_err(|_| PyValueError::new_err("gradient must be contiguous"))?;
            if gradient.len() != g.len() {
                return Err(PyValueError::new_err("gradient and x differ in length"));
            }
            g.copy_from_slice(gradient);
            Ok(value)
        });
        match call {
            Ok(value) => value,
            Err(error) => {
                failure = Some(error);
                g.iter_mut().for_each(|v| *v = f64::NAN);
                f64::NAN
            }
        }
    };
    let result = lbfgs::minfunc(&mut callback, &x0, &options);
    if let Some(error) = failure {
        return Err(error);
    }
    let result = result.map_err(|e| PyErr::new::<pyo3::exceptions::PyFloatingPointError, _>(e))?;
    Ok((
        PyArray1::from_vec(py, result.x),
        result.f,
        result.iterations,
        result.func_count,
        result.message.to_string(),
        PyArray1::from_vec(py, result.fval),
        PyArray1::from_vec(py, result.func_count_trace.iter().map(|&c| c as i64).collect()),
    ))
}

fn planes_to_array<'py>(
    py: Python<'py>,
    planes: &[Vec<f64>; 2],
    rows: usize,
    cols: usize,
) -> PyResult<Bound<'py, PyArray3<f64>>> {
    let mut out = vec![0.0; rows * cols * 2];
    for k in 0..2 {
        for p in 0..rows * cols {
            out[2 * p + k] = planes[k][p];
        }
    }
    Ok(PyArray1::from_vec(py, out).reshape([rows, cols, 2])?)
}

/// `BayesPyd_sub.m`: one patch, coarse to fine. Returns velocity (`n x n x 2`, rows first), alpha, iterations and
/// function evaluations of the last minimization.
#[pyfunction]
#[pyo3(signature = (image0, image1, eta, vartheta, mask, levels, median=None, fill=false, evaluator="cells"))]
#[allow(clippy::too_many_arguments, clippy::type_complexity)]
fn solve_patch<'py>(
    py: Python<'py>,
    image0: PyReadonlyArray2<'py, f64>,
    image1: PyReadonlyArray2<'py, f64>,
    eta: f64,
    vartheta: PyReadonlyArray2<'py, f64>,
    mask: PyReadonlyArray2<'py, f64>,
    levels: usize,
    median: Option<(usize, usize)>,
    fill: bool,
    evaluator: &str,
) -> PyResult<(Bound<'py, PyArray3<f64>>, Bound<'py, PyArray2<f64>>, usize, usize)> {
    let mode = parse_evaluator(evaluator)?;
    let n = image0.shape()[0];
    if image0.shape()[1] != n {
        return Err(PyValueError::new_err("patches must be square"));
    }
    let (a, b, v, m) = (contiguous(&image0)?, contiguous(&image1)?, contiguous(&vartheta)?, contiguous(&mask)?);
    let result =
        py.detach(|| wofv::solve_patch(a, b, eta, v, m, n, levels, median, fill, mode)).map_err(value_error)?;
    Ok((
        planes_to_array(py, &result.velocity, n, n)?,
        PyArray1::from_vec(py, result.alpha).reshape([n, n])?,
        result.iterations,
        result.func_count,
    ))
}

/// `RunMain_DatasetProc.m`: wOFV over a region of interest. Returns u, v, the type vector, any warnings and each patch's
/// (iterations, function evaluations).
#[pyfunction]
#[pyo3(signature = (image0, image1, mask, roirect, eta, vartheta, median, levels, patch, fill=false, evaluator="cells"))]
#[allow(clippy::too_many_arguments, clippy::type_complexity)]
fn run_main<'py>(
    py: Python<'py>,
    image0: PyReadonlyArray2<'py, f64>,
    image1: PyReadonlyArray2<'py, f64>,
    mask: PyReadonlyArray2<'py, bool>,
    roirect: (usize, usize, usize, usize),
    eta: f64,
    vartheta: PyReadonlyArray2<'py, f64>,
    median: Option<(usize, usize)>,
    levels: usize,
    patch: usize,
    fill: bool,
    evaluator: &str,
) -> PyResult<(
    Bound<'py, PyArray2<f64>>,
    Bound<'py, PyArray2<f64>>,
    Bound<'py, PyArray2<f64>>,
    Vec<String>,
    Vec<(usize, usize)>,
)> {
    let mode = parse_evaluator(evaluator)?;
    let (rows, cols) = (image0.shape()[0], image0.shape()[1]);
    let (height, width) = (roirect.3, roirect.2);
    let vcols = vartheta.shape()[1];
    let (a, b, m, v) = (contiguous(&image0)?, contiguous(&image1)?, contiguous(&mask)?, contiguous(&vartheta)?);
    let out = py
        .detach(|| wofv::run_main(a, b, m, rows, cols, roirect, eta, v, vcols, median, levels, patch, fill, mode))
        .map_err(value_error)?;
    Ok((
        PyArray1::from_vec(py, out.u).reshape([height, width])?,
        PyArray1::from_vec(py, out.v).reshape([height, width])?,
        PyArray1::from_vec(py, out.typevector).reshape([height, width])?,
        out.warnings,
        out.patch_stats,
    ))
}

/// The velocity (`n x n x 2`) continued under the mask from the nearest pixel outside it.
#[pyfunction]
fn fill_under_mask<'py>(
    py: Python<'py>,
    velocity: PyReadonlyArray3<'py, f64>,
    mask: PyReadonlyArray2<'py, f64>,
) -> PyResult<Bound<'py, PyArray3<f64>>> {
    let shape = velocity.shape();
    let (rows, cols) = (shape[0], shape[1]);
    let data = flat(&velocity)?;
    let mut planes: [Vec<f64>; 2] =
        [(0..rows * cols).map(|k| data[2 * k]).collect(), (0..rows * cols).map(|k| data[2 * k + 1]).collect()];
    wofv::fill_under_mask(&mut planes, contiguous(&mask)?, rows, cols);
    planes_to_array(py, &planes, rows, cols)
}

/// `nuttall.m`.
#[pyfunction]
fn nuttall<'py>(py: Python<'py>, length: usize) -> Bound<'py, PyArray1<f64>> {
    PyArray1::from_vec(py, wofv::nuttall(length))
}

/// wOFV velocity of one frame pair (px per frame, float32), NaN outside the material of either frame.
#[pyfunction]
#[pyo3(signature = (first, second, material_first, material_second, limits_from, eta, patch_px, fill=false, evaluator="cells"))]
#[allow(clippy::too_many_arguments, clippy::type_complexity)]
fn analyze_pair<'py>(
    py: Python<'py>,
    first: PyReadonlyArray2<'py, u8>,
    second: PyReadonlyArray2<'py, u8>,
    material_first: PyReadonlyArray2<'py, bool>,
    material_second: PyReadonlyArray2<'py, bool>,
    limits_from: Option<PyReadonlyArray2<'py, u8>>,
    eta: f64,
    patch_px: usize,
    fill: bool,
    evaluator: &str,
) -> PyResult<(Bound<'py, PyArray2<f32>>, Bound<'py, PyArray2<f32>>)> {
    let mode = parse_evaluator(evaluator)?;
    let (rows, cols) = (first.shape()[0], first.shape()[1]);
    let previous = match &limits_from {
        Some(a) => Some(contiguous(a)?),
        None => None,
    };
    let (a, b, ma, mb) =
        (contiguous(&first)?, contiguous(&second)?, contiguous(&material_first)?, contiguous(&material_second)?);
    let settings = PairSettings { eta, patch_px, fill, mode };
    let (u, v) =
        py.detach(|| stage::analyze_pair(a, b, ma, mb, rows, cols, previous, &settings)).map_err(value_error)?;
    Ok((
        PyArray1::from_vec(py, u).reshape([rows - 1, cols - 1])?,
        PyArray1::from_vec(py, v).reshape([rows - 1, cols - 1])?,
    ))
}

/// Returns the vectors to blank, the speed limit and the pairs rejected entirely.
#[pyfunction]
fn reject_diverged<'py>(
    py: Python<'py>,
    u: PyReadonlyArray3<'py, f32>,
    v: PyReadonlyArray3<'py, f32>,
) -> PyResult<(Bound<'py, PyArray3<bool>>, f64, Vec<usize>)> {
    let shape = u.shape().to_vec();
    let (ud, vd) = (flat(&u)?, flat(&v)?);
    let (reject, limit, whole) = py.detach(|| stage::reject_diverged(ud, vd, shape[0], shape[1] * shape[2]));
    Ok((PyArray1::from_vec(py, reject).reshape([shape[0], shape[1], shape[2]])?, limit as f64, whole))
}

/// Run `analyze_pair` over the pairs (frame `i` with frame `i + 1` for each `i` in `pairs`) on `workers` threads. The
/// GIL is released while the pairs run; `progress(done, total)` is called from this thread about every 50 ms, and a
/// KeyboardInterrupt stops the run. Returns `u` and `v` as float32 arrays `pairs x (rows - 1) x (columns - 1)`.
#[pyfunction]
#[pyo3(signature = (frames, materials, pairs, eta, patch_px, fill=false, evaluator="cells", workers=1, progress=None))]
#[allow(clippy::too_many_arguments, clippy::type_complexity)]
fn run_pairs<'py>(
    py: Python<'py>,
    frames: PyReadonlyArray3<'py, u8>,
    materials: PyReadonlyArray3<'py, bool>,
    pairs: Vec<usize>,
    eta: f64,
    patch_px: usize,
    fill: bool,
    evaluator: &str,
    workers: usize,
    progress: Option<Bound<'py, PyAny>>,
) -> PyResult<(Bound<'py, PyArray3<f32>>, Bound<'py, PyArray3<f32>>)> {
    let mode = parse_evaluator(evaluator)?;
    let shape = frames.shape().to_vec();
    if materials.shape() != frames.shape() {
        return Err(PyValueError::new_err("frames and materials must have one shape"));
    }
    let (rows, cols) = (shape[1], shape[2]);
    if rows < 2 || cols < 2 {
        return Err(PyValueError::new_err("frames are too small"));
    }
    let (frame_data, material_data) = (flat(&frames)?, flat(&materials)?);
    let (height, width) = (rows - 1, cols - 1);
    let total = pairs.len();
    let u_array = PyArray3::<f32>::zeros(py, [total, height, width], false);
    let v_array = PyArray3::<f32>::zeros(py, [total, height, width], false);
    // SAFETY: the arrays are new, owned by nobody else, and not touched from Python until this function returns.
    let (u_slice, v_slice) = unsafe {
        (
            u_array.as_slice_mut().map_err(|_| PyRuntimeError::new_err("output array not contiguous"))?,
            v_array.as_slice_mut().map_err(|_| PyRuntimeError::new_err("output array not contiguous"))?,
        )
    };
    let inputs = PairInputs { frames: frame_data, materials: material_data, rows, cols };
    let settings = PairSettings { eta, patch_px, fill, mode };
    let (done, cancel) = (AtomicUsize::new(0), AtomicBool::new(false));
    let outcome: PyResult<Result<(), String>> = std::thread::scope(|scope| {
        let handle =
            scope.spawn(|| stage::run_pairs(&inputs, &pairs, &settings, workers, u_slice, v_slice, &done, &cancel));
        let mut reported = 0usize;
        while !handle.is_finished() {
            py.detach(|| std::thread::sleep(Duration::from_millis(50)));
            let now = done.load(Ordering::Relaxed);
            if let Some(callback) = &progress {
                if now != reported {
                    reported = now;
                    if let Err(error) = callback.call1((now, total)) {
                        cancel.store(true, Ordering::Relaxed);
                        let _ = handle.join();
                        return Err(error);
                    }
                }
            }
            if let Err(error) = py.check_signals() {
                cancel.store(true, Ordering::Relaxed);
                let _ = handle.join();
                return Err(error);
            }
        }
        let result = handle.join().unwrap_or_else(|_| Err("a PIV worker thread panicked".to_string()));
        if let (Some(callback), true) = (&progress, done.load(Ordering::Relaxed) != reported) {
            callback.call1((done.load(Ordering::Relaxed), total))?;
        }
        Ok(result)
    });
    match outcome? {
        Ok(()) => Ok((u_array, v_array)),
        Err(message) if message == "cancelled" => Err(PyKeyboardInterrupt::new_err("PIV run cancelled")),
        Err(message) => Err(PyRuntimeError::new_err(message)),
    }
}

#[pymodule]
fn pivrust(m: &Bound<'_, PyModule>) -> PyResult<()> {
    m.add_function(wrap_pyfunction!(version, m)?)?;
    m.add_function(wrap_pyfunction!(register_matrices, m)?)?;
    m.add_function(wrap_pyfunction!(stretch_limits, m)?)?;
    m.add_function(wrap_pyfunction!(adjust, m)?)?;
    m.add_function(wrap_pyfunction!(clahe, m)?)?;
    m.add_function(wrap_pyfunction!(generate_pyramid, m)?)?;
    m.add_function(wrap_pyfunction!(resize_bilinear, m)?)?;
    m.add_function(wrap_pyfunction!(objective, m)?)?;
    m.add_function(wrap_pyfunction!(minfunc, m)?)?;
    m.add_function(wrap_pyfunction!(solve_patch, m)?)?;
    m.add_function(wrap_pyfunction!(run_main, m)?)?;
    m.add_function(wrap_pyfunction!(fill_under_mask, m)?)?;
    m.add_function(wrap_pyfunction!(nuttall, m)?)?;
    m.add_function(wrap_pyfunction!(analyze_pair, m)?)?;
    m.add_function(wrap_pyfunction!(reject_diverged, m)?)?;
    m.add_function(wrap_pyfunction!(run_pairs, m)?)?;
    m.add_class::<PySplineImage>()?;
    post::register(m)?;
    shear::register(m)?;
    slip::register(m)?;
    suggest::register(m)?;
    Ok(())
}
