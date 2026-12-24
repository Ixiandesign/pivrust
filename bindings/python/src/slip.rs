//! Python bindings of the slip-line, automatic region-of-interest and mask code (`pivrust::machining::slipline`, `pivrust::machining::auto_roi`,
//! `pivrust::machining::masks`) and of the `scipy.ndimage` filters they stand on (`pivrust::numerics::filters`). Arrays must be
//! C-contiguous; The caller makes them so and gives the functions the signatures of the Python ones.

use numpy::{
    PyArray1, PyArray2, PyArray3, PyArrayMethods, PyReadonlyArray1, PyReadonlyArray2, PyReadonlyArray3,
    PyUntypedArrayMethods,
};
use pyo3::exceptions::{PyIndexError, PyNotImplementedError, PyValueError};
use pyo3::prelude::*;
use pyo3::types::PyAny;

use ::pivrust::machining::auto_roi::{self, RoiError, ToolMask};
use ::pivrust::machining::masks::{self, Params};
use ::pivrust::machining::slipline::{self, FieldError};
use ::pivrust::numerics::filters;

fn not_contiguous() -> PyErr {
    PyValueError::new_err("array must be C-contiguous")
}

fn slice1<'a, T: numpy::Element>(a: &'a PyReadonlyArray1<'_, T>) -> PyResult<&'a [T]> {
    a.as_slice().map_err(|_| not_contiguous())
}

fn slice2<'a, T: numpy::Element>(a: &'a PyReadonlyArray2<'_, T>) -> PyResult<&'a [T]> {
    a.as_slice().map_err(|_| not_contiguous())
}

fn slice3<'a, T: numpy::Element>(a: &'a PyReadonlyArray3<'_, T>) -> PyResult<&'a [T]> {
    a.as_slice().map_err(|_| not_contiguous())
}

fn matrix<'py, T: numpy::Element>(
    py: Python<'py>,
    data: Vec<T>,
    rows: usize,
    cols: usize,
) -> PyResult<Bound<'py, PyArray2<T>>> {
    PyArray1::from_vec(py, data).reshape([rows, cols])
}

fn roi_error(error: RoiError) -> PyErr {
    match error {
        RoiError::NoValidPixels(message) => PyValueError::new_err(message),
        RoiError::EmptyColumn => PyIndexError::new_err("index 0 is out of bounds for axis 0 with size 0"),
    }
}

fn tool_mask<'a>(tool: &'a Option<PyReadonlyArray2<'_, bool>>) -> PyResult<Option<ToolMask<'a>>> {
    match tool {
        None => Ok(None),
        Some(t) => Ok(Some(ToolMask { data: slice2(t)?, rows: t.shape()[0], cols: t.shape()[1] })),
    }
}

// --- scipy.ndimage filters ----------------------------------------------------------------------------------------------

/// `scipy.ndimage.binary_erosion(mask, structure, border_value=border_value)`.
#[pyfunction]
#[pyo3(signature = (mask, structure, border_value=false))]
fn ndimage_binary_erosion<'py>(
    py: Python<'py>,
    mask: PyReadonlyArray2<'py, bool>,
    structure: PyReadonlyArray2<'py, bool>,
    border_value: bool,
) -> PyResult<Bound<'py, PyArray2<bool>>> {
    let (rows, cols) = (mask.shape()[0], mask.shape()[1]);
    let out = filters::binary_erosion(
        slice2(&mask)?,
        rows,
        cols,
        slice2(&structure)?,
        structure.shape()[0],
        structure.shape()[1],
        border_value,
    );
    matrix(py, out, rows, cols)
}

/// `scipy.ndimage.binary_dilation(mask, structure, border_value=border_value)`.
#[pyfunction]
#[pyo3(signature = (mask, structure, border_value=false))]
fn ndimage_binary_dilation<'py>(
    py: Python<'py>,
    mask: PyReadonlyArray2<'py, bool>,
    structure: PyReadonlyArray2<'py, bool>,
    border_value: bool,
) -> PyResult<Bound<'py, PyArray2<bool>>> {
    let (rows, cols) = (mask.shape()[0], mask.shape()[1]);
    let out = filters::binary_dilation(
        slice2(&mask)?,
        rows,
        cols,
        slice2(&structure)?,
        structure.shape()[0],
        structure.shape()[1],
        border_value,
    );
    matrix(py, out, rows, cols)
}

/// `binary_erosion(np.pad(mask, radius, mode="edge"), disk(radius))[radius:-radius, radius:-radius]`.
#[pyfunction]
fn erode_disk_edge<'py>(
    py: Python<'py>,
    mask: PyReadonlyArray2<'py, bool>,
    radius: usize,
) -> PyResult<Bound<'py, PyArray2<bool>>> {
    let (rows, cols) = (mask.shape()[0], mask.shape()[1]);
    matrix(py, filters::erode_disk_edge(slice2(&mask)?, rows, cols, radius), rows, cols)
}

/// `scipy.ndimage.uniform_filter(data, size=(size_rows, size_cols))` of a float32 or float64 image.
#[pyfunction]
fn ndimage_uniform_filter<'py>(
    py: Python<'py>,
    data: &Bound<'py, PyAny>,
    size_rows: usize,
    size_cols: usize,
) -> PyResult<Bound<'py, PyAny>> {
    if let Ok(a) = data.extract::<PyReadonlyArray2<f32>>() {
        let (rows, cols) = (a.shape()[0], a.shape()[1]);
        let out = filters::uniform_filter_reflect(slice2(&a)?, rows, cols, size_rows, size_cols);
        return Ok(matrix(py, out, rows, cols)?.into_any());
    }
    if let Ok(a) = data.extract::<PyReadonlyArray2<f64>>() {
        let (rows, cols) = (a.shape()[0], a.shape()[1]);
        let out = filters::uniform_filter_reflect(slice2(&a)?, rows, cols, size_rows, size_cols);
        return Ok(matrix(py, out, rows, cols)?.into_any());
    }
    Err(PyValueError::new_err("uniform_filter needs a C-contiguous float32 or float64 image"))
}

// --- auto_roi ------------------------------------------------------------------------------------------------------------

/// Eigenvalues (ascending) and eigenvectors (as columns) of `[[a, b], [b, c]]` with LAPACK's signs:
/// `(w0, w1, v00, v01, v10, v11)`.
#[pyfunction]
fn eigh2(a: f64, b: f64, c: f64) -> (f64, f64, f64, f64, f64, f64) {
    let (w, v) = auto_roi::eigh2(a, b, c);
    (w[0], w[1], v[0][0], v[0][1], v[1][0], v[1][1])
}

/// `detect_psz_polygon`: the `(4, 2)` corners of the oriented rectangle around the primary shear zone.
#[pyfunction]
#[pyo3(signature = (x_grid, y_grid, sr_field, valid_mask, tool_mask=None, h_m=None, pixel_size_m=1e-6))]
#[allow(clippy::too_many_arguments)]
fn detect_psz_polygon<'py>(
    py: Python<'py>,
    x_grid: PyReadonlyArray2<'py, f64>,
    y_grid: PyReadonlyArray2<'py, f64>,
    sr_field: PyReadonlyArray2<'py, f64>,
    valid_mask: PyReadonlyArray2<'py, bool>,
    tool_mask: Option<PyReadonlyArray2<'py, bool>>,
    h_m: Option<f64>,
    pixel_size_m: f64,
) -> PyResult<Bound<'py, PyArray2<f64>>> {
    let (rows, cols) = (sr_field.shape()[0], sr_field.shape()[1]);
    let tool = self::tool_mask(&tool_mask)?;
    let (xg, yg, sr, valid) = (slice2(&x_grid)?, slice2(&y_grid)?, slice2(&sr_field)?, slice2(&valid_mask)?);
    let corners = py
        .detach(|| auto_roi::detect_psz_polygon(xg, yg, sr, valid, rows, cols, tool, h_m, pixel_size_m))
        .map_err(roi_error)?;
    matrix(py, corners.into_iter().flatten().collect(), 4, 2)
}

/// `detect_rake_line`: the `x` and `y` of the rake points.
#[pyfunction]
#[pyo3(signature = (x_grid, y_grid, valid_mask, psz_polygon, tool_mask=None, h_m=None, pixel_size_m=1e-6, n_streams=60))]
#[allow(clippy::too_many_arguments)]
fn detect_rake_line<'py>(
    py: Python<'py>,
    x_grid: PyReadonlyArray2<'py, f64>,
    y_grid: PyReadonlyArray2<'py, f64>,
    valid_mask: PyReadonlyArray2<'py, bool>,
    psz_polygon: PyReadonlyArray2<'py, f64>,
    tool_mask: Option<PyReadonlyArray2<'py, bool>>,
    h_m: Option<f64>,
    pixel_size_m: f64,
    n_streams: usize,
) -> PyResult<(Bound<'py, PyArray1<f64>>, Bound<'py, PyArray1<f64>>)> {
    let (rows, cols) = (valid_mask.shape()[0], valid_mask.shape()[1]);
    let tool = self::tool_mask(&tool_mask)?;
    let polygon: Vec<[f64; 2]> = slice2(&psz_polygon)?.chunks_exact(2).map(|c| [c[0], c[1]]).collect();
    let (xg, yg, valid) = (slice2(&x_grid)?, slice2(&y_grid)?, slice2(&valid_mask)?);
    let (rx, ry) = py
        .detach(|| auto_roi::detect_rake_line(xg, yg, valid, rows, cols, &polygon, tool, h_m, pixel_size_m, n_streams))
        .map_err(roi_error)?;
    Ok((PyArray1::from_vec(py, rx), PyArray1::from_vec(py, ry)))
}

// --- slipline ------------------------------------------------------------------------------------------------------------

type FieldArrays<'py> = (
    Vec<Bound<'py, PyArray2<f64>>>, // xx curves
    Bound<'py, PyArray1<f64>>,      // percentages
    Bound<'py, PyArray2<f64>>,      // yy X, n_yy x n_ok
    Bound<'py, PyArray2<f64>>,      // yy Y
    Bound<'py, PyArray2<f64>>,      // yy angle_deg
    Bound<'py, PyArray1<i64>>,      // valid streamline indices
    Bound<'py, PyArray1<i64>>,      // failed streamline indices
    Vec<Bound<'py, PyArray1<f64>>>, // mu, sigma, sigma_lo, sigma_hi, lo, hi
);

/// `compute_slipline_field`'s numerics. `paths` are the `(n, 2)` streamlines that have at least five points and
/// `indices` their positions in the caller's list, `pre_failed` the positions of the ones left out.
#[pyfunction]
#[pyo3(signature = (paths, indices, pre_failed, x_axis, y_axis, field, pixel_size_m, fit_mode, workers=1))]
#[allow(clippy::too_many_arguments)]
fn slipline_field<'py>(
    py: Python<'py>,
    paths: Vec<PyReadonlyArray2<'py, f64>>,
    indices: Vec<usize>,
    pre_failed: Vec<usize>,
    x_axis: PyReadonlyArray1<'py, f64>,
    y_axis: PyReadonlyArray1<'py, f64>,
    field: PyReadonlyArray2<'py, f64>,
    pixel_size_m: f64,
    fit_mode: &str,
    workers: usize,
) -> PyResult<FieldArrays<'py>> {
    if paths.len() != indices.len() {
        return Err(PyValueError::new_err("one index per path"));
    }
    let mut owned: Vec<(usize, Vec<f64>, Vec<f64>)> = Vec::with_capacity(paths.len());
    for (k, p) in indices.iter().zip(&paths) {
        let data = slice2(p)?;
        owned.push((*k, data.chunks_exact(2).map(|c| c[0]).collect(), data.chunks_exact(2).map(|c| c[1]).collect()));
    }
    let (xa, ya, f) = (slice1(&x_axis)?, slice1(&y_axis)?, slice2(&field)?);
    if f.len() != xa.len() * ya.len() {
        return Err(PyValueError::new_err("the field must be len(y_axis) x len(x_axis)"));
    }
    let result = py
        .detach(|| {
            slipline::compute_slipline_field(
                &owned,
                &pre_failed,
                xa,
                ya,
                f,
                pixel_size_m,
                fit_mode,
                workers,
                &slipline::default_fit,
            )
        })
        .map_err(|e| match e {
            FieldError::TooFewFits(message) => PyValueError::new_err(message),
            FieldError::Unsupported(message) => PyNotImplementedError::new_err(message),
        })?;
    let xx = result
        .xx_curves
        .iter()
        .map(|curve| matrix(py, curve.iter().flatten().copied().collect(), curve.len(), 2))
        .collect::<PyResult<Vec<_>>>()?;
    let (n_yy, n_ok) = (result.yy_curves.len(), result.records.len());
    let stack = |pick: &dyn Fn(&slipline::YyCurve) -> &Vec<f64>| -> PyResult<Bound<'py, PyArray2<f64>>> {
        matrix(py, result.yy_curves.iter().flat_map(|c| pick(c).iter().copied()).collect(), n_yy, n_ok)
    };
    let per_record = |pick: &dyn Fn(&slipline::Record) -> f64| -> Bound<'py, PyArray1<f64>> {
        PyArray1::from_vec(py, result.records.iter().map(pick).collect())
    };
    let as_i64 = |v: &[usize]| PyArray1::from_vec(py, v.iter().map(|&k| k as i64).collect::<Vec<i64>>());
    Ok((
        xx,
        PyArray1::from_vec(py, result.percentages.clone()),
        stack(&|c| &c.x)?,
        stack(&|c| &c.y)?,
        stack(&|c| &c.angle_deg)?,
        as_i64(&result.valid_idx),
        as_i64(&result.failed_idx),
        vec![
            per_record(&|r| r.mu),
            per_record(&|r| r.sigma),
            per_record(&|r| r.sigma_lo),
            per_record(&|r| r.sigma_hi),
            per_record(&|r| r.lo),
            per_record(&|r| r.hi),
        ],
    ))
}

/// `_slipline_fit_worker` of one streamline: `(mu, sigma, sigma_lo, sigma_hi, lo, hi)` or `None` when the fit is not
/// usable. `d` is the distance along the streamline (m) and `sr` the shear rate on it.
#[pyfunction]
fn slipline_fit_worker(
    py: Python<'_>,
    xs: PyReadonlyArray1<'_, f64>,
    ys: PyReadonlyArray1<'_, f64>,
    d: PyReadonlyArray1<'_, f64>,
    sr: PyReadonlyArray1<'_, f64>,
    fit_mode: &str,
) -> PyResult<Option<(f64, f64, f64, f64, f64, f64)>> {
    let (xs, ys, d, sr) = (slice1(&xs)?, slice1(&ys)?, slice1(&d)?, slice1(&sr)?);
    if xs.len() != d.len() || ys.len() != d.len() || sr.len() != d.len() || d.len() < 2 {
        return Err(PyNotImplementedError::new_err("xs, ys, d and sr must have the same length of at least two"));
    }
    let record = py.detach(|| slipline::slipline_fit_worker(xs, ys, d, sr, fit_mode, &slipline::default_fit));
    Ok(record.map(|r| (r.mu, r.sigma, r.sigma_lo, r.sigma_hi, r.lo, r.hi)))
}

/// `compute_slipline_traction` on the YY' curves `(x, y, angle_deg)` given as `n_yy x n_streamlines` arrays:
/// `(phi_deg, Fs, Fn, L_m, Area_m2, tau_max_MPa, sigma_mean_MPa, psi_field_deg, sigma_field_MPa, tau_field_MPa)`, the
/// last three `n_streamlines x n_yy`.
#[pyfunction]
#[allow(clippy::too_many_arguments, clippy::type_complexity)]
fn slipline_traction<'py>(
    py: Python<'py>,
    x: PyReadonlyArray2<'py, f64>,
    y: PyReadonlyArray2<'py, f64>,
    angle_deg: PyReadonlyArray2<'py, f64>,
    fc: f64,
    ff: f64,
    w_m: f64,
    pixel_size_m: f64,
) -> PyResult<(
    f64,
    f64,
    f64,
    f64,
    f64,
    f64,
    f64,
    Bound<'py, PyArray2<f64>>,
    Bound<'py, PyArray2<f64>>,
    Bound<'py, PyArray2<f64>>,
)> {
    let (n_yy, n_sl) = (x.shape()[0], x.shape()[1]);
    if y.shape() != x.shape() || angle_deg.shape() != x.shape() || n_yy == 0 {
        return Err(PyValueError::new_err("x, y and angle_deg must be the same non-empty n_yy x n_streamlines shape"));
    }
    let (xs, ys, angles) = (slice2(&x)?, slice2(&y)?, slice2(&angle_deg)?);
    let t = py.detach(|| {
        let curves: Vec<(&[f64], &[f64], &[f64])> = (0..n_yy)
            .map(|j| (&xs[j * n_sl..(j + 1) * n_sl], &ys[j * n_sl..(j + 1) * n_sl], &angles[j * n_sl..(j + 1) * n_sl]))
            .collect();
        slipline::compute_slipline_traction(n_sl, &curves, fc, ff, w_m, pixel_size_m)
    });
    Ok((
        t.phi_deg,
        t.fs,
        t.fn_,
        t.l_m,
        t.area_m2,
        t.tau_max_mpa,
        t.sigma_mean_mpa,
        matrix(py, t.psi_field_deg, n_sl, n_yy)?,
        matrix(py, t.sigma_field_mpa, n_sl, n_yy)?,
        matrix(py, t.tau_field_mpa, n_sl, n_yy)?,
    ))
}

// --- masks ---------------------------------------------------------------------------------------------------------------

/// The constants of `masks.py`, in the order of `masks.Params`: margin, chip height, moving share, moving ratio, smooth,
/// contact reach, face rows, face tip margin, face outlier, gap search.
type ParamTuple = (usize, usize, f64, f64, usize, usize, usize, usize, usize, usize);

fn params(p: ParamTuple) -> Params {
    Params {
        margin_px: p.0,
        chip_height_px: p.1,
        moving_share: p.2,
        moving_ratio: p.3,
        smooth_px: p.4,
        contact_reach_px: p.5,
        face_rows: p.6,
        face_tip_margin: p.7,
        face_outlier_px: p.8,
        gap_search_px: p.9,
    }
}

/// `pull_in(material, margin)`.
#[pyfunction]
fn pull_in<'py>(
    py: Python<'py>,
    material: PyReadonlyArray2<'py, bool>,
    margin: usize,
) -> PyResult<Bound<'py, PyArray2<bool>>> {
    let (rows, cols) = (material.shape()[0], material.shape()[1]);
    matrix(py, masks::pull_in(slice2(&material)?, rows, cols, margin), rows, cols)
}

/// `moving_pixels(frames, materials, tools, steady=(first, last))` for 8 or 16 bit frames, `None` when the recording
/// cannot tell.
#[pyfunction]
#[pyo3(signature = (frames, materials, tools, first, last, constants, workers=1))]
#[allow(clippy::too_many_arguments)]
fn moving_pixels<'py>(
    py: Python<'py>,
    frames: &Bound<'py, PyAny>,
    materials: PyReadonlyArray3<'py, bool>,
    tools: Option<PyReadonlyArray3<'py, bool>>,
    first: usize,
    last: usize,
    constants: ParamTuple,
    workers: usize,
) -> PyResult<Option<Bound<'py, PyArray2<bool>>>> {
    let (count, rows, cols) = (materials.shape()[0], materials.shape()[1], materials.shape()[2]);
    if first > last || last >= count {
        return Err(PyValueError::new_err("steady frames out of range"));
    }
    let p = params(constants);
    let mats = slice3(&materials)?;
    let tool_slice = match &tools {
        Some(t) => Some(slice3(t)?),
        None => None,
    };
    let pool = if workers > 1 { rayon::ThreadPoolBuilder::new().num_threads(workers).build().ok() } else { None };
    let out = if let Ok(f) = frames.extract::<PyReadonlyArray3<u8>>() {
        let data = slice3(&f)?;
        py.detach(|| masks::moving_pixels(data, mats, tool_slice, rows, cols, first, last, &p, pool.as_ref()))
    } else if let Ok(f) = frames.extract::<PyReadonlyArray3<u16>>() {
        let data = slice3(&f)?;
        py.detach(|| masks::moving_pixels(data, mats, tool_slice, rows, cols, first, last, &p, pool.as_ref()))
    } else {
        return Err(PyNotImplementedError::new_err("frames must be a C-contiguous uint8 or uint16 stack"));
    };
    match out {
        Some(mask) => Ok(Some(matrix(py, mask, rows, cols)?)),
        None => Ok(None),
    }
}

/// The points `rake_face` fits: `(rows, first tool columns, tip row)` or `None` when too little of the face is there.
#[pyfunction]
#[pyo3(signature = (tools, constants, workers=1))]
#[allow(clippy::type_complexity)]
fn rake_face_points<'py>(
    py: Python<'py>,
    tools: PyReadonlyArray3<'py, bool>,
    constants: ParamTuple,
    workers: usize,
) -> PyResult<Option<(Bound<'py, PyArray1<i64>>, Bound<'py, PyArray1<f64>>, usize)>> {
    let (count, rows, cols) = (tools.shape()[0], tools.shape()[1], tools.shape()[2]);
    if count == 0 {
        return Err(PyNotImplementedError::new_err("an empty stack of tool masks"));
    }
    let p = params(constants);
    let data = slice3(&tools)?;
    let pool = if workers > 1 { rayon::ThreadPoolBuilder::new().num_threads(workers).build().ok() } else { None };
    let points = py.detach(|| masks::face_points(data, count, rows, cols, &p, pool.as_ref()));
    Ok(points.map(|f| {
        (
            PyArray1::from_vec(py, f.rows.iter().map(|&r| r as i64).collect::<Vec<_>>()),
            PyArray1::from_vec(py, f.columns.iter().map(|&c| c as f64).collect::<Vec<_>>()),
            f.tip,
        )
    }))
}

/// `face_gap(moving, material, face, top)`.
#[pyfunction]
#[allow(clippy::too_many_arguments)]
fn face_gap(
    py: Python<'_>,
    moving: PyReadonlyArray2<'_, bool>,
    material: PyReadonlyArray2<'_, bool>,
    slope: f64,
    intercept: f64,
    tip: usize,
    top: usize,
    constants: ParamTuple,
) -> PyResult<Option<i64>> {
    let (rows, cols) = (material.shape()[0], material.shape()[1]);
    if moving.shape() != material.shape() {
        return Err(PyNotImplementedError::new_err("moving and material differ in shape"));
    }
    let p = params(constants);
    let (m, mat) = (slice2(&moving)?, slice2(&material)?);
    let face = masks::Face { slope, intercept, tip };
    Ok(py.detach(|| masks::face_gap(m, mat, rows, cols, &face, top, &p)))
}

/// `refine(frames, materials, tools, steady=steady, workers=workers)`: `(refined, chip_cut_row, face_gap_px)`. `face` is
/// the rake face of `tools` as `(slope, intercept, tip)`, or `None`.
#[pyfunction]
#[pyo3(signature = (frames, materials, tools, face, steady, constants, workers=1))]
#[allow(clippy::too_many_arguments, clippy::type_complexity)]
fn refine<'py>(
    py: Python<'py>,
    frames: &Bound<'py, PyAny>,
    materials: PyReadonlyArray3<'py, bool>,
    tools: Option<PyReadonlyArray3<'py, bool>>,
    face: Option<(f64, f64, usize)>,
    steady: Option<(usize, usize)>,
    constants: ParamTuple,
    workers: usize,
) -> PyResult<(Bound<'py, PyArray3<bool>>, Option<usize>, Option<i64>)> {
    let (count, rows, cols) = (materials.shape()[0], materials.shape()[1], materials.shape()[2]);
    if count == 0 {
        return Err(PyNotImplementedError::new_err("an empty stack"));
    }
    if let Some((first, last)) = steady {
        if first > last || last >= count {
            return Err(PyNotImplementedError::new_err("steady frames out of range"));
        }
    }
    let p = params(constants);
    let mats = slice3(&materials)?;
    let tool_slice = match &tools {
        Some(t) => {
            if t.shape() != materials.shape() {
                return Err(PyNotImplementedError::new_err("tools and materials differ in shape"));
            }
            Some(slice3(t)?)
        }
        None => None,
    };
    let face = face.map(|(slope, intercept, tip)| masks::Face { slope, intercept, tip });
    let (refined, report) = if let Ok(f) = frames.extract::<PyReadonlyArray3<u8>>() {
        let data = slice3(&f)?;
        py.detach(|| masks::refine(data, mats, tool_slice, face, count, rows, cols, steady, workers, &p))
    } else if let Ok(f) = frames.extract::<PyReadonlyArray3<u16>>() {
        let data = slice3(&f)?;
        py.detach(|| masks::refine(data, mats, tool_slice, face, count, rows, cols, steady, workers, &p))
    } else {
        return Err(PyNotImplementedError::new_err("frames must be a C-contiguous uint8 or uint16 stack"));
    };
    let array = PyArray1::from_vec(py, refined).reshape([count, rows, cols])?;
    Ok((array, report.chip_cut_row, report.face_gap_px))
}

pub fn register(m: &Bound<'_, PyModule>) -> PyResult<()> {
    m.add_function(wrap_pyfunction!(ndimage_binary_erosion, m)?)?;
    m.add_function(wrap_pyfunction!(ndimage_binary_dilation, m)?)?;
    m.add_function(wrap_pyfunction!(erode_disk_edge, m)?)?;
    m.add_function(wrap_pyfunction!(ndimage_uniform_filter, m)?)?;
    m.add_function(wrap_pyfunction!(eigh2, m)?)?;
    m.add_function(wrap_pyfunction!(detect_psz_polygon, m)?)?;
    m.add_function(wrap_pyfunction!(detect_rake_line, m)?)?;
    m.add_function(wrap_pyfunction!(slipline_field, m)?)?;
    m.add_function(wrap_pyfunction!(slipline_fit_worker, m)?)?;
    m.add_function(wrap_pyfunction!(slipline_traction, m)?)?;
    m.add_function(wrap_pyfunction!(pull_in, m)?)?;
    m.add_function(wrap_pyfunction!(moving_pixels, m)?)?;
    m.add_function(wrap_pyfunction!(rake_face_points, m)?)?;
    m.add_function(wrap_pyfunction!(face_gap, m)?)?;
    m.add_function(wrap_pyfunction!(refine, m)?)?;
    Ok(())
}
