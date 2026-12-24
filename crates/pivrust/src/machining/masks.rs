//! The PIV masks of a cut (`pull_in`, `moving_pixels`, `rake_face`, `face_gap`, `refine`).
//!
//! Stacks are `count x rows x cols`, row-major, frame after frame. Every decision is made on the same numbers as in the
//! Python code: the majority masks are exact counts, the motion image is accumulated in `f32` frame by frame like
//! NumPy does, `uniform_filter` follows SciPy's running sum (see `crate::numerics::filters`), the median of `f32` values
//! rounds like `np.median` does. The one place that is not literal is the straight-line fit of the rake face
//! (`np.polyfit` on a scaled Vandermonde matrix through an SVD): [`rake_face`] uses the closed form on centred data,
//! which agrees to about 1e-13 on the slope but can round the other way where the line passes exactly half-way between
//! two columns. The Python wrapper therefore takes [`face_points`], fits them with NumPy and hands the line to
//! [`refine`].
//!
//! The constants of `masks.py` are passed in ([`Params`]) because the Python tests change them.

use rayon::prelude::*;

use crate::numerics::filters::{erode_disk_edge, uniform_filter_reflect};
use crate::numerics::stats::median;

/// The module constants of `masks.py`, read by the caller when it calls.
#[derive(Clone, Copy, Debug)]
pub struct Params {
    /// Distance to keep from the edge of the material.
    pub margin_px: usize,
    /// Height of the chip above the tool tip that is analysed.
    pub chip_height_px: usize,
    /// A pixel moves if it changes more than this share of the usual change above the noise.
    pub moving_share: f64,
    /// The usual change must exceed the noise by this factor.
    pub moving_ratio: f64,
    /// Window over which changes are averaged.
    pub smooth_px: usize,
    /// Material this close to the rake face touches it.
    pub contact_reach_px: usize,
    /// Rows above the tip that show the rake face.
    pub face_rows: usize,
    /// Rows next to the tip to leave out.
    pub face_tip_margin: usize,
    /// Points further than this from the line do not count.
    pub face_outlier_px: usize,
    /// How far from the face to look for motion.
    pub gap_search_px: usize,
}

impl Default for Params {
    fn default() -> Self {
        Self {
            margin_px: 5,
            chip_height_px: 190,
            moving_share: 0.2,
            moving_ratio: 3.0,
            smooth_px: 5,
            contact_reach_px: 4,
            face_rows: 180,
            face_tip_margin: 10,
            face_outlier_px: 4,
            gap_search_px: 80,
        }
    }
}

/// A pixel type of the gray frames (8 or 16 bit); `astype(np.float32)` of it is exact.
pub trait Pixel: Copy + Sync {
    /// The value as `f32`.
    fn to_f32(self) -> f32;
}

impl Pixel for u8 {
    #[inline]
    fn to_f32(self) -> f32 {
        self as f32
    }
}

impl Pixel for u16 {
    #[inline]
    fn to_f32(self) -> f32 {
        self as f32
    }
}

/// The rake face as a line, `column = slope * row + intercept`, down to the tool tip at row `tip`.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Face {
    /// Columns per row.
    pub slope: f64,
    /// Column at row 0.
    pub intercept: f64,
    /// Row of the tool tip.
    pub tip: usize,
}

impl Face {
    /// `Face.column`: `int(round(slope * row + intercept))` (Python's `round`: halves to even).
    pub fn column(&self, row: i64) -> i64 {
        (self.slope * row as f64 + self.intercept).round_ties_even() as i64
    }
}

/// What `refine` reports besides the masks.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct Report {
    /// Distance kept from the edge of the material.
    pub margin_px: usize,
    /// Row above which the chip was cut off.
    pub chip_cut_row: Option<usize>,
    /// Columns between the rake face and the motion next to it.
    pub face_gap_px: Option<i64>,
}

/// `np.mean(stack[first..=last], axis=0) > 0.5` of a boolean stack: more than half of the frames true.
fn majority(stack: &[bool], pixels: usize, first: usize, last: usize, pool: Option<&rayon::ThreadPool>) -> Vec<bool> {
    let frames = last + 1 - first;
    let chunk = 16384;
    let count_chunk = |start: usize, out: &mut [bool]| {
        let mut counts = vec![0u32; out.len()];
        for f in first..=last {
            let src = &stack[f * pixels + start..f * pixels + start + out.len()];
            for (c, &s) in counts.iter_mut().zip(src) {
                *c += s as u32;
            }
        }
        for (o, &c) in out.iter_mut().zip(&counts) {
            *o = 2 * c as usize > frames; // c / frames > 0.5, exactly
        }
    };
    let mut out = vec![false; pixels];
    let run = |out: &mut Vec<bool>| {
        out.par_chunks_mut(chunk).enumerate().for_each(|(i, piece)| count_chunk(i * chunk, piece));
    };
    match pool {
        Some(pool) => pool.install(|| run(&mut out)),
        None => {
            for (i, piece) in out.chunks_mut(chunk).enumerate() {
                count_chunk(i * chunk, piece);
            }
        }
    }
    out
}

/// `np.median` of a non-empty `f32` list: the middle value, or for an even count the mean of the two middle ones
/// computed in `f32` (NumPy's `mean` of a `float32` array adds and divides in `f32`).
fn median_f32(mut values: Vec<f32>) -> f32 {
    let n = values.len();
    values.sort_by(|a, b| a.total_cmp(b));
    if n % 2 == 1 {
        values[n / 2]
    } else {
        (values[n / 2 - 1] + values[n / 2]) / 2.0
    }
}

/// `pull_in`: the material without the pixels within `margin` of its edge; the frame's edge is not an edge.
pub fn pull_in(material: &[bool], rows: usize, cols: usize, margin: usize) -> Vec<bool> {
    erode_disk_edge(material, rows, cols, margin)
}

/// `moving_pixels(frames, materials, tools, steady=(first, last))`: which pixels change between frames over the steady
/// frames, or `None` when the recording cannot tell. Needs `first <= last < count`.
#[allow(clippy::too_many_arguments)]
pub fn moving_pixels<T: Pixel>(
    frames: &[T],
    materials: &[bool],
    tools: Option<&[bool]>,
    rows: usize,
    cols: usize,
    first: usize,
    last: usize,
    params: &Params,
    pool: Option<&rayon::ThreadPool>,
) -> Option<Vec<bool>> {
    let pixels = rows * cols;
    let mut change = vec![0.0f32; pixels];
    let divisor = (last - first).max(1) as f32;
    let accumulate = |start: usize, out: &mut [f32]| {
        for i in first..last {
            let a = &frames[i * pixels + start..i * pixels + start + out.len()];
            let b = &frames[(i + 1) * pixels + start..(i + 1) * pixels + start + out.len()];
            for ((c, &x), &y) in out.iter_mut().zip(b).zip(a) {
                *c += (x.to_f32() - y.to_f32()).abs();
            }
        }
        for c in out.iter_mut() {
            *c /= divisor;
        }
    };
    let chunk = 16384;
    match pool {
        Some(pool) => pool
            .install(|| change.par_chunks_mut(chunk).enumerate().for_each(|(i, piece)| accumulate(i * chunk, piece))),
        None => {
            for (i, piece) in change.chunks_mut(chunk).enumerate() {
                accumulate(i * chunk, piece);
            }
        }
    }

    let material = majority(materials, pixels, first, last, pool);
    let mut background: Vec<bool> = material.iter().map(|&m| !m).collect();
    if let Some(tools) = tools {
        let tool = majority(tools, pixels, first, last, pool);
        for (b, &t) in background.iter_mut().zip(&tool) {
            *b &= !t;
        }
    }
    if !material.iter().any(|&m| m) || !background.iter().any(|&b| b) {
        return None;
    }
    let pick = |mask: &[bool]| -> Vec<f32> { (0..pixels).filter(|&i| mask[i]).map(|i| change[i]).collect() };
    let noise = median_f32(pick(&background)) as f64;
    let usual = median_f32(pick(&material)) as f64;
    if usual <= params.moving_ratio * noise || usual <= 0.0 {
        return None;
    }
    let smoothed = uniform_filter_reflect(&change, rows, cols, params.smooth_px, params.smooth_px);
    // `smoothed > threshold` with a Python float: NumPy compares in float32, the threshold rounded to float32
    let threshold = (noise + params.moving_share * (usual - noise)) as f32;
    Some(smoothed.iter().map(|&s| s > threshold).collect())
}

/// The points `rake_face` fits its line to.
#[derive(Clone, Debug)]
pub struct FacePoints {
    /// Rows of the points.
    pub rows: Vec<usize>,
    /// The first tool column of each row.
    pub columns: Vec<usize>,
    /// Row of the tool tip.
    pub tip: usize,
}

/// The rows of the straight part of the rake face and the first tool column in each, or `None` when too little of the
/// face is there.
pub fn face_points(
    tools: &[bool],
    count: usize,
    rows: usize,
    cols: usize,
    params: &Params,
    pool: Option<&rayon::ThreadPool>,
) -> Option<FacePoints> {
    let pixels = rows * cols;
    assert_eq!(tools.len(), count * pixels);
    let tool = majority(tools, pixels, 0, count - 1, pool);
    let present: Vec<usize> = (0..rows).filter(|&r| tool[r * cols..(r + 1) * cols].iter().any(|&t| t)).collect();
    let &tip = present.last()?;
    let lower = tip as i64 - params.face_rows as i64;
    let upper = tip as i64 - params.face_tip_margin as i64;
    let selected: Vec<usize> = present.iter().copied().filter(|&r| r as i64 >= lower && r as i64 <= upper).collect();
    if selected.len() < 2 * params.face_tip_margin {
        return None;
    }
    let columns: Vec<usize> = selected
        .iter()
        .map(|&r| tool[r * cols..(r + 1) * cols].iter().position(|&t| t).expect("row has tool"))
        .collect();
    Some(FacePoints { rows: selected, columns, tip })
}

/// `rake_face(tools)`: the rake face in a stack of tool masks (the tool stands still), or `None` when too little of it
/// is there. `Err` when the fit has fewer than two points (NumPy's `polyfit` raises or warns there).
pub fn rake_face(
    tools: &[bool],
    count: usize,
    rows: usize,
    cols: usize,
    params: &Params,
    pool: Option<&rayon::ThreadPool>,
) -> Result<Option<Face>, String> {
    let Some(points) = face_points(tools, count, rows, cols, params, pool) else { return Ok(None) };
    let tip = points.tip;
    let columns: Vec<f64> = points.columns.iter().map(|&c| c as f64).collect();
    let rows_f: Vec<f64> = points.rows.iter().map(|&r| r as f64).collect();
    let spread = median(&columns);
    let limit = (2 * params.face_outlier_px) as f64;
    let limit = if 0.05 * cols as f64 > limit { 0.05 * cols as f64 } else { limit };
    let mut keep: Vec<bool> = columns.iter().map(|&c| (c - spread).abs() < limit).collect();
    let (mut slope, mut intercept) = (0.0, 0.0);
    for _ in 0..2 {
        let x: Vec<f64> = (0..columns.len()).filter(|&i| keep[i]).map(|i| rows_f[i]).collect();
        let y: Vec<f64> = (0..columns.len()).filter(|&i| keep[i]).map(|i| columns[i]).collect();
        if x.len() < 2 {
            return Err("the rake face fit has fewer than two points".into());
        }
        (slope, intercept) = polyfit_line(&x, &y);
        keep = (0..columns.len())
            .map(|i| (columns[i] - (slope * rows_f[i] + intercept)).abs() < params.face_outlier_px as f64)
            .collect();
    }
    Ok(Some(Face { slope, intercept, tip }))
}

/// The least-squares line `y = slope * x + intercept` (`np.polyfit(x, y, 1)`), on centred data.
fn polyfit_line(x: &[f64], y: &[f64]) -> (f64, f64) {
    let n = x.len() as f64;
    let mx = x.iter().sum::<f64>() / n;
    let my = y.iter().sum::<f64>() / n;
    let (mut sxx, mut sxy) = (0.0, 0.0);
    for (&a, &b) in x.iter().zip(y) {
        sxx += (a - mx) * (a - mx);
        sxy += (a - mx) * (b - my);
    }
    let slope = sxy / sxx;
    (slope, my - slope * mx)
}

/// `face_gap(moving, material, face, top)`: how many columns short of the rake face motion is seen, the median over the
/// rows from `top` down in which `material` touches the face; `None` when it touches in none.
pub fn face_gap(
    moving: &[bool],
    material: &[bool],
    rows: usize,
    cols: usize,
    face: &Face,
    top: usize,
    params: &Params,
) -> Option<i64> {
    let mut gaps: Vec<f64> = Vec::new();
    let bottom = (face.tip as i64 - params.face_tip_margin as i64).min(rows as i64);
    for row in top as i64..bottom {
        let edge = face.column(row).max(0);
        let reach_from = (edge - params.contact_reach_px as i64).max(0) as usize;
        let reach_to = (edge.saturating_add(1) as usize).min(cols);
        let r = row as usize;
        if !(reach_from < reach_to && material[r * cols + reach_from..r * cols + reach_to].iter().any(|&m| m)) {
            continue;
        }
        let start = (edge - params.gap_search_px as i64).max(0);
        let end = (edge as usize).min(cols);
        let seen = (start as usize..end).rev().find(|&c| moving[r * cols + c]);
        gaps.push(match seen {
            Some(c) => (edge - start - (c as i64 - start) - 1) as f64,
            None => params.gap_search_px as f64,
        });
    }
    if gaps.is_empty() {
        None
    } else {
        Some(median(&gaps).round_ties_even() as i64)
    }
}

fn build_pool(workers: usize) -> Option<rayon::ThreadPool> {
    if workers > 1 {
        rayon::ThreadPoolBuilder::new().num_threads(workers).build().ok()
    } else {
        None
    }
}

/// `refine(frames, materials, tools, steady=steady, workers=workers)`: the PIV masks of a cut (`count x rows x cols`)
/// and the report. `face` is the rake face of `tools` ([`rake_face`]; `None` without tools or without a face) and
/// `steady` the first and last frame of the steady part (`first <= last < count`) or `None`.
#[allow(clippy::too_many_arguments)]
pub fn refine<T: Pixel>(
    frames: &[T],
    materials: &[bool],
    tools: Option<&[bool]>,
    face: Option<Face>,
    count: usize,
    rows: usize,
    cols: usize,
    steady: Option<(usize, usize)>,
    workers: usize,
    params: &Params,
) -> (Vec<bool>, Report) {
    let pixels = rows * cols;
    assert!(frames.len() == count * pixels && materials.len() == count * pixels);
    let pool = build_pool(workers);
    let pool_ref = pool.as_ref();
    let (first, last) = steady.unwrap_or((0, count - 1));

    let (mut cut_row, mut gap) = (None, None);
    if let Some(face) = face {
        let row = face.tip.saturating_sub(params.chip_height_px);
        cut_row = if row == 0 { None } else { Some(row) };
        if let Some(moving) = moving_pixels(frames, materials, tools, rows, cols, first, last, params, pool_ref) {
            let usual = majority(materials, pixels, first, last, pool_ref);
            gap = face_gap(&moving, &usual, rows, cols, &face, cut_row.unwrap_or(0), params);
        }
    }

    let mut refined = vec![false; count * pixels];
    let work = |(frame, out): (usize, &mut [bool])| {
        out.copy_from_slice(&pull_in(&materials[frame * pixels..(frame + 1) * pixels], rows, cols, params.margin_px));
        if let Some(cut) = cut_row {
            let cut = cut.min(rows);
            out[..cut * cols].fill(false);
        }
    };
    match pool_ref {
        Some(pool) if count >= 16 => pool.install(|| refined.par_chunks_mut(pixels).enumerate().for_each(work)),
        _ => refined.chunks_mut(pixels).enumerate().for_each(work),
    }
    (refined, Report { margin_px: params.margin_px, chip_cut_row: cut_row, face_gap_px: gap })
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn face_column_rounds_halves_to_even() {
        let face = Face { slope: 0.5, intercept: 100.0, tip: 50 };
        assert_eq!(face.column(1), 100); // 100.5 -> 100
        assert_eq!(face.column(3), 102); // 101.5 -> 102
        assert_eq!(face.column(4), 102);
    }

    /// 3 frames of a tool whose rake face is the line column = 60 + 0.1 row, tip at row 79.
    fn tool_stack(count: usize, rows: usize, cols: usize) -> Vec<bool> {
        let mut one = vec![false; rows * cols];
        for r in 0..80usize {
            let start = (60.0 + 0.1 * r as f64).round() as usize;
            for c in start..cols {
                one[r * cols + c] = true;
            }
        }
        (0..count).flat_map(|_| one.clone()).collect()
    }

    #[test]
    fn the_rake_face_is_the_line_of_the_tool_edge() {
        let (rows, cols) = (120, 100);
        let tools = tool_stack(3, rows, cols);
        let face = rake_face(&tools, 3, rows, cols, &Params::default(), None).unwrap().unwrap();
        assert_eq!(face.tip, 79);
        assert!((face.slope - 0.1).abs() < 0.01 && (face.slope * 40.0 + face.intercept - 64.0).abs() < 0.6, "{face:?}");
        assert!(rake_face(&vec![false; 3 * rows * cols], 3, rows, cols, &Params::default(), None).unwrap().is_none());
    }

    #[test]
    fn majority_is_more_than_half_of_the_frames() {
        // one pixel, frames: 1 1 0 -> 2/3 > 0.5; 1 0 -> 0.5 is not above 0.5
        assert_eq!(majority(&[true, true, false], 1, 0, 2, None), vec![true]);
        assert_eq!(majority(&[true, false], 1, 0, 1, None), vec![false]);
    }

    #[test]
    fn refine_pulls_the_material_in_and_keeps_the_frame_edge() {
        let (rows, cols, count) = (40, 50, 4);
        let frames = vec![100u8; count * rows * cols];
        let mut material = vec![false; rows * cols];
        for r in 10..40 {
            for c in 5..45 {
                material[r * cols + c] = true;
            }
        }
        let materials: Vec<bool> = (0..count).flat_map(|_| material.clone()).collect();
        let (refined, report) = refine(&frames, &materials, None, None, count, rows, cols, None, 1, &Params::default());
        assert_eq!(report, Report { margin_px: 5, chip_cut_row: None, face_gap_px: None });
        let at = |f: usize, r: usize, c: usize| refined[f * rows * cols + r * cols + c];
        assert!(at(0, 39, 20)); // the bottom row of the frame is not an edge of the material
        assert!(!at(0, 12, 20) && at(0, 15, 20)); // 5 rows in from the top edge of the material
        assert!(!at(2, 20, 8) && at(2, 20, 10)); // 5 columns in from the left edge
    }
}
