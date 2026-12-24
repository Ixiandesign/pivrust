//! Multi-pass cross-correlation PIV with window deformation, for image pairs and ensembles.
//!
//! Each pass divides the image into windows, correlates them and measures a displacement per window. From the second
//! pass on, both images are first deformed by half of the displacement found so far, one forwards and one backwards, so
//! that only a small remainder is left to measure (Scarano 2002). The symmetric deformation makes the result second-order
//! accurate at the point midway between the exposures (Wereley and Meinhart 2001).

use std::borrow::Cow;

use rayon::prelude::*;

pub use crate::correlate::{Correlation, PhaseFilter, SubPixel};
use crate::correlate::{Correlator, Peak, Plane};
pub use crate::interpolate::Interpolation;
use crate::interpolate::{Sampler, Surface};
use crate::numerics::gaps::spread;
use crate::uncertainty::Statistics;
use crate::validate::Checks;
use crate::{Error, Image, Mask, Reason, Result, Roi, Size, Status, VectorField};

/// One pass over the image.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
#[cfg_attr(feature = "serde", derive(serde::Serialize, serde::Deserialize), serde(deny_unknown_fields))]
pub struct Pass {
    /// Size of the interrogation windows in px, even numbers.
    pub window: Size,
    /// Distance between windows in px. Half the window is a 50 % overlap.
    pub step: Size,
}

impl Pass {
    /// Windows of `window` px every `step` px.
    ///
    /// Where the flow changes much faster along one direction than along the other, as at a wall, long flat windows
    /// resolve it and still hold enough particles: `Pass::new((64, 16), (32, 8))` has windows 64 px wide and 16 px high.
    pub fn new(window: impl Into<Size>, step: impl Into<Size>) -> Self {
        Self { window: window.into(), step: step.into() }
    }
}

/// How the pixels of a window count.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
#[cfg_attr(feature = "serde", derive(serde::Serialize, serde::Deserialize), serde(rename_all = "snake_case"))]
pub enum Weighting {
    /// All alike.
    #[default]
    Uniform,
    /// By a Gaussian that falls to e^-2 at the middle of the window's sides. Resolves smaller structures, at the price
    /// of more scatter, because fewer particles count.
    Gaussian,
}

/// Settings of [`analyze`] and [`analyze_ensemble`].
///
/// ```
/// use pivrust::piv::{Pass, Settings};
/// let settings = Settings { passes: vec![Pass::new(64, 32), Pass::new(24, 12)], ..Settings::default() };
/// ```
#[derive(Clone, Debug, PartialEq)]
#[cfg_attr(feature = "serde", derive(serde::Serialize, serde::Deserialize), serde(default, deny_unknown_fields))]
pub struct Settings {
    /// The passes, usually from large windows to small ones.
    pub passes: Vec<Pass>,
    /// How often the last pass is repeated.
    pub refinements: usize,
    /// How windows are correlated.
    pub correlation: Correlation,
    /// Filter in Fourier space.
    pub phase_filter: PhaseFilter,
    /// How the pixels of a window count.
    pub weighting: Weighting,
    /// The fit that finds the peak between whole pixels.
    pub subpixel: SubPixel,
    /// How images are read between pixels to deform the windows.
    pub interpolation: Interpolation,
    /// Multiply the correlation with that of four windows shifted by a quarter (Hart 2000). Suppresses wrong peaks and
    /// takes five times as long.
    pub repeated_correlation: bool,
    /// Ignore the correlation peak of anything that does not move between the images, such as dirt or reflections.
    /// Leave this off if parts of the flow are nearly at rest.
    pub ignore_stationary: bool,
    /// Largest displacement per axis in px that the first pass looks for. Half the window if not set.
    pub max_displacement: Option<usize>,
    /// Windows with this share of masked pixels or more are left empty. At 0.5, vectors stop at a straight wall.
    pub max_masked: f64,
    /// The checks on the final vectors. Between passes the median test always runs.
    pub checks: Checks,
    /// Estimate the uncertainty of each vector from the correlation statistics (Wieneke 2015). The scatter that repeated
    /// deformation adds is included; bias, for example from peak locking, is not.
    pub uncertainty: bool,
    /// Analyse this part of the image only.
    pub roi: Option<Roi>,
}

impl Default for Settings {
    fn default() -> Self {
        Self {
            passes: vec![Pass::new(64, 32), Pass::new(32, 16)],
            refinements: 2,
            correlation: Correlation::Circular,
            phase_filter: PhaseFilter::Off,
            weighting: Weighting::Uniform,
            subpixel: SubPixel::Gauss,
            interpolation: Interpolation::Sinc,
            repeated_correlation: false,
            ignore_stationary: false,
            max_displacement: None,
            max_masked: 0.5,
            checks: Checks::default(),
            uncertainty: true,
            roi: None,
        }
    }
}

impl Settings {
    /// For a quick look: linear interpolation, no repetition, no uncertainty.
    pub fn fast() -> Self {
        Self { refinements: 0, interpolation: Interpolation::Linear, uncertainty: false, ..Self::default() }
    }

    /// For final results: padded and repeated correlation, less scatter and fewer outliers for more time.
    pub fn accurate() -> Self {
        Self {
            passes: vec![Pass::new(64, 32), Pass::new(48, 24), Pass::new(32, 16)],
            correlation: Correlation::Linear,
            repeated_correlation: true,
            ..Self::default()
        }
    }

    /// Check the settings for images of the given size and return the region to analyse.
    ///
    /// # Errors
    /// Names the first setting that cannot be used and says why.
    pub fn check(&self, width: usize, height: usize) -> Result<Roi> {
        let roi = self.roi.unwrap_or(Roi { x: 0, y: 0, width, height });
        if roi.width == 0 || roi.height == 0 || roi.x + roi.width > width || roi.y + roi.height > height {
            return Err(Error::setting("roi", format!("must lie inside the {width} x {height} image")));
        }
        if self.passes.is_empty() {
            return Err(Error::setting("passes", "at least one pass is needed"));
        }
        for pass in &self.passes {
            let Pass { window, step } = *pass;
            let odd = |side: usize| side < 8 || !side.is_multiple_of(2);
            if odd(window.width) || odd(window.height) {
                return Err(Error::setting("passes", format!("window {window} must have even sides from 8")));
            }
            let fits = |step: usize, window: usize| (1..=window).contains(&step);
            if !fits(step.width, window.width) || !fits(step.height, window.height) {
                let message = format!("step {step} must be between 1 and the window, {window}");
                return Err(Error::setting("passes", message));
            }
            if window.width > roi.width || window.height > roi.height {
                let message = format!("window {window} is larger than the {} x {} region", roi.width, roi.height);
                return Err(Error::setting("passes", message));
            }
        }
        if !(0.0..=1.0).contains(&self.max_masked) {
            return Err(Error::setting("max_masked", "must be between 0 and 1"));
        }
        if self.max_displacement == Some(0) {
            return Err(Error::setting("max_displacement", "must be at least 1"));
        }
        if let PhaseFilter::Robust { diameter } = self.phase_filter {
            if !(diameter > 0.0 && diameter.is_finite()) {
                return Err(Error::setting("phase_filter", "the particle diameter must be positive"));
            }
        }
        Ok(roi)
    }
}

/// Measure the displacement between two images.
///
/// Positions are pixel coordinates; vectors are in px and point from the first image to the second.
///
/// # Errors
/// If the images or the mask differ in size, or a setting cannot be used.
///
/// ```
/// use pivrust::{piv, synthetic::{flow, Scene}};
/// let (a, b) = Scene { width: 128, height: 128, ..Scene::default() }.render(flow::uniform(3.2, -1.5));
/// let field = piv::analyze(&a, &b, None, &piv::Settings::default())?;
/// assert!((field.u[10] - 3.2).abs() < 0.2);
/// # Ok::<(), pivrust::Error>(())
/// ```
pub fn analyze(first: &Image, second: &Image, mask: Option<&Mask>, settings: &Settings) -> Result<VectorField> {
    run(1, &|_| Ok((Cow::Borrowed(first), Cow::Borrowed(second))), mask, settings)
}

/// Measure the mean displacement over many image pairs of a steady flow, from the sum of their correlations.
///
/// Needs far fewer particles per window than single pairs do (Meinhart, Wereley and Santiago 2000). `load(k)` returns
/// pair `k`; it is called for every pair in every pass, so only one pair at a time is in memory.
///
/// # Errors
/// As [`analyze`], and whatever `load` returns.
pub fn analyze_ensemble(
    pairs: usize,
    load: impl Fn(usize) -> Result<(Image, Image)>,
    mask: Option<&Mask>,
    settings: &Settings,
) -> Result<VectorField> {
    run(pairs, &|k| load(k).map(|(a, b)| (Cow::Owned(a), Cow::Owned(b))), mask, settings)
}

type Load<'a> = dyn Fn(usize) -> Result<(Cow<'a, Image>, Cow<'a, Image>)> + 'a;

/// The windows of one pass.
struct Grid {
    pass: Pass,
    /// First column and row of each window.
    left: Vec<usize>,
    top: Vec<usize>,
    /// Whether each window is left empty because of the mask.
    closed: Vec<bool>,
}

impl Grid {
    fn new(pass: Pass, roi: Roi, mask: Option<&Mask>, max_masked: f64) -> Self {
        let Pass { window, step } = pass;
        let left: Vec<usize> = (roi.x..=roi.x + roi.width - window.width).step_by(step.width).collect();
        let top: Vec<usize> = (roi.y..=roi.y + roi.height - window.height).step_by(step.height).collect();
        let closed = top
            .iter()
            .flat_map(|&y| left.iter().map(move |&x| (x, y)))
            .map(|(x, y)| {
                mask.is_some_and(|m| {
                    let row = |r: usize| &m.data()[r * m.width() + x..][..window.width];
                    let hidden: usize = (y..y + window.height).map(|r| row(r).iter().filter(|v| **v).count()).sum();
                    let middle = [(0, 0), (1, 0), (0, 1), (1, 1)];
                    let (cx, cy) = (x + window.width / 2 - 1, y + window.height / 2 - 1);
                    (hidden > 0 && hidden as f64 >= max_masked * window.area() as f64)
                        || middle.iter().all(|(i, j)| m.is_excluded(cx + i, cy + j))
                })
            })
            .collect();
        Self { pass, left, top, closed }
    }

    fn centres(&self) -> (Vec<f64>, Vec<f64>) {
        let at = |starts: &[usize], side: usize| {
            let middle = (side - 1) as f64 / 2.0;
            starts.iter().map(|&s| s as f64 + middle).collect()
        };
        (at(&self.left, self.pass.window.width), at(&self.top, self.pass.window.height))
    }

    fn len(&self) -> usize {
        self.left.len() * self.top.len()
    }
}

/// The displacement found so far, everywhere.
struct Predictor {
    u: Surface,
    v: Surface,
}

impl Predictor {
    /// From the vectors of a pass, missing ones filled in and structures below the window size damped.
    fn new(grid: &Grid, field: &VectorField) -> Self {
        let (columns, pass) = (grid.left.len(), grid.pass);
        let surface = |component: &[f64]| {
            let mut values = component.to_vec();
            spread(&mut values, columns);
            if values[0].is_nan() {
                values.fill(0.0);
            }
            let values = damp(&values, columns, pass);
            let origin = (field.x[0], field.y[0]);
            let wide = |s: Size| (s.width as f64, s.height as f64);
            let (window, step) = (wide(pass.window), wide(pass.step));
            let beyond = (window.0 / 2.0 + step.0, window.1 / 2.0 + step.1);
            Surface::new(&values, columns, origin, step, beyond, window)
        };
        Self { u: surface(&field.u), v: surface(&field.v) }
    }
}

/// Local least-squares parabola over about one window. Without it, repeated deformation amplifies scatter and waves
/// shorter than the window, to which the correlation responds weakly or with the wrong sign (Schrijer and Scarano 2008).
fn damp(values: &[f64], columns: usize, pass: Pass) -> Vec<f64> {
    let along = |values: &[f64], reach: usize, n: usize, stride: usize, lanes: usize, jump: usize| -> Vec<f64> {
        let mut out = values.to_vec();
        for lane in 0..lanes {
            for k in 0..n {
                let m = reach.min(k).min(n - 1 - k);
                let at = |i: usize| values[lane * jump + i * stride];
                let pairs = (1..=m).map(|i| parabola_weight(m, i) * (at(k - i) + at(k + i)));
                out[lane * jump + k * stride] = parabola_weight(m, 0) * at(k) + pairs.sum::<f64>();
            }
        }
        out
    };
    let rows = values.len() / columns;
    let Pass { window, step } = pass;
    let across = along(values, damping_reach(window.width, step.width), columns, 1, rows, columns);
    along(&across, damping_reach(window.height, step.height), rows, columns, columns, 1)
}

/// Grid points on each side that the damping uses along one axis.
fn damping_reach(window: usize, step: usize) -> usize {
    // windows that overlap less than half do not feed each other's scatter
    if window < 2 * step {
        0
    } else {
        ((window as f64 / step as f64 / 2.0).round() as usize).max(2)
    }
}

/// Weight at distance `i` of a parabola fitted to `2 m + 1` points and read at the middle (Savitzky and Golay 1964).
fn parabola_weight(m: usize, i: usize) -> f64 {
    if m < 2 {
        return if i == 0 { 1.0 } else { 0.0 };
    }
    let (m, i) = (m as f64, i as f64);
    3.0 * (3.0 * m * m + 3.0 * m - 1.0 - 5.0 * i * i) / ((4.0 * m * m - 1.0) * (2.0 * m + 3.0))
}

/// How much the scatter of the vectors has grown after `rounds` repetitions of a pass, relative to that of a single
/// correlation. Overlapping windows share their scatter, and each repetition takes out of the images only the part of it
/// that lasts over a whole window. Linear theory: `e' = n + (1 - W) D e` for each wave on the grid, with the response `W`
/// of the window and `D` of the damping.
fn growth(pass: Pass, weighting: Weighting, rounds: usize) -> f64 {
    let across = responses(pass.window.width, pass.step.width, weighting);
    let down = responses(pass.window.height, pass.step.height, weighting);
    let (mut before, mut after) = (0.0, 0.0);
    for (i, a) in down.iter().enumerate() {
        for (j, b) in across.iter().enumerate() {
            let kept = (1.0 - a[0] * b[0]) * a[1] * b[1];
            let gain = (0..rounds).fold(1.0, |gain, _| 1.0 + kept * gain);
            // the axes themselves count once, all other waves have a mirror image
            let power = a[2] * b[2] * if i == 0 { 1.0 } else { 2.0 } * if j == 0 { 1.0 } else { 2.0 };
            before += power;
            after += power * gain * gain;
        }
    }
    (after / before).sqrt()
}

/// Response of the window, response of the damping and power of the scatter to waves along one axis, from no wave to the
/// shortest that the grid can hold.
fn responses(window: usize, step: usize, weighting: Weighting) -> Vec<[f64; 3]> {
    const N: usize = 32;
    let weight: Vec<f64> =
        (0..window).map(|k| if weighting == Weighting::Gaussian { gaussian(k, window).powi(2) } else { 1.0 }).collect();
    let total: f64 = weight.iter().sum();
    let reach = damping_reach(window, step);
    (0..N)
        .map(|k| {
            let wave = std::f64::consts::PI * k as f64 / N as f64;
            let middle = (window - 1) as f64 / 2.0;
            let seen = weight
                .iter()
                .enumerate()
                .map(|(x, w)| w * (wave * (x as f64 - middle) / step as f64).cos())
                .sum::<f64>();
            let damped = (1..=reach).map(|i| 2.0 * parabola_weight(reach, i) * (wave * i as f64).cos()).sum::<f64>();
            let shared = |lag: usize| weight.iter().zip(&weight[lag * step..]).map(|(p, q)| p * q).sum::<f64>();
            let power = (1..=(window - 1) / step).map(|lag| 2.0 * shared(lag) * (wave * lag as f64).cos()).sum::<f64>();
            [seen / total, parabola_weight(reach, 0) + damped, (shared(0) + power).max(0.0)]
        })
        .collect()
}

/// Displacement at every pixel, or per window as whole pixels.
struct Shift {
    /// Per window: the displacement already taken out of the images.
    u: Vec<f64>,
    v: Vec<f64>,
    /// Per pixel, for deformed windows.
    dense: Option<(Vec<f32>, Vec<f32>)>,
}

impl Shift {
    fn new(predictor: Option<&Predictor>, grid: &Grid, width: usize, height: usize, kind: Interpolation) -> Self {
        let Some(p) = predictor else {
            return Self { u: vec![0.0; grid.len()], v: vec![0.0; grid.len()], dense: None };
        };
        let (x, y) = grid.centres();
        let wide = |values: Vec<f32>| values.into_iter().map(f64::from).collect::<Vec<f64>>();
        let (u, v) = (wide(p.u.grid(&x, &y)), wide(p.v.grid(&x, &y)));
        if kind == Interpolation::None {
            let whole = |values: Vec<f64>| values.iter().map(|d| d.round()).collect();
            return Self { u: whole(u), v: whole(v), dense: None };
        }
        let pixels = |n: usize| (0..n).map(|k| k as f64).collect::<Vec<f64>>();
        let (px, py) = (pixels(width), pixels(height));
        Self { u, v, dense: Some((p.u.grid(&px, &py), p.v.grid(&px, &py))) }
    }
}

/// An image pair ready for correlation.
struct Frames {
    width: usize,
    height: usize,
    a: Vec<f32>,
    b: Vec<f32>,
    /// Pixels of deformed images that were taken from beyond the border of the first or second image.
    beyond: Option<Vec<bool>>,
}

impl Frames {
    fn new(first: &Image, second: &Image, mask: Option<&Mask>, shift: &Shift, kind: Interpolation) -> Self {
        let (width, height) = (first.width(), first.height());
        let ready = |image: &Image, scale: f32| -> Vec<f32> {
            let covered = mask.map(|m| cover(image, m));
            let image = covered.as_ref().unwrap_or(image);
            match &shift.dense {
                None => image.data().to_vec(),
                Some((du, dv)) => Sampler::new(image, kind).warp(du, dv, scale),
            }
        };
        let (a, b) = rayon::join(|| ready(first, -0.5), || ready(second, 0.5));
        let beyond = shift.dense.as_ref().map(|(du, dv)| {
            // half a pixel is no more than the pixel at the border covers
            let leaves = |at: usize, d: f32, n: usize| {
                let room = at.min(n - 1 - at) as f32 + 0.5;
                0.5 * d.abs() > room
            };
            (0..width * height)
                .into_par_iter()
                .map(|k| leaves(k % width, du[k], width) || leaves(k / width, dv[k], height))
                .collect()
        });
        Self { width, height, a, b, beyond }
    }
}

/// The image with masked pixels set to the mean of the others, so that a bright wall does not leak into its
/// neighbourhood when the image is deformed.
fn cover(image: &Image, mask: &Mask) -> Image {
    let open = image.data().iter().zip(mask.data()).filter(|(_, m)| !**m);
    let (sum, count) = open.fold((0.0f64, 0usize), |(s, n), (p, _)| (s + f64::from(*p), n + 1));
    let mean = (sum / count.max(1) as f64) as f32;
    let mut out = image.clone();
    out.data_mut().iter_mut().zip(mask.data()).filter(|(_, m)| **m).for_each(|(p, _)| *p = mean);
    out
}

/// Buffers of one thread.
struct Bench {
    correlator: Correlator,
    a: Vec<f32>,
    b: Vec<f32>,
    plane: Plane,
    part: Plane,
}

impl Bench {
    fn new(window: Size, settings: &Settings) -> Self {
        let mut correlator = Correlator::new(window, settings.correlation, settings.phase_filter);
        if settings.weighting == Weighting::Gaussian {
            correlator = correlator.with_weights(gaussian_weights(window));
        }
        let pixels = vec![0.0; window.area()];
        Self { correlator, a: pixels.clone(), b: pixels, plane: Plane::new(window), part: Plane::new(window) }
    }

    /// Copy the windows at `(x, y)`, moved apart by the whole displacement `(du, dv)`.
    fn cut(&mut self, frames: &Frames, mask: Option<&Mask>, window: Size, at: (i64, i64), move_by: (i64, i64)) {
        let (w, h) = (frames.width as i64, frames.height as i64);
        let (back_x, back_y) = (move_by.0.div_euclid(2), move_by.1.div_euclid(2));
        let (wide, tall) = (window.width as i64, window.height as i64);
        let copy = |from: &[f32], x: i64, y: i64, to: &mut [f32]| {
            for (row, line) in to.chunks_exact_mut(window.width).enumerate() {
                let r = (y + row as i64).clamp(0, h - 1) * w;
                if x >= 0 && x + wide <= w {
                    line.copy_from_slice(&from[(r + x) as usize..(r + x + wide) as usize]);
                } else {
                    line.iter_mut()
                        .enumerate()
                        .for_each(|(c, v)| *v = from[(r + (x + c as i64).clamp(0, w - 1)) as usize]);
                }
            }
        };
        copy(&frames.a, at.0 - back_x, at.1 - back_y, &mut self.a);
        copy(&frames.b, at.0 - back_x + move_by.0, at.1 - back_y + move_by.1, &mut self.b);
        // Pixels under the mask or beyond the border carry no particles. Left as they are they would look like a
        // pattern that stands still.
        let inside = |x: i64, y: i64| x >= 0 && y >= 0 && x < w && y < h;
        let within = |x: i64, y: i64| inside(x, y) && inside(x + wide - 1, y + tall - 1);
        let (ax, ay) = (at.0 - back_x, at.1 - back_y);
        let (bx, by) = (ax + move_by.0, ay + move_by.1);
        if mask.is_none() && frames.beyond.is_none() && within(ax, ay) && within(bx, by) {
            return;
        }
        let hidden = |k: usize| {
            let (c, r) = ((k % window.width) as i64, (k / window.width) as i64);
            if !inside(ax + c, ay + r) || !inside(bx + c, by + r) || !inside(at.0 + c, at.1 + r) {
                return true;
            }
            let (x, y) = ((at.0 + c) as usize, (at.1 + r) as usize);
            mask.is_some_and(|m| m.is_excluded(x, y)) || frames.beyond.as_ref().is_some_and(|b| b[y * frames.width + x])
        };
        let list: Vec<usize> = (0..window.area()).filter(|&k| hidden(k)).collect();
        if !list.is_empty() {
            blank(&mut self.a, &list);
            blank(&mut self.b, &list);
        }
    }
}

/// Set the listed pixels to the mean of the others: they then add nothing to the correlation.
fn blank(window: &mut [f32], list: &[usize]) {
    let hidden: f64 = list.iter().map(|&k| f64::from(window[k])).sum();
    let all: f64 = window.iter().map(|v| f64::from(*v)).sum();
    let mean = ((all - hidden) / (window.len() - list.len()).max(1) as f64) as f32;
    list.iter().for_each(|&k| window[k] = mean);
}

fn run<'a>(pairs: usize, load: &Load<'a>, mask: Option<&Mask>, settings: &Settings) -> Result<VectorField> {
    if pairs == 0 {
        return Err(Error::Size("there are no image pairs to analyse".into()));
    }
    let (first, second) = load(0)?;
    first.same_size(&second)?;
    let (width, height) = (first.width(), first.height());
    if mask.is_some_and(|m| (m.width(), m.height()) != (width, height)) {
        return Err(Error::Size(format!("the mask does not have the size of the images, {width} x {height}")));
    }
    let roi = settings.check(width, height)?;
    let mut start = Some((first, second));
    // the first pair is in memory already; a single pair stays there
    let mut fetch = |k: usize| -> Result<(Cow<'a, Image>, Cow<'a, Image>)> {
        let pair = match start.take() {
            Some(pair) if k == 0 => pair,
            _ => load(k)?,
        };
        if (pair.0.width(), pair.0.height()) != (width, height) {
            return Err(Error::Size(format!("pair {k} differs in size from the first pair, {width} x {height}")));
        }
        pair.0.same_size(&pair.1)?;
        Ok(pair)
    };
    let last = *settings.passes.last().expect("the settings were checked");
    let passes = settings.passes.iter().copied().chain(std::iter::repeat_n(last, settings.refinements));
    let count = settings.passes.len() + settings.refinements;
    let mut predictor: Option<Predictor> = None;
    let mut result = None;
    for (number, pass) in passes.enumerate() {
        let grid = Grid::new(pass, roi, mask, settings.max_masked);
        let shift = Shift::new(predictor.as_ref(), &grid, width, height, settings.interpolation);
        let peaks = if pairs == 1 {
            let (a, b) = fetch(0)?;
            let frames = Frames::new(&a, &b, mask, &shift, settings.interpolation);
            single(&frames, &grid, mask, &shift, settings, number)
        } else {
            let mut planes = vec![Plane::new(pass.window); grid.len()];
            for k in 0..pairs {
                let (a, b) = fetch(k)?;
                let frames = Frames::new(&a, &b, mask, &shift, settings.interpolation);
                planes.par_iter_mut().enumerate().for_each_init(
                    || Bench::new(pass.window, settings),
                    |bench, (at, plane)| {
                        if !grid.closed[at] {
                            correlate(bench, &frames, &grid, mask, &shift, settings, at);
                            plane.add(&bench.plane);
                        }
                    },
                );
            }
            planes
                .par_iter_mut()
                .enumerate()
                .map(|(at, plane)| find(plane, &grid, &shift, settings, number, at))
                .collect()
        };
        let (mut field, alternatives) = assemble(&grid, &shift, &peaks);
        let checks = if number + 1 == count { settings.checks } else { Checks::default() };
        checks.settle(&mut field, &alternatives);
        let next = Predictor::new(&grid, &field);
        if number + 1 == count && settings.uncertainty {
            // match the images with the final vectors once more, then see how well they agree
            let kind = if settings.interpolation == Interpolation::None {
                Interpolation::Sinc
            } else {
                settings.interpolation
            };
            let shift = Shift::new(Some(&next), &grid, width, height, kind);
            let mut statistics = vec![Statistics::default(); grid.len()];
            for k in 0..pairs {
                let (a, b) = fetch(k)?;
                add_statistics(&mut statistics, &Frames::new(&a, &b, mask, &shift, kind), &grid, mask, settings);
            }
            let same = settings.passes.iter().rev().take_while(|p| **p == last).count() - 1 + settings.refinements;
            let deformed = settings.interpolation != Interpolation::None;
            let growth = if deformed { growth(last, settings.weighting, same) as f32 } else { 1.0 };
            let scaled = |(u, v): (f32, f32)| (u * growth, v * growth);
            (field.uncertainty_u, field.uncertainty_v) = statistics
                .iter()
                .zip(&field.status)
                .map(|(s, status)| if status.is_measured() { scaled(s.uncertainty()) } else { (f32::NAN, f32::NAN) })
                .unzip();
        }
        predictor = Some(next);
        result = Some(field);
    }
    Ok(result.expect("there is at least one pass"))
}

/// The peaks of all windows of one pair.
fn single(
    frames: &Frames,
    grid: &Grid,
    mask: Option<&Mask>,
    shift: &Shift,
    settings: &Settings,
    number: usize,
) -> Vec<Option<Peak>> {
    (0..grid.len())
        .into_par_iter()
        .map_init(
            || Bench::new(grid.pass.window, settings),
            |bench, at| {
                if grid.closed[at] {
                    return None;
                }
                correlate(bench, frames, grid, mask, shift, settings, at);
                find(&mut bench.plane, grid, shift, settings, number, at)
            },
        )
        .collect()
}

fn add_statistics(
    statistics: &mut [Statistics],
    frames: &Frames,
    grid: &Grid,
    mask: Option<&Mask>,
    settings: &Settings,
) {
    let window = grid.pass.window;
    let weights = (settings.weighting == Weighting::Gaussian).then(|| gaussian_weights(window));
    statistics.par_iter_mut().enumerate().for_each_init(
        || (Bench::new(window, settings), Vec::new()),
        |(bench, spare), (at, out)| {
            if !grid.closed[at] {
                let place = (grid.left[at % grid.left.len()] as i64, grid.top[at / grid.left.len()] as i64);
                bench.cut(frames, mask, window, place, (0, 0));
                out.add(&bench.a, &bench.b, window.width, weights.as_deref(), spare);
            }
        },
    );
}

/// Weight of pixel `k` along one side of a Gaussian window.
fn gaussian(k: usize, window: usize) -> f64 {
    (-2.0 * ((k as f64 - (window - 1) as f64 / 2.0) / (window as f64 / 2.0)).powi(2)).exp()
}

fn gaussian_weights(window: Size) -> Vec<f32> {
    let Size { width, height } = window;
    (0..window.area()).map(|k| (gaussian(k / width, height) * gaussian(k % width, width)) as f32).collect()
}

/// Correlate window `at` into `bench.plane`.
fn correlate(
    bench: &mut Bench,
    frames: &Frames,
    grid: &Grid,
    mask: Option<&Mask>,
    shift: &Shift,
    settings: &Settings,
    at: usize,
) {
    let window = grid.pass.window;
    let place = (grid.left[at % grid.left.len()] as i64, grid.top[at / grid.left.len()] as i64);
    let move_by = if shift.dense.is_some() { (0, 0) } else { (shift.u[at] as i64, shift.v[at] as i64) };
    bench.plane.clear();
    bench.cut(frames, mask, window, place, move_by);
    bench.correlator.add(&bench.a, &bench.b, &mut bench.plane);
    if settings.repeated_correlation {
        let (qx, qy) = (window.width as i64 / 4, window.height as i64 / 4);
        for (dx, dy) in [(-qx, -qy), (qx, -qy), (-qx, qy), (qx, qy)] {
            bench.part.clear();
            bench.cut(frames, mask, window, (place.0 + dx, place.1 + dy), move_by);
            bench.correlator.add(&bench.a, &bench.b, &mut bench.part);
            bench.plane.multiply(&bench.part);
        }
        bench.plane.root(5);
    }
}

fn find(plane: &mut Plane, grid: &Grid, shift: &Shift, settings: &Settings, number: usize, at: usize) -> Option<Peak> {
    let (u, v) = (shift.u[at], shift.v[at]);
    // what stands still shows up at minus the displacement already taken out
    if settings.ignore_stationary && (number == 0 || u.hypot(v) > 4.0) {
        plane.suppress(-u, -v, 2.5);
    }
    let later = grid.pass.window.map(|side| (side / 4).max(4));
    let limit = if number == 0 { settings.max_displacement.map(Size::from) } else { Some(later) };
    plane.peak(settings.subpixel, limit)
}

fn assemble(grid: &Grid, shift: &Shift, peaks: &[Option<Peak>]) -> (VectorField, Vec<Option<(f64, f64)>>) {
    let (x, y) = grid.centres();
    let empty = vec![f64::NAN; grid.len()];
    let mut field = VectorField::new(x, y, empty.clone(), empty).expect("the grid has windows");
    let mut alternatives = vec![None; grid.len()];
    for (k, peak) in peaks.iter().enumerate() {
        if grid.closed[k] {
            field.status[k] = Status::Masked;
        } else if let Some(peak) = peak {
            (field.u[k], field.v[k], field.status[k]) = (shift.u[k] + peak.u, shift.v[k] + peak.v, Status::Valid);
            (field.correlation[k], field.peak_ratio[k]) = (peak.height, peak.ratio);
            alternatives[k] = peak.second.map(|(u, v)| (shift.u[k] + u, shift.v[k] + v));
        } else {
            field.reject(k, Reason::NoPeak);
        }
    }
    (field, alternatives)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn scatter_grows_with_repetition_and_overlap_but_settles() {
        let of = |step, rounds| growth(Pass::new(32, step), Weighting::Uniform, rounds);
        assert_eq!(of(16, 0), 1.0);
        assert!(of(16, 1) > 1.05 && of(8, 2) > of(16, 2));
        assert!((of(8, 60) - of(8, 40)).abs() < 0.02 && of(8, 60) < 2.0);
        // more overlap along one side only lies between
        let flat = growth(Pass::new(32, (8, 16)), Weighting::Uniform, 2);
        assert!(flat > of(16, 2) && flat < of(8, 2));
    }

    #[test]
    fn damping_leaves_a_parabola_alone_and_removes_the_shortest_wave() {
        let parabola: Vec<f64> = (0..90).map(|k| ((k % 10) as f64 - 3.0).powi(2) + 0.5 * (k / 10) as f64).collect();
        let same = damp(&parabola, 10, Pass::new(32, 8));
        assert!(same.iter().zip(&parabola).all(|(a, b)| (a - b).abs() < 1e-9));
        let wave: Vec<f64> = (0..90).map(|k| if k % 2 == 0 { 1.0 } else { -1.0 }).collect();
        assert!(damp(&wave, 10, Pass::new(32, 8))[45].abs() < 0.5);
    }
}
