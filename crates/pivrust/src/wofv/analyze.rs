//! Wavelet optical flow for one image pair.

use crate::wofv::image::Evaluator;
use crate::wofv::solver::run_main;
use crate::wofv::stage::{fitting_patch, PYRAMID_LEVELS, SMALLEST_PATCH};
use crate::{Error, Image, Mask, Result, Status, VectorField};

/// Settings of [`analyze`].
#[derive(Clone, Debug, PartialEq)]
#[cfg_attr(feature = "serde", derive(serde::Serialize, serde::Deserialize), serde(default, deny_unknown_fields))]
pub struct Settings {
    /// How smooth the flow should be, on PIVlab's scale: 10 more is ten times the weight. Low values follow the noise of
    /// the images, high values flatten the flow.
    pub smoothness: f64,
    /// Side of the square patches that are solved one by one and blended, in px: 64, 128 or 256.
    pub patch: usize,
    /// Distance between vectors in px. The flow is found at every pixel; a step of 1 keeps them all.
    pub step: usize,
    /// Let the solution continue under the mask, which steadies it beside walls. Masked vectors are left out either way.
    pub fill: bool,
}

impl Default for Settings {
    fn default() -> Self {
        Self { smoothness: 40.0, patch: 256, step: 4, fill: false }
    }
}

/// Measure the displacement between two images with wavelet-based optical flow (Schmidt and Sutton 2019, 2020).
///
/// Finds a vector at every pixel, but needs clean images and displacements of a few px. On smooth flows and noisy images
/// [`piv::analyze`](crate::piv::analyze) is more accurate and much faster; the validation report compares the two. This is
/// a port of the solver in PIVlab; see `NOTICE`.
///
/// # Errors
/// If the images differ in size or are smaller than 64 px, or a setting cannot be used.
pub fn analyze(first: &Image, second: &Image, mask: Option<&Mask>, settings: &Settings) -> Result<VectorField> {
    first.same_size(second)?;
    let (width, height) = (first.width(), first.height());
    if mask.is_some_and(|m| (m.width(), m.height()) != (width, height)) {
        return Err(Error::Size(format!("the mask does not have the size of the images, {width} x {height}")));
    }
    if width.min(height) < SMALLEST_PATCH {
        return Err(Error::Size(format!(
            "optical flow needs images of at least {SMALLEST_PATCH} x {SMALLEST_PATCH} px, not {width} x {height}"
        )));
    }
    if settings.step == 0 || settings.step > width.min(height) {
        return Err(Error::setting("step", "must be between 1 and the size of the image"));
    }
    if !(-50.0..=100.0).contains(&settings.smoothness) {
        return Err(Error::setting("smoothness", "must be between -50 and 100"));
    }
    if ![64, 128, 256].contains(&settings.patch) {
        return Err(Error::setting("patch", "must be 64, 128 or 256"));
    }
    let hidden = mask.map_or_else(|| vec![false; width * height], |m| m.data().to_vec());
    // vectors in the middle of cells of `step` px
    let axis =
        |n: usize| (0..n / settings.step).map(|k| k * settings.step + (settings.step - 1) / 2).collect::<Vec<usize>>();
    let (columns, rows) = (axis(width), axis(height));
    let centre =
        |at: &[usize]| at.iter().map(|k| *k as f64 + ((settings.step - 1) % 2) as f64 / 2.0).collect::<Vec<f64>>();
    let empty = vec![f64::NAN; columns.len() * rows.len()];
    let mut field = VectorField::new(centre(&columns), centre(&rows), empty.clone(), empty)?;
    let patch = fitting_patch(&hidden, height, width, settings.patch);
    let flow = if patch < SMALLEST_PATCH {
        None
    } else {
        let eta = 10f64.powf(0.1 * settings.smoothness - 5.0);
        let ones = vec![1.0; width * height];
        let region = (1, 1, width, height);
        let (a, b) = (stretched(first), stretched(second));
        let out = run_main(
            &a,
            &b,
            &hidden,
            height,
            width,
            region,
            eta,
            &ones,
            width,
            None,
            PYRAMID_LEVELS,
            patch,
            settings.fill,
            Evaluator::Cells,
        );
        Some(out.map_err(Error::Computation)?)
    };
    let (n, last) = (columns.len(), (width - 1, height - 1));
    for k in 0..field.len() {
        // an even step puts the centre between pixels: take the mean of those around it
        let (c, r) = (columns[k % n], rows[k / n]);
        let more = (settings.step - 1) % 2;
        let around = [
            (c, r),
            ((c + more).min(last.0), r),
            (c, (r + more).min(last.1)),
            ((c + more).min(last.0), (r + more).min(last.1)),
        ];
        if around.iter().any(|(c, r)| hidden[r * width + c]) {
            field.status[k] = Status::Masked;
        } else if let Some(flow) = &flow {
            let mean = |values: &[f64]| around.iter().map(|(c, r)| values[r * width + c]).sum::<f64>() / 4.0;
            (field.u[k], field.v[k]) = (mean(&flow.u), mean(&flow.v));
            field.status[k] = if (field.u[k] + field.v[k]).is_finite() { Status::Valid } else { Status::Rejected };
        }
    }
    Ok(field)
}

/// Brightness stretched so that 1 % of the pixels are black and 1 % white, which the scale of the smoothness assumes.
fn stretched(image: &Image) -> Vec<f64> {
    let step = crate::preprocess::Step::Stretch { low: 0.01, high: 0.99 };
    let image = crate::preprocess::apply(image, &[step]).expect("the step is valid");
    image.data().iter().map(|v| f64::from(*v)).collect()
}
