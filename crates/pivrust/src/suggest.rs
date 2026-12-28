//! Settings that suit an image pair, found from the images.

use rayon::prelude::*;

use crate::piv::{analyze, Interpolation, Pass, Settings};
use crate::{Error, Image, Result};

/// What the images look like and which settings follow from it.
#[derive(Clone, Debug, PartialEq)]
#[cfg_attr(feature = "serde", derive(serde::Serialize))]
pub struct Suggestion {
    /// The settings.
    pub settings: Settings,
    /// Particle images per pixel. Overlapping ones cannot be told apart, so dense images hold somewhat more.
    pub density: f64,
    /// Diameter of the particle images in px, between the points where they fall to e^-2 of their peak.
    pub particle_diameter: f64,
    /// Displacement in px that 99 % of the vectors stay below.
    pub largest_displacement: f64,
    /// What to improve in the recording, if anything.
    pub notes: Vec<String>,
}

/// Particles that a window should hold for a reliable correlation: Keane and Adrian (1992) ask for more than 7 that
/// appear in both windows, and some leave.
const PARTICLES: f64 = 10.0;

/// Suggest settings for an image pair.
///
/// Windows are chosen to hold about ten particles in the last pass, and to be at least four times as wide as the largest
/// displacement in the first (Keane and Adrian 1992).
///
/// # Errors
/// If the images differ in size, are smaller than 32 px, or show no particles.
pub fn suggest(first: &Image, second: &Image) -> Result<Suggestion> {
    first.same_size(second)?;
    let side = first.width().min(first.height());
    if side < 32 {
        return Err(Error::Size("images of at least 32 x 32 px are needed".into()));
    }
    let nothing = || Error::Computation("the images show no particles to follow".into());
    let diameter = diameter(first).ok_or_else(nothing)?;
    let density = density(first);
    if density <= 0.0 {
        return Err(nothing());
    }
    // a quick analysis: how fast the flow is, and which share of the vectors passes the checks
    let look = |passes: Vec<Pass>| -> Result<(f64, f64)> {
        let quick = Settings {
            passes,
            refinements: 0,
            interpolation: Interpolation::Linear,
            uncertainty: false,
            ..Settings::default()
        };
        let field = analyze(first, second, None, &quick)?;
        let mut speeds: Vec<f64> = field.magnitude().into_iter().filter(|s| !s.is_nan()).collect();
        if speeds.is_empty() {
            return Err(nothing());
        }
        speeds.sort_by(f64::total_cmp);
        Ok((speeds[(speeds.len() - 1) * 99 / 100], field.valid_share()))
    };
    let round = |w: f64| ((w / 8.0).ceil() as usize * 8).clamp(16, side & !7);
    let last = round((PARTICLES / density).sqrt()).min(round(side as f64 / 3.0));
    let windows = |largest: f64| -> Vec<Pass> {
        let start = round((4.0 * largest).max(2.0 * last as f64));
        let mut windows = vec![start];
        while windows[windows.len() - 1] / 2 > last {
            windows.push(round(windows[windows.len() - 1] as f64 / 2.0));
        }
        windows.push(last);
        windows.dedup();
        windows.into_iter().map(|w| Pass::new(w, w / 2)).collect()
    };
    // large windows find any displacement but blur small structures, so the settings they lead to have a look as well
    let coarse = (side / 2).clamp(16, 256) & !7;
    let (fastest, _) = look(vec![Pass::new(coarse, coarse / 4), Pass::new((coarse / 2).max(16), (coarse / 4).max(8))])?;
    let (seen, accepted) = look(windows(fastest))?;
    let largest = fastest.max(seen);
    let settings = Settings { passes: windows(largest), ..Settings::default() };

    let mut notes = Vec::new();
    if diameter < 1.8 {
        notes.push(format!(
            "The particle images are only {diameter:.1} px wide. Expect peak locking: displacements drift towards whole pixels. Defocus slightly, close the aperture or blur the images."
        ));
    }
    if diameter > 7.0 {
        notes.push(format!(
            "The particle images are {diameter:.1} px wide. Smaller ones, of 2 to 4 px, would give smaller errors."
        ));
    }
    if accepted < 0.8 {
        notes.push(format!(
            "Only {:.0} % of the vectors passed the checks in a quick analysis. Look for reflections, particles that leave the light sheet, or too much time between the two images.",
            100.0 * accepted
        ));
    }
    if largest < 1.0 {
        notes.push(format!("Nothing moves more than {largest:.2} px. With more time between the images, for displacements of 5 to 10 px, the relative error would be smaller."));
    }
    if (last * last) as f64 * density < 0.6 * PARTICLES {
        notes.push("There are few particles in the images. If the flow is steady, combine many pairs with ensemble correlation.".into());
    }
    Ok(Suggestion { settings, density, particle_diameter: diameter, largest_displacement: largest, notes })
}

/// Width of the particle images from how fast the image stops resembling itself when shifted. The value without a shift
/// is not used, because noise raises it.
fn diameter(image: &Image) -> Option<f64> {
    let (width, height) = (image.width(), image.height());
    let mean = image.data().iter().map(|v| f64::from(*v)).sum::<f64>() / image.data().len() as f64;
    let alike = |dx: usize, dy: usize| -> f64 {
        let sum: f64 = (0..height - dy)
            .into_par_iter()
            .map(|y| {
                let (here, there) = (image.row(y), image.row(y + dy));
                here[..width - dx]
                    .iter()
                    .zip(&there[dx..])
                    .map(|(p, q)| (f64::from(*p) - mean) * (f64::from(*q) - mean))
                    .sum::<f64>()
            })
            .collect::<Vec<f64>>()
            .iter()
            .sum();
        sum / ((width - dx) * (height - dy)) as f64
    };
    // uneven light makes distant pixels alike as well
    let floor = (alike(12, 0) + alike(0, 12)) / 2.0;
    let near = (alike(1, 0) + alike(0, 1)) / 2.0 - floor;
    let far = ((alike(2, 0) + alike(0, 2)) / 2.0 - floor).max(near * 1e-3);
    if !(near > 1e-9 && far < near) {
        return None;
    }
    // Gaussian of standard deviation s: exp(-r^2 / 4 s^2); a pixel adds 1/12 to s^2
    let square = 3.0 / (4.0 * (near / far).ln()) - 1.0 / 12.0;
    Some(4.0 * square.max(0.01).sqrt())
}

/// Local maxima per pixel that stand out from the noise.
fn density(image: &Image) -> f64 {
    let (width, height) = (image.width(), image.height());
    let mut sorted = image.data().to_vec();
    let n = sorted.len();
    let quantile =
        |values: &mut Vec<f32>, q: f64| *values.select_nth_unstable_by(((n - 1) as f64 * q) as usize, f32::total_cmp).1;
    let (dark, bright) = (quantile(&mut sorted, 0.1), quantile(&mut sorted, 0.995));
    let level = dark + 0.1 * (bright - dark);
    let peaks: usize = (1..height - 1)
        .into_par_iter()
        .map(|y| {
            let rows = [image.row(y - 1), image.row(y), image.row(y + 1)];
            (1..width - 1)
                .filter(|&x| {
                    let v = rows[1][x];
                    // of equal neighbours only the last one counts
                    let before = [rows[0][x - 1], rows[0][x], rows[0][x + 1], rows[1][x - 1]];
                    let after = [rows[1][x + 1], rows[2][x - 1], rows[2][x], rows[2][x + 1]];
                    v > level && before.iter().all(|p| v >= *p) && after.iter().all(|p| v > *p)
                })
                .count()
        })
        .sum();
    peaks as f64 / ((width - 2) * (height - 2)) as f64
}
