//! Preparing images: uneven light, bright spots, noise and standing background.
//!
//! None of these steps moves the particles. Preprocessing helps with uneven light and reflections; on clean images it
//! mostly adds error, so none is applied unless asked for.

use rayon::prelude::*;

use crate::numerics::filters::uniform_filter_reflect;
use crate::{Error, Image, Result};

/// One step of the preparation.
#[derive(Clone, Copy, Debug, PartialEq)]
#[cfg_attr(
    feature = "serde",
    derive(serde::Serialize, serde::Deserialize),
    serde(tag = "kind", rename_all = "snake_case", deny_unknown_fields)
)]
#[non_exhaustive]
pub enum Step {
    /// Contrast-limited adaptive histogram equalisation (Zuiderveld 1994): makes dim regions as rich in contrast as
    /// bright ones.
    Clahe {
        /// Side of the regions that are equalised on their own, in px.
        tile: usize,
        /// Share of a region's pixels that one brightness level may take, from 0 to 1. Limits the gain in empty regions.
        clip: f32,
    },
    /// Remove everything much larger than `sigma` px, such as uneven light, by subtracting a blurred copy.
    HighPass {
        /// Standard deviation of the blur in px.
        sigma: f32,
    },
    /// Cut off the brightest pixels at the median plus so many standard deviations (Shavit 2007), so that a few bright
    /// particles do not dominate their window.
    Cap {
        /// Number of standard deviations.
        deviations: f32,
    },
    /// Adaptive noise filter (Lee 1980): smooths where the image is flat and leaves particles alone.
    Wiener {
        /// Side of the neighbourhood in px, an odd number.
        size: usize,
    },
    /// Gaussian blur, for particle images smaller than 2 px.
    Blur {
        /// Standard deviation in px.
        sigma: f32,
    },
    /// Median filter against single bad pixels.
    Median {
        /// Side of the neighbourhood in px, an odd number.
        size: usize,
    },
    /// Stretch the brightness so that the given shares of the pixels, for example 0.01 and 0.99, become black and white.
    Stretch {
        /// Share of the pixels that become black.
        low: f32,
        /// One minus the share that become white.
        high: f32,
    },
    /// Subtract the local mean and divide by the local standard deviation.
    Normalize {
        /// Side of the neighbourhood in px, an odd number.
        size: usize,
    },
    /// Swap dark and bright, for shadow images.
    Invert,
}

/// How to combine images into their background.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
#[cfg_attr(feature = "serde", derive(serde::Serialize, serde::Deserialize), serde(rename_all = "snake_case"))]
pub enum Background {
    /// The darkest value at each pixel. Best for steady light.
    #[default]
    Minimum,
    /// The mean at each pixel.
    Mean,
    /// The median at each pixel. Withstands flicker. Uses at most 101 images, evenly spread, because all must be in
    /// memory together.
    Median,
}

fn wrong(reason: impl Into<String>) -> Error {
    Error::setting("preprocess", reason)
}

impl Step {
    fn check(&self) -> Result<()> {
        let positive = |v: f32, what: &str| {
            if v > 0.0 && v.is_finite() {
                Ok(())
            } else {
                Err(wrong(format!("{what} must be positive")))
            }
        };
        let odd =
            |n: usize| if n >= 3 && n % 2 == 1 { Ok(()) } else { Err(wrong("the size must be an odd number from 3")) };
        match *self {
            Self::Clahe { tile, clip } if tile < 8 || !(clip > 0.0 && clip <= 1.0) => {
                Err(wrong("CLAHE needs a tile of at least 8 px and a clip limit above 0 and up to 1"))
            }
            Self::HighPass { sigma } | Self::Blur { sigma } => positive(sigma, "sigma"),
            Self::Cap { deviations } => positive(deviations, "the number of deviations"),
            Self::Wiener { size } | Self::Median { size } | Self::Normalize { size } => odd(size),
            Self::Stretch { low, high } if !(0.0 <= low && low < high && high <= 1.0) => {
                Err(wrong("the stretch needs 0 <= low < high <= 1"))
            }
            _ => Ok(()),
        }
    }
}

/// Apply the steps in order.
///
/// # Errors
/// If a step has an impossible setting.
pub fn apply(image: &Image, steps: &[Step]) -> Result<Image> {
    steps.iter().try_for_each(Step::check)?;
    let mut out = image.clone();
    for step in steps {
        match *step {
            Step::Clahe { tile, clip } => clahe(&mut out, tile, clip),
            Step::HighPass { sigma } => {
                let low = blur(&out, sigma);
                let mean = low.iter().sum::<f32>() / low.len() as f32;
                out.data_mut().iter_mut().zip(low).for_each(|(v, l)| *v = *v - l + mean);
            }
            Step::Cap { deviations } => {
                let deviation = spread(out.data()).1;
                let top = quantile(out.data(), 0.5) + deviations * deviation;
                out.data_mut().iter_mut().for_each(|v| *v = v.min(top));
            }
            Step::Wiener { size } => {
                let (mean, variance) = local(&out, size);
                let noise = variance.iter().sum::<f32>() / variance.len() as f32;
                for ((v, m), s) in out.data_mut().iter_mut().zip(mean).zip(variance) {
                    let kept = if s > noise { (s - noise) / s } else { 0.0 };
                    *v = m + kept * (*v - m);
                }
            }
            Step::Blur { sigma } => {
                let low = blur(&out, sigma);
                out.data_mut().copy_from_slice(&low);
            }
            Step::Median { size } => {
                let filtered = median(&out, size);
                out.data_mut().copy_from_slice(&filtered);
            }
            Step::Stretch { low, high } => {
                let (black, white) = (quantile(out.data(), low), quantile(out.data(), high));
                if white > black {
                    out.data_mut().iter_mut().for_each(|v| *v = ((*v - black) / (white - black)).clamp(0.0, 1.0));
                }
            }
            Step::Normalize { size } => {
                let floor = 0.02 * spread(out.data()).1 + 1e-6;
                let (mean, variance) = local(&out, size);
                for ((v, m), s) in out.data_mut().iter_mut().zip(mean).zip(variance) {
                    // four standard deviations to either side fill the range
                    *v = (0.5 + (*v - m) / (s.sqrt() + floor) / 8.0).clamp(0.0, 1.0);
                }
            }
            Step::Invert => out.data_mut().iter_mut().for_each(|v| *v = 1.0 - *v),
        }
    }
    Ok(out)
}

/// The background of a series of images, from `load(k)` for `k` below `count`.
///
/// # Errors
/// If there are no images, they differ in size, or `load` fails.
pub fn background(count: usize, load: impl Fn(usize) -> Result<Image>, kind: Background) -> Result<Image> {
    if count == 0 {
        return Err(Error::Size("there are no images to find the background of".into()));
    }
    let mut out = load(0)?;
    let next = |k: usize, first: &Image| load(k).and_then(|image| first.same_size(&image).map(|()| image));
    match kind {
        Background::Minimum => {
            for k in 1..count {
                let image = next(k, &out)?;
                out.data_mut().iter_mut().zip(image.data()).for_each(|(a, b)| *a = a.min(*b));
            }
        }
        Background::Mean => {
            let mut sum: Vec<f64> = out.data().iter().map(|v| f64::from(*v)).collect();
            for k in 1..count {
                let image = next(k, &out)?;
                sum.iter_mut().zip(image.data()).for_each(|(a, b)| *a += f64::from(*b));
            }
            out.data_mut().iter_mut().zip(sum).for_each(|(v, s)| *v = (s / count as f64) as f32);
        }
        Background::Median => {
            let used = count.min(101);
            let images: Vec<Image> = (0..used).map(|k| next(k * count / used, &out)).collect::<Result<_>>()?;
            out.data_mut().par_iter_mut().enumerate().for_each_init(Vec::new, |values, (at, v)| {
                values.clear();
                values.extend(images.iter().map(|i| i.data()[at]));
                *v = *values.select_nth_unstable_by(used / 2, f32::total_cmp).1;
            });
        }
    }
    Ok(out)
}

/// The image minus a background, nowhere below 0.
///
/// # Errors
/// If the two differ in size.
pub fn subtract(image: &Image, background: &Image) -> Result<Image> {
    image.same_size(background)?;
    let mut out = image.clone();
    out.data_mut().iter_mut().zip(background.data()).for_each(|(v, b)| *v = (*v - b).max(0.0));
    Ok(out)
}

fn spread(values: &[f32]) -> (f32, f32) {
    let n = values.len() as f64;
    let mean = values.iter().map(|v| f64::from(*v)).sum::<f64>() / n;
    let variance = values.iter().map(|v| (f64::from(*v) - mean).powi(2)).sum::<f64>() / n;
    (mean as f32, variance.sqrt() as f32)
}

fn quantile(values: &[f32], q: f32) -> f32 {
    let mut values = values.to_vec();
    let at = (f64::from(q) * (values.len() - 1) as f64).round() as usize;
    *values.select_nth_unstable_by(at, f32::total_cmp).1
}

/// Mean and variance of the `size` x `size` px around each pixel.
fn local(image: &Image, size: usize) -> (Vec<f32>, Vec<f32>) {
    let (rows, columns) = (image.height(), image.width());
    let values: Vec<f64> = image.data().iter().map(|v| f64::from(*v)).collect();
    let squares: Vec<f64> = values.iter().map(|v| v * v).collect();
    let mean = uniform_filter_reflect(&values, rows, columns, size, size);
    let square = uniform_filter_reflect(&squares, rows, columns, size, size);
    let variance = square.iter().zip(&mean).map(|(s, m)| (s - m * m).max(0.0) as f32).collect();
    (mean.into_iter().map(|m| m as f32).collect(), variance)
}

/// Position `k` mirrored into `0..n`, the edge pixel occurring twice.
fn mirror(k: isize, n: usize) -> usize {
    let k = k.rem_euclid(2 * n as isize) as usize;
    if k < n {
        k
    } else {
        2 * n - 1 - k
    }
}

fn blur(image: &Image, sigma: f32) -> Vec<f32> {
    let reach = (4.0 * sigma).ceil() as isize;
    let mut kernel: Vec<f32> = (-reach..=reach).map(|k| (-0.5 * (k as f32 / sigma).powi(2)).exp()).collect();
    let sum: f32 = kernel.iter().sum();
    kernel.iter_mut().for_each(|w| *w /= sum);
    let (width, height) = (image.width(), image.height());
    let mut across = vec![0.0f32; width * height];
    across.par_chunks_mut(width).zip(image.data().par_chunks(width)).for_each_init(
        Vec::new,
        |wide: &mut Vec<f32>, (out, row)| {
            wide.clear();
            wide.extend((-reach..width as isize + reach).map(|k| row[mirror(k, width)]));
            for (x, v) in out.iter_mut().enumerate() {
                *v = kernel.iter().zip(&wide[x..]).map(|(w, p)| w * p).sum();
            }
        },
    );
    let mut out = vec![0.0f32; width * height];
    out.par_chunks_mut(width).enumerate().for_each(|(y, row)| {
        for (w, k) in kernel.iter().zip(-reach..) {
            let from = mirror(y as isize + k, height) * width;
            row.iter_mut().zip(&across[from..from + width]).for_each(|(v, p)| *v += w * p);
        }
    });
    out
}

fn median(image: &Image, size: usize) -> Vec<f32> {
    let (width, height, reach) = (image.width(), image.height(), (size / 2) as isize);
    let mut out = vec![0.0; width * height];
    out.par_chunks_mut(width).enumerate().for_each_init(Vec::new, |values, (y, row)| {
        for (x, v) in row.iter_mut().enumerate() {
            values.clear();
            for r in y as isize - reach..=y as isize + reach {
                let line = image.row(mirror(r, height));
                values.extend((x as isize - reach..=x as isize + reach).map(|c| line[mirror(c, width)]));
            }
            *v = *values.select_nth_unstable_by(size * size / 2, f32::total_cmp).1;
        }
    });
    out
}

const LEVELS: usize = 256;

fn clahe(image: &mut Image, tile: usize, clip: f32) {
    let (width, height) = (image.width(), image.height());
    let count = |length: usize| (length as f64 / tile as f64).round().max(1.0) as usize;
    let (across, down) = (count(width), count(height));
    let level = |v: f32| v.clamp(0.0, 1.0) * (LEVELS - 1) as f32;
    // share of the pixels of each region up to each level, with the excess of crowded levels spread over all
    let maps: Vec<Vec<f32>> = (0..across * down)
        .into_par_iter()
        .map(|k| {
            let (c, r) = (k % across, k / across);
            let (left, right) = (c * width / across, (c + 1) * width / across);
            let (top, bottom) = (r * height / down, (r + 1) * height / down);
            let mut counts = vec![0.0f32; LEVELS];
            for y in top..bottom {
                image.row(y)[left..right].iter().for_each(|v| counts[level(*v).round() as usize] += 1.0);
            }
            let total = ((right - left) * (bottom - top)) as f32;
            let most = (clip * total).max(total / LEVELS as f32);
            let excess: f32 = counts.iter().map(|n| (n - most).max(0.0)).sum();
            let mut sum = 0.0;
            counts
                .iter()
                .map(|n| {
                    sum += n.min(most) + excess / LEVELS as f32;
                    sum / total
                })
                .collect()
        })
        .collect();
    let place = |at: usize, length: usize, n: usize| -> (usize, usize, f32) {
        let p = ((at as f32 + 0.5) * n as f32 / length as f32 - 0.5).clamp(0.0, (n - 1) as f32);
        (p as usize, (p as usize + 1).min(n - 1), p.fract())
    };
    image.data_mut().par_chunks_mut(width).enumerate().for_each(|(y, row)| {
        let (r0, r1, fy) = place(y, height, down);
        for (x, v) in row.iter_mut().enumerate() {
            let (c0, c1, fx) = place(x, width, across);
            let l = level(*v);
            let (i, f) = ((l as usize).min(LEVELS - 2), l - (l as usize).min(LEVELS - 2) as f32);
            let read = |r: usize, c: usize| {
                let map = &maps[r * across + c];
                map[i] + f * (map[i + 1] - map[i])
            };
            let top = read(r0, c0) * (1.0 - fx) + read(r0, c1) * fx;
            let bottom = read(r1, c0) * (1.0 - fx) + read(r1, c1) * fx;
            *v = (top * (1.0 - fy) + bottom * fy).clamp(0.0, 1.0);
        }
    });
}
