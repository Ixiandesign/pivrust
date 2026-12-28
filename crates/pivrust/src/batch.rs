//! Many images with the same settings.

use std::cmp::Ordering;
use std::path::{Path, PathBuf};
use std::sync::atomic::{self, AtomicBool};

use rayon::prelude::*;
use serde::{Deserialize, Serialize};

use crate::calibration::Rectification;
use crate::config::{Config, Method};
use crate::io::{frame_count, io, read_frame};
use crate::preprocess::background;
use crate::{piv, wofv, Error, Image, Mask, Result, VectorField};

/// Which images are compared with each other.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum Pairing {
    /// 1 with 2, 3 with 4: double exposures.
    #[default]
    Pairs,
    /// 1 with 2, 2 with 3: a film.
    Successive,
    /// 1 with 2, 1 with 3: everything against the first image.
    Reference,
    /// 1 with 1 + n, 2 with 2 + n: a film of a slow flow.
    Skip(usize),
}

impl Pairing {
    /// The pairs of a series of `count` images.
    pub fn pairs(self, count: usize) -> Vec<(usize, usize)> {
        match self {
            Self::Pairs => (0..count / 2).map(|k| (2 * k, 2 * k + 1)).collect(),
            Self::Successive => Self::Skip(1).pairs(count),
            Self::Reference => (1..count).map(|k| (0, k)).collect(),
            Self::Skip(n) => (0..count.saturating_sub(n.max(1))).map(|k| (k, k + n.max(1))).collect(),
        }
    }
}

/// A series of images on disk. They are read when needed.
#[derive(Clone, Debug)]
pub struct Frames {
    /// File, page and name of each image.
    list: Vec<(PathBuf, usize, String)>,
}

/// Endings of the image files that [`Frames::open`] takes from a folder, in lower case.
pub const EXTENSIONS: [&str; 6] = ["png", "tif", "tiff", "bmp", "jpg", "jpeg"];

/// Compare names so that `im2` comes before `im10`.
pub fn natural_order(a: &str, b: &str) -> Ordering {
    let (mut a, mut b) = (a.as_bytes(), b.as_bytes());
    loop {
        let (Some(&p), Some(&q)) = (a.first(), b.first()) else {
            return a.len().cmp(&b.len());
        };
        if p.is_ascii_digit() && q.is_ascii_digit() {
            let digits = |s: &[u8]| s.iter().take_while(|c| c.is_ascii_digit()).count();
            let (m, n) = (digits(a), digits(b));
            let strip = |s: &[u8]| s.iter().position(|c| *c != b'0').unwrap_or(s.len());
            let (x, y) = (&a[..m][strip(&a[..m])..], &b[..n][strip(&b[..n])..]);
            let order = x.len().cmp(&y.len()).then_with(|| x.cmp(y));
            if order != Ordering::Equal {
                return order;
            }
            (a, b) = (&a[m..], &b[n..]);
        } else {
            let order = p.to_ascii_lowercase().cmp(&q.to_ascii_lowercase());
            if order != Ordering::Equal {
                return order;
            }
            (a, b) = (&a[1..], &b[1..]);
        }
    }
}

impl Frames {
    /// The images in the given files, in that order, and in the given folders, in natural order of their names. Each
    /// page of a TIFF is an image.
    ///
    /// # Errors
    /// If a file cannot be read or there is no image at all.
    pub fn open(paths: &[PathBuf]) -> Result<Self> {
        let mut files = Vec::new();
        for path in paths {
            if path.is_dir() {
                let image = |p: &PathBuf| {
                    p.extension()
                        .and_then(|e| e.to_str())
                        .is_some_and(|e| EXTENSIONS.contains(&e.to_ascii_lowercase().as_str()))
                };
                let entries = std::fs::read_dir(path).map_err(|e| io(path, e))?;
                let mut found: Vec<PathBuf> = entries.filter_map(|e| e.ok().map(|e| e.path())).filter(image).collect();
                found.sort_by(|a, b| natural_order(&a.to_string_lossy(), &b.to_string_lossy()));
                files.extend(found);
            } else {
                files.push(path.clone());
            }
        }
        // collected twice so that the first file with an error is reported, not whichever thread found one first
        let counts: Vec<Result<usize>> = files.par_iter().map(|f| frame_count(f)).collect();
        let counts: Vec<usize> = counts.into_iter().collect::<Result<_>>()?;
        let stem = |p: &Path| p.file_stem().unwrap_or_default().to_string_lossy().into_owned();
        let mut list = Vec::new();
        for (file, count) in files.into_iter().zip(counts) {
            let stem = stem(&file);
            list.extend(
                (0..count)
                    .map(|k| (file.clone(), k, if count == 1 { stem.clone() } else { format!("{stem}_{:04}", k + 1) })),
            );
        }
        if list.is_empty() {
            return Err(Error::Size("no images were found; PNG, TIFF, BMP and JPEG are supported".into()));
        }
        Ok(Self { list })
    }

    /// Number of images.
    pub fn len(&self) -> usize {
        self.list.len()
    }

    /// Whether there are none.
    pub fn is_empty(&self) -> bool {
        self.list.is_empty()
    }

    /// Name of image `k`: that of the file without its extension, and the page if it has several.
    pub fn name(&self, k: usize) -> &str {
        &self.list[k].2
    }

    /// File of image `k`.
    pub fn path(&self, k: usize) -> &Path {
        &self.list[k].0
    }

    /// Read image `k`.
    ///
    /// # Errors
    /// If the file cannot be read.
    pub fn load(&self, k: usize) -> Result<Image> {
        read_frame(&self.list[k].0, self.list[k].1)
    }
}

/// One result of a run.
#[derive(Clone, Debug)]
pub struct Output {
    /// Position among the pairs, from 0.
    pub number: usize,
    /// Names of the first and second image; for an ensemble those of the first and last image used.
    pub names: (String, String),
    /// The vectors, in the units of the calibration.
    pub field: VectorField,
}

/// What all pairs of a run share: mask, backgrounds and rectification. Make it once and use it for every pair.
#[derive(Clone, Debug)]
pub struct Shared {
    mask: Option<Mask>,
    /// For the first and the second image of a pair. Double exposures often differ in brightness.
    backgrounds: [Option<Image>; 2],
    view: Option<Rectification>,
}

impl Shared {
    /// Prepare for these settings and this series.
    ///
    /// # Errors
    /// If an image, the mask or the calibration points cannot be used.
    pub fn new(config: &Config, frames: &Frames, pairs: &[(usize, usize)]) -> Result<Self> {
        let first = frames.load(0)?;
        let view = config.rectify.as_ref().map(|r| r.build()).transpose()?;
        let (width, height) = config.rectify.as_ref().map_or((first.width(), first.height()), |r| (r.width, r.height));
        config.calibration.check()?;
        let mask = config.mask.build(width, height)?;
        let backgrounds = match config.background {
            None => [None, None],
            Some(kind) if config.pairing == Pairing::Pairs => {
                let of = |side: usize| background(pairs.len(), |k| frames.load(2 * k + side), kind);
                [Some(of(0)?), Some(of(1)?)]
            }
            Some(kind) => {
                let all = background(frames.len(), |k| frames.load(k), kind)?;
                [Some(all.clone()), Some(all)]
            }
        };
        Ok(Self { mask, backgrounds, view })
    }

    /// The mask, if anything is masked.
    pub fn mask(&self) -> Option<&Mask> {
        self.mask.as_ref()
    }

    /// Read and prepare the images of a pair.
    ///
    /// # Errors
    /// If a file cannot be read or prepared.
    pub fn load(&self, config: &Config, frames: &Frames, pair: (usize, usize)) -> Result<(Image, Image)> {
        let one = |k: usize, side: usize| {
            config.prepare(frames.load(k)?, self.backgrounds[side].as_ref(), self.view.as_ref())
        };
        Ok((one(pair.0, 0)?, one(pair.1, 1)?))
    }

    /// Analyse one pair of prepared images: vectors, checks, repair, calibration.
    ///
    /// # Errors
    /// If the images or settings cannot be used.
    pub fn analyze(&self, config: &Config, first: &Image, second: &Image) -> Result<VectorField> {
        let mask = self.mask.as_ref();
        let field = match config.method {
            Method::OpticalFlow => wofv::analyze(first, second, mask, &config.flow)?,
            _ => piv::analyze(first, second, mask, &config.piv)?,
        };
        finish(config, field)
    }
}

fn finish(config: &Config, mut field: VectorField) -> Result<VectorField> {
    config.repair.apply(&mut field)?;
    Ok(config.calibration.apply(&field))
}

/// Analyse a series and hand over each result, in order. Pairs are analysed side by side, as many as there are
/// processor cores. Set `cancel` to stop early.
///
/// # Errors
/// If there is no pair, an image or setting cannot be used, `deliver` fails, or the run was cancelled.
pub fn run(
    config: &Config,
    frames: &Frames,
    cancel: &AtomicBool,
    mut deliver: impl FnMut(Output) -> Result<()>,
) -> Result<()> {
    let pairs = config.pairing.pairs(frames.len());
    if pairs.is_empty() {
        return Err(Error::Size(format!("no pair can be made from {} image(s)", frames.len())));
    }
    let shared = Shared::new(config, frames, &pairs)?;
    let stopped = || cancel.load(atomic::Ordering::Relaxed);
    let name = |k: usize| frames.name(k).to_string();
    if config.method == Method::Ensemble {
        let load = |k: usize| if stopped() { Err(Error::Cancelled) } else { shared.load(config, frames, pairs[k]) };
        let field = piv::analyze_ensemble(pairs.len(), load, shared.mask(), &config.piv)?;
        let names = (name(pairs[0].0), name(pairs[pairs.len() - 1].1));
        return deliver(Output { number: 0, names, field: finish(config, field)? });
    }
    let side_by_side = rayon::current_num_threads().max(1);
    for (group, part) in pairs.chunks(side_by_side).enumerate() {
        let results: Vec<Result<VectorField>> = part
            .par_iter()
            .map(|pair| {
                if stopped() {
                    return Err(Error::Cancelled);
                }
                let (first, second) = shared.load(config, frames, *pair)?;
                shared.analyze(config, &first, &second)
            })
            .collect();
        for (k, field) in results.into_iter().enumerate() {
            if stopped() {
                return Err(Error::Cancelled);
            }
            let names = (name(part[k].0), name(part[k].1));
            deliver(Output { number: group * side_by_side + k, names, field: field? })?;
        }
    }
    Ok(())
}
