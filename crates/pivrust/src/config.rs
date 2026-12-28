//! Everything a run needs to know, in one file.

use std::path::{Path, PathBuf};

use serde::{Deserialize, Serialize};

use crate::batch::Pairing;
use crate::calibration::{Calibration, Model, Rectification};
use crate::io::{read_image, write};
use crate::preprocess::{Background, Step};
use crate::{piv, validate, wofv, Error, Image, Mask, Result, VectorField};

/// How to find the vectors.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum Method {
    /// Cross-correlation of each pair.
    #[default]
    Correlation,
    /// One field for all pairs of a steady flow, from the sum of their correlations.
    Ensemble,
    /// Wavelet optical flow of each pair.
    OpticalFlow,
}

/// What to leave out. A pixel is masked if any of the given sources masks it.
#[derive(Clone, Debug, Default, PartialEq, Serialize, Deserialize)]
#[serde(default, deny_unknown_fields)]
pub struct MaskSource {
    /// Polygons in pixel coordinates.
    pub polygons: Vec<Vec<(f64, f64)>>,
    /// An image in which bright pixels are masked.
    pub image: Option<PathBuf>,
}

impl MaskSource {
    /// The mask for images of this size, or `None` if nothing is masked.
    ///
    /// # Errors
    /// If the mask image cannot be read or has another size.
    pub fn build(&self, width: usize, height: usize) -> Result<Option<Mask>> {
        let mut mask = Mask::from_polygons(width, height, &self.polygons);
        if let Some(path) = &self.image {
            let image = read_image(path)?;
            if (image.width(), image.height()) != (width, height) {
                let message = format!("the mask {} is not {width} x {height} px like the images", path.display());
                return Err(Error::Size(message));
            }
            mask = mask.union(&Mask::from_fn(width, height, |x, y| image.get(x, y) > 0.5))?;
        }
        Ok(mask.data().contains(&true).then_some(mask))
    }
}

/// How strongly to smooth.
#[derive(Clone, Copy, Debug, PartialEq, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum Smoothing {
    /// As much as cross-validation finds best for each field.
    Automatic,
    /// This much: 0 is nothing, 1 removes scatter between neighbours, 100 leaves broad features only.
    Strength(f64),
}

/// What to do with the vectors after the checks.
#[derive(Clone, Copy, Debug, Default, PartialEq, Serialize, Deserialize)]
#[serde(default, deny_unknown_fields)]
pub struct Repair {
    /// Fill rejected vectors from their neighbours. They are marked as replaced.
    pub fill_gaps: bool,
    /// Smooth the field.
    pub smoothing: Option<Smoothing>,
}

impl Repair {
    /// Apply to a field.
    ///
    /// # Errors
    /// If there is no vector to start from.
    pub fn apply(&self, field: &mut VectorField) -> Result<()> {
        if self.fill_gaps {
            validate::fill_gaps(field)?;
        }
        match self.smoothing {
            None => Ok(()),
            Some(Smoothing::Automatic) => validate::smooth(field, None),
            Some(Smoothing::Strength(s)) => validate::smooth(field, Some(s)),
        }
    }
}

/// How to undo a tilted or bent view before the analysis.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
#[serde(default, deny_unknown_fields)]
pub struct Rectify {
    /// Points of a calibration target: position in the recorded image, then in the flat one, all in px.
    pub points: Vec<[f64; 4]>,
    /// The kind of view.
    pub model: Model,
    /// Width of the flat image in px.
    pub width: usize,
    /// Height of the flat image in px.
    pub height: usize,
}

impl Default for Rectify {
    fn default() -> Self {
        Self { points: Vec::new(), model: Model::Projective, width: 1024, height: 1024 }
    }
}

impl Rectify {
    /// The map that belongs to the points.
    ///
    /// # Errors
    /// If they do not determine one.
    pub fn build(&self) -> Result<Rectification> {
        if self.width == 0 || self.height == 0 {
            return Err(Error::setting("rectify", "the flat image needs a width and a height"));
        }
        let points: Vec<_> = self.points.iter().map(|p| ((p[0], p[1]), (p[2], p[3]))).collect();
        Rectification::fit(&points, self.model)
    }
}

/// All settings of an analysis, from images to vector fields. Every part has a default, so a file only needs to name what
/// differs.
#[derive(Clone, Debug, Default, PartialEq, Serialize, Deserialize)]
#[serde(default, deny_unknown_fields)]
pub struct Config {
    /// How to find the vectors.
    pub method: Method,
    /// Which images belong together.
    pub pairing: Pairing,
    /// Subtract the background of the whole series, found in this way.
    pub background: Option<Background>,
    /// Steps that prepare each image.
    pub preprocess: Vec<Step>,
    /// Undo a tilted or bent view.
    pub rectify: Option<Rectify>,
    /// What to leave out, in the flat image if the view is rectified.
    pub mask: MaskSource,
    /// Settings of the correlation, single or ensemble.
    pub piv: piv::Settings,
    /// Settings of the optical flow.
    pub flow: wofv::Settings,
    /// What to do with the vectors after the checks.
    pub repair: Repair,
    /// Units and axes of the result.
    pub calibration: Calibration,
}

impl Config {
    /// Read from TOML.
    ///
    /// # Errors
    /// Names the line and the entry that was not understood.
    pub fn from_toml(text: &str) -> Result<Self> {
        toml::from_str(text).map_err(|e| Error::Format { path: "configuration".into(), reason: e.to_string() })
    }

    /// As TOML, with every setting.
    pub fn to_toml(&self) -> String {
        toml::to_string_pretty(self).expect("every setting has a TOML form")
    }

    /// Read a file. A relative path of the mask image counts from the folder of the file.
    ///
    /// # Errors
    /// If the file cannot be read or understood.
    pub fn read(path: &Path) -> Result<Self> {
        let text = std::fs::read_to_string(path).map_err(|e| crate::io::io(path, e))?;
        let mut config: Self = toml::from_str(&text)
            .map_err(|e| Error::Format { path: path.display().to_string(), reason: e.to_string() })?;
        if let (Some(image), Some(folder)) = (&mut config.mask.image, path.parent()) {
            *image = folder.join(&*image);
        }
        Ok(config)
    }

    /// Write a file.
    ///
    /// # Errors
    /// If the file cannot be written.
    pub fn write(&self, path: &Path) -> Result<()> {
        let head = concat!("# Written by pivrust ", env!("CARGO_PKG_VERSION"), "\n\n");
        write(path, (head.to_string() + &self.to_toml()).as_bytes())
    }

    /// Prepare one image: background, then the steps, then rectification.
    ///
    /// # Errors
    /// If a step has an impossible setting or the background has another size.
    pub fn prepare(&self, image: Image, background: Option<&Image>, view: Option<&Rectification>) -> Result<Image> {
        let image = match background {
            Some(background) => crate::preprocess::subtract(&image, background)?,
            None => image,
        };
        let image =
            if self.preprocess.is_empty() { image } else { crate::preprocess::apply(&image, &self.preprocess)? };
        Ok(match (view, &self.rectify) {
            (Some(view), Some(r)) => view.image(&image, r.width, r.height),
            _ => image,
        })
    }
}
