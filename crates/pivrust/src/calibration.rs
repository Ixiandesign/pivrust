//! From pixels to physical units, and from tilted or distorted views to flat ones.

use rayon::prelude::*;

use crate::interpolate::{Interpolation, Sampler};
use crate::numerics::lstsq::lstsq;
use crate::{Error, Image, Result, Units, VectorField};

/// Scale, time and axes.
#[derive(Clone, Debug, PartialEq)]
#[cfg_attr(feature = "serde", derive(serde::Serialize, serde::Deserialize), serde(default, deny_unknown_fields))]
pub struct Calibration {
    /// Length of one pixel.
    pub length_per_px: f64,
    /// Unit of that length, for example `mm`.
    pub length_unit: String,
    /// Time between the two images of a pair.
    pub interval: f64,
    /// Unit of that time, for example `s`.
    pub time_unit: String,
    /// The image position, in px with y down, that becomes (0, 0).
    pub origin: (f64, f64),
    /// Let y point up. In images it points down.
    pub y_up: bool,
    /// Velocity to subtract, in the new units and axes, for example that of a moving frame.
    pub offset: (f64, f64),
}

impl Default for Calibration {
    fn default() -> Self {
        Self {
            length_per_px: 1.0,
            length_unit: "px".into(),
            interval: 1.0,
            time_unit: "pair".into(),
            origin: (0.0, 0.0),
            y_up: false,
            offset: (0.0, 0.0),
        }
    }
}

impl Calibration {
    /// Set the scale from two image points that are `length` apart.
    ///
    /// # Errors
    /// If the points coincide or the length is not positive.
    pub fn with_distance(self, a: (f64, f64), b: (f64, f64), length: f64, unit: &str) -> Result<Self> {
        let pixels = (a.0 - b.0).hypot(a.1 - b.1);
        if !(pixels > 0.0 && length > 0.0 && (length / pixels).is_finite()) {
            return Err(Error::setting("length_per_px", "two different points and a positive length are needed"));
        }
        Ok(Self { length_per_px: length / pixels, length_unit: unit.into(), ..self })
    }

    /// Check that scale and interval are positive.
    ///
    /// # Errors
    /// Names the wrong one.
    pub fn check(&self) -> Result<()> {
        for (name, value) in [("length_per_px", self.length_per_px), ("interval", self.interval)] {
            if !(value > 0.0 && value.is_finite()) {
                return Err(Error::setting(name, "must be positive"));
            }
        }
        Ok(())
    }

    /// The field in physical units. It must come straight from an analysis, in px and px per pair.
    pub fn apply(&self, field: &VectorField) -> VectorField {
        let mut out = field.clone();
        let (scale, up) = (self.length_per_px, if self.y_up { -1.0 } else { 1.0 });
        let speed = scale / self.interval;
        out.x.iter_mut().for_each(|x| *x = (*x - self.origin.0) * scale);
        out.y.iter_mut().for_each(|y| *y = up * (*y - self.origin.1) * scale);
        out.u.iter_mut().for_each(|u| *u = *u * speed - self.offset.0);
        out.v.iter_mut().for_each(|v| *v = up * *v * speed - self.offset.1);
        out.uncertainty_u.iter_mut().chain(&mut out.uncertainty_v).for_each(|e| *e *= speed as f32);
        out.units =
            Units { length: self.length_unit.clone(), velocity: format!("{}/{}", self.length_unit, self.time_unit) };
        out
    }
}

/// How the view differs from a flat one.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
#[cfg_attr(feature = "serde", derive(serde::Serialize, serde::Deserialize), serde(rename_all = "snake_case"))]
pub enum Model {
    /// A plane seen at an angle by a perfect lens. Needs 4 points.
    #[default]
    Projective,
    /// Also bent, by a lens or a curved window: a cubic polynomial (Soloff 1997 for a plane). Needs 10 points.
    Cubic,
}

/// A map from flat coordinates to positions in the image, fitted to known points of a calibration target.
#[derive(Clone, Debug, PartialEq)]
pub struct Rectification {
    model: Model,
    /// Centre and scale that bring the flat coordinates to about -1..1.
    centre: (f64, f64),
    scale: f64,
    coefficients: Vec<f64>,
    residual: f64,
}

fn powers(x: f64, y: f64) -> [f64; 10] {
    [1.0, x, y, x * x, x * y, y * y, x * x * x, x * x * y, x * y * y, y * y * y]
}

impl Rectification {
    /// Fit the map to pairs of an image position and the flat position it shows. Give the flat positions in the pixels
    /// of the image to be made.
    ///
    /// # Errors
    /// If there are too few points or they lie on a line.
    pub fn fit(points: &[((f64, f64), (f64, f64))], model: Model) -> Result<Self> {
        let needed = if model == Model::Projective { 4 } else { 10 };
        if points.len() < needed {
            return Err(Error::setting(
                "points",
                format!("this model needs at least {needed} points, not {}", points.len()),
            ));
        }
        let n = points.len() as f64;
        let mean = |f: &dyn Fn(&((f64, f64), (f64, f64))) -> f64| points.iter().map(f).sum::<f64>() / n;
        let centre = (mean(&|p| p.1 .0), mean(&|p| p.1 .1));
        let (xx, yy) = (mean(&|p| (p.1 .0 - centre.0).powi(2)), mean(&|p| (p.1 .1 - centre.1).powi(2)));
        let xy = mean(&|p| (p.1 .0 - centre.0) * (p.1 .1 - centre.1));
        if xx * yy - xy * xy <= 1e-9 * (xx + yy).powi(2) {
            return Err(Error::setting("points", "the points must not lie on one line"));
        }
        let mut out = Self { model, centre, scale: 1.0 / (xx + yy).sqrt(), coefficients: Vec::new(), residual: 0.0 };
        let flat: Vec<(f64, f64)> =
            points.iter().map(|(_, (x, y))| ((x - centre.0) * out.scale, (y - centre.1) * out.scale)).collect();
        match model {
            Model::Cubic => {
                let matrix: Vec<f64> = flat.iter().flat_map(|(x, y)| powers(*x, *y)).collect();
                for side in [|p: (f64, f64)| p.0, |p: (f64, f64)| p.1] {
                    let values: Vec<f64> = points.iter().map(|(image, _)| side(*image)).collect();
                    out.coefficients.extend(lstsq(&matrix, points.len(), 10, &values));
                }
            }
            Model::Projective => {
                // linear in the unknowns once multiplied by the denominator; dividing by that of the round before makes
                // the errors count in pixels
                let mut weight = vec![1.0; points.len()];
                for _ in 0..5 {
                    let (mut matrix, mut values) = (Vec::new(), Vec::new());
                    for (((image, _), (x, y)), w) in points.iter().zip(&flat).zip(&weight) {
                        let (i, j) = (image.0 / w, image.1 / w);
                        let (p, q, one) = (x / w, y / w, 1.0 / w);
                        matrix.extend([p, q, one, 0.0, 0.0, 0.0, -i * x, -i * y]);
                        matrix.extend([0.0, 0.0, 0.0, p, q, one, -j * x, -j * y]);
                        values.extend([i, j]);
                    }
                    out.coefficients = lstsq(&matrix, 2 * points.len(), 8, &values);
                    let c = &out.coefficients;
                    weight = flat.iter().map(|(x, y)| c[6] * x + c[7] * y + 1.0).collect();
                }
            }
        }
        let error = |((i, j), (x, y)): &((f64, f64), (f64, f64))| {
            let (p, q) = out.to_image(*x, *y);
            (p - i).powi(2) + (q - j).powi(2)
        };
        out.residual = (points.iter().map(error).sum::<f64>() / n).sqrt();
        if !out.residual.is_finite() {
            return Err(Error::Computation("no map fits these points".into()));
        }
        Ok(out)
    }

    /// RMS distance in px between the given image positions and those of the map. Well below 1 for a good calibration.
    pub fn residual(&self) -> f64 {
        self.residual
    }

    /// Image position that shows the flat position `(x, y)`.
    pub fn to_image(&self, x: f64, y: f64) -> (f64, f64) {
        let (x, y) = ((x - self.centre.0) * self.scale, (y - self.centre.1) * self.scale);
        let c = &self.coefficients;
        match self.model {
            Model::Projective => {
                let w = c[6] * x + c[7] * y + 1.0;
                ((c[0] * x + c[1] * y + c[2]) / w, (c[3] * x + c[4] * y + c[5]) / w)
            }
            Model::Cubic => {
                let along = |c: &[f64]| powers(x, y).iter().zip(c).map(|(p, c)| p * c).sum();
                (along(&c[..10]), along(&c[10..]))
            }
        }
    }

    /// The flat view, `width` x `height` px. Parts the camera did not see are black.
    pub fn image(&self, source: &Image, width: usize, height: usize) -> Image {
        let sampler = Sampler::new(source, Interpolation::Sinc);
        let mut data = vec![0.0; width * height];
        data.par_chunks_mut(width.max(1)).enumerate().for_each(|(y, row)| {
            for (x, v) in row.iter_mut().enumerate() {
                let (i, j) = self.to_image(x as f64, y as f64);
                *v = sampler.read(i, j).unwrap_or(0.0);
            }
        });
        Image::new(width, height, data).expect("the buffer has the size of the image")
    }
}
