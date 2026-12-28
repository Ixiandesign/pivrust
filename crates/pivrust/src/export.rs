//! Save results: tables in several formats, further quantities and plots.

use std::path::{Path, PathBuf};

use crate::batch::{Frames, Pairing};
use crate::config::{Config, Method};
use crate::derive::{compute, Quantity};
use crate::io::{write, write_field, Column};
use crate::render::Plot;
use crate::statistics::Averages;
use crate::{Error, Result, VectorField};

/// In which forms to save each field.
#[derive(Clone, Debug, PartialEq)]
pub struct Export {
    /// File extensions: those of [`write_field`] for tables, `svg` and (with the feature `png`) `png` for plots.
    pub formats: Vec<String>,
    /// Quantities to add to the tables. The first one colours the plots.
    pub quantities: Vec<Quantity>,
    /// How plots look; their quantity is set as described.
    pub plot: Plot,
}

impl Default for Export {
    fn default() -> Self {
        Self { formats: vec!["csv".into()], quantities: Vec::new(), plot: Plot::default() }
    }
}

impl Export {
    /// The files of a result with this name, one per format.
    pub fn files(&self, folder: &Path, name: &str) -> Vec<PathBuf> {
        self.formats.iter().map(|f| folder.join(format!("{name}.{f}"))).collect()
    }

    /// Write a field to these files, each in the form that its extension asks for.
    ///
    /// # Errors
    /// If a format is unknown or a file cannot be written.
    pub fn write(&self, files: &[PathBuf], field: &VectorField) -> Result<()> {
        // u and v are in every table
        let quantities = self.quantities.iter().filter(|q| !matches!(q, Quantity::U | Quantity::V));
        let extra: Vec<(Quantity, String, Vec<f64>)> =
            quantities.map(|q| (*q, q.unit(&field.units), compute(field, *q, self.plot.derivative))).collect();
        let columns: Vec<Column> =
            extra.iter().map(|(q, unit, values)| Column { name: q.name(), unit, values }).collect();
        for file in files {
            if is_plot(file) {
                let plot = Plot { quantity: self.quantities.first().copied(), ..self.plot.clone() };
                write_plot(file, &plot.svg(field, None)?)?;
            } else {
                write_field(file, field, &columns)?;
            }
        }
        Ok(())
    }
}

fn extension(path: &Path) -> String {
    path.extension().and_then(|e| e.to_str()).unwrap_or_default().to_ascii_lowercase()
}

fn is_plot(path: &Path) -> bool {
    ["svg", "png"].contains(&extension(path).as_str())
}

/// Write a plot from [`Plot::svg`] as SVG or, with the feature `png`, as PNG, depending on the extension.
///
/// # Errors
/// If the extension is another one or the file cannot be written.
pub fn write_plot(path: &Path, svg: &str) -> Result<()> {
    match extension(path).as_str() {
        "svg" => write(path, svg.as_bytes()),
        #[cfg(feature = "png")]
        "png" => write(path, &crate::render::png(svg, 1.0)?),
        _ => Err(Error::Format { path: path.display().to_string(), reason: "a plot must end in .svg or .png".into() }),
    }
}

/// Names for the results of a run, in order: the number of the pair and the name of its first image. With a common
/// reference the second image gives the name.
pub fn names(config: &Config, frames: &Frames) -> Vec<String> {
    if config.method == Method::Ensemble {
        return vec!["ensemble".into()];
    }
    let own = |(a, b): (usize, usize)| if config.pairing == Pairing::Reference { b } else { a };
    let pairs = config.pairing.pairs(frames.len());
    pairs.into_iter().enumerate().map(|(k, pair)| format!("{:04}_{}", k + 1, frames.name(own(pair)))).collect()
}

/// Write a mean field with Reynolds stresses, turbulent kinetic energy, turbulence intensity and the number of
/// vectors behind each mean.
///
/// # Errors
/// If the format is unknown or the file cannot be written.
pub fn write_averages(path: &Path, averages: &Averages) -> Result<()> {
    let square = format!("({})²", averages.mean.units.velocity);
    let count: Vec<f64> = averages.count.iter().map(|n| *n as f64).collect();
    let (energy, intensity) = (averages.kinetic_energy(), averages.turbulence_intensity());
    let columns = [
        Column { name: "uu", unit: &square, values: &averages.uu },
        Column { name: "vv", unit: &square, values: &averages.vv },
        Column { name: "uv", unit: &square, values: &averages.uv },
        Column { name: "kinetic_energy", unit: &square, values: &energy },
        Column { name: "turbulence_intensity", unit: "", values: &intensity },
        Column { name: "count", unit: "", values: &count },
    ];
    write_field(path, &averages.mean, &columns)
}
