//! Commands that work on saved fields.

use std::path::{Path, PathBuf};

use pivrust::calibration::Calibration;
use pivrust::config::{Repair, Smoothing};
use pivrust::derive::{compute, Derivative, Quantity};
use pivrust::io::{read_field, read_image, write_field, Column, FieldFormat};
use pivrust::render::Plot;
use pivrust::sample::value_at;
use pivrust::statistics::{Averages, Statistics};
use pivrust::validate::{Checks, Limits};
use pivrust::VectorField;
use serde_json::{json, Value};

use crate::args::{self, PlotKind, Scale};
use crate::output::{may_write, name, summary, summary_line, value, Failure, Report};
use crate::run::save_plot;

/// Where the results of a command on several fields go.
#[derive(clap::Args)]
pub struct Target {
    /// A file for one field, a folder for several
    #[arg(long, short, value_name = "PATH")]
    output: PathBuf,
    /// Replace existing files
    #[arg(long)]
    force: bool,
}

impl Target {
    /// One path per input.
    fn paths(&self, inputs: &[PathBuf]) -> Result<Vec<PathBuf>, Failure> {
        let paths: Vec<PathBuf> = if FieldFormat::of(&self.output).is_ok() {
            if inputs.len() > 1 {
                return Err(Failure::usage(format!("-o must be a folder for {} fields", inputs.len())));
            }
            vec![self.output.clone()]
        } else {
            inputs.iter().map(|p| self.output.join(p.file_name().unwrap_or_default())).collect()
        };
        may_write(paths.iter().map(PathBuf::as_path), self.force)?;
        Ok(paths)
    }
}

/// Read each field, let `change` work on it, and report on what was written.
fn each(
    inputs: &[PathBuf],
    target: &Target,
    change: impl Fn(&Path, VectorField) -> Result<VectorField, Failure>,
) -> Result<Report, Failure> {
    let inputs = args::expand(inputs)?;
    let mut text = String::new();
    let mut results = Vec::new();
    for (input, output) in inputs.iter().zip(target.paths(&inputs)?) {
        let numbers = summary(&change(&output, read_field(input)?)?);
        text += &format!("{:<32} {}\n", name(&output), summary_line(&numbers));
        let mut entry = json!({ "input": name(input), "file": name(&output) });
        if let (Value::Object(entry), Value::Object(numbers)) = (&mut entry, numbers) {
            entry.extend(numbers);
        }
        results.push(entry);
    }
    Ok(Report::new(text, json!({ "results": results })))
}

#[derive(clap::Args)]
pub struct Clean {
    /// Fields in CSV or JSON, also text files of PIVlab and OpenPIV
    #[arg(required = true)]
    fields: Vec<PathBuf>,
    #[command(flatten)]
    target: Target,
    /// Reject vectors that differ from the median of their neighbours by this many times its usual scatter
    #[arg(long, value_name = "THRESHOLD")]
    median: Option<f64>,
    /// Scatter that the median test always allows, in units of the field
    #[arg(long, value_name = "NOISE", requires = "median", default_value_t = 0.1)]
    noise: f64,
    /// Reject vectors further than this many standard deviations from the mean
    #[arg(long, value_name = "DEVIATIONS")]
    deviation: Option<f64>,
    /// Allowed range of u
    #[arg(long, value_name = "LOW:HIGH", value_parser = args::range, allow_hyphen_values = true)]
    u: Option<[f64; 2]>,
    /// Allowed range of v
    #[arg(long, value_name = "LOW:HIGH", value_parser = args::range, allow_hyphen_values = true)]
    v: Option<[f64; 2]>,
    /// Fill rejected vectors from their neighbours
    #[arg(long)]
    fill: bool,
    /// Smooth, automatically or with a strength (1 removes scatter between neighbours)
    #[arg(long, value_name = "STRENGTH", num_args = 0..=1, default_missing_value = "auto", value_parser = args::smoothing)]
    smooth: Option<Smoothing>,
}

impl Clean {
    pub fn run(&self) -> Result<Report, Failure> {
        const ANY: [f64; 2] = [f64::NEG_INFINITY, f64::INFINITY];
        let limits = Limits { u: self.u.unwrap_or(ANY), v: self.v.unwrap_or(ANY) };
        let checks = Checks {
            median_threshold: self.median,
            median_noise: self.noise,
            deviation: self.deviation,
            limits: (self.u.is_some() || self.v.is_some()).then_some(limits),
            ..Checks::none()
        };
        let repair = Repair { fill_gaps: self.fill, smoothing: self.smooth };
        each(&self.fields, &self.target, |path, mut field| {
            checks.apply(&mut field);
            repair.apply(&mut field)?;
            write_field(path, &field, &[])?;
            Ok(field)
        })
    }
}

#[derive(clap::Args)]
pub struct Derive {
    /// Fields in CSV or JSON
    #[arg(required = true)]
    fields: Vec<PathBuf>,
    #[command(flatten)]
    target: Target,
    #[arg(long, short, required = true, value_name = "NAME,...", value_delimiter = ',', value_parser = args::quantity,
          help = format!("Quantities: {}", args::QUANTITIES))]
    quantities: Vec<Quantity>,
    /// Fit derivatives over five points, which halves their noise and blurs small structures
    #[arg(long)]
    least_squares: bool,
}

impl Derive {
    pub fn run(&self) -> Result<Report, Failure> {
        let method = if self.least_squares { Derivative::LeastSquares } else { Derivative::Central };
        each(&self.fields, &self.target, |path, field| {
            let quantities: Vec<_> =
                self.quantities.iter().filter(|q| !matches!(q, Quantity::U | Quantity::V)).collect();
            let values: Vec<_> =
                quantities.iter().map(|q| (q.unit(&field.units), compute(&field, **q, method))).collect();
            let columns: Vec<Column> = quantities
                .iter()
                .zip(&values)
                .map(|(q, (unit, values))| Column { name: q.name(), unit, values })
                .collect();
            write_field(path, &field, &columns)?;
            Ok(field)
        })
    }
}

#[derive(clap::Args)]
pub struct Convert {
    /// Fields in CSV or JSON, also text files of PIVlab and OpenPIV
    #[arg(required = true)]
    fields: Vec<PathBuf>,
    /// The file to write; its extension gives the format: csv, txt, dat, vtk, mat, npz, nc or json
    #[arg(long, short, value_name = "FILE")]
    output: PathBuf,
    /// Replace an existing file
    #[arg(long)]
    force: bool,
    #[command(flatten)]
    scale: Scale,
}

impl Convert {
    pub fn run(&self) -> Result<Report, Failure> {
        FieldFormat::of(&self.output).map_err(|e| Failure::usage(e.to_string()))?;
        let mut calibration = Calibration::default();
        self.scale.apply(&mut calibration);
        calibration.check()?;
        let target = Target { output: self.output.clone(), force: self.force };
        each(&self.fields, &target, |path, field| {
            let field = if calibration == Calibration::default() {
                field
            } else if field.units == pivrust::Units::default() {
                calibration.apply(&field)
            } else {
                return Err(Failure::usage(format!("the field is in {} already", field.units.velocity)));
            };
            write_field(path, &field, &[])?;
            Ok(field)
        })
    }
}

/// Write a mean field with its turbulence quantities.
pub fn write_averages(path: &Path, averages: &Averages) -> pivrust::Result<()> {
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

#[derive(clap::Args)]
pub struct Stats {
    /// Fields on the same grid, in CSV or JSON
    #[arg(required = true)]
    fields: Vec<PathBuf>,
    /// The file for the mean field, Reynolds stresses, kinetic energy and turbulence intensity
    #[arg(long, short, value_name = "FILE")]
    output: PathBuf,
    /// Replace an existing file
    #[arg(long)]
    force: bool,
    /// Leave out points with fewer measured vectors than this
    #[arg(long, value_name = "N", default_value_t = 1)]
    least: usize,
}

impl Stats {
    pub fn run(&self) -> Result<Report, Failure> {
        FieldFormat::of(&self.output).map_err(|e| Failure::usage(e.to_string()))?;
        may_write([self.output.as_path()], self.force)?;
        let mut statistics = Statistics::default();
        let inputs = args::expand(&self.fields)?;
        for path in &inputs {
            statistics.add(&read_field(path)?)?;
        }
        let averages = statistics.finish(self.least)?;
        write_averages(&self.output, &averages)?;
        let numbers = summary(&averages.mean);
        let text = format!("{}: mean of {} field(s), {}", name(&self.output), inputs.len(), summary_line(&numbers));
        Ok(Report::new(text, json!({ "fields": inputs.len(), "file": name(&self.output), "mean": numbers })))
    }
}

#[derive(clap::Args)]
pub struct Compare {
    /// The field to judge
    field: PathBuf,
    /// The field to judge it by; it is interpolated to the points of the first
    truth: PathBuf,
    /// Leave out vectors that were filled in
    #[arg(long)]
    measured: bool,
}

impl Compare {
    pub fn run(&self) -> Result<Report, Failure> {
        let (field, truth) = (read_field(&self.field)?, read_field(&self.truth)?);
        if field.units != truth.units {
            return Err(Failure::failed(format!(
                "the fields have different units: {} and {}",
                field.units.velocity, truth.units.velocity
            )));
        }
        let mut errors: Vec<[f64; 2]> = Vec::new();
        for k in 0..field.len() {
            if self.measured && !field.status[k].is_measured() {
                continue;
            }
            let (x, y) = (field.x[k % field.columns()], field.y[k / field.columns()]);
            if let (Some(u), Some(v)) = (value_at(&truth, &truth.u, x, y), value_at(&truth, &truth.v, x, y)) {
                let error = [field.u[k] - u, field.v[k] - v];
                if error.iter().all(|e| e.is_finite()) {
                    errors.push(error);
                }
            }
        }
        if errors.is_empty() {
            return Err(Failure::failed("the fields have no point in common"));
        }
        let n = errors.len() as f64;
        let mean = |f: &dyn Fn(&[f64; 2]) -> f64| errors.iter().map(f).sum::<f64>() / n;
        let bias = [mean(&|e| e[0]), mean(&|e| e[1])];
        let rms = [mean(&|e| e[0] * e[0]).sqrt(), mean(&|e| e[1] * e[1]).sqrt()];
        let mut sizes: Vec<f64> = errors.iter().map(|e| e[0].hypot(e[1])).collect();
        sizes.sort_by(f64::total_cmp);
        let at = |q: f64| sizes[((sizes.len() - 1) as f64 * q).round() as usize];
        let unit = &field.units.velocity;
        let text = format!(
            "points     {}\nbias       u {:+.4}  v {:+.4} {unit}\nrms error  u {:.4}  v {:.4} {unit}\nerror      median {:.4}, 95 % below {:.4}, largest {:.4} {unit}\n",
            errors.len(), bias[0], bias[1], rms[0], rms[1], at(0.5), at(0.95), at(1.0)
        );
        let json = json!({
            "points": errors.len(), "unit": unit,
            "bias_u": value(bias[0]), "bias_v": value(bias[1]), "rms_u": value(rms[0]), "rms_v": value(rms[1]),
            "median": value(at(0.5)), "percentile_95": value(at(0.95)), "largest": value(at(1.0)),
        });
        Ok(Report::new(text, json))
    }
}

#[derive(clap::Args)]
pub struct Draw {
    /// A field in CSV or JSON
    field: PathBuf,
    /// The plot, .svg or .png
    #[arg(long, short, value_name = "FILE")]
    output: PathBuf,
    /// Replace an existing file
    #[arg(long)]
    force: bool,
    #[arg(long, short, value_name = "NAME", value_parser = args::quantity,
          help = format!("Colour the background by a quantity: {}", args::QUANTITIES))]
    quantity: Option<Quantity>,
    /// Ends of the colour scale; from the values if not given
    #[arg(long, value_name = "LOW:HIGH", value_parser = args::range, allow_hyphen_values = true)]
    limits: Option<[f64; 2]>,
    /// Draw this image beneath
    #[arg(long, value_name = "FILE")]
    image: Option<PathBuf>,
    /// The units of the field, to place the image beneath one that is not in px
    #[command(flatten)]
    scale: Scale,
    /// Leave out the arrows
    #[arg(long)]
    no_arrows: bool,
    /// Draw every N-th arrow; 0 chooses so that they do not crowd
    #[arg(long, value_name = "N", default_value_t = 0)]
    every: usize,
    /// Longer or shorter arrows
    #[arg(long, value_name = "FACTOR", default_value_t = 1.0)]
    arrow_scale: f64,
    /// Title above the plot
    #[arg(long, default_value = "")]
    title: String,
    /// Width in px
    #[arg(long, value_name = "PX", default_value_t = 900)]
    width: usize,
}

impl Draw {
    pub fn run(&self) -> Result<Report, Failure> {
        let kind = match self.output.extension().and_then(|e| e.to_str()).map(str::to_ascii_lowercase).as_deref() {
            Some("svg") => PlotKind::Svg,
            Some("png") => PlotKind::Png,
            _ => return Err(Failure::usage("the plot must end in .svg or .png")),
        };
        may_write([self.output.as_path()], self.force)?;
        let field = read_field(&self.field)?;
        let image = self.image.as_deref().map(read_image).transpose()?;
        let mut calibration = Calibration::default();
        self.scale.apply(&mut calibration);
        if image.is_some() && calibration.length_unit != field.units.length {
            return Err(Failure::usage(format!(
                "the field is in {}; give --scale, --unit and --origin to place the image",
                field.units.length
            )));
        }
        let plot = Plot {
            quantity: self.quantity,
            limits: self.limits,
            arrows: !self.no_arrows,
            every: self.every,
            arrow_scale: self.arrow_scale,
            title: self.title.clone(),
            width: self.width,
            ..Plot::default()
        };
        let svg = plot.svg(&field, image.as_ref().map(|i| (i, &calibration)))?;
        save_plot(&self.output, kind, &svg)?;
        Ok(Report::new(format!("wrote {}", name(&self.output)), json!({ "file": name(&self.output) })))
    }
}
