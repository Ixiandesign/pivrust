//! `run`: from images to fields.

use std::io::IsTerminal;
use std::path::PathBuf;
use std::sync::atomic::{AtomicBool, Ordering};
use std::sync::Arc;
use std::time::Instant;

use pivrust::batch::{self, Frames, Pairing};
use pivrust::config::{Config, Method, Smoothing};
use pivrust::derive::Quantity;
use pivrust::export::{names, write_averages, Export};
use pivrust::piv::Pass;
use pivrust::preprocess::Step;
use pivrust::render::Plot;
use pivrust::statistics::Statistics;
use pivrust::Roi;
use serde_json::{json, Value};

use crate::args::{self, BackgroundName, MethodName, PlotKind, PresetName, Scale};
use crate::output::{may_write, name, summary, summary_line, Failure, Report};
use crate::recipe;

#[derive(clap::Args)]
pub struct Args {
    /// Images, folders of images or patterns such as "images/*.tif"; each page of a TIFF counts as an image
    #[arg(required = true)]
    images: Vec<PathBuf>,
    /// Folder for the results
    #[arg(long, short, value_name = "FOLDER", default_value = "piv")]
    output: PathBuf,
    /// Settings file, from `pivrust config`, `pivrust suggest` or the app; the options below override it
    #[arg(long, short, value_name = "FILE")]
    config: Option<PathBuf>,
    /// Replace existing results
    #[arg(long)]
    force: bool,
    /// Show which pairs would be analysed and stop
    #[arg(long)]
    dry_run: bool,

    /// Settings to start from
    #[arg(long, value_enum, conflicts_with = "config", help_heading = "Analysis")]
    preset: Option<PresetName>,
    /// How to find the vectors [default: correlation]
    #[arg(long, value_enum, help_heading = "Analysis")]
    method: Option<MethodName>,
    /// Which images belong together: pairs (1-2, 3-4), successive (1-2, 2-3), reference (1-2, 1-3) or skip=N
    #[arg(long, value_parser = args::pairing, help_heading = "Analysis")]
    pairing: Option<Pairing>,
    /// Interrogation windows and steps in px, pass by pass, for example 64:32,32:16, or as width x height,
    /// 128x32:64x16,64x16:32x8
    #[arg(long, value_name = "WINDOW:STEP,...", value_delimiter = ',', value_parser = args::pass, help_heading = "Analysis")]
    windows: Vec<Pass>,
    /// Part of the image to analyse
    #[arg(long, value_name = "X,Y,WIDTH,HEIGHT", value_parser = args::roi, help_heading = "Analysis")]
    roi: Option<Roi>,

    /// Subtract the background of the series
    #[arg(long, value_enum, help_heading = "Images")]
    background: Option<BackgroundName>,
    /// Filter the images, for example clahe or high-pass=15; repeat for several steps
    #[arg(long = "step", value_name = "NAME[=VALUE]", value_parser = args::step, help_heading = "Images")]
    steps: Vec<Step>,
    /// Image that is bright where nothing should be analysed
    #[arg(long, value_name = "FILE", help_heading = "Images")]
    mask: Option<PathBuf>,

    /// Fill rejected vectors from their neighbours
    #[arg(long, help_heading = "Vectors")]
    fill: bool,
    /// Smooth, automatically or with a strength (1 removes scatter between neighbours)
    #[arg(long, value_name = "STRENGTH", num_args = 0..=1, default_missing_value = "auto", value_parser = args::smoothing, help_heading = "Vectors")]
    smooth: Option<Smoothing>,

    #[command(flatten)]
    scale: Scale,

    /// File formats: csv, txt, dat (Tecplot), vtk, mat, npz, nc, json
    #[arg(long, short, value_name = "FORMAT,...", value_delimiter = ',', value_parser = args::format, default_value = "csv", help_heading = "Results")]
    format: Vec<String>,
    /// Also write these quantities: speed, vorticity, divergence, shear_rate, ... (see `pivrust derive --help`)
    #[arg(long, short, value_name = "NAME,...", value_delimiter = ',', value_parser = args::quantity, help_heading = "Results")]
    quantities: Vec<Quantity>,
    /// Draw each field, coloured by the first of the quantities
    #[arg(long, value_enum, value_name = "KIND", help_heading = "Results")]
    plot: Option<PlotKind>,
    /// Also write the mean of all fields, with Reynolds stresses
    #[arg(long, help_heading = "Results")]
    average: bool,
}

impl Args {
    fn recipe(&self) -> Result<Config, Failure> {
        let mut config = match (&self.config, self.preset) {
            (Some(path), _) => recipe::read(path)?,
            (None, Some(name)) => Config { piv: recipe::preset(name), ..Config::default() },
            (None, None) => Config::default(),
        };
        if let Some(method) = self.method {
            config.method = method.into();
        }
        if let Some(pairing) = self.pairing {
            config.pairing = pairing;
        }
        if !self.windows.is_empty() {
            config.piv.passes = self.windows.clone();
        }
        if self.roi.is_some() {
            config.piv.roi = self.roi;
        }
        if let Some(kind) = self.background {
            config.background = Some(kind.into());
        }
        if !self.steps.is_empty() {
            config.preprocess = self.steps.clone();
        }
        if self.mask.is_some() {
            config.mask.image = self.mask.clone();
        }
        if let Some(mask) = &mut config.mask.image {
            // the settings are saved elsewhere
            *mask = std::path::absolute(&*mask).unwrap_or_else(|_| mask.clone());
        }
        config.repair.fill_gaps |= self.fill;
        if self.smooth.is_some() {
            config.repair.smoothing = self.smooth;
        }
        self.scale.apply(&mut config.calibration);
        Ok(config)
    }

    fn export(&self) -> Export {
        let plot = self.plot.map(|kind| kind.extension().to_string());
        let formats = self.format.iter().cloned().chain(plot).collect();
        Export { formats, quantities: self.quantities.clone(), plot: Plot::default() }
    }

    pub fn run(&self, chatty: bool) -> Result<Report, Failure> {
        let start = Instant::now();
        let config = self.recipe()?;
        let frames = Frames::open(&args::expand(&self.images)?)?;
        let pairs = config.pairing.pairs(frames.len());
        if pairs.is_empty() {
            return Err(Failure::failed(format!("no pair can be made from {} image(s)", frames.len())));
        }
        let first = frames.load(0)?;
        let (width, height) = config.rectify.as_ref().map_or((first.width(), first.height()), |r| (r.width, r.height));
        if config.method != Method::OpticalFlow {
            config.piv.check(width, height)?;
        }
        config.calibration.check()?;

        let stems = names(&config, &frames);
        let export = self.export();
        let mut warnings = Vec::new();
        if config.pairing == Pairing::Pairs && frames.len() % 2 == 1 {
            warnings.push(format!("{} has no partner and was left out", frames.name(frames.len() - 1)));
        }
        if self.dry_run {
            let list: Vec<Value> =
                pairs.iter().map(|(a, b)| json!([name(frames.path(*a)), name(frames.path(*b))])).collect();
            let text: String =
                pairs.iter().map(|(a, b)| format!("{} + {}\n", frames.name(*a), frames.name(*b))).collect();
            let text = format!("{text}{} x {} px, {} pair(s)\n", width, height, pairs.len());
            let json = json!({ "pairs": list, "warnings": warnings, "settings": config });
            return Ok(Report::new(warned(text, &warnings), json));
        }
        let settings = self.output.join("settings.toml");
        let log = self.output.join("run.json");
        let mean = self.output.join(format!("mean.{}", self.format[0]));
        let planned: Vec<PathBuf> = stems.iter().flat_map(|s| export.files(&self.output, s)).collect();
        let extra = self.average.then_some(&mean);
        may_write([&settings, &log].into_iter().chain(extra).chain(&planned).map(PathBuf::as_path), self.force)?;

        let cancel = Arc::new(AtomicBool::new(false));
        let handler = cancel.clone();
        // without a handler Ctrl-C still works, it only leaves the current file unfinished
        let _ = ctrlc::set_handler(move || handler.store(true, Ordering::Relaxed));
        let progress = chatty && std::io::stderr().is_terminal();
        let mut results = Vec::new();
        let mut text = String::new();
        let mut statistics = Statistics::default();
        batch::run(&config, &frames, &cancel, |output| {
            if output.number == 0 {
                config.write(&settings)?;
            }
            let files = export.files(&self.output, &stems[output.number]);
            export.write(&files, &output.field)?;
            if self.average {
                statistics.add(&output.field)?;
            }
            let numbers = summary(&output.field);
            text += &format!("{:<32} {}\n", name(&files[0]), summary_line(&numbers));
            let mut entry = json!({
                "number": output.number + 1,
                "first": output.names.0,
                "second": output.names.1,
                "files": files.iter().map(|f| name(f)).collect::<Vec<_>>(),
            });
            if let (Value::Object(entry), Value::Object(numbers)) = (&mut entry, numbers) {
                entry.extend(numbers);
            }
            results.push(entry);
            if progress {
                eprint!("\r{} of {}", output.number + 1, stems.len());
            }
            Ok(())
        })
        .inspect_err(|_| {
            if progress {
                eprintln!();
            }
        })?;
        if progress {
            eprint!("\r{:24}\r", "");
        }
        if self.average {
            write_averages(&mean, &statistics.finish(1)?)?;
        }
        let seconds = start.elapsed().as_secs_f64();
        text += &format!("{} field(s) in {} after {seconds:.1} s\n", results.len(), name(&self.output));
        let report = json!({
            "program": "pivrust",
            "version": env!("CARGO_PKG_VERSION"),
            "images": frames.len(),
            "settings": name(&settings),
            "mean": self.average.then(|| name(&mean)),
            "seconds": seconds,
            "warnings": warnings,
            "results": results,
        });
        let failed = |e: std::io::Error| Failure::failed(format!("{}: {e}", log.display()));
        std::fs::write(&log, format!("{report:#}\n")).map_err(failed)?;
        Ok(Report::new(warned(text, &warnings), report))
    }
}

fn warned(mut text: String, warnings: &[String]) -> String {
    for warning in warnings {
        text += &format!("warning: {warning}\n");
    }
    text
}
