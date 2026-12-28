//! Commands that work on images.

use std::path::{Path, PathBuf};

use pivrust::batch::{Frames, Pairing, Shared};
use pivrust::config::Config;
use pivrust::io::{frame_count, read_field, read_image, write_field, write_image, Depth};
use pivrust::preprocess::Step;
use pivrust::synthetic::{flow, Scene};
use pivrust::VectorField;
use serde_json::{json, Value};

use crate::args::{self, BackgroundName};
use crate::output::{differ, may_write, name, short, summary, summary_line, value, Failure, Report};
use crate::recipe;

#[derive(clap::Args)]
pub struct Preprocess {
    /// Images, folders or patterns
    #[arg(required = true)]
    images: Vec<PathBuf>,
    /// Folder for the prepared images
    #[arg(long, short, value_name = "FOLDER")]
    output: PathBuf,
    /// Take background, steps and rectification from this settings file
    #[arg(long, short, value_name = "FILE")]
    config: Option<PathBuf>,
    /// Subtract the background of the series, separately for first and second images
    #[arg(long, value_enum)]
    background: Option<BackgroundName>,
    /// The images are a film, so all of them share one background
    #[arg(long)]
    film: bool,
    /// clahe[=TILE:CLIP], high-pass[=SIGMA], cap[=DEVIATIONS], wiener[=SIZE], blur[=SIGMA], median[=SIZE],
    /// stretch[=LOW:HIGH], normalize[=SIZE] or invert; repeat for several, which are applied in order
    #[arg(long = "step", value_name = "NAME[=VALUE]", value_parser = args::step)]
    steps: Vec<Step>,
    /// Write 8 bits per pixel instead of 16
    #[arg(long)]
    eight_bit: bool,
    /// Replace existing files
    #[arg(long)]
    force: bool,
}

impl Preprocess {
    pub fn run(&self) -> Result<Report, Failure> {
        let mut config = self.config.as_deref().map_or_else(|| Ok(Config::default()), recipe::read)?;
        if let Some(kind) = self.background {
            config.background = Some(kind.into());
        }
        if !self.steps.is_empty() {
            config.preprocess = self.steps.clone();
        }
        if self.film {
            config.pairing = Pairing::Successive;
        }
        // masks belong to the analysis
        config.mask = Default::default();
        let frames = Frames::open(&args::expand(&self.images)?)?;
        if config.pairing == Pairing::Pairs && config.background.is_some() && frames.len() % 2 == 1 {
            return Err(Failure::usage(format!(
                "{} images cannot be split into pairs; add --film if they are a film",
                frames.len()
            )));
        }
        let files: Vec<PathBuf> =
            (0..frames.len()).map(|k| self.output.join(format!("{}.png", frames.name(k)))).collect();
        differ((0..files.len()).map(|k| (frames.path(k), files[k].as_path())))?;
        may_write(files.iter().map(PathBuf::as_path), self.force)?;
        let shared = Shared::new(&config, &frames, &config.pairing.pairs(frames.len()))?;
        let depth = if self.eight_bit { Depth::Eight } else { Depth::Sixteen };
        let mut text = String::new();
        for start in (0..frames.len()).step_by(2) {
            let end = (start + 1).min(frames.len() - 1);
            let (first, second) = shared.load(&config, &frames, (start, end))?;
            for (k, image) in [(start, first), (end, second)] {
                write_image(&files[k], &image, depth)?;
                if k == start || end > start {
                    text += &format!("wrote {}\n", name(&files[k]));
                }
            }
        }
        let list: Vec<String> = files.iter().map(|f| name(f)).collect();
        Ok(Report::new(text, json!({ "files": list })))
    }
}

/// A flow with a formula.
#[derive(Clone, Copy, Debug, PartialEq)]
enum Flow {
    Uniform(f64, f64),
    Rotation(f64),
    Shear(f64),
    Sinusoid(f64, f64),
    TaylorGreen(f64, f64),
    Rankine(f64, f64),
    LambOseen(f64, f64),
}

fn parse_flow(text: &str) -> Result<Flow, String> {
    let known = "choose from uniform=U:V, rotation=ANGLE, shear=RATE, sinusoid=AMPLITUDE:WAVELENGTH, \
                 taylor-green=AMPLITUDE:WAVELENGTH, rankine=PEAK:RADIUS and lamb-oseen=CIRCULATION:CORE";
    let (name, values) = text.split_once('=').ok_or(known)?;
    let number = |v: &str| v.trim().parse::<f64>().ok().filter(|v| v.is_finite());
    let values: Vec<f64> = values.split(':').map(number).collect::<Option<_>>().ok_or(known)?;
    match (name, &values[..]) {
        ("uniform", [u, v]) => Ok(Flow::Uniform(*u, *v)),
        ("rotation", [angle]) => Ok(Flow::Rotation(*angle)),
        ("shear", [rate]) => Ok(Flow::Shear(*rate)),
        ("sinusoid", [amplitude, length]) => Ok(Flow::Sinusoid(*amplitude, *length)),
        ("taylor-green", [amplitude, length]) => Ok(Flow::TaylorGreen(*amplitude, *length)),
        ("rankine", [peak, radius]) => Ok(Flow::Rankine(*peak, *radius)),
        ("lamb-oseen", [circulation, core]) => Ok(Flow::LambOseen(*circulation, *core)),
        _ => Err(known.into()),
    }
}

impl Flow {
    fn at(self, (width, height): (usize, usize), x: f64, y: f64) -> (f64, f64) {
        let (cx, cy) = ((width as f64 - 1.0) / 2.0, (height as f64 - 1.0) / 2.0);
        match self {
            Self::Uniform(u, v) => flow::uniform(u, v)(x, y),
            Self::Rotation(angle) => flow::rotation(cx, cy, angle)(x, y),
            Self::Shear(rate) => flow::shear(cy, rate)(x, y),
            Self::Sinusoid(amplitude, length) => flow::sinusoid(amplitude, length)(x, y),
            Self::TaylorGreen(amplitude, length) => flow::taylor_green(amplitude, length)(x, y),
            Self::Rankine(peak, radius) => flow::rankine(cx, cy, peak, radius)(x, y),
            Self::LambOseen(circulation, core) => flow::lamb_oseen(cx, cy, circulation, core)(x, y),
        }
    }
}

#[derive(clap::Args)]
pub struct Synth {
    /// Folder for the images and truth.csv
    #[arg(long, short, value_name = "FOLDER")]
    output: PathBuf,
    /// Displacement in px: uniform=U:V, rotation=ANGLE, shear=RATE, sinusoid=AMPLITUDE:WAVELENGTH,
    /// taylor-green=AMPLITUDE:WAVELENGTH, rankine=PEAK:RADIUS or lamb-oseen=CIRCULATION:CORE
    #[arg(long, value_name = "NAME=VALUES", value_parser = parse_flow, default_value = "rankine=5:60")]
    flow: Flow,
    /// Size of the images
    #[arg(long, value_name = "WIDTHxHEIGHT", value_parser = args::size, default_value = "512x512")]
    size: (usize, usize),
    /// Number of pairs, each with new particles
    #[arg(long, value_name = "N", default_value_t = 1)]
    pairs: usize,
    /// Particles per pixel
    #[arg(long, default_value_t = 0.04)]
    density: f64,
    /// Particle image diameter in px
    #[arg(long, default_value_t = 2.5)]
    diameter: f64,
    /// Camera noise as a share of full scale
    #[arg(long, default_value_t = 0.0)]
    noise: f64,
    /// Share of the particles that are seen in one image only
    #[arg(long, default_value_t = 0.0)]
    lost: f64,
    /// Start of the random numbers; the same seed gives the same images
    #[arg(long, default_value_t = 0)]
    seed: u64,
    /// Replace existing files
    #[arg(long)]
    force: bool,
}

impl Synth {
    pub fn run(&self) -> Result<Report, Failure> {
        let (width, height) = self.size;
        let share = 0.0..=1.0;
        if width < 16 || height < 16 || self.pairs == 0 || !share.contains(&self.lost) || !share.contains(&self.noise) {
            return Err(Failure::usage("needs at least 16x16 px, one pair, and --lost and --noise from 0 to 1"));
        }
        if !(self.density > 0.0 && self.density <= 1.0 && self.diameter > 0.0) {
            return Err(Failure::usage("--density must be above 0 and up to 1, and --diameter positive"));
        }
        let file = |k: usize, side: char| self.output.join(format!("image_{:04}_{side}.png", k + 1));
        let truth = self.output.join("truth.csv");
        let files: Vec<PathBuf> = (0..self.pairs).flat_map(|k| [file(k, 'a'), file(k, 'b')]).collect();
        may_write(files.iter().chain([&truth]).map(PathBuf::as_path), self.force)?;
        let flow = |x: f64, y: f64| self.flow.at(self.size, x, y);
        for (k, pair) in files.chunks(2).enumerate() {
            let scene = Scene {
                width,
                height,
                density: self.density,
                diameter: self.diameter,
                noise: self.noise,
                lost: self.lost,
                seed: self.seed + k as u64,
                ..Scene::default()
            };
            let (a, b) = scene.render(flow);
            write_image(&pair[0], &a, Depth::Eight)?;
            write_image(&pair[1], &b, Depth::Eight)?;
        }
        // every fourth pixel, and the last one so that no vector lies outside
        let axis = |n: usize| (0..n).step_by(4).chain((n % 4 != 1).then_some(n - 1)).map(|k| k as f64).collect();
        write_field(&truth, &VectorField::from_fn(axis(width), axis(height), flow), &[])?;
        let list: Vec<String> = files.iter().map(|f| name(f)).collect();
        let text = format!("wrote {} image(s) and {}", files.len(), name(&truth));
        Ok(Report::new(text, json!({ "files": list, "truth": name(&truth) })))
    }
}

#[derive(clap::Args)]
pub struct Info {
    /// Images and fields
    #[arg(required = true)]
    files: Vec<PathBuf>,
}

fn describe(path: &Path) -> Result<(String, Value), Failure> {
    let extension = path.extension().and_then(|e| e.to_str()).unwrap_or_default().to_ascii_lowercase();
    if ["csv", "json", "txt", "dat", "vec"].contains(&extension.as_str()) {
        let field = read_field(path)?;
        let (dx, dy) = field.spacing();
        let numbers = summary(&field);
        let text = format!(
            "field, {} x {} points {} and {} {} apart, {}",
            field.columns(),
            field.rows(),
            short(dx.abs()),
            short(dy.abs()),
            field.units.length,
            summary_line(&numbers)
        );
        let mut json = json!({
            "file": name(path), "kind": "field", "columns": field.columns(), "rows": field.rows(),
            "spacing": [dx, dy], "length_unit": field.units.length, "velocity_unit": field.units.velocity,
        });
        if let (Value::Object(json), Value::Object(numbers)) = (&mut json, numbers) {
            json.extend(numbers);
        }
        return Ok((text, json));
    }
    let (image, pages) = (read_image(path)?, frame_count(path)?);
    let data = image.data();
    let mean = data.iter().map(|v| f64::from(*v)).sum::<f64>() / data.len() as f64;
    let (low, high) = data.iter().fold((f32::MAX, f32::MIN), |(l, h), v| (l.min(*v), h.max(*v)));
    let more = if pages > 1 { format!(", {pages} pages") } else { String::new() };
    let text = format!(
        "image, {} x {} px{more}, brightness {low:.3} to {high:.3}, mean {mean:.3}",
        image.width(),
        image.height()
    );
    let json = json!({
        "file": name(path), "kind": "image", "width": image.width(), "height": image.height(), "pages": pages,
        "minimum": value(low.into()), "maximum": value(high.into()), "mean": value(mean),
    });
    Ok((text, json))
}

impl Info {
    pub fn run(&self) -> Result<Report, Failure> {
        let mut text = String::new();
        let mut list = Vec::new();
        for path in args::expand(&self.files)? {
            let (line, json) = describe(&path)?;
            text += &format!("{}: {line}\n", name(&path));
            list.push(json);
        }
        Ok(Report::new(text, Value::Array(list)))
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn flows_are_read_and_centred() {
        assert_eq!(parse_flow("uniform=1:-2"), Ok(Flow::Uniform(1.0, -2.0)));
        assert!(parse_flow("uniform=1").is_err() && parse_flow("storm=1").unwrap_err().contains("rankine"));
        assert!(parse_flow("uniform=1:x:2").is_err() && parse_flow("shear=0.1:").is_err());
        assert_eq!(Flow::Rotation(0.1).at((101, 101), 50.0, 50.0), (0.0, 0.0));
    }
}
