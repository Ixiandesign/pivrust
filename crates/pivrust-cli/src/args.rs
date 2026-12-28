//! Arguments that several commands share, and how they are read.

use std::path::{Path, PathBuf};
use std::str::FromStr;

use clap::ValueEnum;
use pivrust::batch::{natural_order, Pairing};
use pivrust::calibration::Calibration;
use pivrust::config::{Method, Smoothing};
use pivrust::derive::Quantity;
use pivrust::io::FieldFormat;
use pivrust::piv::Pass;
use pivrust::preprocess::{Background, Step};
use pivrust::{Roi, Size};

use crate::output::Failure;

pub const QUANTITIES: &str = "u, v, speed, angle, vorticity, divergence, strain_xx, strain_yy, strain_xy, shear_rate, \
                              q_criterion, swirling_strength";

#[derive(Clone, Copy, Debug, ValueEnum)]
pub enum PresetName {
    /// Good accuracy in moderate time
    Default,
    /// Several times faster, for a first look
    Fast,
    /// Several times slower, for final results of difficult images
    Accurate,
}

#[derive(Clone, Copy, Debug, ValueEnum)]
pub enum MethodName {
    /// Cross-correlation of each pair
    Correlation,
    /// One field for all pairs of a steady flow
    Ensemble,
    /// Wavelet optical flow of each pair
    OpticalFlow,
}

impl From<MethodName> for Method {
    fn from(name: MethodName) -> Self {
        match name {
            MethodName::Correlation => Self::Correlation,
            MethodName::Ensemble => Self::Ensemble,
            MethodName::OpticalFlow => Self::OpticalFlow,
        }
    }
}

#[derive(Clone, Copy, Debug, ValueEnum)]
pub enum BackgroundName {
    /// The darkest value at each pixel
    Minimum,
    /// The mean at each pixel
    Mean,
    /// The median at each pixel
    Median,
}

impl From<BackgroundName> for Background {
    fn from(name: BackgroundName) -> Self {
        match name {
            BackgroundName::Minimum => Self::Minimum,
            BackgroundName::Mean => Self::Mean,
            BackgroundName::Median => Self::Median,
        }
    }
}

#[derive(Clone, Copy, Debug, PartialEq, Eq, ValueEnum)]
pub enum PlotKind {
    Svg,
    Png,
}

impl PlotKind {
    pub fn extension(self) -> &'static str {
        match self {
            Self::Svg => "svg",
            Self::Png => "png",
        }
    }
}

/// Scale and time.
#[derive(clap::Args, Clone, Debug, Default)]
#[command(next_help_heading = "Physical units")]
pub struct Scale {
    /// Length of one pixel
    #[arg(long, value_name = "LENGTH", requires = "unit")]
    pub scale: Option<f64>,
    /// Unit of that length, for example mm
    #[arg(long, value_name = "UNIT", requires = "scale")]
    pub unit: Option<String>,
    /// Time between the two images of a pair
    #[arg(long, value_name = "TIME")]
    pub interval: Option<f64>,
    /// Unit of that time [default: s]
    #[arg(long, value_name = "UNIT", requires = "interval")]
    pub time_unit: Option<String>,
    /// Image position in px that becomes (0, 0)
    #[arg(long, value_name = "X,Y", value_parser = point, allow_hyphen_values = true)]
    pub origin: Option<(f64, f64)>,
    /// Let y point up; in images it points down
    #[arg(long)]
    pub y_up: bool,
}

impl Scale {
    pub fn apply(&self, calibration: &mut Calibration) {
        if let (Some(scale), Some(unit)) = (self.scale, &self.unit) {
            (calibration.length_per_px, calibration.length_unit) = (scale, unit.clone());
        }
        if let Some(interval) = self.interval {
            calibration.interval = interval;
            calibration.time_unit = self.time_unit.clone().unwrap_or_else(|| "s".into());
        }
        if let Some(origin) = self.origin {
            calibration.origin = origin;
        }
        calibration.y_up |= self.y_up;
    }
}

fn numbers<const N: usize>(text: &str, separator: char, example: &str) -> Result<[f64; N], String> {
    let found: Result<Vec<f64>, _> = text.split(separator).map(|v| v.trim().parse::<f64>()).collect();
    found
        .ok()
        .filter(|v| v.iter().all(|x| x.is_finite()))
        .and_then(|v| v.try_into().ok())
        .ok_or_else(|| format!("write it like {example}"))
}

/// `X,Y`
pub fn point(text: &str) -> Result<(f64, f64), String> {
    numbers::<2>(text, ',', "12.5,40").map(|[x, y]| (x, y))
}

/// One or several points: `X,Y` or `X,Y:X,Y`.
pub fn points(text: &str) -> Result<Points, String> {
    text.split(':').map(point).collect::<Result<_, _>>().map(Points)
}

#[derive(Clone, Debug)]
pub struct Points(pub Vec<(f64, f64)>);

pub fn all_points(parts: &[Points]) -> Vec<(f64, f64)> {
    parts.iter().flat_map(|p| p.0.iter().copied()).collect()
}

/// `LOW:HIGH`
pub fn range(text: &str) -> Result<[f64; 2], String> {
    numbers::<2>(text, ':', "-5:12.5")
}

/// `X,Y,WIDTH,HEIGHT`
pub fn roi(text: &str) -> Result<Roi, String> {
    let found: Option<Vec<usize>> = text.split(',').map(|v| v.trim().parse().ok()).collect();
    match found.as_deref() {
        Some(&[x, y, width, height]) => Ok(Roi { x, y, width, height }),
        _ => Err("write it like 0,0,512,256: first column, first row, width, height".into()),
    }
}

/// `WIDTHxHEIGHT`
pub fn size(text: &str) -> Result<(usize, usize), String> {
    let found: Option<Vec<usize>> = text.split(['x', 'X']).map(|v| v.trim().parse().ok()).collect();
    match found.as_deref() {
        Some(&[width, height]) => Ok((width, height)),
        _ => Err("write it like 1024x768".into()),
    }
}

/// `WINDOW` or `WINDOW:STEP`, each a number or `WIDTHxHEIGHT`
pub fn pass(text: &str) -> Result<Pass, String> {
    let side = |text: &str| text.trim().parse::<usize>().ok();
    let size = |text: &str| match text.split_once(['x', 'X']) {
        Some((width, height)) => Some(Size::from((side(width)?, side(height)?))),
        None => side(text).map(Size::from),
    };
    let parts: Vec<Option<Size>> = text.split(':').map(size).collect();
    match parts[..] {
        [Some(window)] => Ok(Pass::new(window, window.map(|side| side / 2))),
        [Some(window), Some(step)] => Ok(Pass::new(window, step)),
        _ => Err("write windows with their steps, like 64:32,32:16 or 64x16:32x8 for width x height".into()),
    }
}

pub fn pairing(text: &str) -> Result<Pairing, String> {
    match text {
        "pairs" => Ok(Pairing::Pairs),
        "successive" => Ok(Pairing::Successive),
        "reference" => Ok(Pairing::Reference),
        _ => match text.strip_prefix("skip=").and_then(|n| n.parse().ok()).filter(|n| *n > 0) {
            Some(n) => Ok(Pairing::Skip(n)),
            None => Err("choose pairs, successive, reference or skip=N".into()),
        },
    }
}

pub fn smoothing(text: &str) -> Result<Smoothing, String> {
    match text {
        "auto" => Ok(Smoothing::Automatic),
        _ => match text.parse() {
            Ok(s) if s >= 0.0 => Ok(Smoothing::Strength(s)),
            _ => Err("write a strength from 0, or auto".into()),
        },
    }
}

pub fn quantity(text: &str) -> Result<Quantity, String> {
    Quantity::from_str(&text.replace('-', "_")).map_err(|_| format!("choose from {QUANTITIES}"))
}

/// An extension that a field can be written with.
pub fn format(text: &str) -> Result<String, String> {
    let text = text.trim_start_matches('.').to_ascii_lowercase();
    match FieldFormat::of(Path::new(&format!("f.{text}"))) {
        Ok(_) => Ok(text),
        Err(_) => Err("choose from csv, txt, dat, vtk, mat, npz, nc and json".into()),
    }
}

/// `NAME`, `NAME=VALUE` or `NAME=VALUE:VALUE`.
pub fn step(text: &str) -> Result<Step, String> {
    let (name, values) = text.split_once('=').unwrap_or((text, ""));
    let given: Vec<f64> = if values.is_empty() {
        Vec::new()
    } else {
        values
            .split(':')
            .map(str::parse)
            .collect::<Result<_, _>>()
            .map_err(|_| format!("`{values}` is not a number"))?
    };
    let at = |k: usize, usual: f64| given.get(k).copied().unwrap_or(usual);
    let (step, most) = match name.replace('_', "-").as_str() {
        "clahe" => (Step::Clahe { tile: at(0, 64.0) as usize, clip: at(1, 0.01) as f32 }, 2),
        "high-pass" => (Step::HighPass { sigma: at(0, 15.0) as f32 }, 1),
        "cap" => (Step::Cap { deviations: at(0, 2.0) as f32 }, 1),
        "wiener" => (Step::Wiener { size: at(0, 3.0) as usize }, 1),
        "blur" => (Step::Blur { sigma: at(0, 1.0) as f32 }, 1),
        "median" => (Step::Median { size: at(0, 3.0) as usize }, 1),
        "stretch" => (Step::Stretch { low: at(0, 0.01) as f32, high: at(1, 0.99) as f32 }, 2),
        "normalize" => (Step::Normalize { size: at(0, 31.0) as usize }, 1),
        "invert" => (Step::Invert, 0),
        _ => {
            return Err("choose from clahe[=TILE:CLIP], high-pass[=SIGMA], cap[=DEVIATIONS], wiener[=SIZE], \
                        blur[=SIGMA], median[=SIZE], stretch[=LOW:HIGH], normalize[=SIZE] and invert"
                .into())
        }
    };
    if given.len() > most {
        return Err(format!("{name} takes at most {most} value(s)"));
    }
    Ok(step)
}

/// Replace patterns such as `*.tif` by the files they match, which the shells of Windows leave to the program.
pub fn expand(paths: &[PathBuf]) -> Result<Vec<PathBuf>, Failure> {
    let mut out = Vec::new();
    for path in paths {
        let text = path.to_string_lossy();
        if path.exists() || !text.contains(['*', '?', '[']) {
            out.push(path.clone());
            continue;
        }
        let found = glob::glob(&text).map_err(|e| Failure::usage(format!("{text}: {e}")))?;
        let mut found: Vec<PathBuf> = found.filter_map(Result::ok).collect();
        if found.is_empty() {
            return Err(Failure::failed(format!("no file matches {text}")));
        }
        found.sort_by(|a, b| natural_order(&a.to_string_lossy(), &b.to_string_lossy()));
        out.extend(found);
    }
    Ok(out)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn values_are_read_as_documented() {
        assert_eq!(pass("48:12"), Ok(Pass::new(48, 12)));
        assert_eq!(pass("48"), Ok(Pass::new(48, 24)));
        assert_eq!(pass("64x16:32x8"), Ok(Pass::new((64, 16), (32, 8))));
        assert_eq!(pass("64x16"), Ok(Pass::new((64, 16), (32, 8))));
        assert_eq!(pass("64x16:8"), Ok(Pass::new((64, 16), 8)));
        assert!(pass("64x16x8").is_err() && pass("64x").is_err() && pass("a:8").is_err());
        assert_eq!(points("1,2:-3,4.5").unwrap().0, [(1.0, 2.0), (-3.0, 4.5)]);
        assert_eq!(range("-1:2"), Ok([-1.0, 2.0]));
        assert_eq!(roi("1,2,3,4"), Ok(Roi { x: 1, y: 2, width: 3, height: 4 }));
        assert_eq!(pairing("skip=3"), Ok(Pairing::Skip(3)));
        assert_eq!(step("stretch=0.1:0.9"), Ok(Step::Stretch { low: 0.1, high: 0.9 }));
        assert_eq!(step("high_pass=8"), Ok(Step::HighPass { sigma: 8.0 }));
        assert_eq!(quantity("strain-xy"), Ok(Quantity::StrainXy));
        for wrong in [pass("a").is_err(), points("1").is_err(), range("1").is_err(), roi("1,2,3").is_err()] {
            assert!(wrong);
        }
        // a mistyped number must not be passed over
        assert!(roi("1.5,0,0,512,256").is_err() && roi("0,0,,512,256").is_err());
        assert_eq!(size("1024x768"), Ok((1024, 768)));
        assert!(size("1024xx768").is_err() && size("1024x768xa").is_err() && size("1024").is_err());
        assert!(pairing("skip=0").is_err() && step("blur=1:2").is_err() && smoothing("-1").is_err());
        assert!(QUANTITIES.split(", ").eq(Quantity::ALL.iter().map(|q| q.name())));
    }
}
