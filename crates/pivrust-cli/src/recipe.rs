//! `config` and `suggest`: settings files.

use std::path::PathBuf;

use pivrust::config::Config;
use pivrust::io::read_image;
use pivrust::piv::Settings;
use pivrust::suggest::suggest;
use serde_json::{json, to_value};

use crate::args::PresetName;
use crate::output::{may_write, name, Failure, Report};

pub fn preset(name: PresetName) -> Settings {
    match name {
        PresetName::Default => Settings::default(),
        PresetName::Fast => Settings::fast(),
        PresetName::Accurate => Settings::accurate(),
    }
}

/// Read a settings file. Whatever is wrong with its content is wrong usage.
pub fn read(path: &std::path::Path) -> Result<Config, Failure> {
    Config::read(path).map_err(|e| match e {
        pivrust::Error::Format { .. } => Failure::usage(e.to_string()),
        _ => e.into(),
    })
}

#[derive(clap::Args)]
pub struct Args {
    /// Settings to start from
    #[arg(long, value_enum, default_value = "default")]
    preset: PresetName,
    /// Write to this file instead of the screen
    #[arg(long, short, value_name = "FILE")]
    output: Option<PathBuf>,
    /// Replace an existing file
    #[arg(long)]
    force: bool,
    /// Check a settings file instead of writing one
    #[arg(long, value_name = "FILE", conflicts_with_all = ["preset", "output"])]
    check: Option<PathBuf>,
}

impl Args {
    pub fn run(&self) -> Result<Report, Failure> {
        if let Some(path) = &self.check {
            let config = read(path)?;
            config.calibration.check()?;
            // the largest window decides how large an image must be
            let side = config.piv.passes.iter().map(|p| p.window.width.max(p.window.height)).max().unwrap_or(1) * 4;
            let settings = Settings { roi: None, ..config.piv.clone() };
            settings.check(side, side)?;
            if let Some(view) = &config.rectify {
                view.build()?;
            }
            return Ok(Report::new(
                format!("{} is a valid settings file", name(path)),
                to_value(&config).unwrap_or_default(),
            ));
        }
        let config = Config { piv: preset(self.preset), ..Config::default() };
        let json = to_value(&config).unwrap_or_default();
        match &self.output {
            None => Ok(Report::new(config.to_toml(), json)),
            Some(path) => {
                may_write([path.as_path()], self.force)?;
                config.write(path)?;
                Ok(Report::new(format!("wrote {}", name(path)), json))
            }
        }
    }
}

#[derive(clap::Args)]
pub struct Suggest {
    /// First image
    first: PathBuf,
    /// Second image
    second: PathBuf,
    /// Write the suggested settings to this file
    #[arg(long, short, value_name = "FILE")]
    output: Option<PathBuf>,
    /// Replace an existing file
    #[arg(long)]
    force: bool,
}

impl Suggest {
    pub fn run(&self) -> Result<Report, Failure> {
        if let Some(path) = &self.output {
            may_write([path.as_path()], self.force)?;
        }
        let found = suggest(&read_image(&self.first)?, &read_image(&self.second)?)?;
        let passes: Vec<String> = found.settings.passes.iter().map(|p| format!("{}:{}", p.window, p.step)).collect();
        let mut text = format!(
            "particles per px      {:.4}\nparticle diameter     {:.1} px\nlargest displacement  {:.1} px\nwindows               {}\n",
            found.density,
            found.particle_diameter,
            found.largest_displacement,
            passes.join(",")
        );
        for note in &found.notes {
            text += &format!("note: {note}\n");
        }
        let json = json!({
            "density": found.density,
            "particle_diameter": found.particle_diameter,
            "largest_displacement": found.largest_displacement,
            "notes": found.notes,
            "settings": found.settings,
        });
        if let Some(path) = &self.output {
            Config { piv: found.settings, ..Config::default() }.write(path)?;
            text += &format!("wrote {}\n", name(path));
        }
        Ok(Report::new(text, json))
    }
}
