//! Runs pivrust on synthetic images and on open datasets, compares the results with what is known, and writes
//! `docs/validation.md`. See the README of this package.

mod cases;
mod chart;
mod data;
mod measure;
mod others;
mod report;

use cases::{challenge, jet, pivlab2021, synthetic, vsj};
use data::Store;
use report::{markdown, Block, Section};
use std::error::Error;
use std::path::{Path, PathBuf};
use std::process::ExitCode;

const HELP: &str = "\
Checks pivrust on synthetic images and open datasets.

Usage: pivrust-validation [OPTIONS] [STUDY]...

Without a study, runs all of them and writes the report. With studies, prints theirs.

Options:
      --data <FOLDER>  Where downloads are kept [default: data]
      --out <FOLDER>   Where validation.md and charts/ are written [default: docs]
      --list           List the studies
  -h, --help           Print help

Exit code 1 if a limit is broken.";

type Study = fn(&Store) -> Result<Section, Box<dyn Error>>;

const STUDIES: [(&str, Study); 12] = [
    ("disc", challenge::case_f),
    ("resolution", challenge::case_a4),
    ("standard", vsj::all),
    ("jet", jet::all),
    ("checks", vsj::checks),
    ("subpixel", |_| synthetic::subpixel()),
    ("diameter", |_| synthetic::diameter()),
    ("particles", |_| synthetic::particles()),
    ("robustness", pivlab2021::robustness),
    ("ensemble", pivlab2021::ensemble),
    ("uncertainty", |_| synthetic::uncertainty()),
    ("optical-flow", |_| synthetic::optical_flow()),
];

fn main() -> ExitCode {
    match run(std::env::args().skip(1).collect()) {
        Ok(true) => ExitCode::SUCCESS,
        Ok(false) => ExitCode::FAILURE,
        Err(e) => {
            eprintln!("error: {e}");
            ExitCode::from(2)
        }
    }
}

fn run(arguments: Vec<String>) -> Result<bool, Box<dyn Error>> {
    let root = Path::new(env!("CARGO_MANIFEST_DIR")).join("../..");
    let (mut data, mut out, mut names) = (root.join("data"), root.join("docs"), Vec::new());
    let mut rest = arguments.into_iter();
    while let Some(argument) = rest.next() {
        let mut folder = || rest.next().map(PathBuf::from).ok_or(format!("{argument} needs a folder"));
        match argument.as_str() {
            "-h" | "--help" => {
                println!("{HELP}");
                return Ok(true);
            }
            "--list" => {
                STUDIES.iter().for_each(|s| println!("{}", s.0));
                return Ok(true);
            }
            "--data" => data = folder()?,
            "--out" => out = folder()?,
            name if STUDIES.iter().any(|s| s.0 == name) => names.push(argument),
            other => return Err(format!("there is no study or option {other}; see --help").into()),
        }
    }
    let store = Store { folder: data };
    let mut sections = Vec::new();
    for (name, study) in STUDIES.iter().filter(|s| names.is_empty() || names.iter().any(|n| n == s.0)) {
        let start = std::time::Instant::now();
        sections.push(study(&store).map_err(|e| format!("{name}: {e}"))?);
        eprintln!("{name}: {:.1} s", start.elapsed().as_secs_f64());
    }
    let broken = sections.iter().flat_map(|s| &s.checks).filter(|c| !c.kept()).count();
    if names.is_empty() {
        write(&out, &sections)?;
        eprintln!("wrote {}", out.join("validation.md").display());
    } else {
        println!("{}", markdown("", &sections, ""));
    }
    if broken > 0 {
        eprintln!("{broken} limit(s) broken");
    }
    Ok(broken == 0)
}

fn write(out: &Path, sections: &[Section]) -> Result<(), Box<dyn Error>> {
    let charts = out.join("charts");
    std::fs::create_dir_all(&charts)?;
    for section in sections {
        for block in &section.blocks {
            if let Block::Chart(name, _, chart) = block {
                std::fs::write(charts.join(format!("{name}.svg")), chart.svg())?;
            }
        }
    }
    let text = markdown(include_str!("intro.md"), sections, include_str!("references.md"));
    std::fs::write(out.join("validation.md"), text)?;
    Ok(())
}
