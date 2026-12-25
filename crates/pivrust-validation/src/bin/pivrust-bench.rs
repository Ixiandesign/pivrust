//! The runner of pivrust for the comparison in `benchmarks/`. It does what `benchmarks/tools/common.py` does for the
//! programs in Python.
//!
//!     pivrust-bench fields BENCH RESULTS [CASE...]
//!     pivrust-bench ensemble BENCH RESULTS CASE...
//!     pivrust-bench speed BENCH RESULTS

use pivrust::io::{read_image, write_field};
use pivrust::piv::{analyze, analyze_ensemble, Pass, Settings};
use pivrust::validate::fill_gaps;
use pivrust::{wofv, Image, VectorField};
use rayon::prelude::*;
use serde_json::{json, Value};
use std::error::Error;
use std::io::Write;
use std::path::{Path, PathBuf};
use std::time::Instant;

struct Case {
    name: String,
    folder: PathBuf,
    windows: Vec<usize>,
    pairs: usize,
}

fn cases(bench: &Path) -> Result<Vec<Case>, Box<dyn Error>> {
    let about: Value = serde_json::from_str(&std::fs::read_to_string(bench.join("cases.json"))?)?;
    let one = |(name, case): (&String, &Value)| -> Option<Case> {
        Some(Case {
            name: name.clone(),
            folder: bench.join(name),
            windows: case["windows"].as_array()?.iter().filter_map(|w| Some(w.as_u64()? as usize)).collect(),
            pairs: case["names"].as_array()?.len(),
        })
    };
    let all = about.as_object().ok_or("cases.json holds no cases")?.iter().map(one).collect::<Option<_>>();
    Ok(all.ok_or("a case in cases.json is not complete")?)
}

/// The three presets, and wavelet optical flow with its default settings.
const SETTINGS: [&str; 4] = ["fast", "default", "accurate", FLOW];
const FLOW: &str = "optical flow";

/// The presets as they are, with the windows of the case.
fn settings(name: &str, case: &Case) -> Settings {
    let preset = match name {
        "fast" => Settings::fast(),
        "accurate" => Settings::accurate(),
        _ => Settings::default(),
    };
    let mut passes: Vec<Pass> = case.windows.iter().map(|&w| Pass::new(w, w / 2)).collect();
    if name != "fast" {
        // these presets repeat the last pass themselves
        passes.dedup();
    }
    Settings { passes, ..preset }
}

fn image(case: &Case, k: usize, end: &str) -> Result<Image, pivrust::Error> {
    read_image(&case.folder.join(format!("B{:05}_{end}.tif", k + 1)))
}

fn measure(case: &Case, setting: &str, k: usize) -> Result<VectorField, pivrust::Error> {
    let (first, second) = (image(case, k, "A")?, image(case, k, "B")?);
    if setting == FLOW {
        let step = case.windows[case.windows.len() - 1] / 2;
        let settings = wofv::Settings { step, ..wofv::Settings::default() };
        return wofv::analyze(&first, &second, None, &settings);
    }
    let mut field = analyze(&first, &second, None, &settings(setting, case))?;
    fill_gaps(&mut field)?;
    Ok(field)
}

fn main() -> Result<(), Box<dyn Error>> {
    let args: Vec<String> = std::env::args().skip(1).collect();
    let [what, bench, results, chosen @ ..] = args.as_slice() else {
        return Err("name fields or speed, the folder of the images and that of the results".into());
    };
    let (cases, results) = (cases(Path::new(bench))?, Path::new(results));
    // ONLY="default;accurate" runs only these settings
    let only = std::env::var("ONLY").unwrap_or_default();
    let wants = |s: &&str| only.is_empty() || only.split(';').any(|o| o == *s);
    if what == "fields" {
        for setting in SETTINGS.into_iter().filter(wants) {
            let wanted = |c: &&Case| match setting {
                _ if !chosen.is_empty() => chosen.contains(&c.name),
                // the other program with optical flow would take days for the larger images
                FLOW => c.name.starts_with("cai") || c.name == "standard",
                _ => !["speed", "channel"].iter().any(|s| c.name.starts_with(s)),
            };
            for case in cases.iter().filter(wanted) {
                let folder = results.join("fields/pivrust").join(setting).join(&case.name);
                std::fs::create_dir_all(&folder)?;
                let start = Instant::now();
                (0..case.pairs).into_par_iter().try_for_each(|k| {
                    write_field(&folder.join(format!("{:05}.npz", k + 1)), &measure(case, setting, k)?, &[])
                })?;
                println!("pivrust {setting} {} {} pairs {:.1} s", case.name, case.pairs, start.elapsed().as_secs_f64());
            }
        }
        return Ok(());
    }
    if what == "ensemble" {
        let setting = "default";
        for case in cases.iter().filter(|c| chosen.contains(&c.name)) {
            let folder = results.join("ensemble/pivrust").join(setting).join(&case.name);
            std::fs::create_dir_all(&folder)?;
            let small =
                Case { windows: vec![64, 32, 16], name: String::new(), folder: PathBuf::new(), pairs: case.pairs };
            let start = Instant::now();
            let load = |k: usize| Ok((image(case, k, "A")?, image(case, k, "B")?));
            let field = analyze_ensemble(case.pairs, load, None, &settings(setting, &small))?;
            write_field(&folder.join("00001.npz"), &field, &[])?;
            println!(
                "pivrust {setting} {} ensemble of {} pairs {:.1} s",
                case.name,
                case.pairs,
                start.elapsed().as_secs_f64()
            );
        }
        return Ok(());
    }
    let mut out = std::fs::OpenOptions::new().create(true).append(true).open(results.join("speed.jsonl"))?;
    let all = std::thread::available_parallelism()?.get();
    let quick = std::env::var_os("QUICK").is_some();
    let more = SETTINGS.into_iter().filter(|s| *s != "default").map(|s| (s, all));
    for (setting, threads) in
        [1, 2, 4, 6, 10, all].map(|n| ("default", n)).into_iter().chain(more).filter(|(s, _)| wants(s))
    {
        let pool = rayon::ThreadPoolBuilder::new().num_threads(threads).build()?;
        let sizes: &[_] = if setting == FLOW {
            &[("256 px", "cai_SQG", 18)]
        } else {
            &[("1 MP", "speed_1mp", 48), ("4 MP", "channel_clean", 48)]
        };
        for &(label, name, count) in sizes {
            let count = match threads {
                _ if quick => 4,
                1 => 12,
                _ => count,
            };
            let case = cases.iter().find(|c| c.name == name).ok_or("the case is missing")?;
            let run = || -> Result<f64, pivrust::Error> {
                let start = Instant::now();
                pool.install(|| (0..count).into_par_iter().try_for_each(|k| measure(case, setting, k).map(|_| ())))?;
                Ok(start.elapsed().as_secs_f64())
            };
            // the first run does not count; one more if that takes more than a minute, else three
            let runs = if run()? > 60.0 { 1 } else { 3 };
            let times = (0..runs).map(|_| run()).collect::<Result<Vec<_>, _>>()?;
            let line = json!({"program": "pivrust", "setting": setting, "images": label, "threads": threads, "pairs": count, "seconds": times});
            writeln!(out, "{line}")?;
            let mut sorted = times.clone();
            sorted.sort_by(f64::total_cmp);
            println!(
                "pivrust {setting} {label} {threads} threads: {:.1} ms per pair",
                1000.0 * sorted[runs / 2] / count as f64
            );
        }
    }
    Ok(())
}
