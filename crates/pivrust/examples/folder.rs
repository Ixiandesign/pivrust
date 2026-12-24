//! A whole folder with the settings of the command line and the app.
//!
//! cargo run --release --example folder -- images settings.toml results
//!
//! `pivrust config -o settings.toml` writes such a file, and the app saves one with "Settings file".

use std::path::{Path, PathBuf};
use std::sync::atomic::AtomicBool;

use pivrust::batch::{run, Frames};
use pivrust::config::Config;
use pivrust::export::Export;

fn main() -> Result<(), Box<dyn std::error::Error>> {
    let arguments: Vec<String> = std::env::args().skip(1).collect();
    let [images, settings, results] = arguments.as_slice() else {
        return Err("usage: folder IMAGES SETTINGS RESULTS".into());
    };

    let mut paths: Vec<PathBuf> = std::fs::read_dir(images)?.map(|e| e.map(|e| e.path())).collect::<Result<_, _>>()?;
    paths.sort(); // `batch::natural_order` puts img2 before img10
    let frames = Frames::open(&paths)?;
    let config = Config::read(Path::new(settings))?;
    let export = Export { formats: vec!["csv".into(), "svg".into()], ..Export::default() };
    std::fs::create_dir_all(results)?;

    // set to true from another thread to stop early
    let cancel = AtomicBool::new(false);
    run(&config, &frames, &cancel, |result| {
        println!("{} and {}: {:.1} % valid", result.names.0, result.names.1, 100.0 * result.field.valid_share());
        let files = export.files(Path::new(results), &format!("{:04}", result.number + 1));
        export.write(&files, &result.field)
    })?;
    Ok(())
}
