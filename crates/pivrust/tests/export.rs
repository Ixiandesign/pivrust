use std::path::{Path, PathBuf};

use pivrust::batch::{Frames, Pairing};
use pivrust::config::{Config, Method};
use pivrust::derive::Quantity;
use pivrust::export::{names, write_averages, Export};
use pivrust::io::{read_field, write_image, Depth};
use pivrust::statistics::Statistics;
use pivrust::{Image, VectorField};

fn folder(name: &str) -> PathBuf {
    let path = Path::new(env!("CARGO_TARGET_TMPDIR")).join(name);
    let _ = std::fs::remove_dir_all(&path);
    std::fs::create_dir_all(&path).unwrap();
    path
}

fn field() -> VectorField {
    let axis = |n: usize| (0..n).map(|k| 16.0 * k as f64).collect::<Vec<f64>>();
    VectorField::from_fn(axis(8), axis(6), |x, y| (0.1 * y, -0.1 * x))
}

#[test]
fn results_are_written_in_every_wanted_form() {
    let here = folder("export");
    let export = Export {
        formats: vec!["csv".into(), "npz".into(), "svg".into()],
        quantities: vec![Quantity::Vorticity, Quantity::U],
        ..Export::default()
    };
    let files = export.files(&here, "a");
    export.write(&files, &field()).unwrap();
    assert_eq!(files, [here.join("a.csv"), here.join("a.npz"), here.join("a.svg")]);
    let table = std::fs::read_to_string(&files[0]).unwrap();
    let again = read_field(&files[0]).unwrap();
    assert_eq!((again.u, again.v), (field().u, field().v));
    assert_eq!((table.matches("vorticity").count(), table.lines().last().unwrap().split(',').count()), (1, 9));
    let plot = std::fs::read_to_string(&files[2]).unwrap();
    assert!(plot.contains("vorticity [1/pair]"), "the first quantity colours the plot");
    let wrong = Export { formats: vec!["xyz".into()], ..Export::default() };
    assert!(wrong.write(&wrong.files(&here, "a"), &field()).is_err());
}

#[test]
fn results_are_named_after_their_images() {
    let here = folder("names");
    for name in ["x1", "x2", "x3", "x4"] {
        write_image(&here.join(format!("{name}.png")), &Image::from_fn(16, 16, |_, _| 0.5), Depth::Eight).unwrap();
    }
    let frames = Frames::open(&[here]).unwrap();
    let of = |config: &Config| names(config, &frames);
    assert_eq!(of(&Config::default()), ["0001_x1", "0002_x3"]);
    assert_eq!(of(&Config { pairing: Pairing::Reference, ..Config::default() }), ["0001_x2", "0002_x3", "0003_x4"]);
    assert_eq!(of(&Config { method: Method::Ensemble, ..Config::default() }), ["ensemble"]);
}

#[test]
fn averages_bring_their_turbulence() {
    let path = folder("averages").join("mean.csv");
    let mut statistics = Statistics::default();
    statistics.add(&field()).unwrap();
    statistics.add(&field()).unwrap();
    write_averages(&path, &statistics.finish(1).unwrap()).unwrap();
    let table = std::fs::read_to_string(path).unwrap();
    assert!(["uu", "uv", "kinetic_energy", "turbulence_intensity", "count"].iter().all(|n| table.contains(n)));
}
