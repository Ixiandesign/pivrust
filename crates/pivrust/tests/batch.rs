use std::path::{Path, PathBuf};
use std::sync::atomic::{AtomicBool, Ordering};

use pivrust::batch::{run, Frames, Pairing};
use pivrust::config::{Config, Method, Rectify};
use pivrust::io::{write_image, Depth};
use pivrust::piv::Pass;
use pivrust::preprocess::Step;
use pivrust::synthetic::{flow, Scene};
use pivrust::{Error, Image, Mask, Status};

fn folder(name: &str) -> PathBuf {
    let path = std::env::temp_dir().join(format!("pivrust-batch-{}-{name}", std::process::id()));
    let _ = std::fs::remove_dir_all(&path);
    std::fs::create_dir_all(&path).unwrap();
    path
}

/// Images numbered without leading zeros, in which everything moves by (2, 1) px from each to the next.
fn recording(name: &str, count: usize) -> PathBuf {
    let place = folder(name);
    let scene = Scene { width: 128, height: 96, ..Scene::default() };
    let mut random = pivrust::numerics::random::Random::new(1);
    let particles: Vec<(f64, f64)> =
        (0..600).map(|_| (random.uniform() * 180.0 - 40.0, random.uniform() * 140.0 - 30.0)).collect();
    for k in 0..count {
        let moved: Vec<(f64, f64)> = particles.iter().map(|(x, y)| (x + 2.0 * k as f64, y + k as f64)).collect();
        let (image, _) = scene.render_particles(&moved, flow::uniform(0.0, 0.0));
        write_image(&place.join(format!("im{}.png", k + 1)), &image, Depth::Eight).unwrap();
    }
    place
}

fn mean(values: &[f64]) -> f64 {
    let used: Vec<f64> = values.iter().copied().filter(|v| !v.is_nan()).collect();
    used.iter().sum::<f64>() / used.len() as f64
}

#[test]
fn files_are_taken_in_natural_order() {
    let place = recording("order", 11);
    std::fs::write(place.join("notes.txt"), "not an image").unwrap();
    let frames = Frames::open(&[place]).unwrap();
    let names: Vec<&str> = (0..frames.len()).map(|k| frames.name(k)).collect();
    assert_eq!(names.len(), 11);
    assert_eq!((names[1], names[9], names[10]), ("im2", "im10", "im11"));
}

#[test]
fn images_are_paired_as_asked() {
    assert_eq!(Pairing::Pairs.pairs(5), [(0, 1), (2, 3)]);
    assert_eq!(Pairing::Successive.pairs(4), [(0, 1), (1, 2), (2, 3)]);
    assert_eq!(Pairing::Reference.pairs(4), [(0, 1), (0, 2), (0, 3)]);
    assert_eq!(Pairing::Skip(2).pairs(4), [(0, 2), (1, 3)]);
    assert!(Pairing::Successive.pairs(1).is_empty());
}

#[test]
fn a_run_delivers_every_pair_in_order() {
    let frames = Frames::open(&[recording("run", 6)]).unwrap();
    let config = Config { pairing: Pairing::Successive, ..Config::default() };
    let mut seen = Vec::new();
    run(&config, &frames, &AtomicBool::new(false), |result| {
        seen.push(result.number);
        assert!((mean(&result.field.u) - 2.0).abs() < 0.05 && (mean(&result.field.v) - 1.0).abs() < 0.05);
        Ok(())
    })
    .unwrap();
    assert_eq!(seen, [0, 1, 2, 3, 4]);
}

#[test]
fn an_ensemble_gives_one_field() {
    let frames = Frames::open(&[recording("ensemble", 6)]).unwrap();
    let config = Config { method: Method::Ensemble, pairing: Pairing::Pairs, ..Config::default() };
    let mut fields = Vec::new();
    run(&config, &frames, &AtomicBool::new(false), |r| {
        fields.push(r.field);
        Ok(())
    })
    .unwrap();
    assert_eq!(fields.len(), 1);
    assert!((mean(&fields[0].u) - 2.0).abs() < 0.03);
}

#[test]
fn a_run_can_be_stopped() {
    let frames = Frames::open(&[recording("stop", 40)]).unwrap();
    let config = Config { pairing: Pairing::Successive, ..Config::default() };
    let stop = AtomicBool::new(false);
    let mut count = 0;
    let end = run(&config, &frames, &stop, |_| {
        count += 1;
        stop.store(true, Ordering::Relaxed);
        Ok(())
    });
    assert!(matches!(end, Err(Error::Cancelled)) && count < 39);
}

#[test]
fn a_config_survives_a_round_trip_and_names_mistakes() {
    let config = Config {
        preprocess: vec![Step::HighPass { sigma: 8.0 }, Step::Clahe { tile: 64, clip: 0.01 }],
        ..Config::default()
    };
    let text = config.to_toml();
    assert_eq!(Config::from_toml(&text).unwrap(), config);
    assert_eq!(Config::from_toml("").unwrap(), Config::default());
    let wrong = Config::from_toml("[piv]\nwindow = 32\n").unwrap_err().to_string();
    assert!(wrong.contains("window"), "{wrong}");
    let short = Config::from_toml(
        "method = \"optical_flow\"\npairing = { skip = 3 }\n[[piv.passes]]\nwindow = 48\nstep = 24\n",
    )
    .unwrap();
    assert_eq!((short.method, short.pairing, short.piv.passes.len()), (Method::OpticalFlow, Pairing::Skip(3), 1));
}

#[test]
fn a_recipe_gives_one_number_for_square_windows_and_two_for_others() {
    let read = |lines: &str| Config::from_toml(&format!("[[piv.passes]]\n{lines}\n"));
    let mut config = read("window = [64, 16]\nstep = [32, 8]").unwrap();
    assert_eq!(config.piv.passes, [Pass::new((64, 16), (32, 8))]);
    assert_eq!(read("window = [64, 16]\nstep = 8").unwrap().piv.passes, [Pass::new((64, 16), 8)]);
    config.piv.passes.push(Pass::new(32, 16));
    let text = config.to_toml();
    assert_eq!(Config::from_toml(&text).unwrap(), config);
    assert!(text.contains("window = 32\nstep = 16"), "{text}");
    for wrong in ["window = [64]\nstep = 8", "window = \"64\"\nstep = 8", "window = -8\nstep = 8"] {
        assert!(read(wrong).is_err(), "{wrong}");
    }
}

#[test]
fn mask_calibration_and_repair_are_applied() {
    let frames = Frames::open(&[recording("mask", 2)]).unwrap();
    let mut config = Config::default();
    config.mask.polygons = vec![vec![(-1.0, -1.0), (50.0, -1.0), (50.0, 200.0), (-1.0, 200.0)]];
    config.calibration.length_per_px = 0.5;
    config.calibration.length_unit = "mm".into();
    config.repair.fill_gaps = true;
    run(&config, &frames, &AtomicBool::new(false), |r| {
        assert_eq!(r.field.status[0], Status::Masked);
        assert!((mean(&r.field.u) - 1.0).abs() < 0.03, "{}", mean(&r.field.u));
        assert_eq!(r.field.units.velocity, "mm/pair");
        Ok(())
    })
    .unwrap();
}

#[test]
fn a_mask_can_come_from_an_image() {
    let place = folder("maskfile");
    write_image(&place.join("mask.png"), &Image::from_fn(10, 6, |x, _| if x < 4 { 1.0 } else { 0.0 }), Depth::Eight)
        .unwrap();
    let mut config = Config::default();
    config.mask.image = Some(place.join("mask.png"));
    let mask = config.mask.build(10, 6).unwrap().unwrap();
    assert_eq!(mask, Mask::from_fn(10, 6, |x, _| x < 4));
    assert!(matches!(config.mask.build(9, 6), Err(Error::Size(_))));
    assert!(Config::default().mask.build(10, 6).unwrap().is_none());
}

#[test]
fn a_view_can_be_rectified_first() {
    let frames = Frames::open(&[recording("rectify", 2)]).unwrap();
    // twice as large and shifted: 1 px of the recording becomes 2 px
    let points = [(0.0, 0.0), (100.0, 0.0), (100.0, 80.0), (0.0, 80.0)].map(|(x, y)| [x, y, 2.0 * x, 2.0 * y]).to_vec();
    let config = Config {
        rectify: Some(Rectify { points, width: 240, height: 180, ..Rectify::default() }),
        ..Config::default()
    };
    run(&config, &frames, &AtomicBool::new(false), |r| {
        assert!((mean(&r.field.u) - 4.0).abs() < 0.08, "{}", mean(&r.field.u));
        Ok(())
    })
    .unwrap();
}

#[test]
fn nothing_to_do_is_an_error() {
    assert!(Frames::open(&[folder("empty")]).is_err());
    assert!(matches!(Frames::open(&[Path::new("does/not/exist.png").into()]), Err(Error::Io { .. })));
    let frames = Frames::open(&[recording("one", 1)]).unwrap();
    assert!(matches!(run(&Config::default(), &frames, &AtomicBool::new(false), |_| Ok(())), Err(Error::Size(_))));
}
