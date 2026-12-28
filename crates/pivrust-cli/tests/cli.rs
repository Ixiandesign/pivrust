//! Runs the program as a user would.

use std::path::{Path, PathBuf};
use std::process::{Command, Output};

use pivrust::io::read_field;
use pivrust::Status;
use serde_json::Value;

/// A fresh folder for one test.
fn folder(name: &str) -> PathBuf {
    let path = Path::new(env!("CARGO_TARGET_TMPDIR")).join(name);
    let _ = std::fs::remove_dir_all(&path);
    std::fs::create_dir_all(&path).unwrap();
    path
}

fn pivrust(folder: &Path, line: &str) -> Output {
    let args = line.split_whitespace();
    Command::new(env!("CARGO_BIN_EXE_pivrust")).args(args).current_dir(folder).output().unwrap()
}

fn text(bytes: &[u8]) -> String {
    String::from_utf8_lossy(bytes).into_owned()
}

/// Run and expect success; the standard output.
fn ok(folder: &Path, line: &str) -> String {
    let out = pivrust(folder, line);
    assert!(out.status.success(), "{line}\n{}{}", text(&out.stdout), text(&out.stderr));
    text(&out.stdout)
}

fn json(folder: &Path, line: &str) -> Value {
    let out = ok(folder, &format!("{line} --json"));
    serde_json::from_str(&out).unwrap_or_else(|e| panic!("{line}: {e}\n{out}"))
}

/// Run and expect this exit code; the standard error.
fn fails(folder: &Path, line: &str, code: i32) -> String {
    let out = pivrust(folder, line);
    assert_eq!(out.status.code(), Some(code), "{line}\n{}{}", text(&out.stdout), text(&out.stderr));
    text(&out.stderr)
}

fn number(value: &Value, key: &str) -> f64 {
    value[key].as_f64().unwrap_or_else(|| panic!("{key} in {value}"))
}

/// Images of a uniform flow of (3.4, -1.7) px.
fn uniform(name: &str, pairs: usize) -> PathBuf {
    let here = folder(name);
    ok(&here, &format!("synth -o images --flow uniform=3.4:-1.7 --size 192x128 --pairs {pairs}"));
    here
}

#[test]
fn from_images_to_a_field_and_a_comparison_with_the_truth() {
    let here = uniform("chain", 1);
    let run = json(&here, "run images/image_0001_a.png images/image_0001_b.png -o out");
    let result = &run["results"][0];
    assert_eq!((result["first"].as_str(), run["results"].as_array().unwrap().len()), (Some("image_0001_a"), 1));
    assert!(number(result, "measured") > 0.95);
    let file = result["files"][0].as_str().unwrap();
    let field = read_field(&here.join(file)).unwrap();
    assert!((field.u[10] - 3.4).abs() < 0.1 && (field.v[10] + 1.7).abs() < 0.1);
    let compared = json(&here, &format!("compare {file} images/truth.csv"));
    assert!(number(&compared, "rms_u") < 0.05 && number(&compared, "bias_v").abs() < 0.02);
}

#[test]
fn a_run_can_be_repeated_from_its_settings_file() {
    let here = uniform("repeat", 1);
    let first = json(
        &here,
        "run images -o one --windows 48:24,24:12 --scale 0.02 --unit mm --interval 0.001 --time-unit s --y-up --fill",
    );
    json(&here, "run images -o two --config one/settings.toml");
    let name = Path::new(first["results"][0]["files"][0].as_str().unwrap()).file_name().unwrap().to_owned();
    let read = |f: &str| std::fs::read(here.join(f).join(&name)).unwrap();
    assert_eq!(read("one"), read("two"));
    let field = read_field(&here.join("one").join(&name)).unwrap();
    assert_eq!((field.units.length.as_str(), field.units.velocity.as_str()), ("mm", "mm/s"));
    assert!((field.u[10] - 68.0).abs() < 2.0 && (field.v[10] - 34.0).abs() < 2.0);
    let report: Value = serde_json::from_slice(&std::fs::read(here.join("one/run.json")).unwrap()).unwrap();
    assert_eq!(report["version"], env!("CARGO_PKG_VERSION"));
    assert_eq!(report["results"], first["results"]);
}

#[test]
fn a_run_writes_all_formats_quantities_plots_and_the_mean() {
    let here = uniform("formats", 3);
    let run = json(&here, "run images -o out -f csv,npz,mat,vtk,nc,json,dat -q vorticity,speed --plot png --average");
    let results = run["results"].as_array().unwrap();
    assert_eq!(results.len(), 3);
    let files = results[2]["files"].as_array().unwrap();
    assert_eq!(files.len(), 8);
    assert!(files.iter().all(|f| here.join(f.as_str().unwrap()).metadata().unwrap().len() > 100));
    let csv = std::fs::read_to_string(here.join(files[0].as_str().unwrap())).unwrap();
    assert!(csv.contains("vorticity") && csv.contains("speed"));
    let mean = std::fs::read_to_string(here.join(run["mean"].as_str().unwrap())).unwrap();
    assert!(mean.contains("uu") && mean.contains("turbulence_intensity"));
}

#[test]
fn ensemble_and_optical_flow_are_methods_of_a_run() {
    let here = uniform("methods", 4);
    let ensemble = json(&here, "run images -o e --method ensemble");
    assert_eq!(ensemble["results"].as_array().unwrap().len(), 1);
    let flow = json(&here, "run images/image_0001_a.png images/image_0001_b.png -o f --method optical-flow");
    let field = read_field(&here.join(flow["results"][0]["files"][0].as_str().unwrap())).unwrap();
    assert!((field.u[field.len() / 2] - 3.4).abs() < 0.1);
}

#[test]
fn patterns_are_expanded_and_pairings_chosen() {
    let here = uniform("patterns", 3);
    assert_eq!(json(&here, "run images/*_a.png -o out --pairing successive")["results"].as_array().unwrap().len(), 2);
    assert_eq!(json(&here, "run images/*_a.png -o skip --pairing skip=2")["results"].as_array().unwrap().len(), 1);
}

#[test]
fn results_are_not_overwritten_without_being_asked() {
    let here = uniform("overwrite", 1);
    ok(&here, "run images -o out");
    assert!(fails(&here, "run images -o out", 1).contains("--force"));
    ok(&here, "run images -o out --force");
    ok(&here, "config -o settings.toml");
    assert!(fails(&here, "config -o settings.toml", 1).contains("--force"));
}

#[test]
fn inputs_of_the_same_name_do_not_replace_each_other() {
    let here = uniform("same_name", 1);
    for (folder, image) in [("a", "image_0001_a.png"), ("b", "image_0001_b.png")] {
        std::fs::create_dir(here.join(folder)).unwrap();
        std::fs::copy(here.join("images").join(image), here.join(folder).join("i.png")).unwrap();
        std::fs::copy(here.join("images/truth.csv"), here.join(folder).join("f.csv")).unwrap();
    }
    for line in
        ["clean a/f.csv b/f.csv -o out", "derive a/f.csv b/f.csv -o out -q speed", "preprocess a/i.png b/i.png -o out"]
    {
        for force in ["", " --force"] {
            assert!(fails(&here, &format!("{line}{force}"), 2).contains("would both be written"), "{line}{force}");
        }
    }
    assert!(!here.join("out").exists());
}

#[test]
fn mistakes_are_explained() {
    let here = uniform("mistakes", 1);
    assert!(fails(&here, "run missing.png other.png -o out", 1).contains("missing.png"));
    assert!(fails(&here, "run nothing/*.png -o out", 1).contains("nothing/*.png"));
    assert!(fails(&here, "run images -o out --windows 30:0", 2).contains("window"));
    assert!(fails(&here, "run images -o out --windows abc", 2).contains("64:32"));
    assert!(fails(&here, "run images -o out -f xyz", 2).contains("csv"));
    std::fs::write(here.join("bad.toml"), "[piv]\nwindws = 3\n").unwrap();
    assert!(fails(&here, "run images -o out --config bad.toml", 2).contains("windws"));
    let error: Value = serde_json::from_str(&fails(&here, "info missing.csv --json", 1)).unwrap();
    assert!(error["error"].as_str().unwrap().contains("missing.csv"));
    assert!(!here.join("out").exists(), "a run that cannot start leaves nothing behind");
}

#[test]
fn wrong_usage_is_json_for_a_program_that_asked_for_it() {
    let here = folder("usage");
    for line in ["run images --jsn --json", "--json run", "--json runn images", "synth --json --pairs many"] {
        let error: Value = serde_json::from_str(&fails(&here, line, 2)).unwrap_or_else(|e| panic!("{line}: {e}"));
        assert_eq!(error["code"], 2, "{line}");
        assert!(!error["error"].as_str().unwrap().starts_with("error"), "{line}: {error}");
    }
    let error: Value = serde_json::from_str(&fails(&here, "run images --jsn --json", 2)).unwrap();
    assert!(error["error"].as_str().unwrap().contains("--jsn"), "{error}");
    // people still get text, and help is no error
    assert!(fails(&here, "run images --jsn", 2).starts_with("error:"));
    assert!(ok(&here, "run --help --json").contains("Usage"));
}

#[test]
fn suggested_settings_can_be_used_as_a_file() {
    let here = uniform("suggest", 1);
    let found = json(&here, "suggest images/image_0001_a.png images/image_0001_b.png -o settings.toml");
    assert!((number(&found, "largest_displacement") - 3.8).abs() < 0.5);
    ok(&here, "run images -o out --config settings.toml");
    ok(&here, "config --check settings.toml");
}

#[test]
fn settings_files_start_from_a_preset() {
    let here = folder("presets");
    assert!(ok(&here, "config").contains("[[piv.passes]]"));
    assert_ne!(ok(&here, "config --preset fast"), ok(&here, "config --preset accurate"));
}

#[test]
fn images_are_prepared() {
    let here = uniform("prepare", 2);
    let done = json(
        &here,
        "preprocess images -o clean --background minimum --step high-pass=15 --step clahe=64:0.02 --step median=3",
    );
    assert_eq!(done["files"].as_array().unwrap().len(), 4);
    let image = pivrust::io::read_image(&here.join("clean/image_0002_b.png")).unwrap();
    assert_eq!((image.width(), image.height()), (192, 128));
    assert!(fails(&here, "preprocess images -o x --step sparkle", 2).contains("clahe"));
}

#[test]
fn a_saved_field_can_be_cleaned_derived_and_averaged() {
    let here = folder("fields");
    let axis = |n: usize| (0..n).map(|k| 16.0 * k as f64).collect::<Vec<f64>>();
    let mut f = pivrust::VectorField::from_fn(axis(12), axis(9), |x, y| (0.02 * y, -0.02 * x));
    f.u[40] += 5.0;
    pivrust::io::write_field(&here.join("f.csv"), &f, &[]).unwrap();
    let cleaned = json(&here, "clean f.csv -o g.csv --median 2 --fill");
    assert_eq!((number(&cleaned["results"][0], "rejected"), number(&cleaned["results"][0], "replaced")), (0.0, 1.0));
    let g = read_field(&here.join("g.csv")).unwrap();
    assert_eq!(g.status[40], Status::Replaced);
    assert!((g.u[40] - (f.u[40] - 5.0)).abs() < 1e-6);
    ok(&here, "derive g.csv -o h.csv -q vorticity");
    assert!(std::fs::read_to_string(here.join("h.csv")).unwrap().contains("-0.04"));
    let mean = json(&here, "stats f.csv g.csv -o mean.csv");
    assert_eq!(number(&mean, "fields"), 2.0);
    let average = read_field(&here.join("mean.csv")).unwrap();
    assert!((average.u[41] - f.u[41]).abs() < 1e-6);
    assert!((average.u[40] - f.u[40]).abs() < 1e-6, "a vector that was filled in is no measurement");
}

#[test]
fn values_are_extracted() {
    let here = folder("extract");
    let axis = |n: usize| (0..n).map(|k| k as f64).collect::<Vec<f64>>();
    let f = pivrust::VectorField::from_fn(axis(41), axis(41), |x, y| (20.0 - y, x - 20.0));
    pivrust::io::write_field(&here.join("f.csv"), &f, &[]).unwrap();
    let around = json(&here, "extract circulation f.csv --points 10,10 30,10 30,30 10,30");
    assert!((number(&around, "value").abs() - 800.0).abs() < 1.0);
    assert!(number(&json(&here, "extract flux f.csv --points 20,0 20,40"), "value").abs() < 1e-9);
    let region = json(&here, "extract region f.csv --points 10,10 30,10 30,30 10,30 -q vorticity");
    assert!((number(&region, "mean").abs() - 2.0).abs() < 1e-9);
    let profile = ok(&here, "extract profile f.csv --points 20,0 20,40 --spacing 10");
    assert_eq!(profile.lines().count(), 6);
    assert!(profile.starts_with("distance,x,y,u,v,tangential,normal"));
    ok(&here, "extract streamline f.csv --start 30,20 -o line.csv");
    let line = std::fs::read_to_string(here.join("line.csv")).unwrap();
    assert!(line.lines().skip(1).all(|l| {
        let p: Vec<f64> = l.split(',').map(|v| v.parse().unwrap()).collect();
        ((p[0] - 20.0).hypot(p[1] - 20.0) - 10.0).abs() < 0.1
    }));
}

#[test]
fn fields_are_converted_and_plotted() {
    let here = uniform("convert", 1);
    ok(&here, "run images -o out");
    let field = std::fs::read_dir(here.join("out")).unwrap().find_map(|e| {
        let p = e.unwrap().path();
        (p.extension()? == "csv").then(|| format!("out/{}", p.file_name().unwrap().to_string_lossy()))
    });
    let field = field.unwrap();
    ok(&here, &format!("convert {field} -o scaled.npz --scale 0.5 --unit um --interval 2 --time-unit us"));
    assert!(here.join("scaled.npz").exists());
    ok(&here, &format!("plot {field} -o plot.svg -q speed --title Test"));
    ok(&here, &format!("plot {field} -o plot.png --image images/image_0001_a.png --width 500"));
    assert!(std::fs::read_to_string(here.join("plot.svg")).unwrap().contains("speed [px/pair]"));
    let plot = pivrust::io::read_image(&here.join("plot.png")).unwrap();
    assert_eq!(plot.width(), 500);
}

#[test]
fn files_describe_themselves() {
    let here = uniform("info", 1);
    let info = json(&here, "info images/image_0001_a.png images/truth.csv");
    assert_eq!((number(&info[0], "width"), number(&info[0], "height")), (192.0, 128.0));
    assert_eq!(info[1]["kind"], "field");
    assert!((number(&info[1], "mean_u") - 3.4).abs() < 1e-9);
}

#[test]
fn a_dry_run_shows_the_plan_only() {
    let here = uniform("dry", 2);
    let plan = json(&here, "run images -o out --dry-run");
    assert_eq!(plan["pairs"].as_array().unwrap().len(), 2);
    assert!(!here.join("out").exists());
}
