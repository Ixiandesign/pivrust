//! The optical-flow solver against PIVlab's MATLAB code on synthetic textures shifted by a known amount.
//! The files hold a JSON line `[[name, rows, cols], ...]` followed by the arrays as little-endian doubles.
use pivrust::wofv::image::Evaluator;
use pivrust::wofv::solver::run_main;
use std::collections::HashMap;

fn load(name: &str) -> HashMap<String, Vec<f64>> {
    let bytes = std::fs::read(std::path::Path::new(env!("CARGO_MANIFEST_DIR")).join("tests/data").join(name)).unwrap();
    let split = bytes.iter().position(|&b| b == b'\n').unwrap();
    let header = std::str::from_utf8(&bytes[..split]).unwrap();
    let mut data = bytes[split + 1..].chunks_exact(8).map(|b| f64::from_le_bytes(b.try_into().unwrap()));
    header
        .trim_matches(['[', ']'])
        .split("], [")
        .map(|entry| {
            let parts: Vec<&str> = entry.split(", ").collect();
            let size = parts[1].parse::<usize>().unwrap() * parts[2].parse::<usize>().unwrap();
            (parts[0].trim_matches('"').to_string(), data.by_ref().take(size).collect())
        })
        .collect()
}

fn check(name: &str) {
    let g = load(name);
    let (rows, cols) = (121, 131);
    let scaled = |key: &str| -> Vec<f64> { g[key].iter().map(|v| v / 255.0).collect() };
    let mask: Vec<bool> = g.get("mask").map_or(vec![false; rows * cols], |m| m.iter().map(|&v| v != 0.0).collect());
    let roi: Vec<usize> = g["roirect"].iter().map(|&v| v as usize).collect();
    let out = run_main(
        &scaled("I0"),
        &scaled("I1"),
        &mask,
        rows,
        cols,
        (roi[0], roi[1], roi[2], roi[3]),
        g["eta"][0],
        &vec![1.0; roi[2] * roi[3]],
        roi[2],
        None,
        g["levels"][0] as usize,
        g["M"][0] as usize,
        false,
        Evaluator::Cells,
    )
    .unwrap();
    for (ours, theirs) in [(&out.u, &g["vHorz"]), (&out.v, &g["vVert"])] {
        assert_eq!(ours.len(), theirs.len());
        for (a, b) in ours.iter().zip(theirs) {
            assert!((a.is_nan() && b.is_nan()) || (a - b).abs() < 5e-6, "{a} instead of {b}");
        }
    }
}

#[test]
fn open_region_agrees_with_matlab() {
    check("wofv_driver_open.f64");
}

#[test]
fn masked_region_agrees_with_matlab() {
    check("wofv_driver_masked.f64");
}
