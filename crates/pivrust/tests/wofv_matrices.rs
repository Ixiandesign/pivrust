//! The generated wavelet and difference matrices against the ones PIVlab ships (MIT licence), and against properties
//! they must have whatever their source.
use pivrust::wofv::matrices::{get, Matrices};

fn fixture(path: &std::path::Path) -> Vec<f64> {
    std::fs::read(path).unwrap().chunks_exact(8).map(|b| f64::from_le_bytes(b.try_into().unwrap())).collect()
}

fn compare(m: &Matrices, expected: &[f64]) {
    let size = m.n * m.n;
    let mut dense = vec![0.0; size];
    for i in 0..m.n {
        for k in m.dmat.indptr[i]..m.dmat.indptr[i + 1] {
            dense[i * m.n + m.dmat.indices[k]] = m.dmat.data[k];
        }
    }
    let parts = [&m.fw, &m.fw_inv, &m.ni[0], &m.ni[1], &m.ni[2], &m.ni[3], &m.ni[4], &dense];
    for (part, name) in
        parts.iter().zip(["Fw", "FwInv", "N0", "N1", "N2", "N3", "N4", "D"]).enumerate().map(|(k, (p, n))| ((k, p), n))
    {
        let (k, values) = part;
        let reference = &expected[k * size..(k + 1) * size];
        let scale = reference.iter().fold(0.0f64, |a, v| a.max(v.abs()));
        let worst = values.iter().zip(reference).fold(0.0f64, |a, (x, y)| a.max((x - y).abs()));
        // PIVlab takes the weights from an eigenvalue solver, here they come from a linear system: 1e-9 apart at order 4
        assert!(worst < 1e-8 * scale, "{name} of size {}: off by {worst:e} on a scale of {scale:e}", m.n);
    }
}

#[test]
fn match_the_matrices_of_pivlab() {
    let path = std::path::Path::new(env!("CARGO_MANIFEST_DIR")).join("tests/data/wofv_matrices_16.f64");
    compare(&get(16).unwrap(), &fixture(&path));
}

/// Larger sizes are not in the repository. Point `PIVRUST_WOFV_MATRICES` at a folder with `wofv_matrices_<n>.f64`.
#[test]
fn match_the_larger_matrices_when_available() {
    let Ok(folder) = std::env::var("PIVRUST_WOFV_MATRICES") else { return };
    for n in [32, 64, 128, 256] {
        compare(&get(n).unwrap(), &fixture(&std::path::Path::new(&folder).join(format!("wofv_matrices_{n}.f64"))));
    }
}

#[test]
fn transform_and_inverse_cancel() {
    let m = get(64).unwrap();
    for i in 0..64 {
        for j in 0..64 {
            let sum: f64 = (0..64).map(|k| m.fw[i * 64 + k] * m.fw_inv[k * 64 + j]).sum();
            assert!((sum - f64::from(u8::from(i == j))).abs() < 1e-10);
        }
    }
}

#[test]
fn difference_matrix_is_exact_for_a_parabola() {
    let m = get(32).unwrap();
    for i in 0..32 {
        let slope: f64 =
            (m.dmat.indptr[i]..m.dmat.indptr[i + 1]).map(|k| m.dmat.data[k] * (m.dmat.indices[k] as f64).powi(2)).sum();
        assert!((slope - 2.0 * i as f64).abs() < 1e-10, "row {i}: {slope}");
    }
}

#[test]
fn sizes_that_are_not_a_power_of_two_are_refused() {
    assert!(get(100).is_err());
    assert!(get(8).is_err());
}
