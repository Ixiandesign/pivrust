//! The wavelet-transform and finite-difference matrices of wOFV, computed on first use and kept for the process.

use std::collections::HashMap;
use std::sync::{Arc, OnceLock, RwLock};

/// A sparse matrix in compressed row form, as `scipy.sparse.csr_matrix(dense)` stores it (nonzeros of a row in
/// column order).
pub struct Csr {
    pub indptr: Vec<usize>,
    pub indices: Vec<usize>,
    pub data: Vec<f64>,
}

impl Csr {
    pub fn from_dense(dense: &[f64], n: usize) -> Self {
        let mut indptr = vec![0];
        let (mut indices, mut data) = (Vec::new(), Vec::new());
        for i in 0..n {
            for j in 0..n {
                let v = dense[i * n + j];
                if v != 0.0 {
                    indices.push(j);
                    data.push(v);
                }
            }
            indptr.push(indices.len());
        }
        Self { indptr, indices, data }
    }
}

/// The matrices of one size `n` (a power of two from 16 to 256), all `n x n` row-major.
pub struct Matrices {
    pub n: usize,
    pub fw: Vec<f64>,
    pub fw_inv: Vec<f64>,
    /// `N0` to `N4`.
    pub ni: [Vec<f64>; 5],
    pub dmat: Csr,
    pub interior: Interior,
}

/// The rows of `D` around the middle that repeat one stencil: row `i` in `rows` has `values[k]` in column
/// `i + offsets[k]`, `offsets` ascending. For the central difference that is every row but the first and the last,
/// and applying it as a stencil gives the bits the sparse product gives.
pub struct Interior {
    pub rows: std::ops::Range<usize>,
    pub offsets: Vec<isize>,
    pub values: Vec<f64>,
}

impl Interior {
    fn of(d: &Csr, n: usize) -> Self {
        let row = |i: usize| -> (Vec<isize>, Vec<f64>) {
            let range = d.indptr[i]..d.indptr[i + 1];
            (d.indices[range.clone()].iter().map(|&k| k as isize - i as isize).collect(), d.data[range].to_vec())
        };
        let middle = row(n / 2);
        let first = (0..=n / 2).rev().take_while(|&i| row(i) == middle).last().unwrap_or(n / 2);
        let last = (n / 2..n).take_while(|&i| row(i) == middle).last().unwrap_or(n / 2);
        Self { rows: first..last + 1, offsets: middle.0, values: middle.1 }
    }
}

fn store() -> &'static RwLock<HashMap<usize, Arc<Matrices>>> {
    static STORE: OnceLock<RwLock<HashMap<usize, Arc<Matrices>>>> = OnceLock::new();
    STORE.get_or_init(|| RwLock::new(HashMap::new()))
}

/// Make the matrices of size `n` available to the solvers (replacing any earlier ones of that size).
pub fn register(n: usize, fw: Vec<f64>, fw_inv: Vec<f64>, ni: [Vec<f64>; 5], dmat_dense: &[f64]) -> Result<(), String> {
    let all = [&fw, &fw_inv, &ni[0], &ni[1], &ni[2], &ni[3], &ni[4]];
    if let Some(bad) = all.iter().find(|m| m.len() != n * n) {
        return Err(format!("matrices of size {n} must hold {} numbers, got {}", n * n, bad.len()));
    }
    if dmat_dense.len() != n * n {
        return Err(format!("Dmat of size {n} must hold {} numbers, got {}", n * n, dmat_dense.len()));
    }
    let dmat = Csr::from_dense(dmat_dense, n);
    let interior = Interior::of(&dmat, n);
    let matrices = Matrices { n, fw, fw_inv, ni, dmat, interior };
    store().write().map_err(|_| "matrix store poisoned".to_string())?.insert(n, Arc::new(matrices));
    Ok(())
}

/// Matrix sizes the solver works with.
pub const SIZES: [usize; 5] = [16, 32, 64, 128, 256];

/// The matrices of size `n` (one of [`SIZES`]): the ones registered for it, or computed here the first time.
pub fn get(n: usize) -> Result<Arc<Matrices>, String> {
    if let Some(found) = store().read().map_err(|_| "matrix store poisoned".to_string())?.get(&n) {
        return Ok(found.clone());
    }
    if !SIZES.contains(&n) {
        return Err(format!("wOFV has no matrices of size {n}: use a power of two from 16 to 256"));
    }
    // computed under the lock, so that threads that start together do not repeat the work
    let mut store = store().write().map_err(|_| "matrix store poisoned".to_string())?;
    let made = store.entry(n).or_insert_with(|| {
        let (fw, fw_inv, ni, dmat) = super::wavelet::matrices(n);
        let interior = Interior::of(&dmat, n);
        Arc::new(Matrices { n, fw, fw_inv, ni, dmat, interior })
    });
    Ok(made.clone())
}
