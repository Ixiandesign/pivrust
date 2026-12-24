//! The matrices of wOFV, computed instead of read from files: the bior6.8 wavelet transform with symmetric edges, its
//! inverse, the smoothness weights `N0` to `N4` built from the wavelet's connection coefficients (Beylkin 1992), and
//! the smooth first difference.
//!
//! The construction follows `GenerateFilterMatrices.m`, `computeNsym.m` and `computeFsym.m` of PIVlab (MIT licence,
//! see `NOTICE`), so the values agree with the files PIVlab ships.

use super::matrices::Csr;
use crate::numerics::linalg::{gemm, MatRef};
use crate::numerics::lstsq::lstsq;

/// Decomposition low-pass filter of bior6.8 (Cohen, Daubechies and Feauveau), centre last; the rest is its mirror.
const LOW: [f64; 9] = [
    0.0019088317364812906,
    -0.0019142861290887667,
    -0.016990639867602342,
    0.01193456527972926,
    0.04973290349094079,
    -0.07726317316720414,
    -0.09405920349573646,
    0.4207962846098268,
    0.8259229974584023,
];
/// Reconstruction low-pass filter of bior6.8, centre last; the rest is its mirror.
const RECONSTRUCTION_LOW: [f64; 6] = [
    0.014426282505624435,
    0.014467504896790148,
    -0.07872200106262882,
    -0.04036797903033992,
    0.41784910915027457,
    0.7589077294536541,
];
/// Length MATLAB and PyWavelets pad both filters to.
const PADDED: usize = 18;

fn mirrored(half: &[f64]) -> Vec<f64> {
    half.iter().chain(half.iter().rev().skip(1)).copied().collect()
}

/// The high-pass partner of a symmetric low-pass filter: the sign alternates, positive at the centre.
fn alternating(filter: &[f64]) -> Vec<f64> {
    let centre = filter.len() / 2;
    filter.iter().enumerate().map(|(k, v)| if (k + centre).is_multiple_of(2) { *v } else { -v }).collect()
}

/// Convolution with `filter` (centred) as an `n x n` matrix, with whole-sample symmetric edges.
fn symmetric_filter(filter: &[f64], n: usize) -> Vec<f64> {
    let half = (filter.len() / 2) as i64;
    let size = n as i64;
    let entry = |p: i64, q: i64, shift: i64| -> f64 {
        let k = p - q - shift + half;
        if (0..filter.len() as i64).contains(&k) {
            filter[k as usize]
        } else {
            0.0
        }
    };
    let mut out = vec![0.0; n * n];
    for p in 0..size {
        let row = &mut out[p as usize * n..(p as usize + 1) * n];
        for q in 0..size {
            row[q as usize] = entry(p, q, 0);
        }
        for side in 1..=(half as usize).div_ceil(n) as i64 {
            for q in 1..size {
                row[q as usize] += entry(p, size - q, -size * side);
                row[(q - 1) as usize] += entry(p, size - 1 - q, size * side);
            }
            row[n - 2] += entry(p, 0, -size * side);
            row[1] += entry(p, size - 1, size * side);
        }
    }
    out
}

fn product(a: &[f64], b: &[f64], n: usize) -> Vec<f64> {
    let mut out = vec![0.0; n * n];
    gemm(1.0, MatRef::new(a, n, n), MatRef::new(b, n, n), 0.0, &mut out, n);
    out
}

/// The full multi-level transform for a pair of filters: even rows of the low-pass, odd rows of the high-pass, down to
/// one coefficient.
fn transform(low: &[f64], high: &[f64], n: usize) -> Vec<f64> {
    let mut out: Vec<f64> = (0..n * n).map(|k| f64::from(u8::from(k / n == k % n))).collect();
    let mut size = n;
    while size >= 2 {
        let (l, h) = (symmetric_filter(low, size), symmetric_filter(high, size));
        let mut step = Vec::with_capacity(size * size);
        for (filter, start) in [(&l, 0), (&h, 1)] {
            for row in (start..size).step_by(2) {
                step.extend_from_slice(&filter[row * size..(row + 1) * size]);
            }
        }
        let mut top = vec![0.0; size * n];
        gemm(1.0, MatRef::new(&step, size, size), MatRef::new(&out[..size * n], size, n), 0.0, &mut top, n);
        out[..size * n].copy_from_slice(&top);
        size /= 2;
    }
    out
}

/// The inverse of an `n x n` matrix by Gauss-Jordan elimination with partial pivoting.
fn inverse(a: &[f64], n: usize) -> Vec<f64> {
    let mut a = a.to_vec();
    let mut inv: Vec<f64> = (0..n * n).map(|k| f64::from(u8::from(k / n == k % n))).collect();
    for c in 0..n {
        let pivot = (c..n).max_by(|&i, &j| a[i * n + c].abs().total_cmp(&a[j * n + c].abs())).unwrap_or(c);
        if pivot != c {
            for k in 0..n {
                a.swap(c * n + k, pivot * n + k);
                inv.swap(c * n + k, pivot * n + k);
            }
        }
        let scale = 1.0 / a[c * n + c];
        for k in 0..n {
            a[c * n + k] *= scale;
            inv[c * n + k] *= scale;
        }
        let (row_a, row_inv) = (a[c * n..(c + 1) * n].to_vec(), inv[c * n..(c + 1) * n].to_vec());
        for r in (0..n).filter(|&r| r != c) {
            let factor = a[r * n + c];
            if factor != 0.0 {
                for k in 0..n {
                    a[r * n + k] -= factor * row_a[k];
                    inv[r * n + k] -= factor * row_inv[k];
                }
            }
        }
    }
    inv
}

/// Connection coefficients of the reconstruction scaling function for derivative `order`: the eigenvector of the
/// two-scale matrix for eigenvalue `2^-order`, scaled so that it differentiates `x^order` exactly.
fn connection_coefficients(order: u32) -> Vec<f64> {
    let mut filter = [0.0; PADDED];
    filter[3..14].copy_from_slice(&mirrored(&RECONSTRUCTION_LOW));
    let dim = 2 * PADDED - 3;
    // entries below this are treated as zero, as PIVlab does: the cube of the smallest filter value's power of ten
    let negligible = 1e-6;
    let mut a = vec![0.0; (dim + 1) * dim];
    for n in 0..dim {
        for m in 0..dim {
            let sum: f64 = (0..PADDED)
                .filter_map(|p| {
                    (m + p + PADDED - 2).checked_sub(2 * n).filter(|&k| k < PADDED).map(|k| filter[p] * filter[k])
                })
                .sum();
            if sum.abs() > negligible {
                a[n * dim + m] = sum;
            }
        }
        a[n * dim + n] -= 0.5f64.powi(order as i32);
    }
    for k in 0..dim {
        a[dim * dim + k] = (k as f64 - (PADDED - 2) as f64).powi(order as i32);
    }
    let factorial: f64 = (1..=order).map(f64::from).product();
    let mut b = vec![0.0; dim + 1];
    b[dim] = if order.is_multiple_of(2) { factorial } else { -factorial };
    let mut out = lstsq(&a, dim + 1, dim, &b);
    if order % 2 == 1 {
        out[dim / 2] = 0.0;
    }
    out
}

/// First difference over eleven points that suppresses noise (Holoborodko's smooth differentiator); the first and last
/// five rows extend it linearly with the matching second difference.
fn smooth_difference(n: usize) -> Vec<f64> {
    const FIRST: [f64; 5] = [42.0, 48.0, 27.0, 8.0, 1.0];
    const SECOND: [f64; 6] = [-28.0, -14.0, 8.0, 13.0, 6.0, 1.0];
    let mut out = vec![0.0; n * n];
    for row in 0..n {
        let centre = row.clamp(5, n - 6);
        let distance = row as f64 - centre as f64;
        for column in centre - 5..=centre + 5 {
            let offset = column.abs_diff(centre);
            let first = if offset == 0 { 0.0 } else { FIRST[offset - 1] / 512.0 };
            let signed = if column < centre { -first } else { first };
            out[row * n + column] = signed + distance * SECOND[offset] / 256.0;
        }
    }
    out
}

/// Central first difference, second order to the edges.
fn central_difference(n: usize) -> Vec<f64> {
    let mut out = vec![0.0; n * n];
    for row in 1..n - 1 {
        out[row * n + row - 1] = -0.5;
        out[row * n + row + 1] = 0.5;
    }
    for (k, value) in [-1.5, 2.0, -0.5].into_iter().enumerate() {
        out[k] = value;
        out[n * n - 1 - k] = -value;
    }
    out
}

/// `(Fw, FwInv, [N0..N4], D)` for signals of `n` points. PIVlab smooths the difference at size 16 only.
pub(super) fn matrices(n: usize) -> (Vec<f64>, Vec<f64>, [Vec<f64>; 5], Csr) {
    let (low, reconstruction) = (mirrored(&LOW), mirrored(&RECONSTRUCTION_LOW));
    let fw = transform(&low, &alternating(&reconstruction), n);
    let fw_inv = inverse(&fw, n);
    let dual = transform(&reconstruction, &alternating(&low), n);
    let weights = std::array::from_fn(|order| {
        let m = symmetric_filter(&connection_coefficients(order as u32), n);
        product(&product(&dual, &m, n), &fw_inv, n)
    });
    let difference = if n == 16 { smooth_difference(n) } else { central_difference(n) };
    (fw, fw_inv, weights, Csr::from_dense(&difference, n))
}
