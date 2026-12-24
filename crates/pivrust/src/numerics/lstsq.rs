//! `np.linalg.lstsq(a, b, rcond=None)[0]` for one right-hand side: the minimum-norm least-squares solution of a dense
//! system. A system of clearly full column rank is solved through the banded Cholesky factor of its normal equations
//! (with one step of refinement), which for the sparse systems of hole filling takes milliseconds where an SVD takes
//! seconds; anything else by Householder QR and a one-sided Jacobi SVD of the triangular factor.
//!
//! LAPACK's `gelsd` (what NumPy calls) treats singular values at or below `rcond * s_max` as zero, with
//! `rcond = eps * max(m, n)` for `rcond=None`; so does this, and a rank-deficient or underdetermined system gets the
//! solution of least norm. For full-rank systems both give the same solution to the conditioning of the system times
//! `1e-16`; the two SVD algorithms round differently, so the digits beyond that differ.

const EPS: f64 = f64::EPSILON;

/// Householder QR of a row-major `m x n` matrix with `m >= n`, in place: `R` ends up in the upper triangle and the
/// reflectors below it (with their scale factors returned).
fn householder_qr(a: &mut [f64], m: usize, n: usize) -> Vec<f64> {
    let mut tau = vec![0.0; n];
    for k in 0..n {
        let norm = (k..m).map(|i| a[i * n + k] * a[i * n + k]).sum::<f64>().sqrt();
        if norm == 0.0 {
            tau[k] = 0.0;
            continue;
        }
        let alpha = a[k * n + k];
        let beta = if alpha >= 0.0 { -norm } else { norm };
        // v = x - beta e1, stored with v[0] = 1 after scaling by (alpha - beta)
        let scale = alpha - beta;
        for i in k + 1..m {
            a[i * n + k] /= scale;
        }
        tau[k] = (beta - alpha) / beta;
        a[k * n + k] = beta;
        // apply H = I - tau v v^T to the remaining columns
        for j in k + 1..n {
            let mut dot = a[k * n + j];
            for i in k + 1..m {
                dot += a[i * n + k] * a[i * n + j];
            }
            let t = tau[k] * dot;
            a[k * n + j] -= t;
            for i in k + 1..m {
                a[i * n + j] -= t * a[i * n + k];
            }
        }
    }
    tau
}

/// `Q^T b` for the reflectors left by `householder_qr` (in place on `b`, length `m`).
fn apply_qt(a: &[f64], tau: &[f64], m: usize, n: usize, b: &mut [f64]) {
    for k in 0..n {
        if tau[k] == 0.0 {
            continue;
        }
        let mut dot = b[k];
        for i in k + 1..m {
            dot += a[i * n + k] * b[i];
        }
        let t = tau[k] * dot;
        b[k] -= t;
        for i in k + 1..m {
            b[i] -= t * a[i * n + k];
        }
    }
}

/// `Q b` (the reflectors in the opposite order), in place on `b` of length `m`.
fn apply_q(a: &[f64], tau: &[f64], m: usize, n: usize, b: &mut [f64]) {
    for k in (0..n).rev() {
        if tau[k] == 0.0 {
            continue;
        }
        let mut dot = b[k];
        for i in k + 1..m {
            dot += a[i * n + k] * b[i];
        }
        let t = tau[k] * dot;
        b[k] -= t;
        for i in k + 1..m {
            b[i] -= t * a[i * n + k];
        }
    }
}

/// One-sided Jacobi SVD of a square matrix `b` stored by columns (column `p` is `b[p * n..(p + 1) * n]`): on return its
/// columns are `U S` (orthogonal columns whose norms are the singular values) and `v` (also by columns) holds `V`, with
/// `B_original V = U S`.
fn jacobi_columns(b: &mut [f64], v: &mut [f64], n: usize) {
    v.fill(0.0);
    for i in 0..n {
        v[i * n + i] = 1.0;
    }
    for _sweep in 0..60 {
        let mut rotated = false;
        for p in 0..n {
            for q in p + 1..n {
                let (mut alpha, mut beta, mut gamma) = (0.0, 0.0, 0.0);
                {
                    let (left, right) = b.split_at(q * n);
                    for (&x, &y) in left[p * n..(p + 1) * n].iter().zip(&right[..n]) {
                        alpha += x * x;
                        beta += y * y;
                        gamma += x * y;
                    }
                }
                if gamma == 0.0 || gamma.abs() <= EPS * (alpha * beta).sqrt() {
                    continue;
                }
                rotated = true;
                let zeta = (beta - alpha) / (2.0 * gamma);
                let t = zeta.signum() / (zeta.abs() + (1.0 + zeta * zeta).sqrt());
                let c = 1.0 / (1.0 + t * t).sqrt();
                let s = c * t;
                for m in [&mut *b, &mut *v] {
                    let (left, right) = m.split_at_mut(q * n);
                    for (x, y) in left[p * n..(p + 1) * n].iter_mut().zip(&mut right[..n]) {
                        let (a, d) = (*x, *y);
                        *x = c * a - s * d;
                        *y = s * a + c * d;
                    }
                }
            }
        }
        if !rotated {
            break;
        }
    }
}

/// `y = V S^+ U^T c` for the SVD that `jacobi_columns` finds of the square row-major matrix `r` (`r y = c` in the
/// least-squares, minimum-norm sense); singular values at or below `cutoff_scale` times the largest count as zero.
fn solve_square(r: &[f64], n: usize, c: &[f64], cutoff_scale: f64) -> Vec<f64> {
    let mut b = vec![0.0; n * n];
    for i in 0..n {
        for j in 0..n {
            b[j * n + i] = r[i * n + j];
        }
    }
    let mut v = vec![0.0; n * n];
    jacobi_columns(&mut b, &mut v, n);
    let norms: Vec<f64> = (0..n).map(|j| b[j * n..(j + 1) * n].iter().map(|x| x * x).sum::<f64>().sqrt()).collect();
    let largest = norms.iter().cloned().fold(0.0, f64::max);
    let cutoff = cutoff_scale * largest;
    let mut y = vec![0.0; n];
    for k in 0..n {
        let s = norms[k];
        if s <= cutoff || s == 0.0 {
            continue;
        }
        // (U_k . c) / s_k with U_k = B_k / s_k, then times V_k
        let coefficient = b[k * n..(k + 1) * n].iter().zip(c).map(|(x, y)| x * y).sum::<f64>() / (s * s);
        for (yi, vi) in y.iter_mut().zip(&v[k * n..(k + 1) * n]) {
            *yi += coefficient * vi;
        }
    }
    y
}

/// A pivot of the normal equations this small against its column's squared norm counts as rank deficiency.
const SMALL_PIVOT: f64 = 1e-10;

/// The least-squares solution of a system of full column rank, or `None` when it is not clearly one. The cost is that of
/// the bandwidth of `a^T a`: `O(n w^2)` for rows whose entries lie within `w` columns of each other.
fn full_rank_solve(a: &[f64], m: usize, n: usize, b: &[f64]) -> Option<Vec<f64>> {
    let rows: Vec<Vec<(usize, f64)>> = (0..m)
        .map(|i| a[i * n..(i + 1) * n].iter().enumerate().filter(|(_, &v)| v != 0.0).map(|(j, &v)| (j, v)).collect())
        .collect();
    let width = rows.iter().filter_map(|row| Some(row.last()?.0 - row.first()?.0)).max().unwrap_or(0);
    // the lower band of a^T a, later of its Cholesky factor: entry (i, j), j <= i <= j + width, at i * (width + 1) + i - j
    let stride = width + 1;
    let mut band = vec![0.0; n * stride];
    for row in &rows {
        for (position, &(i, x)) in row.iter().enumerate() {
            for &(j, y) in &row[..=position] {
                band[i * stride + i - j] += x * y;
            }
        }
    }
    for i in 0..n {
        let first = i.saturating_sub(width);
        let diagonal = band[i * stride];
        for j in first..=i {
            let mut sum = band[i * stride + i - j];
            for k in first..j {
                sum -= band[i * stride + i - k] * band[j * stride + j - k];
            }
            if j < i {
                band[i * stride + i - j] = sum / band[j * stride];
            } else if sum > SMALL_PIVOT * diagonal {
                band[i * stride] = sum.sqrt();
            } else {
                return None;
            }
        }
    }
    // x = (L L^T)^-1 a^T r
    let solve = |r: &[f64]| {
        let mut x = vec![0.0; n];
        for (row, &value) in rows.iter().zip(r) {
            for &(j, v) in row {
                x[j] += v * value;
            }
        }
        for i in 0..n {
            for k in i.saturating_sub(width)..i {
                x[i] -= band[i * stride + i - k] * x[k];
            }
            x[i] /= band[i * stride];
        }
        for i in (0..n).rev() {
            for k in i + 1..(i + stride).min(n) {
                x[i] -= band[k * stride + k - i] * x[k];
            }
            x[i] /= band[i * stride];
        }
        x
    };
    let mut x = solve(b);
    let residual: Vec<f64> =
        rows.iter().zip(b).map(|(row, &value)| value - row.iter().map(|&(j, v)| v * x[j]).sum::<f64>()).collect();
    for (xi, correction) in x.iter_mut().zip(solve(&residual)) {
        *xi += correction;
    }
    Some(x)
}

/// The minimum-norm least-squares solution `x` (length `n`) of `a x = b` for a row-major `m x n` matrix `a`.
pub fn lstsq(a: &[f64], m: usize, n: usize, b: &[f64]) -> Vec<f64> {
    assert_eq!(a.len(), m * n);
    assert_eq!(b.len(), m);
    if m == 0 || n == 0 || b.iter().all(|&v| v == 0.0) {
        return vec![0.0; n];
    }
    if m >= n {
        if let Some(x) = full_rank_solve(a, m, n, b) {
            return x;
        }
    }
    let cutoff_scale = EPS * m.max(n) as f64;
    if m >= n {
        // A = Q R: x = V S^+ U^T (Q^T b)
        let mut qr = a.to_vec();
        let tau = householder_qr(&mut qr, m, n);
        let mut c = b.to_vec();
        apply_qt(&qr, &tau, m, n, &mut c);
        let mut r = vec![0.0; n * n];
        for i in 0..n {
            for j in i..n {
                r[i * n + j] = qr[i * n + j];
            }
        }
        solve_square(&r, n, &c[..n], cutoff_scale)
    } else {
        // A^T = Q R (n x m, tall), so A = R^T Q^T and x = Q (R^T)^+ b
        let mut qr = vec![0.0; n * m];
        for i in 0..m {
            for j in 0..n {
                qr[j * m + i] = a[i * n + j];
            }
        }
        let tau = householder_qr(&mut qr, n, m);
        let mut rt = vec![0.0; m * m];
        for i in 0..m {
            for j in i..m {
                rt[j * m + i] = qr[i * m + j];
            }
        }
        let y = solve_square(&rt, m, b, cutoff_scale);
        let mut x = vec![0.0; n];
        x[..m].copy_from_slice(&y);
        apply_q(&qr, &tau, n, m, &mut x);
        x
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn residual_norm(a: &[f64], m: usize, n: usize, x: &[f64], b: &[f64]) -> f64 {
        (0..m).map(|i| ((0..n).map(|j| a[i * n + j] * x[j]).sum::<f64>() - b[i]).powi(2)).sum::<f64>().sqrt()
    }

    #[test]
    fn full_rank_overdetermined_system_gives_the_normal_equation_solution() {
        // a line through four noisy points at t = 0, 1, 2, 3: the normal equations [4 6; 6 14] x = [16.1; 34.2]
        let a = [1.0, 0.0, 1.0, 1.0, 1.0, 2.0, 1.0, 3.0];
        let b = [1.0, 3.1, 4.9, 7.1];
        let x = lstsq(&a, 4, 2, &b);
        let (s0, s1, s2, t0, t1) = (4.0, 6.0, 14.0, 16.1, 34.2);
        let det = s0 * s2 - s1 * s1;
        let expected = [(s2 * t0 - s1 * t1) / det, (s0 * t1 - s1 * t0) / det];
        assert!((x[0] - expected[0]).abs() < 1e-12 && (x[1] - expected[1]).abs() < 1e-12, "{x:?} against {expected:?}");
    }

    #[test]
    fn rank_deficient_and_underdetermined_systems_give_the_minimum_norm_solution() {
        // x1 + x2 = 2 (one equation, two unknowns): the minimum-norm solution is (1, 1)
        let x = lstsq(&[1.0, 1.0], 1, 2, &[2.0]);
        assert!((x[0] - 1.0).abs() < 1e-14 && (x[1] - 1.0).abs() < 1e-14, "{x:?}");
        // two identical columns, three equations: x1 + x2 = column fit, minimum norm splits it evenly
        let a = [1.0, 1.0, 2.0, 2.0, 3.0, 3.0];
        let x = lstsq(&a, 3, 2, &[1.0, 2.0, 3.0]);
        assert!((x[0] - 0.5).abs() < 1e-14 && (x[1] - 0.5).abs() < 1e-14, "{x:?}");
        // a zero system gives zero
        assert_eq!(lstsq(&[0.0; 6], 3, 2, &[0.0; 3]), vec![0.0, 0.0]);
        assert_eq!(lstsq(&[], 0, 3, &[]), vec![0.0; 3]);
    }

    #[test]
    fn random_systems_have_a_residual_orthogonal_to_the_columns() {
        let mut state = 12345u64;
        let mut next = || {
            state = state.wrapping_mul(6364136223846793005).wrapping_add(1442695040888963407);
            ((state >> 33) as f64 / (1u64 << 31) as f64) - 0.5
        };
        for &(m, n) in &[(9usize, 4usize), (30, 12), (5, 5), (4, 9)] {
            let a: Vec<f64> = (0..m * n).map(|_| next()).collect();
            let b: Vec<f64> = (0..m).map(|_| next()).collect();
            let x = lstsq(&a, m, n, &b);
            let r: Vec<f64> = (0..m).map(|i| b[i] - (0..n).map(|j| a[i * n + j] * x[j]).sum::<f64>()).collect();
            if m >= n {
                for j in 0..n {
                    let dot: f64 = (0..m).map(|i| a[i * n + j] * r[i]).sum();
                    assert!(dot.abs() < 1e-12, "{m}x{n}: column {j} not orthogonal to the residual: {dot}");
                }
            } else {
                assert!(residual_norm(&a, m, n, &x, &b) < 1e-12, "{m}x{n} should be solved exactly");
            }
        }
    }
}
