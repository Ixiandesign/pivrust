//! Thin singular value decomposition of a small dense matrix (`m x n`, `n` of a few), by a Householder QR and one-sided
//! Jacobi rotations (Hestenes) of the triangle. It stands in for LAPACK's `gesdd`, which `scipy.linalg.svd` calls in `scipy.optimize.least_squares`
//! (the trust-region subproblem in [`crate::numerics::trf`]); the singular values agree with LAPACK's to a few ulp of the largest
//! one, and singular vectors agree up to sign (and up to rotation inside a repeated singular value).

/// `A = U diag(s) V^T` of an `m x n` matrix, with the singular values in descending order.
///
/// `av` holds `A V = U diag(s)` (row-major `m x n`), so `U^T f` for a vector `f` is `(av^T f) / s` without forming `U`;
/// `v` is `n x n` row-major with the right singular vectors as columns.
#[derive(Clone, Debug, Default)]
pub struct Svd {
    pub m: usize,
    pub n: usize,
    pub s: Vec<f64>,
    /// Row-major `n x n`; column `j` is the right singular vector of `s[j]`.
    pub v: Vec<f64>,
    /// Row-major `m x n`; column `j` is `s[j]` times the left singular vector `j`.
    pub av: Vec<f64>,
    /// Scratch of [`Svd::compute`], kept so that a solver that decomposes once per iteration allocates nothing.
    work: Vec<f64>,
    reflectors: Vec<f64>,
}

impl Svd {
    /// `U^T f`: `(av^T f) / s`; a column with a zero singular value gives zero.
    pub fn ut_f(&self, f: &[f64]) -> Vec<f64> {
        let mut out = self.s_ut_f(f);
        for (v, &s) in out.iter_mut().zip(&self.s) {
            *v = if s > 0.0 { *v / s } else { 0.0 };
        }
        out
    }

    /// `diag(s) U^T f` without the division (`s * uf`, safe for zero singular values).
    pub fn s_ut_f(&self, f: &[f64]) -> Vec<f64> {
        assert_eq!(f.len(), self.m);
        let mut out = vec![0.0; self.n];
        for (row, &x) in self.av.chunks_exact(self.n).zip(f) {
            for (acc, &a) in out.iter_mut().zip(row) {
                *acc += a * x;
            }
        }
        out
    }

    /// The left singular vectors (`m x n` row-major); a column with a zero singular value is left zero.
    pub fn u(&self) -> Vec<f64> {
        let mut u = self.av.clone();
        for j in 0..self.n {
            if self.s[j] > 0.0 {
                for i in 0..self.m {
                    u[i * self.n + j] /= self.s[j];
                }
            }
        }
        u
    }
}

crate::numerics::simd::vectorized! {
    /// Apply the Householder reflector `x -= beta (v . x) v` to every column of the row-major `rows` (`v.len() x n`).
    fn reflect(v: &[f64], beta: f64, rows: &mut [f64], n: usize) {
        match n {
            1 => reflect_fixed::<1>(v, beta, rows),
            2 => reflect_fixed::<2>(v, beta, rows),
            3 => reflect_fixed::<3>(v, beta, rows),
            4 => reflect_fixed::<4>(v, beta, rows),
            5 => reflect_fixed::<5>(v, beta, rows),
            6 => reflect_fixed::<6>(v, beta, rows),
            _ => {
                let mut dot = vec![0.0; n];
                for (&a, row) in v.iter().zip(rows.chunks_exact(n)) {
                    for (d, &x) in dot.iter_mut().zip(row) {
                        *d += a * x;
                    }
                }
                for d in dot.iter_mut() {
                    *d *= beta;
                }
                for (&a, row) in v.iter().zip(rows.chunks_exact_mut(n)) {
                    for (x, &s) in row.iter_mut().zip(&dot) {
                        *x -= s * a;
                    }
                }
            }
        }
    }
}

/// [`reflect`] for a width known at compile time: the columns' sums run side by side, each in row order.
#[inline(always)]
fn reflect_fixed<const N: usize>(v: &[f64], beta: f64, rows: &mut [f64]) {
    let mut dot = [0.0f64; N];
    for (&a, row) in v.iter().zip(rows.chunks_exact(N)) {
        for k in 0..N {
            dot[k] += a * row[k];
        }
    }
    let s = dot.map(|d| beta * d);
    for (&a, row) in v.iter().zip(rows.chunks_exact_mut(N)) {
        for k in 0..N {
            row[k] -= s[k] * a;
        }
    }
}

/// Thin SVD of the row-major `m x n` matrix `a` with `m >= n`.
pub fn svd_thin(a: &[f64], m: usize, n: usize) -> Svd {
    let mut svd = Svd::default();
    svd.compute(a, m, n);
    svd
}

impl Svd {
    /// [`svd_thin`] into this decomposition, reusing its buffers.
    pub fn compute(&mut self, a: &[f64], m: usize, n: usize) {
        assert!(m >= n, "svd_thin needs at least as many rows as columns");
        assert_eq!(a.len(), m * n);
        (self.m, self.n) = (m, n);
        // A = Q R first (as LAPACK does for a tall matrix): the rotations then act on the columns of the small R.
        // Householder vector `j` occupies `reflectors[j * m + j..(j + 1) * m]`, its factor `betas[j]`.
        self.work.clear();
        self.work.extend_from_slice(a);
        self.reflectors.resize(n * m, 0.0);
        let mut betas = vec![0.0; n];
        for j in 0..n {
            let v = &mut self.reflectors[j * m + j..(j + 1) * m];
            for (v, row) in v.iter_mut().zip(self.work[j * n..].chunks_exact(n)) {
                *v = row[j];
            }
            let scale = v.iter().fold(0.0f64, |acc, &x| acc.max(x.abs()));
            let mut alpha = 0.0;
            if scale != 0.0 {
                let norm = scale * v.iter().map(|&x| (x / scale) * (x / scale)).sum::<f64>().sqrt();
                alpha = if v[0] > 0.0 { -norm } else { norm };
                // v = (x - alpha e1) / (x0 - alpha), so v[0] = 1
                let pivot = v[0] - alpha;
                for x in v.iter_mut() {
                    *x /= pivot;
                }
                v[0] = 1.0;
                betas[j] = -pivot / alpha;
            }
            if betas[j] != 0.0 && j + 1 < n {
                // columns up to `j` are overwritten too, but nothing below row `j` of them is read again
                reflect(v, betas[j], &mut self.work[j * n..], n);
            }
            self.work[j * n + j] = alpha;
        }
        let rows = n;
        let mut w = vec![0.0; n * n];
        for j in 0..n {
            for k in j..n {
                w[k * n + j] = self.work[j * n + k];
            }
        }
        let mut v: Vec<f64> = vec![0.0; n * n];
        for j in 0..n {
            v[j * n + j] = 1.0;
        }
        let eps = f64::EPSILON;
        for _sweep in 0..60 {
            let mut rotated = false;
            for p in 0..n.saturating_sub(1) {
                for q in p + 1..n {
                    let (mut alpha, mut beta, mut gamma) = (0.0, 0.0, 0.0);
                    {
                        let (wp, wq) = (&w[p * rows..p * rows + rows], &w[q * rows..q * rows + rows]);
                        for i in 0..rows {
                            alpha += wp[i] * wp[i];
                            beta += wq[i] * wq[i];
                            gamma += wp[i] * wq[i];
                        }
                    }
                    if gamma == 0.0 || gamma.abs() <= eps * (alpha * beta).sqrt() {
                        continue;
                    }
                    rotated = true;
                    let zeta = (beta - alpha) / (2.0 * gamma);
                    let t = if zeta.abs() > 1e150 {
                        0.5 / zeta
                    } else {
                        zeta.signum() / (zeta.abs() + (1.0 + zeta * zeta).sqrt())
                    };
                    let c = 1.0 / (1.0 + t * t).sqrt();
                    let s = c * t;
                    for i in 0..rows {
                        let (x, y) = (w[p * rows + i], w[q * rows + i]);
                        w[p * rows + i] = c * x - s * y;
                        w[q * rows + i] = s * x + c * y;
                    }
                    for i in 0..n {
                        let (x, y) = (v[p * n + i], v[q * n + i]);
                        v[p * n + i] = c * x - s * y;
                        v[q * n + i] = s * x + c * y;
                    }
                }
            }
            if !rotated {
                break;
            }
        }
        let norms: Vec<f64> = (0..n)
            .map(|j| {
                let col = &w[j * rows..j * rows + rows];
                // scaled to survive extreme magnitudes
                let scale = col.iter().fold(0.0f64, |acc, &x| acc.max(x.abs()));
                if scale == 0.0 || !scale.is_finite() {
                    scale
                } else {
                    let mut sum = 0.0;
                    for &x in col {
                        let r = x / scale;
                        sum += r * r;
                    }
                    scale * sum.sqrt()
                }
            })
            .collect();
        let mut order: Vec<usize> = (0..n).collect();
        order.sort_by(|&a, &b| norms[b].partial_cmp(&norms[a]).unwrap_or(std::cmp::Ordering::Equal));
        self.s.clear();
        self.s.extend(order.iter().map(|&j| norms[j]));
        self.v.clear();
        self.v.resize(n * n, 0.0);
        // A V = Q (R V), every column through the reflectors at once
        self.av.clear();
        self.av.resize(m * n, 0.0);
        for (k, &j) in order.iter().enumerate() {
            for i in 0..n {
                self.v[i * n + k] = v[j * n + i];
                self.av[i * n + k] = w[j * rows + i];
            }
        }
        for j in (0..n).rev() {
            if betas[j] != 0.0 {
                reflect(&self.reflectors[j * m + j..(j + 1) * m], betas[j], &mut self.av[j * n..], n);
            }
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    /// Integer test matrices; the expected values are `numpy.linalg.svd`'s.
    fn matrix(m: usize, n: usize, a: usize, b: usize, c: usize, modulus: usize) -> Vec<f64> {
        let mut out = Vec::with_capacity(m * n);
        for i in 0..m {
            for j in 0..n {
                out.push(((i * a + j * b + c) % modulus) as f64 - (modulus / 2) as f64);
            }
        }
        out
    }

    fn check(a: &[f64], m: usize, n: usize, expected: &[f64]) {
        let svd = svd_thin(a, m, n);
        for (got, want) in svd.s.iter().zip(expected) {
            assert!((got - want).abs() <= 4e-15 * expected[0], "{got} vs {want}");
        }
        // A = U S V^T, V orthogonal
        let u = svd.u();
        for i in 0..m {
            for j in 0..n {
                let mut acc = 0.0;
                for k in 0..n {
                    acc += u[i * n + k] * svd.s[k] * svd.v[j * n + k];
                }
                assert!((acc - a[i * n + j]).abs() <= 1e-13 * expected[0], "reconstruction {i},{j}");
            }
        }
        for p in 0..n {
            for q in 0..n {
                let mut acc = 0.0;
                for i in 0..n {
                    acc += svd.v[i * n + p] * svd.v[i * n + q];
                }
                let want = if p == q { 1.0 } else { 0.0 };
                assert!((acc - want).abs() < 1e-14);
            }
        }
        for w in svd.s.windows(2) {
            assert!(w[0] >= w[1]);
        }
    }

    #[test]
    fn singular_values_match_numpy() {
        check(
            &matrix(7, 4, 7, 13, 3, 17),
            7,
            4,
            &[17.03463998614022, 15.36331653631944, 11.129594897782507, 6.1580567518252245],
        );
        check(
            &matrix(30, 6, 5, 11, 2, 23),
            30,
            6,
            &[
                71.00666704919321,
                35.2931720635687,
                27.200618327828444,
                22.014555922193285,
                14.66348751866111,
                13.073372333826104,
            ],
        );
        check(&matrix(12, 3, 3, 1, 0, 7), 12, 3, &[8.157340739178796, 7.541434697323718, 5.0581177102688955]);
    }

    #[test]
    fn rank_deficient_matrix_has_a_zero_singular_value() {
        let mut a = matrix(10, 4, 7, 13, 3, 17);
        for i in 0..10 {
            a[i * 4 + 3] = a[i * 4] + a[i * 4 + 1];
        }
        let svd = svd_thin(&a, 10, 4);
        assert!(
            (svd.s[0] - 24.938026_9).abs() < 1e-6
                && (svd.s[1] - 18.727324_7).abs() < 1e-6
                && (svd.s[2] - 12.303744_2).abs() < 1e-6
        );
        assert!(svd.s[3] < 1e-13);
        let f: Vec<f64> = (0..10).map(|i| i as f64).collect();
        assert!(svd.s_ut_f(&f)[3].abs() < 1e-12);
    }

    #[test]
    fn zero_and_square_matrices() {
        let svd = svd_thin(&[0.0; 6], 3, 2);
        assert_eq!(svd.s, vec![0.0, 0.0]);
        let svd = svd_thin(&[2.0, 0.0, 0.0, -3.0], 2, 2);
        assert!((svd.s[0] - 3.0).abs() < 1e-15 && (svd.s[1] - 2.0).abs() < 1e-15);
    }
}
