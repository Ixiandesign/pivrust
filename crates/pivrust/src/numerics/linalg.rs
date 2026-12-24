//! Dense matrix products on strided views: the AVX2 kernel of `numerics::kernel` for the solver's small matrices,
//! `matrixmultiply` otherwise.
//!
//! The views make transposes and sub-blocks free: a block of a larger row-major matrix is `MatRef::new(data, ld).block(..)`
//! and `a.t()` swaps the strides. Products write to a row-major `out` with its own leading dimension.

use matrixmultiply::dgemm;

/// A read-only strided view of a matrix: element `(i, j)` is `data[origin + i * rs + j * cs]`.
#[derive(Clone, Copy, Debug)]
pub struct MatRef<'a> {
    data: &'a [f64],
    origin: usize,
    rows: usize,
    cols: usize,
    rs: isize,
    cs: isize,
}

impl<'a> MatRef<'a> {
    /// A contiguous row-major `rows x cols` matrix.
    pub fn new(data: &'a [f64], rows: usize, cols: usize) -> Self {
        Self::with_strides(data, rows, cols, cols as isize, 1)
    }

    /// A column-major `rows x cols` matrix (element `(i, j)` at `i + j * rows`).
    pub fn col_major(data: &'a [f64], rows: usize, cols: usize) -> Self {
        Self::with_strides(data, rows, cols, 1, rows as isize)
    }

    /// Any layout. The view must lie inside `data`.
    pub fn with_strides(data: &'a [f64], rows: usize, cols: usize, rs: isize, cs: isize) -> Self {
        let view = Self { data, origin: 0, rows, cols, rs, cs };
        view.check();
        view
    }

    fn check(&self) {
        if self.rows == 0 || self.cols == 0 {
            return;
        }
        let last = self.origin as isize + (self.rows as isize - 1) * self.rs + (self.cols as isize - 1) * self.cs;
        let first = self.origin as isize;
        assert!(
            first >= 0 && last >= 0 && (first.max(last) as usize) < self.data.len(),
            "matrix view outside its data"
        );
        assert!(first.min(last) >= 0, "matrix view starts before its data");
    }

    pub fn rows(&self) -> usize {
        self.rows
    }

    pub fn cols(&self) -> usize {
        self.cols
    }

    /// The transpose (same data, strides swapped).
    pub fn t(self) -> Self {
        Self { data: self.data, origin: self.origin, rows: self.cols, cols: self.rows, rs: self.cs, cs: self.rs }
    }

    /// The `rows x cols` block whose top left element is `(r0, c0)`.
    pub fn block(self, r0: usize, c0: usize, rows: usize, cols: usize) -> Self {
        assert!(r0 + rows <= self.rows && c0 + cols <= self.cols, "block outside its matrix");
        let origin = (self.origin as isize + r0 as isize * self.rs + c0 as isize * self.cs) as usize;
        let view = Self { data: self.data, origin, rows, cols, rs: self.rs, cs: self.cs };
        view.check();
        view
    }

    #[inline]
    pub fn at(&self, i: usize, j: usize) -> f64 {
        self.data[(self.origin as isize + i as isize * self.rs + j as isize * self.cs) as usize]
    }

    fn ptr(&self) -> *const f64 {
        // SAFETY: `check` has established that every element of the view lies inside `data`; the origin itself does
        // too, or the view is empty and the pointer is never dereferenced.
        unsafe { self.data.as_ptr().add(self.origin) }
    }
}

/// `out = alpha * a @ b + beta * out`, `out` row-major with leading dimension `ld` (`out.len() >= (m - 1) * ld + n`).
/// With `beta == 0` the previous contents of `out` are ignored.
pub fn gemm(alpha: f64, a: MatRef, b: MatRef, beta: f64, out: &mut [f64], ld: usize) {
    assert_eq!(a.cols, b.rows, "inner dimensions differ: {} and {}", a.cols, b.rows);
    let (m, k, n) = (a.rows, a.cols, b.cols);
    if m == 0 || n == 0 {
        return;
    }
    assert!(ld >= n && out.len() >= (m - 1) * ld + n, "output too small");
    if k == 0 {
        for i in 0..m {
            for j in 0..n {
                out[i * ld + j] = if beta == 0.0 { 0.0 } else { beta * out[i * ld + j] };
            }
        }
        return;
    }
    #[cfg(target_arch = "x86_64")]
    if alpha == 1.0
        && (beta == 0.0 || beta == 1.0)
        && m.max(k).max(n) <= crate::numerics::kernel::LARGEST
        && std::arch::is_x86_feature_detected!("avx2")
        && std::arch::is_x86_feature_detected!("fma")
    {
        // SAFETY: the features are present; both views were bounds-checked on construction, `out` was checked above
        // and cannot overlap them, being borrowed mutably.
        unsafe {
            crate::numerics::kernel::product(
                m,
                k,
                n,
                a.ptr(),
                a.rs,
                a.cs,
                b.ptr(),
                b.rs,
                b.cs,
                out.as_mut_ptr(),
                ld,
                beta == 1.0,
            );
        }
        return;
    }
    // SAFETY: both views were bounds-checked on construction, and `out` was checked above.
    unsafe {
        dgemm(m, k, n, alpha, a.ptr(), a.rs, a.cs, b.ptr(), b.rs, b.cs, beta, out.as_mut_ptr(), ld as isize, 1);
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn product_with_transposes_and_blocks() {
        // A is 2 x 3 inside a 3 x 4 buffer, B is the transpose of a 2 x 3 matrix.
        let big = [1.0, 2.0, 3.0, 9.0, 4.0, 5.0, 6.0, 9.0, 9.0, 9.0, 9.0, 9.0];
        let a = MatRef::new(&big, 3, 4).block(0, 0, 2, 3);
        let bdata = [1.0, 0.0, 2.0, 1.0, 1.0, 0.0];
        let b = MatRef::new(&bdata, 2, 3).t(); // 3 x 2
        let mut out = [0.0; 4];
        gemm(1.0, a, b, 0.0, &mut out, 2);
        // rows of A times columns of B: [1 2 3].[1 0 2] = 7, [1 2 3].[1 1 0] = 3, [4 5 6].[1 0 2] = 16, [4 5 6].[1 1 0] = 9
        assert_eq!(out, [7.0, 3.0, 16.0, 9.0]);
        gemm(2.0, a, b, 1.0, &mut out, 2);
        assert_eq!(out, [21.0, 9.0, 48.0, 27.0]);
    }

    #[test]
    fn column_major_view() {
        let data = [1.0, 3.0, 2.0, 4.0]; // [[1, 2], [3, 4]] column-major
        let m = MatRef::col_major(&data, 2, 2);
        assert_eq!((m.at(0, 1), m.at(1, 0)), (2.0, 3.0));
        let mut out = [0.0; 4];
        gemm(1.0, m, m, 0.0, &mut out, 2);
        assert_eq!(out, [7.0, 10.0, 15.0, 22.0]);
    }

    /// The tile kernel replaced `matrixmultiply` for small products without changing a bit of any result. (Without AVX2
    /// and FMA, `gemm` is `matrixmultiply` itself.)
    #[test]
    fn small_products_round_like_matrixmultiply() {
        let value =
            |i: usize| ((i * 2_654_435_761 % 1_000_003) as f64 / 500_001.5 - 1.0) * (1.0 + (i % 7) as f64 * 0.1);
        let data: Vec<f64> = (0..2 * 256 * 256).map(value).collect();
        let (left, right) = data.split_at(256 * 256);
        let sizes = [(1, 1, 1), (5, 7, 3), (6, 8, 8), (16, 16, 16), (67, 31, 129), (128, 128, 128), (256, 256, 256)];
        for (m, k, n) in sizes {
            for (ta, tb, beta) in [(false, false, 0.0), (true, false, 1.0), (false, true, 1.0), (true, true, 0.0)] {
                let a = if ta { MatRef::new(left, k, m).t() } else { MatRef::new(left, m, k) };
                let b = if tb { MatRef::new(right, n, k).t() } else { MatRef::new(right, k, n) };
                let start: Vec<f64> = (0..m * n).map(|i| value(i + 17)).collect();
                let mut got = start.clone();
                gemm(1.0, a, b, beta, &mut got, n);
                let mut want = start;
                // SAFETY: both views lie inside their data and `want` holds m x n elements.
                unsafe {
                    dgemm(
                        m,
                        k,
                        n,
                        1.0,
                        a.ptr(),
                        a.rs,
                        a.cs,
                        b.ptr(),
                        b.rs,
                        b.cs,
                        beta,
                        want.as_mut_ptr(),
                        n as isize,
                        1,
                    );
                }
                let differ = got.iter().zip(&want).filter(|(x, y)| x.to_bits() != y.to_bits()).count();
                assert_eq!(differ, 0, "{m} x {k} x {n}, transposed {ta}/{tb}, beta {beta}");
            }
        }
    }
}
