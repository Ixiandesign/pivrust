//! Interpolating bicubic splines on the unit grid `1..=rows` x `1..=cols`.
//!
//! Both fits solve what SciPy's `RectBivariateSpline(x, y, z, kx=3, ky=3, s=0)` solves (not-a-knot knots):
//!
//! * [`BicubicSpline::new`] / [`BicubicSpline::fit`] use the vendored FITPACK `regrid`, so the coefficients are
//!   SciPy's bit for bit.
//! * [`BicubicSpline::new_fast`] solves the two banded collocation systems directly: the same spline to rounding
//!   level, many times faster. The engine uses it.
//!
//! Two evaluators:
//!
//! * [`BicubicSpline::eval_fitpack`]: FITPACK's `fpbisp` order of operations, bit-identical to
//!   `RectBivariateSpline.ev` inside the grid. Slow; used by the parity paths.
//! * [`BicubicSpline::eval`] and [`BicubicSpline::eval_many`]: the cubic of each unit cell worked out from the
//!   B-spline coefficients and a small table per axis. Agrees with the first to about 1e-14 relative, and continues
//!   the end cubics outside the grid, as `NdBSpline(..., extrapolate=True)` and MATLAB's
//!   `griddedInterpolant(..., 'spline')` do. The tables are small (a few hundred KB for a 128 px image, against
//!   megabytes for a cubic per cell), so that threads do not compete for the shared cache.

use std::cell::RefCell;
use std::collections::HashMap;
use std::sync::Arc;

use crate::numerics::fitpack::fpbspl;
use crate::numerics::regrid::regrid;

/// The mirroring of `warpS.m`: a position beyond `last` or below 1 is reflected back into the grid. A position that is
/// not a number comes out as `last`.
#[inline(always)]
pub fn reflect(position: f64, last: f64) -> f64 {
    last - position.max(last) + position.min(last).max(2.0 - position)
}

/// One unit cell of one axis: the first (0-based) of its four active B-splines, and each one's cubic about the cell's
/// low end, indexed `[power][B-spline]` so that the four values are computed side by side.
#[derive(Clone, Copy)]
#[repr(C, align(64))]
struct Cell {
    power: [[f64; 4]; 4],
    first: usize,
}

/// Four numbers on a 32-byte boundary, so that a vector stored here is forwarded to the loads that read it back.
#[derive(Clone, Copy, Default)]
#[repr(C, align(32))]
struct Aligned<T>([T; 4]);

impl Cell {
    #[inline(always)]
    fn basis(&self, d: f64) -> [f64; 4] {
        std::array::from_fn(|a| {
            ((self.power[3][a] * d + self.power[2][a]) * d + self.power[1][a]) * d + self.power[0][a]
        })
    }
}

/// See the module documentation. Knot vectors are stored 1-based (element 0 unused) as FITPACK has them.
pub struct BicubicSpline {
    rows: usize,
    cols: usize,
    t1x: Vec<f64>,
    t1y: Vec<f64>,
    coefficients: Vec<f64>,
    x_cells: Arc<Vec<Cell>>,
    y_cells: Arc<Vec<Cell>>,
}

/// What depends only on the number of points along one axis: knots, the factored collocation matrix and the cell
/// tables. Kept per thread, one for each length.
struct Axis {
    /// `[0.0]` followed by the knots.
    t1: Vec<f64>,
    /// LU factors of the collocation matrix (no pivoting: a B-spline collocation matrix is totally positive), which
    /// has at most three diagonals on each side of the main one: `lower[i][d] = L(i, i - 3 + d)`,
    /// `upper[i][d] = U(i, i + 1 + d)`.
    lower: Vec<[f64; 3]>,
    upper: Vec<[f64; 3]>,
    inverse_pivot: Vec<f64>,
    cells: Arc<Vec<Cell>>,
}

impl Axis {
    fn new(points: usize) -> Self {
        let mut t1 = vec![0.0, 1.0, 1.0, 1.0, 1.0];
        t1.extend((3..=points - 2).map(|v| v as f64));
        t1.extend([points as f64; 4]);
        let mut band = vec![[0.0f64; 7]; points]; // band[i][d] = A(i, i - 3 + d)
        for (i, row) in band.iter_mut().enumerate() {
            let x = (i + 1) as f64;
            let mut l = 4;
            while x >= t1[l + 1] && l != points {
                l += 1;
            }
            let h = fpbspl(&t1, 3, x, l);
            for b in 0..4 {
                if h[b + 1] != 0.0 {
                    row[l - 4 + b + 3 - i] = h[b + 1];
                }
            }
        }
        let (mut lower, mut upper, mut inverse_pivot) =
            (vec![[0.0; 3]; points], vec![[0.0; 3]; points], vec![0.0; points]);
        for i in 0..points {
            let mut row = band[i];
            for d in 0..3 {
                if i + d < 3 {
                    continue;
                }
                let k = i + d - 3;
                let factor = row[d] * inverse_pivot[k];
                lower[i][d] = factor;
                for e in 0..3 {
                    row[d + 1 + e] -= factor * upper[k][e];
                }
            }
            upper[i] = [row[4], row[5], row[6]];
            inverse_pivot[i] = 1.0 / row[3];
        }
        let cells = Arc::new(axis_cells(&t1, points));
        Self { t1, lower, upper, inverse_pivot, cells }
    }

    /// Solve `A x = z` in place for every column of `values` (`points x width`), a row at a time.
    fn solve(&self, values: &mut [f64], width: usize) {
        let points = self.inverse_pivot.len();
        let subtract = |values: &mut [f64], target: usize, source: usize, factor: f64| {
            if factor != 0.0 {
                let (low, high) = values.split_at_mut(target.max(source) * width);
                let (to, from) = if target < source {
                    (&mut low[target * width..(target + 1) * width], &high[..width])
                } else {
                    (&mut high[..width], &low[source * width..(source + 1) * width])
                };
                for (t, f) in to.iter_mut().zip(from) {
                    *t -= factor * f;
                }
            }
        };
        for i in 1..points {
            for d in 0..3 {
                if i + d >= 3 {
                    subtract(values, i, i + d - 3, self.lower[i][d]);
                }
            }
        }
        for i in (0..points).rev() {
            for e in 0..3 {
                if i + 1 + e < points {
                    subtract(values, i, i + 1 + e, self.upper[i][e]);
                }
            }
            for v in &mut values[i * width..(i + 1) * width] {
                *v *= self.inverse_pivot[i];
            }
        }
    }
}

fn axis(points: usize) -> Arc<Axis> {
    thread_local! {
        static AXES: RefCell<HashMap<usize, Arc<Axis>>> = RefCell::new(HashMap::new());
    }
    AXES.with(|axes| axes.borrow_mut().entry(points).or_insert_with(|| Arc::new(Axis::new(points))).clone())
}

fn transpose(values: &[f64], rows: usize, cols: usize) -> Vec<f64> {
    let mut out = vec![0.0; rows * cols];
    for (i, row) in values.chunks_exact(cols).enumerate() {
        for (j, &v) in row.iter().enumerate() {
            out[j * rows + i] = v;
        }
    }
    out
}

impl BicubicSpline {
    /// Fit the spline to `values` (row-major, `rows x cols`, both at least 4) with FITPACK.
    pub fn new(values: &[f64], rows: usize, cols: usize) -> Result<Self, String> {
        Self::fit(values, rows, cols)
    }

    fn check(values: &[f64], rows: usize, cols: usize) -> Result<(), String> {
        if rows < 4 || cols < 4 {
            return Err(format!("a cubic spline needs at least 4 points per axis, got {rows} x {cols}"));
        }
        if values.len() != rows * cols {
            return Err(format!("{} values for a {rows} x {cols} grid", values.len()));
        }
        Ok(())
    }

    /// The FITPACK fit (coefficients as SciPy's).
    pub fn fit(values: &[f64], rows: usize, cols: usize) -> Result<Self, String> {
        Self::check(values, rows, cols)?;
        let x: Vec<f64> = (1..=rows).map(|v| v as f64).collect();
        let y: Vec<f64> = (1..=cols).map(|v| v as f64).collect();
        let fit = regrid(&x, &y, values, [x[0], x[rows - 1], y[0], y[cols - 1]], 3, 3, 0.0, 20);
        if fit.ier > 0 {
            return Err(format!("FITPACK regrid failed with ier = {}", fit.ier));
        }
        let mut t1x = vec![0.0];
        t1x.extend(&fit.tx);
        let mut t1y = vec![0.0];
        t1y.extend(&fit.ty);
        let (x_cells, y_cells) = (axis(rows).cells.clone(), axis(cols).cells.clone());
        Ok(Self { rows, cols, t1x, t1y, coefficients: fit.c, x_cells, y_cells })
    }

    /// The same spline from the collocation systems `Ax C Ay^T = values`, to rounding level.
    pub fn new_fast(values: &[f64], rows: usize, cols: usize) -> Result<Self, String> {
        Self::check(values, rows, cols)?;
        let (x, y) = (axis(rows), axis(cols));
        let mut along = values.to_vec();
        x.solve(&mut along, cols);
        let mut across = transpose(&along, rows, cols);
        y.solve(&mut across, rows);
        let coefficients = transpose(&across, cols, rows);
        Ok(Self {
            rows,
            cols,
            t1x: x.t1.clone(),
            t1y: y.t1.clone(),
            coefficients,
            x_cells: x.cells.clone(),
            y_cells: y.cells.clone(),
        })
    }

    pub fn rows(&self) -> usize {
        self.rows
    }

    pub fn cols(&self) -> usize {
        self.cols
    }

    /// The B-spline knots (without FITPACK's padding element) and coefficients, as SciPy's `tck` has them.
    pub fn knots_and_coefficients(&self) -> (&[f64], &[f64], &[f64]) {
        (&self.t1x[1..], &self.t1y[1..], &self.coefficients)
    }

    /// FITPACK's `fpbisp` for one point; arguments outside the grid are clamped to it.
    #[inline]
    pub fn eval_fitpack(&self, r: f64, c: f64) -> f64 {
        if r.is_nan() || c.is_nan() {
            return f64::NAN;
        }
        let (nx, ny) = (self.t1x.len() - 1, self.t1y.len() - 1);
        let (nkx1, nky1) = (nx - 4, ny - 4);
        let locate = |t1: &[f64], nk1: usize, v: f64| {
            let arg = v.max(t1[4]).min(t1[nk1 + 1]);
            let mut l = 4;
            while arg >= t1[l + 1] && l != nk1 {
                l += 1;
            }
            (arg, l)
        };
        let (ax, lx) = locate(&self.t1x, nkx1, r);
        let (ay, ly) = locate(&self.t1y, nky1, c);
        let hx = fpbspl(&self.t1x, 3, ax, lx);
        let hy = fpbspl(&self.t1y, 3, ay, ly);
        let mut l1 = (lx - 4) * nky1 + (ly - 4);
        let mut sp = 0.0;
        for i1 in 1..=4 {
            let mut l2 = l1;
            for j1 in 1..=4 {
                sp += self.coefficients[l2] * hx[i1] * hy[j1];
                l2 += 1;
            }
            l1 += nky1;
        }
        sp
    }

    /// The cell `r` lies in (the nearest one outside the grid) and the distance from its low end. Not-a-number
    /// positions give a not-a-number distance.
    #[inline(always)]
    fn locate(r: f64, points: usize) -> (usize, f64) {
        let i = ((r.floor() as isize) - 1).clamp(0, points as isize - 2) as usize;
        (i, r - (i + 1) as f64)
    }

    /// The spline at one point. Positions outside the grid use the polynomial of the nearest cell, which is the
    /// end-cubic continuation. Not-a-number positions give not-a-number.
    #[inline]
    pub fn eval(&self, r: f64, c: f64) -> f64 {
        let ((i, dr), (j, dc)) = (Self::locate(r, self.rows), Self::locate(c, self.cols));
        let (x, y) = (&self.x_cells[i], &self.y_cells[j]);
        let (u, v) = (x.basis(dr), y.basis(dc));
        let mut sum = 0.0;
        for (a, &u) in u.iter().enumerate() {
            let start = (x.first + a) * self.cols + y.first;
            let row = &self.coefficients[start..start + 4];
            sum += u * (row[0] * v[0] + row[1] * v[1] + row[2] * v[2] + row[3] * v[3]);
        }
        sum
    }

    /// [`eval`](Self::eval) at every `(r[k], c[k])`, with AVX2 and FMA where the processor has them (the results then
    /// differ from `eval`'s by rounding).
    pub fn eval_many(&self, r: &[f64], c: &[f64], out: &mut [f64]) {
        assert!(r.len() == out.len() && c.len() == out.len());
        #[cfg(target_arch = "x86_64")]
        if std::arch::is_x86_feature_detected!("avx2") && std::arch::is_x86_feature_detected!("fma") {
            // SAFETY: the features are present; the lengths were checked above.
            return unsafe { self.eval_many_avx2(r, c, out) };
        }
        for ((o, &r), &c) in out.iter_mut().zip(r).zip(c) {
            *o = self.eval(r, c);
        }
    }

    /// One row of an image warp: `out[j]` is the spline at row `row - sign * down[j]` and column
    /// `j + 1 - sign * right[j]`, each [`reflect`]ed at its `last`.
    pub fn warp_row(&self, row: f64, down: &[f64], right: &[f64], sign: f64, last: (f64, f64), out: &mut [f64]) {
        assert!(down.len() == out.len() && right.len() == out.len());
        #[cfg(target_arch = "x86_64")]
        if std::arch::is_x86_feature_detected!("avx2") && std::arch::is_x86_feature_detected!("fma") {
            // SAFETY: the features are present; the lengths were checked above.
            return unsafe { self.warp_row_avx2(row, down, right, sign, last, out) };
        }
        for (j, o) in out.iter_mut().enumerate() {
            *o = self.eval(reflect(row - sign * down[j], last.0), reflect((j + 1) as f64 - sign * right[j], last.1));
        }
    }

    /// [`warp_row`](Self::warp_row), working out four positions and their cells at a time.
    #[cfg(target_arch = "x86_64")]
    #[target_feature(enable = "avx2,fma")]
    unsafe fn warp_row_avx2(
        &self,
        row: f64,
        down: &[f64],
        right: &[f64],
        sign: f64,
        last: (f64, f64),
        out: &mut [f64],
    ) {
        use std::arch::x86_64::*;
        assert!(self.coefficients.len() == self.rows * self.cols);
        let whole = out.len() & !3;
        let (rows, sign4) = (_mm256_set1_pd(row), _mm256_set1_pd(sign));
        let (last_r, last_c) = (_mm256_set1_pd(last.0), _mm256_set1_pd(last.1));
        let (one, two, zero) = (_mm256_set1_pd(1.0), _mm256_set1_pd(2.0), _mm256_setzero_pd());
        let (top_r, top_c) = (_mm256_set1_pd((self.rows - 2) as f64), _mm256_set1_pd((self.cols - 2) as f64));
        // `_mm256_max_pd` and `_mm256_min_pd` give their second argument when either is not a number
        let reflect4 = |p: __m256d, last: __m256d| {
            let inside = _mm256_max_pd(_mm256_sub_pd(two, p), _mm256_min_pd(p, last));
            _mm256_add_pd(_mm256_sub_pd(last, _mm256_max_pd(p, last)), inside)
        };
        // the cell (zero-based, the nearest one outside the grid) and the distance from its low end
        let locate = |p: __m256d, top: __m256d, cell: &mut Aligned<i32>, distance: &mut Aligned<f64>| {
            let low = _mm256_sub_pd(_mm256_floor_pd(p), one);
            let low = _mm256_min_pd(_mm256_max_pd(low, zero), top);
            _mm_storeu_si128(cell.0.as_mut_ptr().cast(), _mm256_cvttpd_epi32(low));
            _mm256_store_pd(distance.0.as_mut_ptr(), _mm256_sub_pd(p, _mm256_add_pd(low, one)));
        };
        let mut columns = _mm256_setr_pd(1.0, 2.0, 3.0, 4.0);
        let (mut i, mut j) = (Aligned::<i32>::default(), Aligned::<i32>::default());
        let (mut dr, mut dc) = (Aligned::<f64>::default(), Aligned::<f64>::default());
        for start in (0..whole).step_by(4) {
            let r = _mm256_sub_pd(rows, _mm256_mul_pd(sign4, _mm256_loadu_pd(down.as_ptr().add(start))));
            let c = _mm256_sub_pd(columns, _mm256_mul_pd(sign4, _mm256_loadu_pd(right.as_ptr().add(start))));
            locate(reflect4(r, last_r), top_r, &mut i, &mut dr);
            locate(reflect4(c, last_c), top_c, &mut j, &mut dc);
            for k in 0..4 {
                *out.get_unchecked_mut(start + k) = self.cell_value(i.0[k] as usize, dr.0[k], j.0[k] as usize, dc.0[k]);
            }
            columns = _mm256_add_pd(columns, _mm256_set1_pd(4.0));
        }
        for k in whole..out.len() {
            out[k] =
                self.eval(reflect(row - sign * down[k], last.0), reflect((k + 1) as f64 - sign * right[k], last.1));
        }
    }

    /// The cubic of cell `(i, j)` at `(dr, dc)` from its low corner.
    ///
    /// # Safety
    /// The processor must have AVX2 and FMA, and `coefficients` must hold `rows * cols` numbers.
    #[cfg(target_arch = "x86_64")]
    #[inline]
    #[target_feature(enable = "avx2,fma")]
    unsafe fn cell_value(&self, i: usize, dr: f64, j: usize, dc: f64) -> f64 {
        use std::arch::x86_64::*;
        let (x, y) = (&self.x_cells[i], &self.y_cells[j]);
        let basis = |cell: &Cell, d: f64| {
            let d = _mm256_set1_pd(d);
            let p = |k: usize| _mm256_loadu_pd(cell.power[k].as_ptr());
            _mm256_fmadd_pd(_mm256_fmadd_pd(_mm256_fmadd_pd(p(3), d, p(2)), d, p(1)), d, p(0))
        };
        let (u, v) = (basis(x, dr), basis(y, dc));
        // the four row weights are broadcast from memory, which leaves the shuffle port to the sum at the end
        let mut weights = Aligned::<f64>::default();
        _mm256_store_pd(weights.0.as_mut_ptr(), u);
        let weight = |a: usize| _mm256_broadcast_sd(&weights.0[a]);
        // every cell's first B-spline is at most `points - 4`, so these 4 x 4 coefficients are inside the array
        let first = self.coefficients.as_ptr().add(x.first * self.cols + y.first);
        let mut sum = _mm256_mul_pd(weight(0), _mm256_loadu_pd(first));
        sum = _mm256_fmadd_pd(weight(1), _mm256_loadu_pd(first.add(self.cols)), sum);
        sum = _mm256_fmadd_pd(weight(2), _mm256_loadu_pd(first.add(2 * self.cols)), sum);
        sum = _mm256_fmadd_pd(weight(3), _mm256_loadu_pd(first.add(3 * self.cols)), sum);
        let product = _mm256_mul_pd(sum, v);
        let half = _mm_add_pd(_mm256_castpd256_pd128(product), _mm256_extractf128_pd::<1>(product));
        _mm_cvtsd_f64(_mm_add_sd(half, _mm_unpackhi_pd(half, half)))
    }

    #[cfg(target_arch = "x86_64")]
    #[target_feature(enable = "avx2,fma")]
    unsafe fn eval_many_avx2(&self, r: &[f64], c: &[f64], out: &mut [f64]) {
        assert!(self.coefficients.len() == self.rows * self.cols);
        for ((o, &r), &c) in out.iter_mut().zip(r).zip(c) {
            let ((i, dr), (j, dc)) = (Self::locate(r, self.rows), Self::locate(c, self.cols));
            *o = self.cell_value(i, dr, j, dc);
        }
    }
}

/// Per unit cell `[k + 1, k + 2]` of one axis: its four active B-splines and each one's cubic about `k + 1`. The B-spline values are sampled at
/// four points of the cell with `fpbspl` and the Vandermonde system solved (exact for a cubic piece).
fn axis_cells(t1: &[f64], points: usize) -> Vec<Cell> {
    let nk1 = t1.len() - 1 - 4;
    let s: [f64; 4] = [0.0, 1.0 / 3.0, 2.0 / 3.0, 1.0];
    let mut a = [[0.0f64; 8]; 4];
    for j in 0..4 {
        for q in 0..4 {
            a[j][q] = s[j].powi(q as i32);
        }
        a[j][4 + j] = 1.0;
    }
    for c in 0..4 {
        let piv = (c..4).max_by(|&i, &j| a[i][c].abs().partial_cmp(&a[j][c].abs()).unwrap()).unwrap();
        a.swap(c, piv);
        let d = a[c][c];
        for k in 0..8 {
            a[c][k] /= d;
        }
        for r in 0..4 {
            if r != c {
                let f = a[r][c];
                for k in 0..8 {
                    a[r][k] -= f * a[c][k];
                }
            }
        }
    }
    let vinv = |q: usize, j: usize| a[q][4 + j];
    (0..points - 1)
        .map(|k| {
            let xk = (k + 1) as f64;
            let arg = xk + 0.5;
            let mut l = 4;
            while arg >= t1[l + 1] && l != nk1 {
                l += 1;
            }
            let hs: Vec<[f64; 8]> = s.iter().map(|&sj| fpbspl(t1, 3, xk + sj, l)).collect();
            let power =
                std::array::from_fn(|q| std::array::from_fn(|b| (0..4).map(|j| vinv(q, j) * hs[j][b + 1]).sum()));
            Cell { power, first: l - 4 }
        })
        .collect()
}

#[cfg(test)]
mod tests {
    use super::*;

    fn surface(rows: usize, cols: usize) -> Vec<f64> {
        (0..rows * cols)
            .map(|k| {
                let (i, j) = ((k / cols) as f64, (k % cols) as f64);
                (0.31 * i).sin() * (0.17 * j).cos() + 0.01 * i * j
            })
            .collect()
    }

    #[test]
    fn interpolates_the_grid_values() {
        let (rows, cols) = (17, 13);
        let z = surface(rows, cols);
        let s = BicubicSpline::new(&z, rows, cols).unwrap();
        for i in 0..rows {
            for j in 0..cols {
                let want = z[i * cols + j];
                assert!((s.eval((i + 1) as f64, (j + 1) as f64) - want).abs() < 1e-12);
                assert!((s.eval_fitpack((i + 1) as f64, (j + 1) as f64) - want).abs() < 1e-12);
            }
        }
    }

    #[test]
    fn the_two_evaluators_agree_between_grid_points() {
        let (rows, cols) = (33, 29);
        let z = surface(rows, cols);
        let s = BicubicSpline::new(&z, rows, cols).unwrap();
        let mut worst: f64 = 0.0;
        for k in 0..2000 {
            let r = 1.0 + (rows as f64 - 1.0) * ((k * 7919 % 1000) as f64 / 999.0);
            let c = 1.0 + (cols as f64 - 1.0) * ((k * 104729 % 1000) as f64 / 999.0);
            worst = worst.max((s.eval(r, c) - s.eval_fitpack(r, c)).abs());
        }
        assert!(worst < 1e-12, "{worst}");
    }

    #[test]
    fn a_cubic_surface_is_reproduced_everywhere_including_beyond_the_grid() {
        // Not-a-knot splines reproduce cubics exactly, and the end cubic continues the cubic outside the grid.
        let (rows, cols) = (12, 12);
        let f = |r: f64, c: f64| 0.5 * r * r * r - 2.0 * r * c + c * c * c * 0.1 + 3.0;
        let z: Vec<f64> = (0..rows * cols).map(|k| f(((k / cols) + 1) as f64, ((k % cols) + 1) as f64)).collect();
        let s = BicubicSpline::new(&z, rows, cols).unwrap();
        for &(r, c) in &[(2.5, 3.25), (-4.0, 6.0), (15.5, -2.0), (0.2, 14.0), (12.0, 12.0)] {
            assert!((s.eval(r, c) - f(r, c)).abs() < 1e-9 * (1.0 + f(r, c).abs()), "({r}, {c})");
        }
    }

    #[test]
    fn the_fast_fit_is_the_fitpack_spline_to_rounding() {
        for &(rows, cols) in &[(4, 4), (5, 9), (33, 33), (65, 40), (129, 129)] {
            let z = surface(rows, cols);
            let (a, b) =
                (BicubicSpline::new(&z, rows, cols).unwrap(), BicubicSpline::new_fast(&z, rows, cols).unwrap());
            let (ax, ay, ac) = a.knots_and_coefficients();
            let (bx, by, bc) = b.knots_and_coefficients();
            assert!(ax == bx && ay == by, "{rows} x {cols}");
            let scale = ac.iter().fold(1.0f64, |m, v| m.max(v.abs()));
            let worst = ac.iter().zip(bc).fold(0.0f64, |m, (p, q)| m.max((p - q).abs()));
            assert!(worst < 1e-12 * scale, "{rows} x {cols}: {worst}");
        }
    }

    #[test]
    fn many_points_at_once_agree_with_one_at_a_time() {
        let (rows, cols) = (33, 29);
        let s = BicubicSpline::new_fast(&surface(rows, cols), rows, cols).unwrap();
        let mut r: Vec<f64> = (0..501).map(|k| -3.0 + 40.0 * ((k * 7919 % 1000) as f64 / 999.0)).collect();
        let c: Vec<f64> = (0..501).map(|k| -3.0 + 36.0 * ((k * 104729 % 1000) as f64 / 999.0)).collect();
        r[7] = f64::NAN;
        let mut out = vec![0.0; r.len()];
        s.eval_many(&r, &c, &mut out);
        for k in 0..r.len() {
            let one = s.eval(r[k], c[k]);
            assert!(
                one.is_nan() && out[k].is_nan() || (one - out[k]).abs() < 1e-12 * (1.0 + one.abs()),
                "{k}: {one} {}",
                out[k]
            );
        }
    }

    #[test]
    fn a_warped_row_is_the_spline_at_the_reflected_positions() {
        let (rows, cols) = (33, 29);
        let s = BicubicSpline::new_fast(&surface(rows, cols), rows, cols).unwrap();
        // flows that leave the grid on every side, and one that is not a number
        let mut down: Vec<f64> = (0..30).map(|k| ((k * 7919 % 101) as f64 - 50.0) / 1.7).collect();
        let right: Vec<f64> = (0..30).map(|k| ((k * 104729 % 97) as f64 - 48.0) / 2.3).collect();
        down[5] = f64::NAN;
        let last = (rows as f64, cols as f64);
        for row in [1.0, 2.0, 17.0, 32.0] {
            let mut out = vec![0.0; down.len()];
            s.warp_row(row, &down, &right, -0.5, last, &mut out);
            for (k, &got) in out.iter().enumerate() {
                let want =
                    s.eval(reflect(row + 0.5 * down[k], last.0), reflect((k + 1) as f64 + 0.5 * right[k], last.1));
                assert!((got - want).abs() < 1e-12 * (1.0 + want.abs()), "row {row}, {k}: {got} {want}");
            }
        }
    }

    #[test]
    fn nan_positions_give_nan() {
        let z = surface(8, 8);
        let s = BicubicSpline::new(&z, 8, 8).unwrap();
        assert!(s.eval(f64::NAN, 3.0).is_nan());
        assert!(s.eval(3.0, f64::NAN).is_nan());
    }
}
