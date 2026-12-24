//! Automatic primary shear-zone (PSZ) polygon and bulk-to-chip streamline rake placement.
//!
//! Grids are row-major `rows x cols` (`x_grid[i * cols + j]`). Every choice the reference implementation makes between pixels (the
//! first maximum, the component with the larger score, the first usable column) is made the same way here, so the
//! results differ from NumPy's only by rounding of the covariance and projections.

use crate::numerics::interp::linspace;
use crate::numerics::label::label;
use crate::numerics::stats::median;
use crate::numerics::sum::pairwise_sum;

/// Why a detection could not be made; the Python wrapper turns them into the exceptions the reference implementation raises.
#[derive(Clone, Debug, PartialEq, Eq)]
pub enum RoiError {
    /// `ValueError`: no valid shear-rate pixel (PSZ) or no valid pixel at all (rake).
    NoValidPixels(&'static str),
    /// `IndexError`: the fallback column of the rake has no valid pixel (NumPy's `vr[0]` of an empty array).
    EmptyColumn,
}

/// A tool mask already cut to the grid (`tool_mask[:rows, :cols]`), possibly smaller than the grid.
#[derive(Clone, Copy, Debug)]
pub struct ToolMask<'a> {
    /// `true` on the tool, row by row.
    pub data: &'a [bool],
    /// Rows.
    pub rows: usize,
    /// Columns.
    pub cols: usize,
}

/// The eigen-decomposition of the symmetric matrix `[[a, b], [b, c]]` the way LAPACK's `dsyevd` (what
/// `np.linalg.eigh` calls, upper triangle ignored) returns it for a 2 x 2 matrix: eigenvalues ascending and the
/// eigenvectors as columns, `vectors[row][column]`, with LAPACK's signs. That is `dlaev2` (the rotation that
/// diagonalises the block) as applied by `dsteqr` to the identity, then the ascending sort of `dsteqr`.
///
/// The tridiagonal reduction of a 2 x 2 matrix is the identity (`dlarfg` of one element gives `tau = 0`), `dstedc`
/// hands matrices of up to 25 rows to `dsteqr`, and `dsteqr`'s two branches (QL and QR) make the same call for a 2 x 2
/// block. Not reproduced: the scaling of matrices whose largest element is below 1e-146 or above 1e145.
pub fn eigh2(a: f64, b: f64, c: f64) -> ([f64; 2], [[f64; 2]; 2]) {
    const EPS: f64 = 1.110_223_024_625_156_5e-16; // dlamch('E'), 2^-53
    const SAFMIN: f64 = f64::MIN_POSITIVE;
    // dsteqr: a subdiagonal element this small is set to zero and the matrix splits into 1 x 1 blocks
    let negligible = b == 0.0
        || b.abs() <= a.abs().sqrt() * c.abs().sqrt() * EPS
        || b * b <= (EPS * EPS * a.abs()) * c.abs() + SAFMIN;
    let (mut d, mut z) = if negligible {
        ([a, c], [[1.0, 0.0], [0.0, 1.0]])
    } else {
        let (rt1, rt2, cs1, sn1) = dlaev2(a, b, c);
        // z = dlasr applied to the identity: columns (cs, sn) and (-sn, cs)
        ([rt1, rt2], [[cs1, -sn1], [sn1, cs1]])
    };
    if d[1] < d[0] {
        d.swap(0, 1);
        for row in z.iter_mut() {
            row.swap(0, 1);
        }
    }
    (d, z)
}

/// LAPACK `dlaev2`: eigenvalues `rt1` (the larger in absolute value) and `rt2` of `[[a, b], [b, c]]` and the unit
/// eigenvector `(cs1, sn1)` of `rt1`.
fn dlaev2(a: f64, b: f64, c: f64) -> (f64, f64, f64, f64) {
    let sm = a + c;
    let df = a - c;
    let adf = df.abs();
    let tb = b + b;
    let ab = tb.abs();
    let (acmx, acmn) = if a.abs() > c.abs() { (a, c) } else { (c, a) };
    let rt = if adf > ab {
        adf * (1.0 + (ab / adf) * (ab / adf)).sqrt()
    } else if adf < ab {
        ab * (1.0 + (adf / ab) * (adf / ab)).sqrt()
    } else {
        ab * std::f64::consts::SQRT_2
    };
    let (rt1, rt2, sgn1);
    if sm < 0.0 {
        rt1 = 0.5 * (sm - rt);
        sgn1 = -1;
        rt2 = (acmx / rt1) * acmn - (b / rt1) * b;
    } else if sm > 0.0 {
        rt1 = 0.5 * (sm + rt);
        sgn1 = 1;
        rt2 = (acmx / rt1) * acmn - (b / rt1) * b;
    } else {
        rt1 = 0.5 * rt;
        rt2 = -0.5 * rt;
        sgn1 = 1;
    }
    let (cs, sgn2) = if df >= 0.0 { (df + rt, 1) } else { (df - rt, -1) };
    let acs = cs.abs();
    let (mut cs1, mut sn1);
    if acs > ab {
        let ct = -tb / cs;
        sn1 = 1.0 / (1.0 + ct * ct).sqrt();
        cs1 = ct * sn1;
    } else if ab == 0.0 {
        cs1 = 1.0;
        sn1 = 0.0;
    } else {
        let tn = -cs / tb;
        cs1 = 1.0 / (1.0 + tn * tn).sqrt();
        sn1 = tn * cs1;
    }
    if sgn1 == sgn2 {
        let tn = cs1;
        cs1 = -sn1;
        sn1 = tn;
    }
    (rt1, rt2, cs1, sn1)
}

/// `np.percentile(values, q, method="linear")` (`q` in percent) of finite values, with NumPy's `_lerp` rounding.
pub fn percentile_linear(values: &[f64], q: f64) -> f64 {
    let n = values.len();
    if n == 0 {
        return f64::NAN;
    }
    let mut v = values.to_vec();
    v.sort_by(|a, b| a.total_cmp(b));
    let virtual_index = (n as f64 - 1.0) * (q / 100.0);
    if virtual_index >= (n - 1) as f64 {
        return v[n - 1];
    }
    let previous = virtual_index.floor();
    let gamma = virtual_index - previous;
    let (a, b) = (v[previous as usize], v[previous as usize + 1]);
    let diff = b - a;
    if gamma >= 0.5 {
        b - diff * (1.0 - gamma)
    } else {
        a + diff * gamma
    }
}

/// `_tool_tip_xy`: the tool tip (lowest tool row, the leftmost tool pixel within five rows of it), else the peak shear
/// rate, else the middle of the grid.
fn tool_tip_xy(xg: &[f64], yg: &[f64], sr: &[f64], rows: usize, cols: usize, tool: Option<ToolMask>) -> (f64, f64) {
    if let Some(tm) = tool {
        let mut tip_r: Option<usize> = None;
        for r in 0..tm.rows {
            if tm.data[r * tm.cols..(r + 1) * tm.cols].iter().any(|&t| t) {
                tip_r = Some(r);
            }
        }
        if let Some(tip_r) = tip_r {
            let first = tip_r.saturating_sub(5);
            let mut tip_c = usize::MAX;
            for r in first..=tip_r {
                if let Some(c) = tm.data[r * tm.cols..(r + 1) * tm.cols].iter().position(|&t| t) {
                    tip_c = tip_c.min(c);
                }
            }
            return (xg[tip_r * cols + tip_c], yg[tip_r * cols + tip_c]);
        }
    }
    if sr.iter().any(|v| v.is_finite()) {
        // np.nanargmax: the first maximum among the numbers
        let mut best: Option<usize> = None;
        for (i, &v) in sr.iter().enumerate() {
            if v.is_nan() {
                continue;
            }
            if best.is_none_or(|b| v > sr[b]) {
                best = Some(i);
            }
        }
        let idx = best.expect("a finite value exists");
        return (xg[idx], yg[idx]);
    }
    let mid = (rows / 2) * cols + cols / 2;
    (xg[mid], yg[mid])
}

/// `detect_psz_polygon`: the four corners (a `(4, 2)` array, row-major `[x, y]` pairs) of the oriented rectangle that
/// encloses the primary shear zone.
#[allow(clippy::too_many_arguments)]
pub fn detect_psz_polygon(
    xg: &[f64],
    yg: &[f64],
    sr: &[f64],
    valid_mask: &[bool],
    rows: usize,
    cols: usize,
    tool: Option<ToolMask>,
    h_m: Option<f64>,
    pixel_size_m: f64,
) -> Result<[[f64; 2]; 4], RoiError> {
    let n_pix = rows * cols;
    assert!(xg.len() == n_pix && yg.len() == n_pix && sr.len() == n_pix && valid_mask.len() == n_pix);
    let valid: Vec<bool> = (0..n_pix).map(|i| valid_mask[i] && sr[i].is_finite()).collect();
    if !valid.iter().any(|&v| v) {
        return Err(RoiError::NoValidPixels("No valid shear-rate pixels available for PSZ detection."));
    }

    let (tip_x, tip_y) = tool_tip_xy(xg, yg, sr, rows, cols, tool);
    let h_px = match h_m {
        Some(h) if h > 0.0 => h / pixel_size_m,
        _ => 40.0,
    };
    let search_h = (3.5 * h_px).max(100.0);
    let search_w = (5.5 * h_px).max(150.0);

    let mut roi: Vec<bool> = (0..n_pix)
        .map(|i| {
            valid[i]
                && xg[i] >= tip_x - search_w
                && xg[i] <= tip_x + 12.0
                && yg[i] >= tip_y - search_h
                && yg[i] <= tip_y + (0.75 * h_px).max(25.0)
        })
        .collect();
    if roi.iter().filter(|&&r| r).count() < 16 {
        roi = valid.clone();
    }

    let vals: Vec<f64> = (0..n_pix).filter(|&i| roi[i]).map(|i| sr[i]).collect();
    let valid_values: Vec<f64> = (0..n_pix).filter(|&i| valid[i]).map(|i| sr[i]).collect();
    let bg = median(&valid_values);
    let p98 = percentile_linear(&vals, 98.0);
    let thresh = bg + 0.35 * (p98 - bg).max(0.0);
    let band: Vec<bool> = (0..n_pix).map(|i| roi[i] && sr[i] >= thresh).collect();

    let (labels, n_comp) = label(&band, rows, cols, false);
    let points: Vec<usize> = if n_comp > 0 {
        let mut members: Vec<Vec<usize>> = vec![Vec::new(); n_comp as usize];
        for (i, &l) in labels.iter().enumerate() {
            if l > 0 {
                members[l as usize - 1].push(i);
            }
        }
        let mut best_score = -1.0f64;
        let mut best: Option<usize> = None; // None: the whole band, which is what the reference implementation keeps if no component qualifies
        for (cid, comp) in members.iter().enumerate() {
            if comp.len() < 6 {
                continue;
            }
            let values: Vec<f64> = comp.iter().map(|&i| sr[i]).collect();
            let score = pairwise_sum(&values);
            if score > best_score {
                best_score = score;
                best = Some(cid);
            }
        }
        match best {
            Some(cid) => members[cid].clone(),
            None => (0..n_pix).filter(|&i| band[i]).collect(),
        }
    } else {
        (0..n_pix).filter(|&i| roi[i]).collect()
    };

    if points.len() < 4 {
        // a small box around the peak shear rate of the region of interest (the first maximum)
        let mut peak = 0usize;
        let mut peak_value = f64::NEG_INFINITY;
        let mut first = true;
        for i in 0..n_pix {
            let v = if roi[i] { sr[i] } else { f64::NEG_INFINITY };
            if first || v > peak_value {
                peak = i;
                peak_value = v;
                first = false;
            }
        }
        let (px, py) = (xg[peak], yg[peak]);
        return Ok([[px - 15.0, py - 10.0], [px + 15.0, py - 10.0], [px + 15.0, py + 10.0], [px - 15.0, py + 10.0]]);
    }

    let n = points.len();
    let xs: Vec<f64> = points.iter().map(|&i| xg[i]).collect();
    let ys: Vec<f64> = points.iter().map(|&i| yg[i]).collect();
    // pts.mean(axis=0) of an (n, 2) array adds the rows one after the other
    let (mut sx, mut sy) = (0.0, 0.0);
    for k in 0..n {
        sx += xs[k];
        sy += ys[k];
    }
    let center = [sx / n as f64, sy / n as f64];
    let cx: Vec<f64> = xs.iter().map(|v| v - center[0]).collect();
    let cy: Vec<f64> = ys.iter().map(|v| v - center[1]).collect();

    // np.cov(centered, rowvar=False): subtract the mean of each column again, c = X X^T, c *= 1 / (n - 1)
    let (mut ax, mut ay) = (0.0, 0.0);
    for k in 0..n {
        ax += cx[k];
        ay += cy[k];
    }
    let (ax, ay) = (ax / n as f64, ay / n as f64);
    let dx: Vec<f64> = cx.iter().map(|v| v - ax).collect();
    let dy: Vec<f64> = cy.iter().map(|v| v - ay).collect();
    let fact = 1.0 / (n as f64 - 1.0);
    let (cxx, cxy, cyy) = (syrk_dot(&dx, &dx) * fact, syrk_dot(&dx, &dy) * fact, syrk_dot(&dy, &dy) * fact);

    let (_, vectors) = eigh2(cxx, cxy, cyy);
    // eigenvalues ascending: the last column is the major axis, the first the minor one
    let mut u_maj = [vectors[0][1], vectors[1][1]];
    let u_min = [vectors[0][0], vectors[1][0]];
    if u_maj[0] < 0.0 {
        u_maj = [-u_maj[0], -u_maj[1]];
    }

    let (mut min_maj, mut max_maj, mut min_min, mut max_min) =
        (f64::INFINITY, f64::NEG_INFINITY, f64::INFINITY, f64::NEG_INFINITY);
    for k in 0..n {
        let p_maj = gemv_row(cx[k], cy[k], u_maj);
        let p_min = gemv_row(cx[k], cy[k], u_min);
        min_maj = min_maj.min(p_maj);
        max_maj = max_maj.max(p_maj);
        min_min = min_min.min(p_min);
        max_min = max_min.max(p_min);
    }
    let (lo_maj, hi_maj) = (min_maj - 4.0, max_maj + 4.0);
    let (lo_min, hi_min) = (min_min - 3.0, max_min + 3.0);
    let corner = |a: f64, b: f64| [center[0] + a * u_maj[0] + b * u_min[0], center[1] + a * u_maj[1] + b * u_min[1]];
    Ok([corner(lo_maj, lo_min), corner(hi_maj, lo_min), corner(hi_maj, hi_min), corner(lo_maj, hi_min)])
}

/// `X X^T` of one entry for a two-row `X`, as `np.cov` gets it from OpenBLAS: `np.dot(X, X.T)` is a `dsyrk`, whose kernel
/// adds the products one after the other with fused multiply-add inside a block of the `k` index and then adds the
/// block sums. The blocks follow OpenBLAS's driver loop (blocks of at most 128; a remainder of 129 to 255 is cut in
/// halves, the first rounded up). This is how the library on the development machine rounds (checked against NumPy for
/// every length up to 139 and a sample up to 5000); another CPU's tuning may cut the blocks elsewhere, which can only
/// matter where the covariance is a tie to the last digit (a blob symmetric about a diagonal).
fn syrk_dot(a: &[f64], b: &[f64]) -> f64 {
    const BLOCK: usize = 128;
    let n = a.len().min(b.len());
    let (mut total, mut start) = (0.0, 0usize);
    while start < n {
        let left = n - start;
        let len = if left >= 2 * BLOCK {
            BLOCK
        } else if left > BLOCK {
            left.div_ceil(2)
        } else {
            left
        };
        total += block_sum(&a[start..start + len], &b[start..start + len]);
        start += len;
    }
    total
}

/// `sum a[k] * b[k]` added in order, each product fused with the running sum when the CPU has fused multiply-add (the
/// OpenBLAS kernel is then the one with FMA); otherwise plain products. `f64::mul_add` is not used: on the
/// `x86_64-pc-windows-gnu` target it calls MinGW's `fma`, which is not correctly rounded (about one product in ten is
/// off by an ulp).
fn block_sum(a: &[f64], b: &[f64]) -> f64 {
    #[cfg(target_arch = "x86_64")]
    {
        if std::arch::is_x86_feature_detected!("fma") {
            // SAFETY: the CPU reports FMA
            return unsafe { block_sum_fma(a, b) };
        }
        a.iter().zip(b).fold(0.0, |acc, (&p, &q)| acc + p * q)
    }
    #[cfg(not(target_arch = "x86_64"))]
    {
        a.iter().zip(b).fold(0.0, |acc, (&p, &q)| p.mul_add(q, acc))
    }
}

#[cfg(target_arch = "x86_64")]
#[target_feature(enable = "fma")]
unsafe fn block_sum_fma(a: &[f64], b: &[f64]) -> f64 {
    use std::arch::x86_64::{_mm_cvtsd_f64, _mm_fmadd_sd, _mm_set_sd};
    let mut acc = _mm_set_sd(0.0);
    for k in 0..a.len().min(b.len()) {
        acc = _mm_fmadd_sd(_mm_set_sd(a[k]), _mm_set_sd(b[k]), acc);
    }
    _mm_cvtsd_f64(acc)
}

/// One element of `centered @ u` as OpenBLAS's `dgemv` rounds it: `y * u[1]` rounded, then `x * u[0]` fused onto it
/// when the CPU has fused multiply-add (NumPy 2.5.4 on the development machine, every one of 40 000 elements checked).
fn gemv_row(x: f64, y: f64, u: [f64; 2]) -> f64 {
    block_sum(&[y, x], &[u[1], u[0]])
}

/// `np.searchsorted(a, v, side="left")` of a sorted array, NaN sorting last.
fn searchsorted_left(a: &[f64], v: f64) -> usize {
    let less = |x: f64, y: f64| x < y || (y.is_nan() && !x.is_nan());
    let (mut lo, mut hi) = (0usize, a.len());
    while lo < hi {
        let mid = lo + (hi - lo) / 2;
        if less(a[mid], v) {
            lo = mid + 1;
        } else {
            hi = mid;
        }
    }
    lo
}

/// `np.median` of integers, as the float NumPy returns.
fn median_of_indices(sorted: &[usize]) -> f64 {
    let n = sorted.len();
    if n % 2 == 1 {
        sorted[n / 2] as f64
    } else {
        (sorted[n / 2 - 1] as f64 + sorted[n / 2] as f64) / 2.0
    }
}

/// `detect_rake_line`: the `x` and `y` positions of `n_streams` rake points on a column of the incoming bulk.
/// `polygon` is the PSZ polygon (`n x 2`, row-major), `valid` is `rows x cols`; `xg` and `yg` have the same shape.
#[allow(clippy::too_many_arguments)]
pub fn detect_rake_line(
    xg: &[f64],
    yg: &[f64],
    valid: &[bool],
    rows: usize,
    cols: usize,
    polygon: &[[f64; 2]],
    tool: Option<ToolMask>,
    h_m: Option<f64>,
    pixel_size_m: f64,
    n_streams: usize,
) -> Result<(Vec<f64>, Vec<f64>), RoiError> {
    assert!(xg.len() == rows * cols && yg.len() == rows * cols && valid.len() == rows * cols);
    let x_axis: Vec<f64> = xg[..cols].to_vec();
    let y_axis: Vec<f64> = (0..rows).map(|i| yg[i * cols]).collect();

    let psz_x_min = polygon.iter().fold(f64::INFINITY, |m, p| m.min(p[0]));
    let h_px = match h_m {
        Some(h) if h > 0.0 => h / pixel_size_m,
        _ => 40.0,
    };
    let tool_rows_max =
        tool.and_then(|tm| (0..tm.rows).rev().find(|&r| tm.data[r * tm.cols..(r + 1) * tm.cols].iter().any(|&t| t)));
    let tip_y = match tool_rows_max {
        Some(r) => y_axis[r],
        None => polygon.iter().fold(f64::NEG_INFINITY, |m, p| m.max(p[1])),
    };

    let target_x = (psz_x_min - 18.0).min(x_axis[cols / 4]);
    let reference = target_x.max(x_axis[5.min(cols - 1)]);
    let mut col_start = 0usize;
    let mut best_distance = f64::INFINITY;
    for (c, &x) in x_axis.iter().enumerate() {
        let distance = (x - reference).abs();
        // np.argmin: the first minimum (a NaN is the minimum)
        if c == 0 || distance < best_distance || (distance.is_nan() && !best_distance.is_nan()) {
            best_distance = distance;
            col_start = c;
        }
    }

    let valid_rows = |c: usize| -> Vec<usize> { (0..rows).filter(|&r| valid[r * cols + c]).collect() };
    let mut candidates: Vec<usize> = (4..=col_start).rev().collect(); // range(col_start, 3, -1)
    candidates.extend(col_start + 1..searchsorted_left(&x_axis, psz_x_min));
    let mut found: Option<(usize, (f64, f64))> = None;
    for c in candidates {
        let vr = valid_rows(c);
        if vr.len() < 10 {
            continue;
        }
        let y_surf = y_axis[vr[0]];
        let y_top = y_surf + 2.0;
        let cut_limit = match h_m {
            Some(h) if h > 0.0 => y_surf + (h_px - 2.0).max(12.0),
            _ if tool.is_some() => tip_y - 2.0,
            _ => tip_y - 4.0,
        };
        let y_bot = (y_axis[*vr.last().expect("at least ten rows")] - 2.0).min(cut_limit);
        if y_bot > y_top + 6.0 {
            found = Some((c, (y_top, y_bot)));
            break;
        }
    }

    let (best_col, span) = match found {
        Some(f) => f,
        None => {
            let mut all_cols: Vec<usize> = Vec::new();
            for r in 0..rows {
                for c in 0..cols {
                    if valid[r * cols + c] {
                        all_cols.push(c);
                    }
                }
            }
            if all_cols.is_empty() {
                return Err(RoiError::NoValidPixels("No valid pixels available for streamline rake."));
            }
            all_cols.sort_unstable();
            let m = median_of_indices(&all_cols);
            let lower: Vec<usize> = all_cols.iter().copied().filter(|&c| c as f64 <= m).collect();
            let c = median_of_indices(&lower).trunc() as usize;
            let vr = valid_rows(c);
            if vr.is_empty() {
                return Err(RoiError::EmptyColumn);
            }
            (c, (y_axis[vr[0]] + 1.0, y_axis[*vr.last().expect("not empty")] - 1.0))
        }
    };

    let n_sl = n_streams.max(2);
    Ok((vec![x_axis[best_col]; n_sl], linspace(span.0, span.1, n_sl)))
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    #[cfg(target_arch = "x86_64")]
    fn the_block_sum_fuses_products_when_the_cpu_can() {
        if !std::arch::is_x86_feature_detected!("fma") {
            return;
        }
        // the rounding error of a product is exactly fma(a, b, -a*b); Dekker's split gives it without fusing
        let mut state = 99u64;
        let mut next = || {
            state = state.wrapping_mul(6364136223846793005).wrapping_add(1442695040888963407);
            1.0 + (state >> 11) as f64 / (1u64 << 53) as f64 * 1000.0
        };
        for _ in 0..2000 {
            let (a, b) = (next(), next());
            let p = a * b;
            let split = |x: f64| {
                let t = 134217729.0 * x;
                let hi = t - (t - x);
                (hi, x - hi)
            };
            let ((ah, al), (bh, bl)) = (split(a), split(b));
            let exact_error = ((ah * bh - p) + ah * bl + al * bh) + al * bl;
            // the first term puts -p in the accumulator, the second fuses a * b into it
            assert_eq!(block_sum(&[-p, a], &[1.0, b]), exact_error);
        }
    }

    #[test]
    fn syrk_dot_adds_in_blocks() {
        // exact on integers whatever the blocking
        let ones = vec![1.0; 300];
        assert_eq!(syrk_dot(&ones, &ones), 300.0);
        // up to 128 terms it is one running sum
        let a: Vec<f64> = (0..100).map(|i| 0.1 * (i as f64 + 1.0)).collect();
        assert_eq!(syrk_dot(&a, &a), block_sum(&a, &a));
        // 129 terms are cut 65 + 64
        let a: Vec<f64> = (0..129).map(|i| 0.1 * (i as f64 + 1.0)).collect();
        assert_eq!(syrk_dot(&a, &a), block_sum(&a[..65], &a[..65]) + block_sum(&a[65..], &a[65..]));
        // 300 terms are cut 128 + 86 + 86
        let a: Vec<f64> = (0..300).map(|i| 0.1 * (i as f64 + 1.0)).collect();
        let expected =
            block_sum(&a[..128], &a[..128]) + block_sum(&a[128..214], &a[128..214]) + block_sum(&a[214..], &a[214..]);
        assert_eq!(syrk_dot(&a, &a), expected);
    }

    #[test]
    fn eigh2_orders_ascending_and_keeps_lapack_signs() {
        // [[2, 1], [1, 2]]: eigenvalues 1 and 3, eigenvectors (1, -1)/sqrt 2 and (1, 1)/sqrt 2 up to LAPACK's signs
        let (w, v) = eigh2(2.0, 1.0, 2.0);
        assert!((w[0] - 1.0).abs() < 1e-15 && (w[1] - 3.0).abs() < 1e-15);
        let s = std::f64::consts::FRAC_1_SQRT_2;
        assert!((v[0][1].abs() - s).abs() < 1e-15 && (v[1][1].abs() - s).abs() < 1e-15);
        assert!((v[0][0] * v[0][1] + v[1][0] * v[1][1]).abs() < 1e-15); // orthogonal
                                                                        // a diagonal matrix keeps the identity, swapped when the second diagonal is the smaller
        let (w, v) = eigh2(1.0, 0.0, 5.0);
        assert_eq!((w, v), ([1.0, 5.0], [[1.0, 0.0], [0.0, 1.0]]));
        let (w, v) = eigh2(5.0, 0.0, 1.0);
        assert_eq!((w, v), ([1.0, 5.0], [[0.0, 1.0], [1.0, 0.0]]));
    }

    #[test]
    fn eigh2_reconstructs_the_matrix() {
        for &(a, b, c) in &[(3.0, 0.7, 1.0), (1.0, -2.0, 4.0), (-5.0, 3.0, -1.0), (1e-3, 1e-4, 2e-3), (4.0, 1e-20, 4.0)]
        {
            let (w, v) = eigh2(a, b, c);
            assert!(w[0] <= w[1]);
            let (rxx, rxy, ryy) = (
                v[0][0] * w[0] * v[0][0] + v[0][1] * w[1] * v[0][1],
                v[0][0] * w[0] * v[1][0] + v[0][1] * w[1] * v[1][1],
                v[1][0] * w[0] * v[1][0] + v[1][1] * w[1] * v[1][1],
            );
            let scale = a.abs().max(c.abs());
            assert!(
                (rxx - a).abs() < 1e-14 * scale && (rxy - b).abs() < 1e-14 * scale && (ryy - c).abs() < 1e-14 * scale,
                "{a} {b} {c}"
            );
        }
    }

    #[test]
    fn linear_percentile_matches_numpy() {
        // np.percentile([1, 2, 3, 4, 10], 98) = 4 + 0.92 * 6 = 9.52; np.percentile([5], 98) = 5
        assert!((percentile_linear(&[10.0, 1.0, 4.0, 3.0, 2.0], 98.0) - 9.52).abs() < 1e-12);
        assert_eq!(percentile_linear(&[5.0], 98.0), 5.0);
    }

    #[test]
    fn psz_is_the_rectangle_around_the_strongest_blob() {
        let (rows, cols) = (60usize, 80usize);
        let mut xg = vec![0.0; rows * cols];
        let mut yg = vec![0.0; rows * cols];
        let mut sr = vec![1.0; rows * cols];
        for i in 0..rows {
            for j in 0..cols {
                xg[i * cols + j] = j as f64 + 1.0;
                yg[i * cols + j] = i as f64 + 1.0;
                // a diagonal band of high shear rate
                if ((i as f64) - (j as f64) * 0.5 - 10.0).abs() < 2.0 && j > 20 && j < 60 {
                    sr[i * cols + j] = 100.0;
                }
            }
        }
        let valid = vec![true; rows * cols];
        let polygon = detect_psz_polygon(&xg, &yg, &sr, &valid, rows, cols, None, None, 1e-6).unwrap();
        // the search window starts at the first peak pixel (22, 20) and reaches 12 columns to its right
        let (xmin, xmax) =
            polygon.iter().fold((f64::INFINITY, f64::NEG_INFINITY), |a, p| (a.0.min(p[0]), a.1.max(p[0])));
        assert!(xmin < 22.0 && xmax > 30.0, "{xmin} {xmax}");
        // and the rake stays left of it
        let (rx, ry) = detect_rake_line(&xg, &yg, &valid, rows, cols, &polygon, None, None, 1e-6, 12).unwrap();
        assert_eq!(rx.len(), 12);
        assert!(rx.iter().all(|&x| x < xmin));
        assert!(ry.windows(2).all(|w| w[1] > w[0]));
    }

    #[test]
    fn no_valid_pixel_is_an_error() {
        let (xg, yg, sr) = (vec![0.0; 4], vec![0.0; 4], vec![f64::NAN; 4]);
        let valid = vec![true; 4];
        assert!(matches!(
            detect_psz_polygon(&xg, &yg, &sr, &valid, 2, 2, None, None, 1e-6),
            Err(RoiError::NoValidPixels(_))
        ));
    }
}
