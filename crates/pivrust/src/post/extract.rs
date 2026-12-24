//! Post-PIV geometry: point in polygon, the equivalent ellipse, bicubic sampling along a
//! polyline, the two streamline integrators and streamline trimming.
//!
//! Arrays are row-major. The arithmetic keeps the NumPy expressions' order; the streamlines are independent of each
//! other and are traced one per task on the rayon pool.

use crate::numerics::interp::{interp, linspace};
use crate::numerics::sum::pairwise_sum;
use rayon::prelude::*;

/// MATLAB `inpolygon` (interior and boundary), as `points_in_polygon` computes it: ray casting plus a boundary test with
/// tolerance 1e-12. The polygon is closed if it is not.
pub fn points_in_polygon(xq: &[f64], yq: &[f64], xv: &[f64], yv: &[f64]) -> Vec<bool> {
    debug_assert_eq!(xq.len(), yq.len());
    let n = xv.len();
    if n < 3 {
        return vec![false; xq.len()];
    }
    let (mut px, mut py) = (xv.to_vec(), yv.to_vec());
    if px[0] != px[n - 1] || py[0] != py[n - 1] {
        px.push(px[0]);
        py.push(py[0]);
    }
    let tol = 1e-12;
    let edges = px.len() - 1;
    // per-edge constants
    let table: Vec<[f64; 8]> = (0..edges)
        .map(|i| {
            let (x1, y1, x2, y2) = (px[i], py[i], px[i + 1], py[i + 1]);
            let (dx, dy) = (x2 - x1, y2 - y1);
            let seg_len2 = dx * dx + dy * dy;
            [x1, y1, y2, dx, dy, seg_len2, tol * seg_len2.sqrt(), 0.0]
        })
        .collect();
    xq.par_iter()
        .zip(yq.par_iter())
        .map(|(&x, &y)| {
            let (mut inside, mut on_edge) = (false, false);
            for e in &table {
                let (x1, y1, y2, dx, dy, seg_len2, edge_tol) = (e[0], e[1], e[2], e[3], e[4], e[5], e[6]);
                if seg_len2 > 0.0 {
                    let cross = (x - x1) * dy - (y - y1) * dx;
                    let dot = (x - x1) * dx + (y - y1) * dy;
                    if cross.abs() <= edge_tol && dot >= -tol * seg_len2 && dot <= seg_len2 * (1.0 + tol) {
                        on_edge = true;
                    }
                } else if (x - x1).hypot(y - y1) <= tol {
                    on_edge = true;
                }
                if (y1 > y) != (y2 > y) {
                    let x_intersect = x1 + (y - y1) * dx / (y2 - y1);
                    if x < x_intersect {
                        inside = !inside;
                    }
                }
            }
            inside || on_edge
        })
        .collect()
}

/// `compute_equivalent_ellipse`: (angle in degrees, major length, minor length, centroid x, centroid y).
pub fn compute_equivalent_ellipse(xv: &[f64], yv: &[f64]) -> (f64, f64, f64, f64, f64) {
    let n = xv.len();
    if n == 0 {
        return (0.0, 0.0, 0.0, 0.0, 0.0);
    }
    let xn: Vec<f64> = (0..n).map(|i| xv[(i + 1) % n]).collect();
    let yn: Vec<f64> = (0..n).map(|i| yv[(i + 1) % n]).collect();
    let ct: Vec<f64> = (0..n).map(|i| xv[i] * yn[i] - xn[i] * yv[i]).collect();
    let area_signed = pairwise_sum(&ct) / 2.0;
    if area_signed.abs() < 1e-10 {
        let mean = |a: &[f64]| pairwise_sum(a) / a.len() as f64;
        return (0.0, 0.0, 0.0, mean(xv), mean(yv));
    }
    let weighted =
        |f: &dyn Fn(usize) -> f64| -> f64 { pairwise_sum(&(0..n).map(|i| f(i) * ct[i]).collect::<Vec<_>>()) };
    let cx = weighted(&|i| xv[i] + xn[i]) / (6.0 * area_signed);
    let cy = weighted(&|i| yv[i] + yn[i]) / (6.0 * area_signed);
    let iyy = weighted(&|i| xv[i] * xv[i] + xv[i] * xn[i] + xn[i] * xn[i]) / 12.0;
    let ixx = weighted(&|i| yv[i] * yv[i] + yv[i] * yn[i] + yn[i] * yn[i]) / 12.0;
    let ixy = weighted(&|i| 2.0 * xv[i] * yv[i] + 2.0 * xn[i] * yn[i] + xv[i] * yn[i] + xn[i] * yv[i]) / 24.0;
    let mu_yy = iyy / area_signed - cx * cx;
    let mu_xx = ixx / area_signed - cy * cy;
    let mu_xy = ixy / area_signed - cx * cy;
    let disc = ((mu_yy - mu_xx).powi(2) + 4.0 * mu_xy * mu_xy).max(0.0).sqrt();
    let lam1 = ((mu_yy + mu_xx + disc) / 2.0).max(0.0);
    let lam2 = ((mu_yy + mu_xx - disc) / 2.0).max(0.0);
    let angle = (0.5 * (2.0 * mu_xy).atan2(mu_yy - mu_xx)).to_degrees();
    (angle, 4.0 * lam1.sqrt(), 4.0 * lam2.sqrt(), cx, cy)
}

fn keys_weights(t: f64) -> [f64; 4] {
    let t2 = t * t;
    let t3 = t2 * t;
    [-0.5 * t3 + t2 - 0.5 * t, 1.5 * t3 - 2.5 * t2 + 1.0, -1.5 * t3 + 2.0 * t2 + 0.5 * t, 0.5 * t3 - 0.5 * t2]
}

/// `_bicubic_interp2`: Keys' bicubic convolution (a = -0.5) of a `rows x cols` field on the axes `x_axis`, `y_axis`;
/// NaN outside the grid.
pub fn bicubic_interp2(
    field: &[f64],
    rows: usize,
    cols: usize,
    x_axis: &[f64],
    y_axis: &[f64],
    xq: &[f64],
    yq: &[f64],
) -> Vec<f64> {
    let (x0, x1) = (x_axis[0], x_axis[x_axis.len() - 1]);
    let (y0, y1) = (y_axis[0], y_axis[y_axis.len() - 1]);
    let dx = (x1 - x0) / (cols.saturating_sub(1)).max(1) as f64;
    let dy = (y1 - y0) / (rows.saturating_sub(1)).max(1) as f64;
    xq.iter()
        .zip(yq)
        .map(|(&xv, &yv)| {
            let fx = (xv - x0) / dx;
            let fy = (yv - y0) / dy;
            let in_bounds = fx >= 0.0
                && fx <= (cols - 1) as f64
                && fy >= 0.0
                && fy <= (rows - 1) as f64
                && fx.is_finite()
                && fy.is_finite();
            if !in_bounds {
                return f64::NAN;
            }
            let fx_c = fx.clamp(0.0, cols as f64 - 1.0);
            let fy_c = fy.clamp(0.0, rows as f64 - 1.0);
            let ix = (fx_c.floor() as i64).min((cols as i64 - 2).max(0));
            let iy = (fy_c.floor() as i64).min((rows as i64 - 2).max(0));
            let wx = keys_weights(fx_c - ix as f64);
            let wy = keys_weights(fy_c - iy as f64);
            let mut out = 0.0;
            for (m, oy) in [-1i64, 0, 1, 2].into_iter().enumerate() {
                let ry = (iy + oy).clamp(0, rows as i64 - 1) as usize;
                let mut row_acc = 0.0;
                for (n, ox) in [-1i64, 0, 1, 2].into_iter().enumerate() {
                    let cx = (ix + ox).clamp(0, cols as i64 - 1) as usize;
                    row_acc += wx[n] * field[ry * cols + cx];
                }
                out += wy[m] * row_acc;
            }
            out
        })
        .collect()
}

/// `sample_polyline_bicubic`: (x, y, values, distance in metres) along the polyline.
#[allow(clippy::too_many_arguments)]
pub fn sample_polyline_bicubic(
    field: &[f64],
    rows: usize,
    cols: usize,
    x_axis: &[f64],
    y_axis: &[f64],
    poly_x: &[f64],
    poly_y: &[f64],
    n_points: Option<usize>,
    pixel_size_m: f64,
) -> Result<(Vec<f64>, Vec<f64>, Vec<f64>, Vec<f64>), String> {
    if poly_x.len() < 2 {
        return Err("Polyline must have at least 2 vertices.".into());
    }
    let seg_len: Vec<f64> =
        poly_x.windows(2).zip(poly_y.windows(2)).map(|(x, y)| (x[1] - x[0]).hypot(y[1] - y[0])).collect();
    let mut arc = vec![0.0];
    let mut running = 0.0;
    for &s in &seg_len {
        running += s;
        arc.push(running);
    }
    let total_len = *arc.last().unwrap();
    let n_points = n_points.unwrap_or_else(|| {
        let dx_step = (x_axis[1] - x_axis[0]).abs().ceil().max(1.0);
        ((total_len / dx_step * 3.0).round_ties_even() as i64).max(2) as usize
    });
    let (cx, cy, dist_px) = if total_len == 0.0 {
        (vec![poly_x[0]; n_points], vec![poly_y[0]; n_points], vec![0.0; n_points])
    } else {
        let keep: Vec<usize> =
            std::iter::once(0).chain((0..seg_len.len()).filter(|&i| seg_len[i] > 0.0).map(|i| i + 1)).collect();
        let arc_u: Vec<f64> = keep.iter().map(|&i| arc[i]).collect();
        let px_u: Vec<f64> = keep.iter().map(|&i| poly_x[i]).collect();
        let py_u: Vec<f64> = keep.iter().map(|&i| poly_y[i]).collect();
        let dist_px = linspace(0.0, total_len, n_points);
        let cx = dist_px.iter().map(|&d| interp(d, &arc_u, &px_u)).collect();
        let cy = dist_px.iter().map(|&d| interp(d, &arc_u, &py_u)).collect();
        (cx, cy, dist_px)
    };
    let values = bicubic_interp2(field, rows, cols, x_axis, y_axis, &cx, &cy);
    let distance = dist_px.iter().map(|d| d * pixel_size_m).collect();
    Ok((cx, cy, values, distance))
}

// ---------------------------------------------------------------------------------------------------------------------
// mmstream2

type Path = Vec<[f64; 2]>;

/// `_mmstream2_cell`: bilinear velocity in one cell and Heun's predictor-corrector, until the path leaves the cell.
#[allow(clippy::too_many_arguments)]
fn mmstream2_cell(
    xlim: [f64; 2],
    ylim: [f64; 2],
    ulim: [f64; 4],
    vlim: [f64; 4],
    x0: f64,
    y0: f64,
    xy0: [f64; 2],
    step: f64,
) -> (Path, i64, i64) {
    let xymin = [xlim[0], ylim[0]];
    let xybox = [xlim[1] - xlim[0], ylim[1] - ylim[0]];
    // uv columns (Fortran-flattened corners): u00, u10, u01, u11 of the 2 x 2 block -> index = i + 2 j
    let uv = |ab: [f64; 2]| -> [f64; 2] {
        let mut out = [0.0; 2];
        for (c, comp) in [ulim, vlim].iter().enumerate() {
            out[c] = (1.0 - ab[0]) * ((1.0 - ab[1]) * comp[0] + ab[1] * comp[1])
                + ab[0] * ((1.0 - ab[1]) * comp[2] + ab[1] * comp[3]);
        }
        out
    };
    let tol = 1e-4;
    let n_max = (3.0 / step).round_ties_even() as usize;
    let cstep = 1.5 * step;
    let mut xy: Path = Vec::with_capacity(n_max + 1);
    xy.push([x0, y0]);
    let mut k = 0usize;
    let (mut ii, mut jj) = (0i64, 0i64);
    loop {
        let abk = [(xy[k][0] - xymin[0]) / xybox[0], (xy[k][1] - xymin[1]) / xybox[1]];
        let uvk = uv(abk);
        if !(uvk[0].is_finite() && uvk[1].is_finite()) || (k > 0 && uvk[0].abs().max(uvk[1].abs()) < tol) {
            break;
        }
        let h = (step * xybox[0].abs() / uvk[0].abs().max(tol)).min(step * xybox[1].abs() / uvk[1].abs().max(tol));
        let pred = [xy[k][0] + h * uvk[0], xy[k][1] + h * uvk[1]];
        let abi = [(pred[0] - xymin[0]) / xybox[0], (pred[1] - xymin[1]) / xybox[1]];
        let uvi = uv(abi);
        if !(uvi[0].is_finite() && uvi[1].is_finite()) {
            break;
        }
        xy.push([xy[k][0] + h * 0.5 * (uvk[0] + uvi[0]), xy[k][1] + h * 0.5 * (uvk[1] + uvi[1])]);
        k += 1;
        if k > 1 {
            let moved = ((xy[k][0] - xy[k - 2][0]) / xybox[0]).abs().max(((xy[k][1] - xy[k - 2][1]) / xybox[1]).abs());
            if moved < step / 2.0 {
                xy.truncate(k.saturating_sub(2));
                break;
            }
            let from_start = ((xy[k][0] - xy0[0]) / xybox[0]).abs().max(((xy[k][1] - xy0[1]) / xybox[1]).abs());
            if from_start <= cstep {
                xy[k] = xy0;
                break;
            }
        }
        if k == n_max {
            break;
        }
        let sign = |x: f64| -> i64 {
            if x > 0.0 {
                1
            } else if x < 0.0 {
                -1
            } else {
                0
            }
        };
        jj = sign(xybox[0]) * (-((xy[k][0] < xlim[0]) as i64) + (xy[k][0] > xlim[1]) as i64);
        ii = sign(xybox[1]) * (-((xy[k][1] < ylim[0]) as i64) + (xy[k][1] > ylim[1]) as i64);
        if jj != 0 || ii != 0 {
            break;
        }
    }
    (xy, ii, jj)
}

/// `_mmstream2_trace`: follow the field from `(x0, y0)` through neighbouring cells. Returns the path and whether it
/// closed on itself.
#[allow(clippy::too_many_arguments)]
fn mmstream2_trace(
    x_vec: &[f64],
    y_vec: &[f64],
    u: &[f64],
    v: &[f64],
    sign: f64,
    mut ilim: [i64; 2],
    mut jlim: [i64; 2],
    mut x0: f64,
    mut y0: f64,
    step: f64,
    max_steps: usize,
) -> (Path, bool) {
    let (nx, ny) = (x_vec.len() as i64, y_vec.len() as i64);
    let xy0 = [x0, y0];
    let mut chunks: Path = Vec::new();
    let mut closed = false;
    let mut steps = 0usize;
    let mut last_chunk_end: Option<[f64; 2]> = None;
    while steps < max_steps {
        let xlim = [x_vec[jlim[0] as usize], x_vec[jlim[1] as usize]];
        let ylim = [y_vec[ilim[0] as usize], y_vec[ilim[1] as usize]];
        // u[np.ix_(ilim, jlim)].ravel(order="F"): (i0,j0), (i1,j0), (i0,j1), (i1,j1)
        let at = |a: &[f64], i: i64, j: i64| sign * a[i as usize * x_vec.len() + j as usize];
        let ulim = [at(u, ilim[0], jlim[0]), at(u, ilim[1], jlim[0]), at(u, ilim[0], jlim[1]), at(u, ilim[1], jlim[1])];
        let vlim = [at(v, ilim[0], jlim[0]), at(v, ilim[1], jlim[0]), at(v, ilim[0], jlim[1]), at(v, ilim[1], jlim[1])];
        let (dxy, ii, jj) = mmstream2_cell(xlim, ylim, ulim, vlim, x0, y0, xy0, step);
        if !dxy.is_empty() {
            steps += dxy.len();
            last_chunk_end = dxy.last().copied();
            chunks.extend_from_slice(&dxy);
        }
        jlim = [jlim[0] + jj, jlim[1] + jj];
        ilim = [ilim[0] + ii, ilim[1] + ii];
        if jlim[0] < 0 || jlim[1] >= nx || ilim[0] < 0 || ilim[1] >= ny {
            break;
        }
        if (ii == 0 && jj == 0) || dxy.is_empty() {
            if last_chunk_end == Some(xy0) {
                closed = true;
            }
            break;
        }
        let last = *dxy.last().unwrap();
        x0 = last[0];
        y0 = last[1];
    }
    (chunks, closed)
}

fn nearest_cell_limits(vec: &[f64], position: f64, index: usize) -> [i64; 2] {
    let n = vec.len();
    if index == 0 {
        [0, 1]
    } else if index == n - 1 {
        [n as i64 - 2, n as i64 - 1]
    } else if (position - vec[index - 1]).abs() < (position - vec[index + 1]).abs() {
        [index as i64 - 1, index as i64]
    } else {
        [index as i64, index as i64 + 1]
    }
}

/// `integrate_mmstream2` for the starts `(x0, y0)`; `mark` is `s`, `e` or `o` (the first letter, lower case).
#[allow(clippy::too_many_arguments)]
pub fn integrate_mmstream2(
    x_vec: &[f64],
    y_vec: &[f64],
    u: &[f64],
    v: &[f64],
    x0: &[f64],
    y0: &[f64],
    mark: char,
    step: f64,
) -> Result<Vec<Path>, String> {
    if !matches!(mark, 's' | 'e' | 'o') {
        return Err("mark must be 'start', 'end', or 'on'".into());
    }
    let (nx, ny) = (x_vec.len(), y_vec.len());
    let (xmin, xmax) = x_vec.iter().fold((f64::INFINITY, f64::NEG_INFINITY), |(a, b), &x| (a.min(x), b.max(x)));
    let (ymin, ymax) = y_vec.iter().fold((f64::INFINITY, f64::NEG_INFINITY), |(a, b), &x| (a.min(x), b.max(x)));
    let max_steps = 10000;
    Ok(x0
        .par_iter()
        .zip(y0.par_iter())
        .map(|(&xi, &yi)| -> Path {
            if xi < xmin || xi > xmax || yi < ymin || yi > ymax {
                return Vec::new();
            }
            // np.argmin(|x - xx| + |y - yy|) over the meshgrid, first minimum in row-major order
            let (mut best, mut best_value) = (0usize, f64::INFINITY);
            for i in 0..ny {
                let dyv = (yi - y_vec[i]).abs();
                for j in 0..nx {
                    let value = (xi - x_vec[j]).abs() + dyv;
                    if value < best_value {
                        best_value = value;
                        best = i * nx + j;
                    }
                }
            }
            let (i, j) = (best / nx, best % nx);
            let jlim = nearest_cell_limits(x_vec, xi, j);
            let ilim = nearest_cell_limits(y_vec, yi, i);
            match mark {
                's' => mmstream2_trace(x_vec, y_vec, u, v, 1.0, ilim, jlim, xi, yi, step, max_steps).0,
                'e' => {
                    let mut path = mmstream2_trace(x_vec, y_vec, u, v, -1.0, ilim, jlim, xi, yi, step, max_steps).0;
                    path.reverse();
                    path
                }
                _ => {
                    let (forward, closed) =
                        mmstream2_trace(x_vec, y_vec, u, v, 1.0, ilim, jlim, xi, yi, step, max_steps);
                    if closed {
                        forward
                    } else {
                        let (backward, _) =
                            mmstream2_trace(x_vec, y_vec, u, v, -1.0, ilim, jlim, xi, yi, step, max_steps);
                        if backward.len() > 1 {
                            let mut path: Path = backward[1..].iter().rev().copied().collect();
                            path.extend(forward);
                            path
                        } else {
                            forward
                        }
                    }
                }
            }
        })
        .collect())
}

// ---------------------------------------------------------------------------------------------------------------------
// stream2

/// One forward-Euler streamline of `sign * (u, v)` from `(x0, y0)` (MATLAB `stream2`).
#[allow(clippy::too_many_arguments)]
fn euler_trace(
    x_vec: &[f64],
    y_vec: &[f64],
    u: &[f64],
    v: &[f64],
    sign: f64,
    x0: f64,
    y0: f64,
    step: f64,
    max_steps: usize,
) -> Path {
    let (rows, cols) = (y_vec.len(), x_vec.len());
    let (x_min, x_max) = (x_vec[0], x_vec[cols - 1]);
    let (y_min, y_max) = (y_vec[0], y_vec[rows - 1]);
    let dx = (x_max - x_min) / (cols.saturating_sub(1)).max(1) as f64;
    let dy = (y_max - y_min) / (rows.saturating_sub(1)).max(1) as f64;
    let mut path = Vec::new();
    let (mut cx, mut cy) = (x0, y0);
    if !(cx >= x_min && cx <= x_max && cy >= y_min && cy <= y_max && cx.is_finite() && cy.is_finite()) {
        return path;
    }
    for _ in 0..max_steps {
        let fx = (cx - x_min) / dx;
        let fy = (cy - y_min) / dy;
        let ix = (fx.floor() as i64).min(cols as i64 - 2).max(0) as usize;
        let iy = (fy.floor() as i64).min(rows as i64 - 2).max(0) as usize;
        let tx = fx - ix as f64;
        let ty = fy - iy as f64;
        let at = |a: &[f64], i: usize, j: usize| sign * a[i * cols + j];
        let ui = (1.0 - ty) * ((1.0 - tx) * at(u, iy, ix) + tx * at(u, iy, ix + 1))
            + ty * ((1.0 - tx) * at(u, iy + 1, ix) + tx * at(u, iy + 1, ix + 1));
        let vi = (1.0 - ty) * ((1.0 - tx) * at(v, iy, ix) + tx * at(v, iy, ix + 1))
            + ty * ((1.0 - tx) * at(v, iy + 1, ix) + tx * at(v, iy + 1, ix + 1));
        if !(ui.is_finite() && vi.is_finite() && (ui.abs() > 0.0 || vi.abs() > 0.0)) {
            break;
        }
        path.push([cx, cy]);
        let denominator = (ui.abs() / dx).max(vi.abs() / dy);
        let dt = step / denominator;
        let (nx_val, ny_val) = (cx + dt * ui, cy + dt * vi);
        cx = nx_val;
        cy = ny_val;
        if !(nx_val >= x_min && nx_val <= x_max && ny_val >= y_min && ny_val <= y_max) {
            break;
        }
    }
    path
}

/// `integrate_stream2`: forward-Euler streamlines, optionally traced backwards too and joined.
#[allow(clippy::too_many_arguments)]
pub fn integrate_stream2(
    x_vec: &[f64],
    y_vec: &[f64],
    u: &[f64],
    v: &[f64],
    x0: &[f64],
    y0: &[f64],
    bidirectional: bool,
    step: f64,
    max_steps: usize,
) -> Vec<Path> {
    x0.par_iter()
        .zip(y0.par_iter())
        .map(|(&xi, &yi)| {
            let forward = euler_trace(x_vec, y_vec, u, v, 1.0, xi, yi, step, max_steps);
            if !bidirectional {
                return forward;
            }
            let backward = euler_trace(x_vec, y_vec, u, v, -1.0, xi, yi, step, max_steps);
            if backward.len() > 1 {
                let mut path: Path = backward[1..].iter().rev().copied().collect();
                path.extend(forward);
                path
            } else {
                forward
            }
        })
        .collect()
}

/// `trim_streamline`: drop `left_pct` and `right_pct` percent of the arc length and resample to `max_vertices`.
pub fn trim_streamline(xy: &[[f64; 2]], left_pct: f64, right_pct: f64, max_vertices: Option<usize>) -> Vec<[f64; 2]> {
    let mut pts: Vec<[f64; 2]> = xy.iter().copied().filter(|p| p[0].is_finite() && p[1].is_finite()).collect();
    if pts.len() < 2 {
        return pts;
    }
    let arc_of = |pts: &[[f64; 2]]| -> Vec<f64> {
        let mut arc = vec![0.0];
        let mut total = 0.0;
        for w in pts.windows(2) {
            total += (w[1][0] - w[0][0]).hypot(w[1][1] - w[0][1]);
            arc.push(total);
        }
        arc
    };
    let lf = left_pct.clamp(0.0, 50.0) / 100.0;
    let rf = right_pct.clamp(0.0, 50.0) / 100.0;
    if (lf > 0.0 || rf > 0.0) && lf + rf < 1.0 {
        let arc = arc_of(&pts);
        let length = *arc.last().unwrap();
        if length > 0.0 {
            let keep: Vec<usize> =
                (0..pts.len()).filter(|&i| arc[i] >= lf * length && arc[i] <= (1.0 - rf) * length).collect();
            if keep.len() >= 2 {
                pts = keep.iter().map(|&i| pts[i]).collect();
            }
        }
    }
    if let Some(max_vertices) = max_vertices {
        if pts.len() > max_vertices {
            let arc2 = arc_of(&pts);
            // np.unique(arc2, return_index=True): the first index of each distinct value (arc2 never decreases)
            let unique: Vec<usize> = (0..pts.len()).filter(|&i| i == 0 || arc2[i] != arc2[i - 1]).collect();
            let arc_u: Vec<f64> = unique.iter().map(|&i| arc2[i]).collect();
            if arc_u.len() >= 2 && *arc_u.last().unwrap() > 0.0 {
                let xs: Vec<f64> = unique.iter().map(|&i| pts[i][0]).collect();
                let ys: Vec<f64> = unique.iter().map(|&i| pts[i][1]).collect();
                let targets = linspace(0.0, *arc_u.last().unwrap(), max_vertices);
                pts = targets.iter().map(|&t| [interp(t, &arc_u, &xs), interp(t, &arc_u, &ys)]).collect();
            }
        }
    }
    pts
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn square_contains_its_inside_and_boundary() {
        let (xv, yv) = ([0.0, 4.0, 4.0, 0.0], [0.0, 0.0, 4.0, 4.0]);
        let (xq, yq) = ([2.0, 0.0, 4.0, 5.0, -1.0, 2.0], [2.0, 2.0, 4.0, 2.0, 2.0, 4.0]);
        assert_eq!(points_in_polygon(&xq, &yq, &xv, &yv), vec![true, true, true, false, false, true]);
    }

    #[test]
    fn ellipse_of_a_rectangle() {
        // 4 x 2 rectangle: the equivalent ellipse has semi-axes of variances 16/12 and 4/12
        let (angle, major, minor, cx, cy) = compute_equivalent_ellipse(&[0.0, 4.0, 4.0, 0.0], &[0.0, 0.0, 2.0, 2.0]);
        assert!((cx - 2.0).abs() < 1e-12 && (cy - 1.0).abs() < 1e-12);
        assert!((major - 4.0 * (16.0f64 / 12.0).sqrt()).abs() < 1e-12);
        assert!((minor - 4.0 * (4.0f64 / 12.0).sqrt()).abs() < 1e-12);
        assert!(angle.abs() < 1e-9);
    }

    #[test]
    fn a_uniform_flow_streamline_runs_straight_to_the_edge() {
        let x: Vec<f64> = (0..10).map(|i| i as f64).collect();
        let y: Vec<f64> = (0..8).map(|i| i as f64).collect();
        let u = vec![1.0; 80];
        let v = vec![0.0; 80];
        let paths = integrate_stream2(&x, &y, &u, &v, &[3.0], &[4.0], true, 0.1, 10000);
        let p = &paths[0];
        assert!(p.first().unwrap()[0] <= 0.2 && p.last().unwrap()[0] >= 8.8);
        assert!(p.iter().all(|q| (q[1] - 4.0).abs() < 1e-12));
        let mm = integrate_mmstream2(&x, &y, &u, &v, &[3.0], &[4.0], 'o', 0.1).unwrap();
        assert!(mm[0].len() > 20 && mm[0].iter().all(|q| (q[1] - 4.0).abs() < 1e-9));
    }

    #[test]
    fn trimming_keeps_the_middle() {
        let line: Vec<[f64; 2]> = (0..101).map(|i| [i as f64, 0.0]).collect();
        let t = trim_streamline(&line, 10.0, 10.0, Some(5));
        assert_eq!(t.len(), 5);
        assert!((t[0][0] - 10.0).abs() < 1e-12 && (t[4][0] - 90.0).abs() < 1e-12);
    }
}
