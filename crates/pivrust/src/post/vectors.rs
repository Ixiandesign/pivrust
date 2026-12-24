//! PIVlab's clean-up of a vector field: reject stray vectors, fill holes, smooth.
//!
//! `+postproc/PIVlab_postproc.m` (`validate_vectors`), `+misc/inpaint_nans.m` methods 0 and 4 (`fill_holes`),
//! `medfilt2` (`median3`) and `+misc/smoothn.m` for finite data (`smooth`). Fields are row-major 2-D arrays with NaN where
//! there is no vector. `validate_vectors` and `median3` run in the precision of the fields NumPy holds them in (single),
//! `fill_holes` and `smooth` in double, as the reference implementation does, so the same roundings happen.

use std::collections::{BTreeMap, BTreeSet};

use crate::numerics::brent::minimize_scalar_bounded;
use crate::numerics::dct::{dctn, idctn};
use crate::numerics::lstsq::lstsq;
use crate::numerics::real::{mean as real_mean, pairwise_sum, Real};
use crate::numerics::sum::pairwise_sum as pairwise_sum_f64;

pub const NOISE_LEVEL_PX: f32 = 0.1; // Westerweel and Scarano's measurement noise
pub const MEDIAN_LIMIT: f32 = 3.0; // their threshold on the normalised distance from the neighbourhood median

/// The four neighbours `fill_holes` looks at, `(down, right)`.
const NEIGHBOURS: [(isize, isize); 4] = [(-1, 0), (1, 0), (0, -1), (0, 1)];

/// Where the holes of `field` are and what to put there: the flat (row-major) indices of the holes and the
/// least-squares solution of the smoothness equations of `method` (0: zero second differences at the holes and beside
/// them; 4: equal neighbours, "springs"). `None` when there is no hole.
fn solve_holes(field: &[f64], rows: usize, cols: usize, method: i64) -> Result<Option<(Vec<usize>, Vec<f64>)>, String> {
    assert_eq!(field.len(), rows * cols);
    let unknown: Vec<usize> = (0..field.len()).filter(|&k| field[k].is_nan()).collect();
    if unknown.is_empty() {
        return Ok(None);
    }
    if method != 0 && method != 4 {
        return Err(format!("inpaint_nans method {method} is not ported (0 and 4 are)"));
    }
    let mut position = vec![usize::MAX; field.len()]; // the column of a hole in the system
    for (k, &flat) in unknown.iter().enumerate() {
        position[flat] = k;
    }
    // (hole, neighbour) pairs: each hole with every neighbour inside the field
    let mut pairs: Vec<(usize, usize)> = Vec::new();
    for &(down, right) in &NEIGHBOURS {
        for &flat in &unknown {
            let (r, c) = ((flat / cols) as isize + down, (flat % cols) as isize + right);
            if r >= 0 && r < rows as isize && c >= 0 && c < cols as isize {
                pairs.push((flat, r as usize * cols + c as usize));
            }
        }
    }

    // each equation as its coefficients on the holes and its right side (the known part moved over)
    let mut equations: Vec<(Vec<(usize, f64)>, f64)> = Vec::new();
    match method {
        4 => {
            let springs: BTreeSet<(usize, usize)> = pairs.iter().map(|&(a, b)| (a.min(b), a.max(b))).collect();
            for &(first, second) in &springs {
                let mut row = Vec::new();
                let mut right_side = 0.0;
                // +1 on the first, -1 on the second
                if position[first] != usize::MAX {
                    row.push((position[first], 1.0));
                } else {
                    right_side += -(1.0 * field[first]);
                }
                if position[second] != usize::MAX {
                    row.push((position[second], -1.0));
                } else {
                    right_side += field[second];
                }
                equations.push((row, right_side));
            }
        }
        _ => {
            let nodes: BTreeSet<usize> =
                unknown.iter().copied().chain(pairs.iter().map(|&(_, neighbour)| neighbour)).collect();
            for &node in &nodes {
                let (r, c) = (node / cols, node % cols);
                let mut coefficients: BTreeMap<usize, f64> = BTreeMap::new();
                if r > 0 && r + 1 < rows {
                    *coefficients.entry(node - cols).or_insert(0.0) += 1.0;
                    *coefficients.entry(node).or_insert(0.0) += -2.0;
                    *coefficients.entry(node + cols).or_insert(0.0) += 1.0;
                }
                if c > 0 && c + 1 < cols {
                    *coefficients.entry(node - 1).or_insert(0.0) += 1.0;
                    *coefficients.entry(node).or_insert(0.0) += -2.0;
                    *coefficients.entry(node + 1).or_insert(0.0) += 1.0;
                }
                let mut row = Vec::new();
                let mut right_side = 0.0;
                for (&flat, &weight) in &coefficients {
                    if position[flat] != usize::MAX {
                        if weight != 0.0 {
                            row.push((position[flat], weight));
                        }
                    } else {
                        right_side += -weight * field[flat];
                    }
                }
                equations.push((row, right_side));
            }
        }
    }
    // only the equations that involve a hole count (`np.any(system != 0, axis=1)`)
    equations.retain(|(row, _)| !row.is_empty());
    let (m, n) = (equations.len(), unknown.len());
    if equations.iter().all(|(_, b)| *b == 0.0) {
        // a homogeneous system: the minimum-norm solution is zero
        return Ok(Some((unknown, vec![0.0; n])));
    }
    let mut system = vec![0.0; m * n];
    let mut right_side = vec![0.0; m];
    for (i, (row, b)) in equations.iter().enumerate() {
        for &(k, weight) in row {
            system[i * n + k] = weight;
        }
        right_side[i] = *b;
    }
    let solution = lstsq(&system, m, n, &right_side);
    Ok(Some((unknown, solution)))
}

/// `inpaint_nans(field, method)` of a row-major `rows x cols` double field: NaN replaced by the least-squares solution of
/// a smoothness equation (method 0 or 4); a field without NaN comes back as it is.
pub fn fill_holes(field: &[f64], rows: usize, cols: usize, method: i64) -> Result<Vec<f64>, String> {
    let mut filled = field.to_vec();
    if let Some((unknown, solution)) = solve_holes(field, rows, cols, method)? {
        for (&flat, &value) in unknown.iter().zip(&solution) {
            filled[flat] = value;
        }
    }
    Ok(filled)
}

/// `fill_holes` of a single precision field: solved in double and rounded to single where it is stored, as NumPy does.
pub fn fill_holes_f32(field: &[f32], rows: usize, cols: usize, method: i64) -> Result<Vec<f32>, String> {
    let wide: Vec<f64> = field.iter().map(|&v| v as f64).collect();
    let mut filled = field.to_vec();
    if let Some((unknown, solution)) = solve_holes(&wide, rows, cols, method)? {
        for (&flat, &value) in unknown.iter().zip(&solution) {
            filled[flat] = value as f32;
        }
    }
    Ok(filled)
}

/// Sort order of `np.sort`: NaN after every number.
fn nan_last<T: Real>(a: &T, b: &T) -> std::cmp::Ordering {
    match (a.is_nan(), b.is_nan()) {
        (true, true) => std::cmp::Ordering::Equal,
        (true, false) => std::cmp::Ordering::Greater,
        (false, true) => std::cmp::Ordering::Less,
        _ => a.partial_cmp(b).unwrap_or(std::cmp::Ordering::Equal),
    }
}

/// `medfilt2(field)`: the 3 x 3 median with zeros beyond the edges, over the values present (so a NaN neighbour does not
/// count) and NaN where the field is NaN. MATLAB's own handling of NaN is not copied.
pub fn median3<T: Real>(field: &[T], rows: usize, cols: usize) -> Vec<T> {
    assert_eq!(field.len(), rows * cols);
    let mut out = vec![T::ZERO; rows * cols];
    let two = T::of_f64(2.0);
    for r in 0..rows {
        for c in 0..cols {
            let mut window = [T::ZERO; 9];
            let mut k = 0;
            for dr in 0..3 {
                for dc in 0..3 {
                    let (rr, cc) = (r as isize + dr as isize - 1, c as isize + dc as isize - 1);
                    window[k] = if rr >= 0 && rr < rows as isize && cc >= 0 && cc < cols as isize {
                        field[rr as usize * cols + cc as usize]
                    } else {
                        T::ZERO
                    };
                    k += 1;
                }
            }
            window.sort_by(nan_last);
            let count = window.iter().filter(|v| !v.is_nan()).count();
            let below = window[count.saturating_sub(1) / 2];
            let above = window[count / 2];
            out[r * cols + c] = if field[r * cols + c].is_nan() { T::NAN } else { (below + above) / two };
        }
    }
    out
}

/// `scipy.ndimage` index of a coordinate in `mode="reflect"` (half-sample symmetric: `d c b a | a b c d | d c b a`).
fn reflect_index(index: isize, length: usize) -> usize {
    let n = length as isize;
    let m = index.rem_euclid(2 * n);
    (if m < n { m } else { 2 * n - 1 - m }) as usize
}

/// `scipy.ndimage.median_filter(field, size=5, mode="reflect")` of a single precision field without NaN.
fn median_filter5(field: &[f32], rows: usize, cols: usize) -> Vec<f32> {
    let mut out = vec![0.0f32; rows * cols];
    let mut window = [0.0f32; 25];
    for r in 0..rows {
        let row_index: Vec<usize> = (0..5).map(|d| reflect_index(r as isize + d as isize - 2, rows)).collect();
        for c in 0..cols {
            let mut k = 0;
            for &rr in &row_index {
                for d in 0..5 {
                    window[k] = field[rr * cols + reflect_index(c as isize + d as isize - 2, cols)];
                    k += 1;
                }
            }
            let (_, middle, _) = window.select_nth_unstable_by(12, nan_last);
            out[r * cols + c] = *middle;
        }
    }
    out
}

/// `np.std(valid, ddof=1)` of single precision numbers, the way NumPy does it (single precision throughout, pairwise
/// sums, the quotient rounded once).
fn std_f32(valid: &[f32], mean: f32) -> f32 {
    let squares: Vec<f32> = valid.iter().map(|&v| (v - mean) * (v - mean)).collect();
    let count = (valid.len() as f32 - 1.0).max(0.0);
    (pairwise_sum(&squares) / count).sqrt()
}

/// `PIVlab_postproc(u, v, [], [], [], 1, std_limit, 1, 3)`: the normalised median test of Westerweel and Scarano on 5 x 5
/// neighbourhoods, then everything beyond `std_limit` standard deviations of the mean. Single precision fields.
pub fn validate_vectors(
    u: &[f32],
    v: &[f32],
    rows: usize,
    cols: usize,
    std_limit: f32,
) -> Result<(Vec<f32>, Vec<f32>), String> {
    assert_eq!(u.len(), rows * cols);
    assert_eq!(v.len(), rows * cols);
    let missing =
        [u.iter().map(|x| x.is_nan()).collect::<Vec<bool>>(), v.iter().map(|x| x.is_nan()).collect::<Vec<bool>>()];
    if missing[0].iter().all(|&m| m) || missing[1].iter().all(|&m| m) {
        return Ok((vec![f32::NAN; rows * cols], vec![f32::NAN; rows * cols]));
    }
    let filled = [fill_holes_f32(u, rows, cols, 0)?, fill_holes_f32(v, rows, cols, 0)?];

    let distance = |component: &[f32]| -> Vec<f32> {
        let median = median_filter5(component, rows, cols);
        let fluctuation: Vec<f32> = component.iter().zip(&median).map(|(&c, &m)| c - m).collect();
        let magnitude: Vec<f32> = fluctuation.iter().map(|f| f.abs()).collect();
        let usual = median_filter5(&magnitude, rows, cols);
        fluctuation.iter().zip(&usual).map(|(&f, &w)| (f / (w + NOISE_LEVEL_PX)).abs()).collect()
    };
    let (du, dv) = (distance(&filled[0]), distance(&filled[1]));
    let stray: Vec<bool> =
        du.iter().zip(&dv).map(|(&a, &b)| (a as f64).hypot(b as f64) as f32 > MEDIAN_LIMIT).collect();

    let mut results: Vec<Vec<f32>> = Vec::new();
    for (component, miss) in filled.iter().zip(&missing) {
        let mut component = component.clone();
        for k in 0..component.len() {
            if stray[k] || miss[k] {
                component[k] = f32::NAN;
            }
        }
        let valid: Vec<f32> = component.iter().copied().filter(|x| !x.is_nan()).collect();
        if valid.len() > 1 {
            let mean = real_mean(&valid);
            let spread = std_f32(&valid, mean);
            let (low, high) = (mean - std_limit * spread, mean + std_limit * spread);
            for x in component.iter_mut() {
                if *x < low || *x > high {
                    *x = f32::NAN;
                }
            }
        }
        results.push(component);
    }
    let mut v_out = results.pop().expect("two components");
    let mut u_out = results.pop().expect("two components");
    for k in 0..u_out.len() {
        if v_out[k].is_nan() {
            u_out[k] = f32::NAN;
        }
        if u_out[k].is_nan() {
            v_out[k] = f32::NAN;
        }
    }
    Ok((u_out, v_out))
}

/// `smoothn(field)` for finite data: a penalised least-squares smoother whose strength is chosen by generalised cross
/// validation, over the range and with the search `smoothn` uses (and SciPy's bounded Brent minimizer with `xatol=0.1`).
/// Like `smoothn` it smooths with the last strength the search tried, not the best one. The field is double precision;
/// a field of fewer than two numbers comes back as it is.
pub fn smooth(field: &[f64], rows: usize, cols: usize) -> Result<Vec<f64>, String> {
    assert_eq!(field.len(), rows * cols);
    if field.len() < 2 {
        return Ok(field.to_vec());
    }
    if !field.iter().all(|v| v.is_finite()) {
        return Err("smooth needs finite data: fill the holes first".into());
    }
    let pi = std::f64::consts::PI;
    let waves = [
        (0..rows).map(|k| (pi * k as f64 / rows as f64).cos()).collect::<Vec<f64>>(),
        (0..cols).map(|k| (pi * k as f64 / cols as f64).cos()).collect::<Vec<f64>>(),
    ];
    let mut eigenvalues = vec![0.0; rows * cols];
    for i in 0..rows {
        for j in 0..cols {
            eigenvalues[i * cols + j] = -2.0 * (2.0 - (waves[0][i] + waves[1][j]));
        }
    }
    let rank = (rows != 1) as i32 + (cols != 1) as i32;
    let bound = |leverage: f64| -> f64 {
        let root = leverage.powf(2.0 / rank as f64);
        let inner = (1.0 + (1.0 + 8.0 * root).sqrt()) / 4.0 / root;
        (inner * inner - 1.0) / 16.0
    };

    let transformed = dctn(field, rows, cols);
    let size = (rows * cols) as f64;
    let mut last_gain = vec![0.0; rows * cols];
    let mut score = |exponent: f64| -> f64 {
        let strength = 10f64.powf(exponent);
        let gain: Vec<f64> = eigenvalues.iter().map(|&e| 1.0 / (1.0 + strength * (e * e))).collect();
        let squares: Vec<f64> = transformed
            .iter()
            .zip(&gain)
            .map(|(&t, &g)| {
                let d = t * (g - 1.0);
                d * d
            })
            .collect();
        let residual = pairwise_sum_f64(&squares);
        let leverage = 1.0 - pairwise_sum_f64(&gain) / size;
        last_gain = gain;
        residual / size / (leverage * leverage)
    };
    minimize_scalar_bounded(&mut score, bound(0.99).log10(), bound(1e-6).log10(), 0.1, 500)?;
    let smoothed: Vec<f64> = last_gain.iter().zip(&transformed).map(|(&g, &t)| g * t).collect();
    Ok(idctn(&smoothed, rows, cols))
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn a_hole_between_equal_neighbours_takes_their_value_with_either_method() {
        let mut field = vec![2.0; 5 * 5];
        field[2 * 5 + 2] = f64::NAN;
        for method in [0, 4] {
            let filled = fill_holes(&field, 5, 5, method).unwrap();
            assert!((filled[12] - 2.0).abs() < 1e-12, "method {method}: {}", filled[12]);
        }
        assert!(fill_holes(&field, 5, 5, 2).is_err());
        // a field without a hole is left alone whatever the method
        assert_eq!(fill_holes(&[1.0, 2.0], 1, 2, 3).unwrap(), vec![1.0, 2.0]);
    }

    #[test]
    fn springs_fill_a_hole_with_the_mean_of_its_neighbours_and_an_all_hole_field_with_zeros() {
        let mut field = vec![0.0, 1.0, 0.0, 4.0, f64::NAN, 2.0, 0.0, 7.0, 0.0];
        let filled = fill_holes(&field, 3, 3, 4).unwrap();
        // the four neighbours 1, 4, 2, 7 pull equally: the least-squares value is their mean
        assert!((filled[4] - 3.5).abs() < 1e-12, "{}", filled[4]);
        field.iter_mut().for_each(|v| *v = f64::NAN);
        assert_eq!(fill_holes(&field, 3, 3, 4).unwrap(), vec![0.0; 9]);
    }

    #[test]
    fn the_median_of_three_by_three_with_zero_edges() {
        let field = [1.0f32, 2.0, 3.0, 4.0, f32::NAN, 5.0, 6.0, f32::NAN, f32::NAN];
        let filtered = median3(&field, 3, 3);
        assert!(filtered[4].is_nan() && filtered[7].is_nan() && filtered[8].is_nan());
        let mut field = field;
        field[4] = 100.0;
        // 1, 2, 3, 4, 100, 5, 6 and two NaN: the median of the seven numbers
        assert_eq!(median3(&field, 3, 3)[4], 4.0);
        // the corner sees five zeros beyond the edges and 1, 2, 4, 100: the median of the nine is 0
        assert_eq!(median3(&field, 3, 3)[0], 0.0);
    }

    #[test]
    fn reflected_indices_repeat_the_edge_sample() {
        let seen: Vec<usize> = (-3..8).map(|i| reflect_index(i, 4)).collect();
        assert_eq!(seen, vec![2, 1, 0, 0, 1, 2, 3, 3, 2, 1, 0]);
        assert_eq!(reflect_index(-1, 1), 0);
        assert_eq!(reflect_index(5, 1), 0);
    }

    #[test]
    fn the_smoother_leaves_a_constant_alone_and_flattens_noise() {
        let flat = vec![3.0; 6 * 7];
        let out = smooth(&flat, 6, 7).unwrap();
        assert!(out.iter().all(|v| (v - 3.0).abs() < 1e-10));
        let noisy: Vec<f64> = (0..8 * 8).map(|k| (((k * 7919) % 17) as f64 - 8.0) * 0.1).collect();
        let smoothed = smooth(&noisy, 8, 8).unwrap();
        let spread = |v: &[f64]| {
            let m = v.iter().sum::<f64>() / v.len() as f64;
            v.iter().map(|x| (x - m) * (x - m)).sum::<f64>()
        };
        assert!(spread(&smoothed) < spread(&noisy));
        assert!(smooth(&[1.0, f64::NAN], 1, 2).is_err());
        assert_eq!(smooth(&[5.0], 1, 1).unwrap(), vec![5.0]);
    }

    #[test]
    fn a_wild_vector_is_rejected_and_its_partner_with_it() {
        let (rows, cols) = (7, 7);
        let mut u: Vec<f32> = (0..rows * cols).map(|k| 1.0 + 0.01 * ((k * 7) % 5) as f32).collect();
        let v: Vec<f32> = (0..rows * cols).map(|k| 2.0 + 0.01 * ((k * 3) % 4) as f32).collect();
        u[24] = 30.0;
        let (ou, ov) = validate_vectors(&u, &v, rows, cols, 6.0).unwrap();
        assert!(ou[24].is_nan() && ov[24].is_nan());
        assert_eq!(ou.iter().filter(|x| x.is_nan()).count(), 1);
        let (nu, nv) = validate_vectors(&[f32::NAN; 9], &[1.0; 9], 3, 3, 6.0).unwrap();
        assert!(nu.iter().chain(&nv).all(|x| x.is_nan()));
    }
}
