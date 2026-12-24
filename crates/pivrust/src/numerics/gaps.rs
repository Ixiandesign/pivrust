//! Fill missing points of a gridded quantity from the points around them.

/// Replace every NaN by spreading values inwards from the known points, ring by ring. Rough but quick, and total: only a
/// grid without any value stays as it is.
pub fn spread(values: &mut [f64], columns: usize) {
    let rows = values.len() / columns.max(1);
    let mut open: Vec<usize> = (0..values.len()).filter(|&k| values[k].is_nan()).collect();
    if open.len() == values.len() {
        return;
    }
    while !open.is_empty() {
        let found: Vec<(usize, f64)> = open
            .iter()
            .filter_map(|&k| {
                let (row, column) = (k / columns, k % columns);
                let (mut sum, mut count) = (0.0, 0.0);
                for r in row.saturating_sub(1)..=(row + 1).min(rows - 1) {
                    for c in column.saturating_sub(1)..=(column + 1).min(columns - 1) {
                        let value = values[r * columns + c];
                        if !value.is_nan() {
                            sum += value;
                            count += 1.0;
                        }
                    }
                }
                (count > 0.0).then(|| (k, sum / count))
            })
            .collect();
        for &(k, value) in &found {
            values[k] = value;
        }
        open.retain(|&k| values[k].is_nan());
    }
}

/// Values for the points in `wanted` that make the surface as straight as possible: least squares on the second
/// differences along both axes that involve them, by conjugate gradients. Points that are NaN and not wanted are treated
/// as absent. The result of `spread` is the starting point and decides where no second difference exists.
pub fn straighten(values: &[f64], columns: usize, wanted: &[usize]) -> Vec<f64> {
    let rows = values.len() / columns.max(1);
    let mut place = vec![usize::MAX; values.len()];
    wanted.iter().enumerate().for_each(|(i, &k)| place[k] = i);
    let known = |k: usize| place[k] != usize::MAX || !values[k].is_nan();
    let mut triples: Vec<[usize; 3]> = Vec::new();
    for k in 0..values.len() {
        let (row, column) = (k / columns, k % columns);
        for triple in [
            (column >= 1 && column + 1 < columns).then(|| [k - 1, k, k + 1]),
            (row >= 1 && row + 1 < rows).then(|| [k - columns, k, k + columns]),
        ] {
            if let Some(t) = triple.filter(|t| t.iter().all(|&i| known(i)) && t.iter().any(|&i| place[i] != usize::MAX))
            {
                triples.push(t);
            }
        }
    }
    let mut start = values.to_vec();
    spread(&mut start, columns);
    let mut x: Vec<f64> = wanted.iter().map(|&k| start[k]).collect();
    if x.iter().any(|v| v.is_nan()) || triples.is_empty() {
        return x;
    }
    // gradient of half the sum of squares, with (`rhs`) or without the known values
    let apply = |x: &[f64], fixed: bool| -> Vec<f64> {
        let mut out = vec![0.0; x.len()];
        for t in &triples {
            let value = |i: usize| {
                if place[i] != usize::MAX {
                    x[place[i]]
                } else if fixed {
                    values[i]
                } else {
                    0.0
                }
            };
            let bend = value(t[0]) - 2.0 * value(t[1]) + value(t[2]);
            for (&i, w) in t.iter().zip([1.0, -2.0, 1.0]) {
                if place[i] != usize::MAX {
                    out[place[i]] += w * bend;
                }
            }
        }
        out
    };
    let dot = |a: &[f64], b: &[f64]| a.iter().zip(b).map(|(p, q)| p * q).sum::<f64>();
    let mut residual: Vec<f64> = apply(&x, true).iter().map(|g| -g).collect();
    let mut direction = residual.clone();
    let mut square = dot(&residual, &residual);
    let target = 1e-20 * (1.0 + square);
    for _ in 0..(4 * x.len()).clamp(50, 2000) {
        if square <= target {
            break;
        }
        let moved = apply(&direction, false);
        let curvature = dot(&direction, &moved);
        if curvature <= 0.0 {
            break;
        }
        let step = square / curvature;
        x.iter_mut().zip(&direction).for_each(|(v, d)| *v += step * d);
        residual.iter_mut().zip(&moved).for_each(|(r, m)| *r -= step * m);
        let next = dot(&residual, &residual);
        let ratio = next / square;
        direction.iter_mut().zip(&residual).for_each(|(d, r)| *d = r + ratio * *d);
        square = next;
    }
    x
}
