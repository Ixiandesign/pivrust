//! Checks that find wrong vectors, and repair of the gaps they leave.

use crate::numerics::dct::{dctn, idctn};
use crate::numerics::gaps::{spread, straighten};
use crate::{Error, Reason, Result, Status, VectorField};

/// Allowed range of each component, in the units of the field.
#[derive(Clone, Copy, Debug, PartialEq)]
#[cfg_attr(feature = "serde", derive(serde::Serialize, serde::Deserialize), serde(deny_unknown_fields))]
pub struct Limits {
    /// Lowest and highest `u`.
    pub u: [f64; 2],
    /// Lowest and highest `v`.
    pub v: [f64; 2],
}

/// Which vectors to reject. A vector fails if any of the active checks fails.
#[derive(Clone, Copy, Debug, PartialEq)]
#[cfg_attr(feature = "serde", derive(serde::Serialize, serde::Deserialize), serde(default, deny_unknown_fields))]
pub struct Checks {
    /// Normalised median test (Westerweel and Scarano 2005): how many times the usual scatter among its neighbours a
    /// vector may lie from their median. `None` turns the test off.
    ///
    /// They recommend 2, with an allowed scatter of 0.1 px. That rejects many good vectors where the velocity has a
    /// maximum or minimum within a few grid points, so the defaults are 2.5 and 0.2 px. The validation report compares both.
    ///
    /// One change to the published test: at edges and beside gaps, where the neighbours lie on one side only, the local
    /// gradient is removed first. Otherwise any strong gradient would fail there.
    pub median_threshold: Option<f64>,
    /// Scatter that is always allowed, in the units of the field.
    pub median_noise: f64,
    /// Neighbours up to this many grid points away count.
    pub median_radius: usize,
    /// Most standard deviations a component may lie from its mean over the field.
    pub deviation: Option<f64>,
    /// Allowed range of the components.
    pub limits: Option<Limits>,
    /// Lowest correlation coefficient.
    pub min_correlation: Option<f32>,
    /// Lowest ratio of the highest to the second-highest correlation peak.
    pub min_peak_ratio: Option<f32>,
}

impl Default for Checks {
    fn default() -> Self {
        Self {
            median_threshold: Some(2.5),
            median_noise: 0.2,
            median_radius: 1,
            deviation: None,
            limits: None,
            min_correlation: None,
            min_peak_ratio: None,
        }
    }
}

fn median(values: &mut [f64]) -> f64 {
    let (middle, odd) = (values.len() / 2, values.len() % 2 == 1);
    let (below, upper, _) = values.select_nth_unstable_by(middle, f64::total_cmp);
    let upper = *upper;
    if odd {
        upper
    } else {
        (below.iter().copied().fold(f64::NEG_INFINITY, f64::max) + upper) / 2.0
    }
}

impl Checks {
    /// No check at all.
    pub fn none() -> Self {
        Self { median_threshold: None, ..Self::default() }
    }

    /// For each vector the first check that it fails, if any. Missing vectors are not flagged.
    pub fn flag(&self, field: &VectorField) -> Vec<Option<Reason>> {
        let present: Vec<bool> = field.u.iter().zip(&field.v).map(|(u, v)| !(u + v).is_nan()).collect();
        let mut bad: Vec<Option<Reason>> = (0..field.len())
            .map(|k| {
                let outside = |value: f64, [low, high]: [f64; 2]| value < low || value > high;
                if !present[k] {
                    None
                } else if self.limits.is_some_and(|l| outside(field.u[k], l.u) || outside(field.v[k], l.v)) {
                    Some(Reason::Limits)
                } else if self.min_correlation.is_some_and(|m| field.correlation[k] < m) {
                    Some(Reason::Correlation)
                } else if self.min_peak_ratio.is_some_and(|m| field.peak_ratio[k] < m) {
                    Some(Reason::PeakRatio)
                } else {
                    None
                }
            })
            .collect();
        if let Some(most) = self.deviation {
            let used: Vec<usize> = (0..field.len()).filter(|&k| present[k] && bad[k].is_none()).collect();
            for component in [&field.u, &field.v] {
                let n = used.len().max(1) as f64;
                let mean = used.iter().map(|&k| component[k]).sum::<f64>() / n;
                let deviation = (used.iter().map(|&k| (component[k] - mean).powi(2)).sum::<f64>() / n).sqrt();
                let far = |k: usize| (component[k] - mean).abs() > most * deviation;
                used.iter().filter(|&&k| far(k)).for_each(|&k| bad[k] = Some(Reason::Deviation));
            }
        }
        if let Some(threshold) = self.median_threshold {
            // a wrong vector can make a good neighbour look wrong, so test again without the ones found
            let earlier = bad.clone();
            for _ in 0..3 {
                let next: Vec<Option<Reason>> = (0..field.len())
                    .map(|k| {
                        if !present[k] || earlier[k].is_some() {
                            return earlier[k];
                        }
                        let known = |i: usize| present[i] && bad[i].is_none();
                        let distance = self.distance(field, k, field.u[k], field.v[k], &known);
                        distance.map_or(bad[k], |d| (d > threshold).then_some(Reason::Neighbours))
                    })
                    .collect();
                if next == bad {
                    break;
                }
                bad = next;
            }
        }
        bad
    }

    /// Normalised distance of the vector `(u, v)` at grid point `k` from the median of the neighbours that count as
    /// `known`; `None` with fewer than three of them.
    fn distance(&self, field: &VectorField, k: usize, u: f64, v: f64, known: &dyn Fn(usize) -> bool) -> Option<f64> {
        let (row, column, r) = (k / field.columns(), k % field.columns(), self.median_radius.max(1));
        let mut around = Vec::with_capacity((2 * r + 1).pow(2));
        for i in row.saturating_sub(r)..=(row + r).min(field.rows() - 1) {
            for j in column.saturating_sub(r)..=(column + r).min(field.columns() - 1) {
                let n = field.index(j, i);
                if n != k && known(n) {
                    around.push(n);
                }
            }
        }
        if around.len() < 3 {
            return None;
        }
        let offset =
            |n: usize| ((n % field.columns()) as f64 - column as f64, (n / field.columns()) as f64 - row as f64);
        let balance = around.iter().fold((0.0, 0.0), |sum, &n| (sum.0 + offset(n).0, sum.1 + offset(n).1));
        // at edges and beside gaps the neighbours lie on one side, and a gradient alone would move their median away
        let one_sided = balance != (0.0, 0.0);
        let along = |component: &[f64], value: f64| {
            let (gx, gy) = if one_sided { self.gradient(field, k, component, known) } else { (0.0, 0.0) };
            let level = |n: usize| component[n] - gx * offset(n).0 - gy * offset(n).1;
            let mut values: Vec<f64> = around.iter().map(|&n| level(n)).collect();
            let middle = median(&mut values);
            values.iter_mut().for_each(|x| *x = (*x - middle).abs());
            (value - middle) / (median(&mut values) + self.median_noise)
        };
        Some(along(&field.u, u).hypot(along(&field.v, v)))
    }

    /// Usual change of a component from one grid column and one grid row to the next around grid point `k`.
    fn gradient(&self, field: &VectorField, k: usize, component: &[f64], known: &dyn Fn(usize) -> bool) -> (f64, f64) {
        let (row, column, r) = (k / field.columns(), k % field.columns(), self.median_radius.max(1) + 1);
        let (last_row, last_column) = ((row + r).min(field.rows() - 1), (column + r).min(field.columns() - 1));
        let (mut across, mut down) = (Vec::new(), Vec::new());
        for i in row.saturating_sub(r)..=last_row {
            for j in column.saturating_sub(r)..=last_column {
                let n = field.index(j, i);
                let step = |other: usize, steps: &mut Vec<f64>| {
                    if n != k && other != k && known(n) && known(other) {
                        steps.push(component[other] - component[n]);
                    }
                };
                if j < last_column {
                    step(n + 1, &mut across);
                }
                if i < last_row {
                    step(n + field.columns(), &mut down);
                }
            }
        }
        let usual = |steps: &mut Vec<f64>| if steps.len() < 3 { 0.0 } else { median(steps) };
        (usual(&mut across), usual(&mut down))
    }

    /// Empty the vectors that fail, mark them [`Status::Rejected`] and note the reason. Returns how many there were.
    pub fn apply(&self, field: &mut VectorField) -> usize {
        self.settle(field, &[])
    }

    /// As [`Self::apply`], but a vector whose second-peak alternative fits its neighbours takes that instead.
    pub(crate) fn settle(&self, field: &mut VectorField, second: &[Option<(f64, f64)>]) -> usize {
        let flags = self.flag(field);
        let mut better = Vec::new();
        if let Some(threshold) = self.median_threshold {
            let known = |i: usize| flags[i].is_none() && !(field.u[i] + field.v[i]).is_nan();
            for (k, alternative) in second.iter().enumerate().filter(|(k, _)| flags[*k].is_some()) {
                if let Some((u, v)) = *alternative {
                    if self.distance(field, k, u, v, &known).is_some_and(|d| d <= threshold) {
                        better.push((k, u, v));
                    }
                }
            }
        }
        let mut count = 0;
        for (k, reason) in flags.iter().enumerate().filter_map(|(k, reason)| reason.map(|r| (k, r))) {
            field.reject(k, reason);
            count += 1;
        }
        for &(k, u, v) in &better {
            (field.u[k], field.v[k], field.status[k]) = (u, v, Status::SecondPeak);
        }
        count - better.len()
    }
}

/// Fill the rejected vectors from those around them and mark them [`Status::Replaced`]. Masked points stay empty.
///
/// The filled values bend the field as little as possible (least squares on second differences).
///
/// # Errors
/// If the field holds no vector at all.
pub fn fill_gaps(field: &mut VectorField) -> Result<usize> {
    let wanted: Vec<usize> =
        (0..field.len()).filter(|&k| (field.u[k] + field.v[k]).is_nan() && field.status[k] != Status::Masked).collect();
    if wanted.is_empty() {
        return Ok(0);
    }
    let columns = field.columns();
    let (u, v) = (straighten(&field.u, columns, &wanted), straighten(&field.v, columns, &wanted));
    if u.iter().chain(&v).any(|x| x.is_nan()) {
        return Err(Error::Computation("there are no vectors to fill the gaps from".into()));
    }
    for (i, &k) in wanted.iter().enumerate() {
        (field.u[k], field.v[k], field.status[k]) = (u[i], v[i], Status::Replaced);
    }
    Ok(wanted.len())
}

/// Smooth both components with a penalised least-squares fit (Garcia 2010). Missing vectors stay missing.
///
/// `strength` is the smoothing parameter `s`: 0 changes nothing, 1 removes scatter from vector to vector, 100 leaves
/// broad features only. With `None` it is chosen by generalised cross-validation.
///
/// # Errors
/// If the field holds no vector at all or the strength is negative.
pub fn smooth(field: &mut VectorField, strength: Option<f64>) -> Result<()> {
    if strength.is_some_and(|s| s.is_nan() || s < 0.0) {
        return Err(Error::setting("smoothing", "must be zero or more"));
    }
    let (rows, columns) = (field.rows(), field.columns());
    for component in [&mut field.u, &mut field.v] {
        let mut full = component.clone();
        spread(&mut full, columns);
        if full[0].is_nan() {
            return Err(Error::Computation("there are no vectors to smooth".into()));
        }
        let smoothed = match strength {
            None => crate::post::vectors::smooth(&full, rows, columns).map_err(Error::Computation)?,
            Some(s) => {
                let mut waves = dctn(&full, rows, columns);
                let bend = |k: usize, n: usize| 2.0 - 2.0 * (std::f64::consts::PI * k as f64 / n as f64).cos();
                for (k, wave) in waves.iter_mut().enumerate() {
                    *wave /= 1.0 + s * (bend(k / columns, rows) + bend(k % columns, columns)).powi(2);
                }
                idctn(&waves, rows, columns)
            }
        };
        for (value, new) in component.iter_mut().zip(smoothed).filter(|(value, _)| !value.is_nan()) {
            *value = new;
        }
    }
    Ok(())
}
