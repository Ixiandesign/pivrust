//! Values along lines, around loops and inside regions of a field.

use crate::{Error, Result, VectorField};

/// Position on an axis as the lower index and the fraction to the next; `None` outside.
fn place(axis: &[f64], at: f64) -> Option<(usize, f64)> {
    if axis.len() == 1 {
        return (at == axis[0]).then_some((0, 0.0));
    }
    let step = (axis[axis.len() - 1] - axis[0]) / (axis.len() - 1) as f64;
    let position = (at - axis[0]) / step;
    let last = (axis.len() - 1) as f64;
    // allow for rounding at the ends
    if !(-1e-9..=last + 1e-9).contains(&position) {
        return None;
    }
    let position = position.clamp(0.0, last);
    let lower = (position as usize).min(axis.len() - 2);
    Some((lower, position - lower as f64))
}

/// Value at a point, interpolated between the four grid points around it. `values` holds one value per grid point of
/// `field`. `None` outside the grid and where a value is missing.
pub fn value_at(field: &VectorField, values: &[f64], x: f64, y: f64) -> Option<f64> {
    let ((c, fx), (r, fy)) = (place(&field.x, x)?, place(&field.y, y)?);
    let mut sum = 0.0;
    for (row, wy) in [(r, 1.0 - fy), (r + 1, fy)] {
        for (column, wx) in [(c, 1.0 - fx), (c + 1, fx)] {
            if wx * wy > 1e-12 {
                sum += wx * wy * values[field.index(column, row)];
            }
        }
    }
    (!sum.is_nan()).then_some(sum)
}

/// Vectors along a line. `NaN` where there are none.
#[derive(Clone, Debug, PartialEq, Default)]
#[cfg_attr(feature = "serde", derive(serde::Serialize))]
pub struct Profile {
    /// Distance from the start.
    pub distance: Vec<f64>,
    /// Positions.
    pub x: Vec<f64>,
    /// Positions.
    pub y: Vec<f64>,
    /// Component along the x axis.
    pub u: Vec<f64>,
    /// Component along the y axis.
    pub v: Vec<f64>,
    /// Component along the line.
    pub tangential: Vec<f64>,
    /// Component across the line, to the right of its direction if `y` points up and to the left if `y` points down.
    pub normal: Vec<f64>,
}

/// Sample the vectors along a line through the given points, every `spacing` and at the end.
///
/// # Errors
/// If the line has no length or the spacing is not positive.
pub fn profile(field: &VectorField, line: &[(f64, f64)], spacing: f64) -> Result<Profile> {
    if !(spacing > 0.0) {
        return Err(Error::setting("spacing", "must be positive"));
    }
    let lengths: Vec<f64> = line.windows(2).map(|p| (p[1].0 - p[0].0).hypot(p[1].1 - p[0].1)).collect();
    let total: f64 = lengths.iter().sum();
    if !(total > 0.0 && total.is_finite()) {
        return Err(Error::setting("line", "needs at least two different points"));
    }
    let steps = (total / spacing + 1e-9).floor() as usize;
    let mut stops: Vec<f64> = (0..=steps).map(|k| k as f64 * spacing).collect();
    if total - stops[steps] > 1e-6 * spacing {
        stops.push(total);
    }
    let mut out = Profile::default();
    let (mut part, mut before) = (0, 0.0);
    for s in stops {
        while part + 1 < lengths.len() && s > before + lengths[part] {
            before += lengths[part];
            part += 1;
        }
        let (from, to, length) = (line[part], line[part + 1], lengths[part].max(f64::MIN_POSITIVE));
        let (tx, ty) = ((to.0 - from.0) / length, (to.1 - from.1) / length);
        let (x, y) = (from.0 + (s - before) * tx, from.1 + (s - before) * ty);
        let u = value_at(field, &field.u, x, y).unwrap_or(f64::NAN);
        let v = value_at(field, &field.v, x, y).unwrap_or(f64::NAN);
        out.distance.push(s);
        out.x.push(x);
        out.y.push(y);
        out.u.push(u);
        out.v.push(v);
        out.tangential.push(u * tx + v * ty);
        out.normal.push(u * ty - v * tx);
    }
    Ok(out)
}

/// Integral of one component along a line, by the midpoint rule in steps of at most half a grid spacing.
fn integral(field: &VectorField, line: &[(f64, f64)], across: bool) -> Result<f64> {
    let (dx, dy) = field.spacing();
    let step = 0.5 * dx.abs().min(dy.abs());
    let mut sum = 0.0;
    for part in line.windows(2) {
        let (lx, ly) = (part[1].0 - part[0].0, part[1].1 - part[0].1);
        let n = (lx.hypot(ly) / step).ceil().max(1.0) as usize;
        for k in 0..n {
            let f = (k as f64 + 0.5) / n as f64;
            let (x, y) = (part[0].0 + f * lx, part[0].1 + f * ly);
            let (Some(u), Some(v)) = (value_at(field, &field.u, x, y), value_at(field, &field.v, x, y)) else {
                return Err(Error::Computation(format!("there is no vector at ({x:.3}, {y:.3}) on the line")));
            };
            sum += if across { u * ly - v * lx } else { u * lx + v * ly } / n as f64;
        }
    }
    Ok(sum)
}

/// Circulation around a closed loop through the given points; the last is joined to the first. Positive if the flow
/// follows the order of the points.
///
/// # Errors
/// If a vector is missing on the loop.
pub fn circulation(field: &VectorField, loop_points: &[(f64, f64)]) -> Result<f64> {
    if loop_points.len() < 3 {
        return Err(Error::setting("line", "a loop needs at least three points"));
    }
    let closed: Vec<(f64, f64)> = loop_points.iter().chain(&loop_points[..1]).copied().collect();
    integral(field, &closed, false)
}

/// Flow rate through a line, per unit of depth. Positive to the right of the line's direction if `y` points up, and to the
/// left if `y` points down.
///
/// # Errors
/// If a vector is missing on the line.
pub fn flux(field: &VectorField, line: &[(f64, f64)]) -> Result<f64> {
    integral(field, line, true)
}

/// The streamline through a point, followed both ways in steps of the given length (fourth-order Runge-Kutta), at most
/// `steps` each way. It ends at the border, at gaps and where the flow stands still. Empty if there is no vector at the
/// start.
pub fn streamline(field: &VectorField, start: (f64, f64), step: f64, steps: usize) -> Vec<(f64, f64)> {
    let direction = |(x, y): (f64, f64)| {
        let (u, v) = (value_at(field, &field.u, x, y)?, value_at(field, &field.v, x, y)?);
        let speed = u.hypot(v);
        (speed > 0.0).then(|| (u / speed, v / speed))
    };
    let follow = |step: f64| {
        let mut points = Vec::new();
        let mut at = start;
        for _ in 0..steps {
            let ahead = |d: (f64, f64), f: f64| (at.0 + f * step * d.0, at.1 + f * step * d.1);
            let next = (|| {
                let a = direction(at)?;
                let b = direction(ahead(a, 0.5))?;
                let c = direction(ahead(b, 0.5))?;
                let d = direction(ahead(c, 1.0))?;
                let mean = |f: fn((f64, f64)) -> f64| (f(a) + 2.0 * f(b) + 2.0 * f(c) + f(d)) / 6.0;
                Some(ahead((mean(|p| p.0), mean(|p| p.1)), 1.0))
            })();
            let Some(next) = next else { break };
            at = next;
            points.push(at);
        }
        points
    };
    if direction(start).is_none() {
        return Vec::new();
    }
    let mut line = follow(-step);
    line.reverse();
    line.push(start);
    line.extend(follow(step));
    line
}

/// Whether a point lies inside a polygon (even-odd rule).
pub fn inside(polygon: &[(f64, f64)], x: f64, y: f64) -> bool {
    let mut odd = false;
    for (k, a) in polygon.iter().enumerate() {
        let b = polygon[(k + 1) % polygon.len()];
        if (a.1 > y) != (b.1 > y) && x < a.0 + (y - a.1) * (b.0 - a.0) / (b.1 - a.1) {
            odd = !odd;
        }
    }
    odd
}

/// Summary of the values inside a polygon.
#[derive(Clone, Copy, Debug, PartialEq)]
#[cfg_attr(feature = "serde", derive(serde::Serialize))]
pub struct Region {
    /// Number of grid points with a value.
    pub count: usize,
    /// Mean.
    pub mean: f64,
    /// Standard deviation.
    pub deviation: f64,
    /// Smallest value.
    pub minimum: f64,
    /// Largest value.
    pub maximum: f64,
    /// Sum of the values times the area of a grid cell.
    pub integral: f64,
}

impl Region {
    /// Summarise `values`, one per grid point of `field`, inside the polygon.
    ///
    /// # Errors
    /// If there is no value inside.
    pub fn of(field: &VectorField, values: &[f64], polygon: &[(f64, f64)]) -> Result<Self> {
        let point = |k: usize| (field.x[k % field.columns()], field.y[k / field.columns()]);
        let within = |k: &usize| !values[*k].is_nan() && inside(polygon, point(*k).0, point(*k).1);
        let found: Vec<f64> = (0..field.len()).filter(within).map(|k| values[k]).collect();
        if found.is_empty() {
            return Err(Error::Computation("there are no values inside the region".into()));
        }
        let (sum, n) = (found.iter().sum::<f64>(), found.len() as f64);
        let mean = sum / n;
        let (dx, dy) = field.spacing();
        Ok(Self {
            count: found.len(),
            mean,
            deviation: (found.iter().map(|v| (v - mean).powi(2)).sum::<f64>() / (n - 1.0).max(1.0)).sqrt(),
            minimum: found.iter().copied().fold(f64::INFINITY, f64::min),
            maximum: found.iter().copied().fold(f64::NEG_INFINITY, f64::max),
            integral: sum * (dx * dy).abs(),
        })
    }
}
