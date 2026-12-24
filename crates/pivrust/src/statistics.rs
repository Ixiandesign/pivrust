//! Averages over many vector fields.

use crate::{Error, Result, Status, VectorField};

/// Collects vector fields on one grid, one at a time (Welford 1962), so that they need not be in memory together.
///
/// Only measured vectors count: filled-in ones would make the flow look calmer than it is.
#[derive(Clone, Debug, Default)]
pub struct Statistics {
    first: Option<VectorField>,
    count: Vec<usize>,
    mean: [Vec<f64>; 2],
    /// Sums of products of deviations: uu, vv, uv.
    sums: [Vec<f64>; 3],
    masked: Vec<bool>,
}

/// Mean and fluctuations at each grid point.
#[derive(Clone, Debug, PartialEq)]
pub struct Averages {
    /// Mean vectors. Their uncertainty is the standard error of the mean, for independent samples.
    pub mean: VectorField,
    /// Variance of `u`, the Reynolds normal stress along x divided by the density.
    pub uu: Vec<f64>,
    /// Variance of `v`.
    pub vv: Vec<f64>,
    /// Covariance of `u` and `v`; its negative is the Reynolds shear stress divided by the density.
    pub uv: Vec<f64>,
    /// Number of measured vectors.
    pub count: Vec<usize>,
}

impl Averages {
    /// Turbulent kinetic energy per mass of the two measured components, `(uu + vv) / 2`. The third component is not
    /// included; for isotropic fluctuations multiply by 3/2.
    pub fn kinetic_energy(&self) -> Vec<f64> {
        self.uu.iter().zip(&self.vv).map(|(a, b)| 0.5 * (a + b)).collect()
    }

    /// Root mean square of the fluctuations over the mean speed.
    pub fn turbulence_intensity(&self) -> Vec<f64> {
        self.kinetic_energy().iter().zip(self.mean.magnitude()).map(|(k, speed)| k.sqrt() / speed).collect()
    }
}

impl Statistics {
    /// Include a field.
    ///
    /// # Errors
    /// If its grid or units differ from those of the first.
    pub fn add(&mut self, field: &VectorField) -> Result<()> {
        let n = field.len();
        let first = self.first.get_or_insert_with(|| {
            self.count = vec![0; n];
            self.mean = [vec![0.0; n], vec![0.0; n]];
            self.sums = [vec![0.0; n], vec![0.0; n], vec![0.0; n]];
            self.masked = vec![true; n];
            field.clone()
        });
        let near = |a: &[f64], b: &[f64], step: f64| {
            a.len() == b.len() && a.iter().zip(b).all(|(p, q)| (p - q).abs() <= 1e-6 * step.abs())
        };
        let (dx, dy) = first.spacing();
        if !near(&first.x, &field.x, dx) || !near(&first.y, &field.y, dy) || first.units != field.units {
            return Err(Error::Size("the fields do not share one grid and unit".into()));
        }
        for k in 0..n {
            self.masked[k] &= field.status[k] == Status::Masked;
            if !field.status[k].is_measured() || (field.u[k] + field.v[k]).is_nan() {
                continue;
            }
            self.count[k] += 1;
            let share = 1.0 / self.count[k] as f64;
            let (du, dv) = (field.u[k] - self.mean[0][k], field.v[k] - self.mean[1][k]);
            self.mean[0][k] += du * share;
            self.mean[1][k] += dv * share;
            let rest = 1.0 - share;
            self.sums[0][k] += du * du * rest;
            self.sums[1][k] += dv * dv * rest;
            self.sums[2][k] += du * dv * rest;
        }
        Ok(())
    }

    /// The averages at grid points with at least `least` measured vectors.
    ///
    /// # Errors
    /// If no field was added.
    pub fn finish(&self, least: usize) -> Result<Averages> {
        let first = self.first.as_ref().ok_or_else(|| Error::Computation("there are no fields to average".into()))?;
        let enough = |k: usize| self.count[k] >= least.max(1);
        let keep = |values: &[f64]| {
            values.iter().enumerate().map(|(k, v)| if enough(k) { *v } else { f64::NAN }).collect::<Vec<f64>>()
        };
        let moment = |sums: &[f64]| {
            let of = |(k, s): (usize, &f64)| {
                if enough(k) && self.count[k] > 1 {
                    s / (self.count[k] - 1) as f64
                } else {
                    f64::NAN
                }
            };
            sums.iter().enumerate().map(of).collect::<Vec<f64>>()
        };
        let (uu, vv, uv) = (moment(&self.sums[0]), moment(&self.sums[1]), moment(&self.sums[2]));
        let mut mean = VectorField::new(first.x.clone(), first.y.clone(), keep(&self.mean[0]), keep(&self.mean[1]))?;
        mean.units = first.units.clone();
        for (status, masked) in mean.status.iter_mut().zip(&self.masked) {
            if *masked {
                *status = Status::Masked;
            }
        }
        let error =
            |variance: &[f64]| variance.iter().zip(&self.count).map(|(s, n)| (s / *n as f64).sqrt() as f32).collect();
        (mean.uncertainty_u, mean.uncertainty_v) = (error(&uu), error(&vv));
        Ok(Averages { mean, uu, vv, uv, count: self.count.clone() })
    }
}
