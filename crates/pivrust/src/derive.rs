//! Quantities that follow from a vector field, such as vorticity and strain.

use std::str::FromStr;

use crate::{Error, Units, VectorField};

/// How to take derivatives.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
#[cfg_attr(feature = "serde", derive(serde::Serialize, serde::Deserialize), serde(rename_all = "snake_case"))]
pub enum Derivative {
    /// Difference of the two neighbours. Resolves the most.
    #[default]
    Central,
    /// Slope of a line through five points. Passes on less than half of the scatter (Raffel et al. 2018).
    LeastSquares,
}

/// A quantity per grid point.
///
/// Signs follow the axes of the field: with `y` pointing up, counterclockwise rotation is positive vorticity. Straight
/// from an analysis `y` points down, and so clockwise rotation is positive.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
#[cfg_attr(feature = "serde", derive(serde::Serialize, serde::Deserialize), serde(rename_all = "snake_case"))]
#[non_exhaustive]
pub enum Quantity {
    /// Component along x.
    U,
    /// Component along y.
    V,
    /// Length of the vector.
    Speed,
    /// Direction of the vector in degrees, from the x axis towards the y axis, -180 to 180.
    Angle,
    /// Rotation, `dv/dx - du/dy`.
    Vorticity,
    /// `du/dx + dv/dy`. In incompressible flow it equals `-dw/dz`.
    Divergence,
    /// `du/dx`.
    StrainXx,
    /// `dv/dy`.
    StrainYy,
    /// `(du/dy + dv/dx) / 2`.
    StrainXy,
    /// Magnitude of the strain-rate tensor, `sqrt(2 S:S)`.
    ShearRate,
    /// Q criterion of the plane flow; positive where rotation outweighs strain (Hunt et al. 1988).
    QCriterion,
    /// Imaginary part of the eigenvalues of the velocity gradient. Marks vortices but not shear (Zhou et al. 1999).
    SwirlingStrength,
}

impl Quantity {
    /// Every quantity.
    pub const ALL: [Self; 12] = [
        Self::U,
        Self::V,
        Self::Speed,
        Self::Angle,
        Self::Vorticity,
        Self::Divergence,
        Self::StrainXx,
        Self::StrainYy,
        Self::StrainXy,
        Self::ShearRate,
        Self::QCriterion,
        Self::SwirlingStrength,
    ];

    /// Name in files and on the command line.
    pub fn name(self) -> &'static str {
        match self {
            Self::U => "u",
            Self::V => "v",
            Self::Speed => "speed",
            Self::Angle => "angle",
            Self::Vorticity => "vorticity",
            Self::Divergence => "divergence",
            Self::StrainXx => "strain_xx",
            Self::StrainYy => "strain_yy",
            Self::StrainXy => "strain_xy",
            Self::ShearRate => "shear_rate",
            Self::QCriterion => "q_criterion",
            Self::SwirlingStrength => "swirling_strength",
        }
    }

    /// Unit for a field in the given units.
    pub fn unit(self, units: &Units) -> String {
        // mm/s over mm is 1/s
        let time = units.velocity.strip_prefix(&units.length).and_then(|rest| rest.strip_prefix('/'));
        match self {
            Self::U | Self::V | Self::Speed => units.velocity.clone(),
            Self::Angle => "°".into(),
            Self::QCriterion => {
                time.map_or_else(|| format!("({}/{})²", units.velocity, units.length), |t| format!("1/{t}²"))
            }
            _ => time.map_or_else(|| format!("{}/{}", units.velocity, units.length), |t| format!("1/{t}")),
        }
    }

    /// Whether the sign of the quantity matters, so that a colour scale should be centred on zero.
    pub fn signed(self) -> bool {
        !matches!(self, Self::Speed | Self::ShearRate | Self::SwirlingStrength)
    }
}

impl std::fmt::Display for Quantity {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        f.write_str(self.name())
    }
}

impl FromStr for Quantity {
    type Err = Error;

    fn from_str(text: &str) -> Result<Self, Error> {
        Self::ALL.into_iter().find(|q| q.name() == text).ok_or_else(|| {
            let names: Vec<&str> = Self::ALL.iter().map(|q| q.name()).collect();
            Error::setting("quantity", format!("`{text}` is none of {}", names.join(", ")))
        })
    }
}

/// Values of a quantity, one per grid point. `NaN` where a vector is missing.
///
/// At borders and beside gaps derivatives are taken from the points that exist.
pub fn compute(field: &VectorField, quantity: Quantity, method: Derivative) -> Vec<f64> {
    match quantity {
        Quantity::U => return field.u.clone(),
        Quantity::V => return field.v.clone(),
        Quantity::Speed => return field.magnitude(),
        Quantity::Angle => return field.u.iter().zip(&field.v).map(|(u, v)| v.atan2(*u).to_degrees()).collect(),
        _ => {}
    }
    let reach = if method == Derivative::Central { 1 } else { 2 };
    (0..field.len())
        .map(|k| {
            let [ux, uy] = slopes(field, &field.u, k, reach);
            let [vx, vy] = slopes(field, &field.v, k, reach);
            match quantity {
                Quantity::Vorticity => vx - uy,
                Quantity::Divergence => ux + vy,
                Quantity::StrainXx => ux,
                Quantity::StrainYy => vy,
                Quantity::StrainXy => 0.5 * (uy + vx),
                Quantity::ShearRate => (2.0 * (ux * ux + vy * vy) + (uy + vx).powi(2)).sqrt(),
                Quantity::QCriterion => -0.5 * (ux * ux + vy * vy) - uy * vx,
                Quantity::SwirlingStrength => {
                    let turning = -(0.25 * (ux - vy).powi(2) + uy * vx);
                    if turning.is_nan() {
                        turning
                    } else {
                        turning.max(0.0).sqrt()
                    }
                }
                _ => unreachable!("handled above"),
            }
        })
        .collect()
}

/// Derivatives along x and y at grid point `k`: least-squares slopes over the unbroken run of known points within `reach`.
fn slopes(field: &VectorField, values: &[f64], k: usize, reach: usize) -> [f64; 2] {
    let (columns, (dx, dy)) = (field.columns(), field.spacing());
    let along = |at: usize, n: usize, stride: usize, step: f64| {
        let value = |i: usize| values[k + i * stride - at * stride];
        let known = |i: &usize| !value(*i).is_nan();
        let first = (at.saturating_sub(reach)..at).rev().take_while(known).last().unwrap_or(at);
        let last = (at + 1..(at + reach + 1).min(n)).take_while(known).last().unwrap_or(at);
        let middle = (first + last) as f64 / 2.0;
        let spread: f64 = (first..=last).map(|i| (i as f64 - middle).powi(2)).sum();
        // 0 / 0 without a neighbour: unknown
        (first..=last).map(|i| (i as f64 - middle) * value(i)).sum::<f64>() / spread / step
    };
    [along(k % columns, columns, 1, dx), along(k / columns, field.rows(), columns, dy)]
}
