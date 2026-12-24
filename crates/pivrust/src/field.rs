//! Vector fields on a regular grid.

/// Why a vector is there, or is not.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq, Hash)]
#[cfg_attr(feature = "serde", derive(serde::Serialize, serde::Deserialize), serde(rename_all = "snake_case"))]
#[non_exhaustive]
pub enum Status {
    /// Measured and accepted.
    #[default]
    Valid,
    /// Measured from the second-highest correlation peak, after the highest failed a check.
    SecondPeak,
    /// Rejected by a check and filled in from its neighbours. Not a measurement.
    Replaced,
    /// Rejected by a check and left empty.
    Rejected,
    /// Inside the mask.
    Masked,
}

impl Status {
    /// Whether the vector was measured here, from either peak.
    pub fn is_measured(self) -> bool {
        matches!(self, Self::Valid | Self::SecondPeak)
    }
}

/// The units of a field, for labels and file headers.
#[derive(Clone, Debug, PartialEq, Eq)]
#[cfg_attr(feature = "serde", derive(serde::Serialize, serde::Deserialize))]
pub struct Units {
    /// Unit of the positions.
    pub length: String,
    /// Unit of the vectors.
    pub velocity: String,
}

impl Default for Units {
    fn default() -> Self {
        Self { length: "px".into(), velocity: "px/pair".into() }
    }
}

/// Vectors on a regular grid, row by row.
///
/// Straight from the analysis, positions are in pixels and vectors in pixels per image pair with `y` pointing down.
/// [`Calibration`](crate::calibration::Calibration) turns them into physical units and can flip `y`.
/// Every array holds `x.len() * y.len()` values. Missing vectors are `NaN`; `status` says why.
#[derive(Clone, Debug, PartialEq, Default)]
#[cfg_attr(feature = "serde", derive(serde::Serialize, serde::Deserialize))]
pub struct VectorField {
    /// Position of each column, evenly spaced.
    pub x: Vec<f64>,
    /// Position of each row, evenly spaced; decreasing if `y` points up.
    pub y: Vec<f64>,
    /// Component along `x`.
    pub u: Vec<f64>,
    /// Component along `y`.
    pub v: Vec<f64>,
    /// Where each vector comes from.
    pub status: Vec<Status>,
    /// Correlation coefficient of the two windows at the measured displacement, from -1 to 1.
    pub correlation: Vec<f32>,
    /// Height of the highest correlation peak over the second highest.
    pub peak_ratio: Vec<f32>,
    /// Standard uncertainty of `u`, or empty if it was not estimated.
    pub uncertainty_u: Vec<f32>,
    /// Standard uncertainty of `v`, or empty if it was not estimated.
    pub uncertainty_v: Vec<f32>,
    /// Units of the positions and vectors.
    pub units: Units,
}

impl VectorField {
    /// A field with the given vectors, all of them valid.
    ///
    /// # Errors
    /// If `u` or `v` does not hold one value per grid point.
    pub fn new(x: Vec<f64>, y: Vec<f64>, u: Vec<f64>, v: Vec<f64>) -> crate::Result<Self> {
        let size = x.len() * y.len();
        if size == 0 || u.len() != size || v.len() != size {
            let message = format!("a {} x {} grid cannot hold {} and {} values", x.len(), y.len(), u.len(), v.len());
            return Err(crate::Error::Size(message));
        }
        let status = u.iter().zip(&v).map(|(a, b)| if (a + b).is_nan() { Status::Rejected } else { Status::Valid });
        Ok(Self {
            status: status.collect(),
            correlation: vec![f32::NAN; size],
            peak_ratio: vec![f32::NAN; size],
            x,
            y,
            u,
            v,
            ..Self::default()
        })
    }

    /// A field whose vector at `(x, y)` is `f(x, y)`.
    pub fn from_fn(x: Vec<f64>, y: Vec<f64>, mut f: impl FnMut(f64, f64) -> (f64, f64)) -> Self {
        let (u, v) = y.iter().flat_map(|&b| x.iter().map(move |&a| (a, b))).map(|(a, b)| f(a, b)).unzip();
        Self::new(x, y, u, v).expect("one vector was made per grid point")
    }

    /// Number of grid columns.
    pub fn columns(&self) -> usize {
        self.x.len()
    }

    /// Number of grid rows.
    pub fn rows(&self) -> usize {
        self.y.len()
    }

    /// Number of grid points.
    pub fn len(&self) -> usize {
        self.u.len()
    }

    /// Whether the field has no grid points.
    pub fn is_empty(&self) -> bool {
        self.u.is_empty()
    }

    /// Position in the arrays of the vector in grid column `column` and grid row `row`.
    pub fn index(&self, column: usize, row: usize) -> usize {
        row * self.x.len() + column
    }

    /// Signed distance between columns and between rows; 1 along a direction with a single point.
    pub fn spacing(&self) -> (f64, f64) {
        let step = |axis: &[f64]| {
            if axis.len() > 1 {
                (axis[axis.len() - 1] - axis[0]) / (axis.len() - 1) as f64
            } else {
                1.0
            }
        };
        (step(&self.x), step(&self.y))
    }

    /// Length of each vector.
    pub fn magnitude(&self) -> Vec<f64> {
        self.u.iter().zip(&self.v).map(|(u, v)| u.hypot(*v)).collect()
    }

    /// Share of measured vectors among those outside the mask, from 0 to 1.
    pub fn valid_share(&self) -> f64 {
        let open = self.status.iter().filter(|s| **s != Status::Masked).count();
        self.status.iter().filter(|s| s.is_measured()).count() as f64 / open.max(1) as f64
    }
}
