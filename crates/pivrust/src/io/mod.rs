//! Reading images and vector fields, and writing them.
//!
//! Images are read from PNG, TIFF (8, 16 and 32 bit, any number of pages), BMP and JPEG. Vector fields are written as
//! CSV, Tecplot, VTK, MATLAB, NumPy, NetCDF or JSON; the extension of the file decides. CSV and JSON files can be read
//! back without loss, and text files of other PIV tools can be read if their first four columns are `x`, `y`, `u`, `v`.

mod binary;
mod images;
mod text;

use std::path::Path;

pub use images::{frame_count, read_frame, read_image, write_image, Depth};

use crate::{Error, Reason, Result, Status, VectorField};

/// A further quantity to write beside the vectors, one value per grid point.
#[derive(Clone, Copy, Debug)]
pub struct Column<'a> {
    /// Name, best without spaces.
    pub name: &'a str,
    /// Unit, or an empty string.
    pub unit: &'a str,
    /// One value per grid point.
    pub values: &'a [f64],
}

/// File formats for vector fields.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
#[non_exhaustive]
pub enum FieldFormat {
    /// `.csv` or `.txt`: a table that [`read_field`] reads back without loss.
    Csv,
    /// `.dat`: Tecplot ASCII. Missing values are written as 0, because Tecplot knows no `NaN`; `status` tells them apart.
    Tecplot,
    /// `.vtk`: rectilinear grid for ParaView.
    Vtk,
    /// `.mat`: MATLAB, one matrix per quantity.
    Matlab,
    /// `.npz`: NumPy, one array per quantity.
    Numpy,
    /// `.nc`: NetCDF 3 with units.
    NetCdf,
    /// `.json`.
    Json,
}

impl FieldFormat {
    /// The format that belongs to the extension of `path`.
    ///
    /// # Errors
    /// If there is none.
    pub fn of(path: &Path) -> Result<Self> {
        let extension = path.extension().and_then(|e| e.to_str()).unwrap_or_default().to_ascii_lowercase();
        Ok(match extension.as_str() {
            "csv" | "txt" => Self::Csv,
            "dat" => Self::Tecplot,
            "vtk" => Self::Vtk,
            "mat" => Self::Matlab,
            "npz" => Self::Numpy,
            "nc" => Self::NetCdf,
            "json" => Self::Json,
            _ => return Err(format(path, "the extension must be csv, txt, dat, vtk, mat, npz, nc or json")),
        })
    }
}

/// Write a vector field, and any further quantities, in the format given by the extension.
///
/// # Errors
/// If the format is unknown, a column has the wrong length or the file cannot be written.
pub fn write_field(path: &Path, field: &VectorField, extra: &[Column]) -> Result<()> {
    if let Some(column) = extra.iter().find(|c| c.values.len() != field.len()) {
        return Err(Error::Size(format!(
            "`{}` has {} values for {} grid points",
            column.name,
            column.values.len(),
            field.len()
        )));
    }
    let format = FieldFormat::of(path)?;
    let table = Table::new(field, extra);
    let bytes = match format {
        FieldFormat::Csv => text::csv(field, extra),
        FieldFormat::Tecplot => text::tecplot(field, &table),
        FieldFormat::Vtk => binary::vtk(field, &table),
        FieldFormat::Matlab => binary::matlab(field, &table),
        FieldFormat::Numpy => binary::numpy(field, &table),
        FieldFormat::NetCdf => binary::netcdf(field, &table),
        FieldFormat::Json => text::json(field, extra),
    };
    write(path, &bytes)
}

/// Read a vector field from a CSV or JSON file of this crate, or from a text table of another tool.
///
/// # Errors
/// If the file cannot be read or holds no grid of vectors.
pub fn read_field(path: &Path) -> Result<VectorField> {
    let bytes = std::fs::read(path).map_err(|e| io(path, e))?;
    let content = String::from_utf8_lossy(&bytes);
    let field = if path.extension().is_some_and(|e| e.eq_ignore_ascii_case("json")) {
        text::read_json(&content)
    } else {
        text::read_csv(&content)
    };
    field.map_err(|reason| format(path, reason))
}

/// All quantities as numbers, for the formats that know nothing else.
struct Table<'a> {
    /// Name, unit and values. Status and reason are numbers: see [`code`] and [`reason_code`].
    columns: Vec<(&'a str, &'a str, Vec<f64>)>,
}

impl<'a> Table<'a> {
    fn new(field: &'a VectorField, extra: &[Column<'a>]) -> Self {
        let wide = |v: &[f32]| v.iter().map(|x| f64::from(*x)).collect::<Vec<f64>>();
        let velocity = field.units.velocity.as_str();
        let mut columns = vec![
            ("u", velocity, field.u.clone()),
            ("v", velocity, field.v.clone()),
            ("status", "", field.status.iter().map(|s| f64::from(code(*s))).collect()),
            ("reason", "", field.reason.iter().map(|r| f64::from(reason_code(*r))).collect()),
            ("correlation", "", wide(&field.correlation)),
            ("peak_ratio", "", wide(&field.peak_ratio)),
        ];
        if !field.uncertainty_u.is_empty() {
            columns.push(("uncertainty_u", velocity, wide(&field.uncertainty_u)));
            columns.push(("uncertainty_v", velocity, wide(&field.uncertainty_v)));
        }
        columns.extend(extra.iter().map(|c| (c.name, c.unit, c.values.to_vec())));
        Self { columns }
    }
}

/// Number of a status in formats that hold numbers only.
fn code(status: Status) -> u8 {
    match status {
        Status::Valid => 0,
        Status::SecondPeak => 1,
        Status::Replaced => 2,
        Status::Rejected => 3,
        Status::Masked => 4,
    }
}

/// Number of a reason in the same formats: 0 for none, then as in [`Reason::ALL`].
fn reason_code(reason: Option<Reason>) -> u8 {
    reason.and_then(|r| Reason::ALL.iter().position(|a| *a == r)).map_or(0, |k| k as u8 + 1)
}

/// The meaning of these numbers, in words.
fn reasons() -> String {
    let names = Reason::ALL.iter().map(|r| format!("{} {}", reason_code(Some(*r)), r.name().replace('_', " ")));
    std::iter::once("0 none".to_string()).chain(names).collect::<Vec<_>>().join(", ")
}

pub(crate) fn write(path: &Path, bytes: &[u8]) -> Result<()> {
    if let Some(folder) = path.parent().filter(|p| !p.as_os_str().is_empty()) {
        std::fs::create_dir_all(folder).map_err(|e| io(folder, e))?;
    }
    std::fs::write(path, bytes).map_err(|e| io(path, e))
}

pub(crate) fn io(path: &Path, source: std::io::Error) -> Error {
    Error::Io { path: path.display().to_string(), source }
}

pub(crate) fn format(path: &Path, reason: impl Into<String>) -> Error {
    Error::Format { path: path.display().to_string(), reason: reason.into() }
}
