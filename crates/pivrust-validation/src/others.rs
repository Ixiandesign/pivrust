//! Results of other programs on the same images, made by the scripts in `others/`.

use crate::measure::Belongs;
use pivrust::io::read_field;
use pivrust::validate::Checks;
use pivrust::{Status, VectorField};
use std::error::Error;
use std::path::PathBuf;

/// The programs as the report names them, and where their vectors belong.
pub const PROGRAMS: [(&str, Belongs); 2] = [("PIVlab", Belongs::First), ("OpenPIV", Belongs::Midway)];

/// The file of a program for a case, if it is there.
fn file(program: &str, case: &str) -> Option<PathBuf> {
    let folder = [env!("CARGO_MANIFEST_DIR"), "others", "results", &program.to_lowercase()].iter().collect::<PathBuf>();
    Some(folder.join(format!("{case}.csv"))).filter(|p| p.exists())
}

/// The field of a program for a case as it is, if it is there.
pub fn raw_field(program: &str, case: &str) -> Result<Option<VectorField>, Box<dyn Error>> {
    let Some(path) = file(program, case) else { return Ok(None) };
    let mut field = read_field(&path).map_err(|e| format!("{}: {e}", path.display()))?;
    for k in 0..field.len() {
        if field.u[k].is_nan() {
            field.status[k] = Status::Rejected;
        }
    }
    Ok(Some(field))
}

/// The field of a program for a case after the same checks as the fields of pivrust, if it is there.
pub fn field(program: &str, case: &str) -> Result<Option<VectorField>, Box<dyn Error>> {
    let mut field = raw_field(program, case)?;
    if let Some(field) = &mut field {
        Checks::default().apply(field);
    }
    Ok(field)
}

/// The lines of numbers that a program's script wrote for a case, below one line of names. None if there is no file.
pub fn numbers(program: &str, case: &str) -> Result<Vec<Vec<f64>>, Box<dyn Error>> {
    let Some(path) = file(program, case) else { return Ok(Vec::new()) };
    let text = std::fs::read_to_string(&path)?;
    let line = |l: &str| l.split(',').map(str::parse).collect::<Result<Vec<f64>, _>>();
    Ok(text.lines().skip(1).map(line).collect::<Result<_, _>>().map_err(|e| format!("{}: {e}", path.display()))?)
}
