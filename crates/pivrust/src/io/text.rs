//! Text formats.

use std::fmt::Write;

use super::{Column, Table};
use crate::{Reason, Status, VectorField};

const FIRST_LINE: &str = "# pivrust vector field";

fn name(status: Status) -> &'static str {
    match status {
        Status::Valid => "valid",
        Status::SecondPeak => "second_peak",
        Status::Replaced => "replaced",
        Status::Rejected => "rejected",
        Status::Masked => "masked",
    }
}

fn status(name: &str) -> Option<Status> {
    [Status::Valid, Status::SecondPeak, Status::Replaced, Status::Rejected, Status::Masked]
        .into_iter()
        .find(|s| self::name(*s) == name)
}

/// Rust writes the shortest text that reads back as the same number.
pub(super) fn csv(field: &VectorField, extra: &[Column]) -> Vec<u8> {
    let mut out = format!("{FIRST_LINE}; length={}; velocity={}\n", field.units.length, field.units.velocity);
    let estimated = !field.uncertainty_u.is_empty();
    out += "x,y,u,v,status,reason,correlation,peak_ratio";
    if estimated {
        out += ",uncertainty_u,uncertainty_v";
    }
    for column in extra {
        let _ = write!(out, ",{}", column.name.replace(',', " "));
    }
    out.push('\n');
    for k in 0..field.len() {
        let (x, y) = (field.x[k % field.columns()], field.y[k / field.columns()]);
        let (u, v, kind) = (field.u[k], field.v[k], name(field.status[k]));
        let reason = field.reason[k].map_or("", Reason::name);
        let _ = write!(out, "{x},{y},{u},{v},{kind},{reason},{},{}", field.correlation[k], field.peak_ratio[k]);
        if estimated {
            let _ = write!(out, ",{},{}", field.uncertainty_u[k], field.uncertainty_v[k]);
        }
        for column in extra {
            let _ = write!(out, ",{}", column.values[k]);
        }
        out.push('\n');
    }
    out.into_bytes()
}

pub(super) fn read_csv(content: &str) -> Result<VectorField, String> {
    let own = content.starts_with(FIRST_LINE);
    let mut names: Vec<String> = Vec::new();
    let mut rows: Vec<Vec<&str>> = Vec::new();
    for line in content.lines() {
        let parts: Vec<&str> = if line.contains(',') {
            line.split(',').map(str::trim).collect()
        } else {
            line.split([' ', '\t', ';']).filter(|p| !p.is_empty()).collect()
        };
        // a line of data starts with two numbers; everything else is a header
        if parts.len() >= 4 && parts[..4].iter().all(|p| p.parse::<f64>().is_ok()) {
            rows.push(parts);
        } else if parts.len() >= 4 {
            names = parts.iter().map(|p| (*p).to_string()).collect();
        }
    }
    if rows.is_empty() {
        return Err("no line starts with four numbers x, y, u, v".into());
    }
    let number = |row: &[&str], k: usize| row.get(k).and_then(|p| p.parse::<f64>().ok()).unwrap_or(f64::NAN);
    let axis = |k: usize| {
        let mut values: Vec<f64> = Vec::new();
        let mut seen = std::collections::HashSet::new();
        for row in &rows {
            let value = number(row, k);
            if value.is_finite() && seen.insert(value.to_bits()) {
                values.push(value);
            }
        }
        let falling = values.first() > values.last();
        values.sort_by(f64::total_cmp);
        if falling {
            values.reverse();
        }
        values
    };
    let (x, y) = (axis(0), axis(1));
    let size = x.len() * y.len();
    if size == 0 || size > 4 * rows.len() + 16 {
        return Err("the points do not lie on a regular grid".into());
    }
    let index = |axis: &[f64]| {
        axis.iter().enumerate().map(|(k, v)| (v.to_bits(), k)).collect::<std::collections::HashMap<u64, usize>>()
    };
    let (columns, lines) = (index(&x), index(&y));
    let width = x.len();
    let empty = vec![f64::NAN; size];
    let mut field = VectorField::new(x, y, empty.clone(), empty).map_err(|e| e.to_string())?;
    let find = |name: &str| names.iter().position(|n| own && n == name);
    let (kind, why) = (find("status"), find("reason"));
    let (correlation, ratio) = (find("correlation"), find("peak_ratio"));
    let uncertainty = find("uncertainty_u").zip(find("uncertainty_v"));
    if uncertainty.is_some() {
        (field.uncertainty_u, field.uncertainty_v) = (vec![f32::NAN; size], vec![f32::NAN; size]);
    }
    for row in &rows {
        let (Some(c), Some(r)) = (columns.get(&number(row, 0).to_bits()), lines.get(&number(row, 1).to_bits())) else {
            continue;
        };
        let k = r * width + c;
        (field.u[k], field.v[k]) = (number(row, 2), number(row, 3));
        let present = !(field.u[k] + field.v[k]).is_nan();
        let stated = kind.and_then(|k| row.get(k)).and_then(|s| status(s));
        field.status[k] = stated.unwrap_or(if present { Status::Valid } else { Status::Rejected });
        let why = why.and_then(|k| row.get(k));
        field.reason[k] = why.and_then(|name| Reason::ALL.into_iter().find(|r| r.name() == *name));
        let slim =
            |k: Option<usize>| k.and_then(|k| row.get(k)).and_then(|p| p.parse::<f32>().ok()).unwrap_or(f32::NAN);
        (field.correlation[k], field.peak_ratio[k]) = (slim(correlation), slim(ratio));
        if let Some((u, v)) = uncertainty {
            (field.uncertainty_u[k], field.uncertainty_v[k]) = (slim(Some(u)), slim(Some(v)));
        }
    }
    if own {
        let first = content.lines().next().unwrap_or_default();
        let unit = |key: &str| first.split("; ").find_map(|p| p.strip_prefix(key)).map(str::to_string);
        if let Some((length, velocity)) = unit("length=").zip(unit("velocity=")) {
            field.units = crate::Units { length, velocity };
        }
    }
    Ok(field)
}

pub(super) fn tecplot(field: &VectorField, table: &Table) -> Vec<u8> {
    let label =
        |name: &str, unit: &str| if unit.is_empty() { format!("\"{name}\"") } else { format!("\"{name} [{unit}]\"") };
    let mut names = vec![label("x", &field.units.length), label("y", &field.units.length)];
    names.extend(table.columns.iter().map(|(name, unit, _)| label(name, unit)));
    let mut out = format!(
        "TITLE = \"pivrust vector field\"\n# status: 0 valid, 1 second peak, 2 replaced, 3 rejected, 4 masked\n# reason: {}\n# missing values are 0\nVARIABLES = {}\nZONE I={}, J={}, F=POINT\n",
        super::reasons(),
        names.join(", "),
        field.columns(),
        field.rows()
    );
    for k in 0..field.len() {
        let _ = write!(out, "{} {}", field.x[k % field.columns()], field.y[k / field.columns()]);
        for (_, _, values) in &table.columns {
            let _ = write!(out, " {}", if values[k].is_finite() { values[k] } else { 0.0 });
        }
        out.push('\n');
    }
    out.into_bytes()
}

/// JSON knows no `NaN`; missing values are `null`.
pub(super) fn json(field: &VectorField, extra: &[Column]) -> Vec<u8> {
    let mut value = serde_json::to_value(field).expect("a field can be serialised");
    let more: serde_json::Map<String, serde_json::Value> =
        extra.iter().map(|c| (c.name.to_string(), serde_json::json!(c.values))).collect();
    if !more.is_empty() {
        value["derived"] = more.into();
    }
    value.to_string().into_bytes()
}

pub(super) fn read_json(content: &str) -> Result<VectorField, String> {
    #[derive(serde::Deserialize)]
    struct Raw {
        x: Vec<f64>,
        y: Vec<f64>,
        u: Vec<Option<f64>>,
        v: Vec<Option<f64>>,
        status: Vec<Status>,
        #[serde(default)]
        reason: Vec<Option<Reason>>,
        correlation: Vec<Option<f32>>,
        peak_ratio: Vec<Option<f32>>,
        uncertainty_u: Vec<Option<f32>>,
        uncertainty_v: Vec<Option<f32>>,
        units: crate::Units,
    }
    let raw: Raw = serde_json::from_str(content).map_err(|e| e.to_string())?;
    let wide = |v: Vec<Option<f64>>| v.into_iter().map(|x| x.unwrap_or(f64::NAN)).collect::<Vec<f64>>();
    let slim = |v: Vec<Option<f32>>| v.into_iter().map(|x| x.unwrap_or(f32::NAN)).collect::<Vec<f32>>();
    let mut field = VectorField::new(raw.x, raw.y, wide(raw.u), wide(raw.v)).map_err(|e| e.to_string())?;
    let size = field.len();
    let (correlation, ratio, eu, ev) =
        (slim(raw.correlation), slim(raw.peak_ratio), slim(raw.uncertainty_u), slim(raw.uncertainty_v));
    let fits = |n: usize| n == size || n == 0;
    if raw.status.len() != size
        || !fits(raw.reason.len())
        || correlation.len() != size
        || ratio.len() != size
        || !fits(eu.len())
        || eu.len() != ev.len()
    {
        return Err("the arrays differ in length".into());
    }
    (field.status, field.correlation, field.peak_ratio) = (raw.status, correlation, ratio);
    if !raw.reason.is_empty() {
        field.reason = raw.reason;
    }
    (field.uncertainty_u, field.uncertainty_v, field.units) = (eu, ev, raw.units);
    Ok(field)
}
