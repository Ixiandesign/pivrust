//! What a command prints, and how it fails.

use std::collections::HashMap;
use std::io::Write;
use std::path::Path;

use pivrust::{Error, Reason, Status, VectorField};
use serde_json::{json, Value};

/// The result of a command, as text for people and as JSON for programs.
pub struct Report {
    pub text: String,
    pub json: Value,
}

impl Report {
    pub fn new(text: impl Into<String>, json: Value) -> Self {
        Self { text: text.into(), json }
    }

    pub fn print(&self, json: bool, quiet: bool) {
        let text = if json { format!("{:#}", self.json) } else { self.text.trim_end().to_string() };
        if json || !quiet && !text.is_empty() {
            // a closed pipe, as after `| head`, is no reason to complain
            let _ = writeln!(std::io::stdout(), "{text}");
        }
    }
}

/// Why a command failed.
#[derive(Debug)]
pub struct Failure {
    pub message: String,
    pub code: u8,
}

impl Failure {
    /// Wrong usage or settings.
    pub fn usage(message: impl Into<String>) -> Self {
        Self { message: message.into(), code: 2 }
    }

    /// A file or an analysis failed.
    pub fn failed(message: impl Into<String>) -> Self {
        Self { message: message.into(), code: 1 }
    }

    pub fn print(&self, json: bool) {
        if json {
            eprintln!("{}", json!({ "error": self.message, "code": self.code }));
        } else {
            eprintln!("error: {}", self.message);
        }
    }
}

impl From<Error> for Failure {
    fn from(error: Error) -> Self {
        let message = error.to_string();
        match error {
            Error::Setting { .. } => Self::usage(message),
            Error::Cancelled => Self { message: "interrupted; the results so far are complete".into(), code: 130 },
            _ => Self::failed(message),
        }
    }
}

/// Refuse to replace files unless asked to.
pub fn may_write<'a>(paths: impl IntoIterator<Item = &'a Path>, force: bool) -> Result<(), Failure> {
    match paths.into_iter().find(|p| p.exists()) {
        Some(path) if !force => {
            Err(Failure::failed(format!("{} exists already; use --force to replace it", path.display())))
        }
        _ => Ok(()),
    }
}

/// Refuse to write the results of two inputs to one file.
pub fn differ<'a>(files: impl IntoIterator<Item = (&'a Path, &'a Path)>) -> Result<(), Failure> {
    let mut seen = HashMap::new();
    for (input, output) in files {
        // Windows takes a.csv and A.csv for the same file
        let key = if cfg!(windows) { name(output).to_lowercase() } else { name(output) };
        if let Some(other) = seen.insert(key, input) {
            return Err(Failure::usage(format!(
                "{} and {} would both be written to {}; rename one, or use a folder for each",
                name(other),
                name(input),
                name(output)
            )));
        }
    }
    Ok(())
}

/// A path with forward slashes, the same on every system.
pub fn name(path: &Path) -> String {
    path.display().to_string().replace('\\', "/")
}

/// `NaN` has no place in JSON.
pub fn value(v: f64) -> Value {
    if v.is_finite() {
        json!(v)
    } else {
        Value::Null
    }
}

/// Six significant digits, for text.
pub fn short(v: f64) -> String {
    let digits = if v == 0.0 || !v.is_finite() { 0 } else { (5 - v.abs().log10().floor() as i32).clamp(0, 12) };
    let text = format!("{v:.*}", digits as usize);
    if text.contains('.') {
        text.trim_end_matches('0').trim_end_matches('.').to_string()
    } else {
        text
    }
}

fn mean(values: impl Iterator<Item = f64>) -> f64 {
    let (sum, n) = values.filter(|v| v.is_finite()).fold((0.0, 0), |(s, n), v| (s + v, n + 1));
    if n == 0 {
        f64::NAN
    } else {
        sum / f64::from(n)
    }
}

/// Counts and means of a field.
pub fn summary(field: &VectorField) -> Value {
    let count = |status: Status| field.status.iter().filter(|s| **s == status).count();
    let mut uncertainty: Vec<f64> =
        field.uncertainty_u.iter().zip(&field.uncertainty_v).map(|(u, v)| f64::from(u.hypot(*v))).collect();
    uncertainty.retain(|v| v.is_finite());
    uncertainty.sort_by(f64::total_cmp);
    let mut reasons = serde_json::Map::new();
    for reason in Reason::ALL {
        let n = field.reason.iter().filter(|r| **r == Some(reason)).count();
        if n > 0 {
            reasons.insert(reason.name().into(), json!(n));
        }
    }
    json!({
        "vectors": field.len(),
        "measured": field.valid_share(),
        "second_peak": count(Status::SecondPeak),
        "replaced": count(Status::Replaced),
        "rejected": count(Status::Rejected),
        "masked": count(Status::Masked),
        "reasons": reasons,
        "mean_u": value(mean(field.u.iter().copied())),
        "mean_v": value(mean(field.v.iter().copied())),
        "largest_speed": value(field.magnitude().into_iter().filter(|s| s.is_finite()).fold(f64::NAN, f64::max)),
        "median_uncertainty": uncertainty.get(uncertainty.len() / 2).copied().map_or(Value::Null, value),
    })
}

/// The same in a line of text.
pub fn summary_line(summary: &Value) -> String {
    let count = |key: &str| summary[key].as_u64().unwrap_or(0);
    let mut line =
        format!("{} vectors, {:.1} % measured", count("vectors"), 100.0 * summary["measured"].as_f64().unwrap_or(0.0));
    for key in ["replaced", "rejected", "masked"] {
        if count(key) > 0 {
            line += &format!(", {} {key}", count(key));
        }
    }
    let reasons = summary["reasons"].as_object().into_iter().flatten();
    let reasons: Vec<String> = reasons.map(|(name, n)| format!("{n} {}", name.replace('_', " "))).collect();
    if !reasons.is_empty() {
        line += &format!("; failed: {}", reasons.join(", "));
    }
    line
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn a_summary_counts_why_vectors_failed() {
        let axis = |n: usize| (0..n).map(|k| k as f64).collect::<Vec<f64>>();
        let mut field = VectorField::from_fn(axis(5), axis(4), |_, _| (1.0, 0.0));
        field.reject(3, Reason::NoPeak);
        field.reject(4, Reason::Neighbours);
        // the second peak was right here
        (field.status[7], field.reason[7]) = (Status::SecondPeak, Some(Reason::Neighbours));
        let found = summary(&field);
        assert_eq!(found["reasons"], json!({ "no_peak": 1, "neighbours": 2 }));
        let line = summary_line(&found);
        assert!(line.contains("2 rejected") && line.ends_with("failed: 1 no peak, 2 neighbours"), "{line}");
        field.reason.fill(None);
        assert!(!summary_line(&summary(&field)).contains("failed"));
    }

    #[test]
    fn numbers_are_short_in_text() {
        assert_eq!(
            [short(6.984420154), short(-0.00012345678), short(1234567.8), short(0.0)],
            ["6.98442", "-0.000123457", "1234568", "0"]
        );
        assert_eq!(short(f64::NAN), "NaN");
    }
}
