//! The studies, in the order of the report.

pub mod challenge;
pub mod jet;
pub mod pivlab2021;
pub mod synthetic;
pub mod vsj;

use pivrust::piv::Settings;

/// The three presets of the library, the command line and the app.
pub fn presets() -> [(&'static str, Settings); 3] {
    [("fast", Settings::fast()), ("default", Settings::default()), ("accurate", Settings::accurate())]
}

/// The mean of some numbers.
pub fn mean(values: impl IntoIterator<Item = f64>) -> f64 {
    let (sum, n) = values.into_iter().fold((0.0, 0.0), |(s, n), v| (s + v, n + 1.0));
    sum / n
}
