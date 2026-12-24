//! Wavelet optical flow velocimetry (wOFV) with viscosity regularisation.
mod analyze;
pub mod correlation;
pub mod image;
pub mod matrices;
pub mod minfunc;
pub mod solver;
pub mod stage;
pub mod suggest;
mod wavelet;

pub use analyze::{analyze, Settings};
