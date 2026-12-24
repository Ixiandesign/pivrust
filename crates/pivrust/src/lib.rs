//! Particle image velocimetry.
#[cfg(feature = "io")]
pub mod batch;
pub mod calibration;
#[cfg(feature = "io")]
pub mod config;
pub mod correlate;
pub mod derive;
pub mod error;
pub mod field;
pub mod image;
mod interpolate;
#[cfg(feature = "io")]
pub mod io;
pub mod machining;
pub mod mask;
#[doc(hidden)]
pub mod numerics;
pub mod piv;
pub mod post;
pub mod preprocess;
#[cfg(feature = "io")]
pub mod render;
pub mod sample;
pub mod statistics;
pub mod suggest;
pub mod synthetic;
mod uncertainty;
pub mod validate;
pub mod wofv;

pub use error::{Error, Result};
pub use field::{Status, Units, VectorField};
pub use image::{Image, Roi};
pub use mask::Mask;
