//! Particle image velocimetry (PIV) in two dimensions.
//!
//! PIV measures the velocity of a fluid, or the motion of a surface, from two images of small particles taken a short time
//! apart. This crate turns such images into vector fields, checks them, estimates their uncertainty and derives further
//! quantities.
//!
//! ```
//! use pivrust::{derive, piv, synthetic};
//!
//! // two images of a vortex; use `io::read_image` for your own
//! let scene = synthetic::Scene { width: 256, height: 256, ..Default::default() };
//! let (first, second) = scene.render(synthetic::flow::lamb_oseen(128.0, 128.0, 300.0, 30.0));
//!
//! let field = piv::analyze(&first, &second, None, &piv::Settings::default())?;
//! let vorticity = derive::compute(&field, derive::Quantity::Vorticity, derive::Derivative::Central);
//!
//! assert!(field.valid_share() > 0.95);
//! assert_eq!(vorticity.len(), field.len());
//! # Ok::<(), pivrust::Error>(())
//! ```
//!
//! # Finding your way
//!
//! | Step | Module |
//! |---|---|
//! | Read and write files | [`io`] |
//! | Prepare images | [`preprocess`], [`mask`] |
//! | Choose settings | [`suggest`] |
//! | Correlate, singly or as an ensemble | [`piv`] |
//! | Optical flow instead of correlation | [`wofv`] |
//! | Check, fill and smooth vectors | [`validate`] |
//! | Physical units, tilted views | [`calibration`] |
//! | Vorticity, strain, swirl | [`derive`](mod@derive) |
//! | Mean flow and turbulence | [`statistics`] |
//! | Profiles, circulation, streamlines | [`sample`] |
//! | Plots | [`render`] |
//! | Save results in several forms | [`export`] |
//! | Whole series with the same settings | [`batch`], [`config`] |
//! | Images with known displacement | [`synthetic`] |
//! | Shear zones in metal cutting | [`machining`] |
//!
//! To build the crate into your program, by hand or with a coding agent, follow the [`guide`].
//!
//! # Conventions
//!
//! - The centre of the first pixel is (0, 0); x points right and y points down.
//! - A displacement is given in pixels per image pair and belongs to the point halfway between its two positions.
//! - `NaN` marks a missing vector and [`Status`] says why it is missing. Filled-in vectors are marked as such.
//! - Results do not depend on the number of threads.
//!
//! # Features
//!
//! - `io` (on by default): files, configuration, batch runs and plots. Without it the crate never touches a file.
//! - `png`: also turns plots into PNG images.
//! - `serde`: settings and results can be serialised. Implied by `io`.
#![warn(missing_docs)]
#![cfg_attr(docsrs, feature(doc_cfg))]

#[cfg(feature = "io")]
pub mod batch;
pub mod calibration;
#[cfg(feature = "io")]
pub mod config;
pub mod correlate;
pub mod derive;
pub mod error;
#[cfg(feature = "io")]
pub mod export;
pub mod field;
#[doc = include_str!("guide.md")]
pub mod guide {}
pub mod image;
mod interpolate;
#[cfg(feature = "io")]
pub mod io;
pub mod machining;
pub mod mask;
#[doc(hidden)]
pub mod numerics;
pub mod piv;
#[doc(hidden)]
pub mod post;
pub mod preprocess;
#[cfg(feature = "io")]
pub mod render;
pub mod sample;
mod size;
pub mod statistics;
pub mod suggest;
pub mod synthetic;
mod uncertainty;
pub mod validate;
pub mod wofv;

pub use error::{Error, Result};
pub use field::{Reason, Status, Units, VectorField};
pub use image::{Image, Roi};
pub use mask::Mask;
pub use size::Size;
