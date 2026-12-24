//! Numerical building blocks. Not part of the stable API: anything here can change in a patch release.
//!
//! Each module follows a NumPy, SciPy or MATLAB routine and says which. `fitpack` and `regrid` are translations of
//! FITPACK (see `NOTICE`).
pub mod brent;
pub mod cubic_spline;
pub mod dct;
pub mod delaunay;
pub mod fft;
pub mod filters;
pub mod fitpack;
pub mod gaps;
pub mod interp;
#[cfg(target_arch = "x86_64")]
mod kernel;
pub mod label;
pub mod linalg;
pub mod lstsq;
pub mod random;
pub mod real;
pub mod regrid;
pub mod simd;
pub mod spline;
pub mod stats;
pub mod sum;
pub mod svd;
pub mod trf;
#[cfg(all(windows, target_env = "gnu"))]
mod ucrt;
