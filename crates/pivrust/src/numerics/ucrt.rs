//! The maths functions of the Universal C Runtime on `x86_64-pc-windows-gnu`.
//!
//! That target takes `exp`, `sin`, `atan2` and the like from MinGW, whose versions are 4 to 13 times slower than the
//! runtime NumPy and SciPy use and differ from it in the last places (`sin` and `cos` by up to 11). Declaring them as
//! imports of `ucrtbase.dll` makes the linker bind every call in the built library to it, those inside `std` and the
//! dependencies included. An MSVC build uses UCRT already. `floor`, `round` and `sqrt` are fast as they are.

#[allow(dead_code)]
#[link(name = "ucrtbase", kind = "raw-dylib")]
extern "C" {
    fn acos(x: f64) -> f64;
    fn asin(x: f64) -> f64;
    fn atan(x: f64) -> f64;
    fn atan2(y: f64, x: f64) -> f64;
    fn cbrt(x: f64) -> f64;
    fn cos(x: f64) -> f64;
    fn cosh(x: f64) -> f64;
    fn exp(x: f64) -> f64;
    fn exp2(x: f64) -> f64;
    fn expm1(x: f64) -> f64;
    fn hypot(x: f64, y: f64) -> f64;
    fn log(x: f64) -> f64;
    fn log10(x: f64) -> f64;
    fn log1p(x: f64) -> f64;
    fn log2(x: f64) -> f64;
    fn pow(x: f64, y: f64) -> f64;
    fn sin(x: f64) -> f64;
    fn sinh(x: f64) -> f64;
    fn tan(x: f64) -> f64;
    fn tanh(x: f64) -> f64;
}
