# pivrust

Particle image velocimetry (PIV) for Rust programs: two images of small particles in, a vector field with checks and
uncertainties out.

```rust
use pivrust::{derive, piv, synthetic};

fn main() -> pivrust::Result<()> {
    // two images of a vortex; use `io::read_image` for your own
    let scene = synthetic::Scene::default();
    let (first, second) = scene.render(synthetic::flow::lamb_oseen(255.5, 255.5, 1500.0, 45.0));

    let field = piv::analyze(&first, &second, None, &piv::Settings::default())?;
    let vorticity = derive::compute(&field, derive::Quantity::Vorticity, derive::Derivative::Central);

    println!("{} vectors, {:.1} % valid", field.len(), 100.0 * field.valid_share());
    println!("largest vorticity {:.3}", vorticity.into_iter().fold(0.0, f64::max));
    Ok(())
}
```

It has multi-pass and ensemble correlation with window deformation, wavelet optical flow, image preparation, outlier
tests, uncertainty from correlation statistics (Wieneke 2015), derived quantities, turbulence statistics, calibration,
plots, and files for NumPy, MATLAB, ParaView, Tecplot and NetCDF. Two-dimensional, two-component PIV only.

- [Documentation](https://docs.rs/pivrust) of the library
- [Guide](https://docs.rs/pivrust/latest/pivrust/guide/) for building it into your program, by hand or with a coding agent; also in the crate, as `src/guide.md`. For agents
  there is a [skill](https://github.com/Ixiandesign/pivrust/blob/main/skills/pivrust/SKILL.md), too
- [Examples](https://github.com/Ixiandesign/pivrust/tree/main/crates/pivrust/examples): a first field, an ensemble,
  turbulence in physical units, a whole folder
- [Methods](https://github.com/Ixiandesign/pivrust/blob/main/docs/methods.md) and the papers they come from
- [Validation](https://github.com/Ixiandesign/pivrust/blob/main/docs/validation.md) on open images, next to PIVlab and
  OpenPIV
- [Benchmarks](https://github.com/Ixiandesign/pivrust/blob/main/docs/benchmarks.md) of accuracy and speed against eight other open
  programs, including where they are better

Not writing a program? There is a [command line](https://crates.io/crates/pivrust-cli) and an
[app](https://github.com/Ixiandesign/pivrust/releases) with the same engine.

## Features

| Feature | Default | Adds |
| --- | --- | --- |
| `io` | yes | Files, settings files, batch runs, SVG plots. Without it the crate never touches a file |
| `png` | no | Plots as PNG |
| `serde` | with `io` | Settings and results can be serialised |

All in Rust: no C library has to be found or built. Rust 1.95 or newer. Without optimisation an analysis takes about a hundred times as
long; the guide says how to keep debug builds fast. Results do not depend on the number of threads. Before 1.0, a new minor version may change the API;
modules hidden from the documentation may change at any time.

## Licence

MIT or Apache-2.0, at your option. Parts follow code by others under similar terms; see `NOTICE`.
