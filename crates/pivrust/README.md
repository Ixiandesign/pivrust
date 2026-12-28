# pivrust

Particle image velocimetry (PIV) for Rust programs. Give it two images of small particles in a flow, and it returns a checked
vector field with an uncertainty for each vector.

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

The crate includes multi-pass and ensemble correlation with window deformation, wavelet optical flow, image preparation, outlier
tests, uncertainty from correlation statistics (Wieneke 2015), derived quantities, turbulence statistics, calibration and plots.
It writes files for NumPy, MATLAB, ParaView, Tecplot and NetCDF. It covers two-dimensional, two-component PIV only.

- [Documentation](https://docs.rs/pivrust): the reference for every function
- [Guide](https://docs.rs/pivrust/latest/pivrust/guide/): how to build pivrust into your program, by hand or with a coding agent. It
  also ships with the crate, as `src/guide.md`, and agents can use the
  [skill](https://github.com/Ixiandesign/pivrust/blob/main/skills/pivrust/SKILL.md)
- [Examples](https://github.com/Ixiandesign/pivrust/tree/main/crates/pivrust/examples): a first field, an ensemble,
  turbulence in physical units, and a whole folder of images
- [Methods](https://github.com/Ixiandesign/pivrust/blob/main/docs/methods.md): what is calculated, and the papers behind it
- [Validation](https://github.com/Ixiandesign/pivrust/blob/main/docs/validation.md): results on open images, next to PIVlab and
  OpenPIV
- [Benchmarks](https://github.com/Ixiandesign/pivrust/blob/main/docs/benchmarks.md): accuracy and speed against eight other open
  programs, including where they do better

If you are not writing a program, use the [command line](https://crates.io/crates/pivrust-cli) or the
[app](https://github.com/Ixiandesign/pivrust/releases). They run the same code.

## Features

| Feature | Default | Adds |
| --- | --- | --- |
| `io` | yes | Image and result files, settings files, batch runs and SVG plots. Without it the crate never touches a file |
| `png` | no | Plots as PNG |
| `serde` | with `io` | Settings and results can be serialised |

## Good to know

- Everything is written in Rust, so there is no C library to find or build. You need Rust 1.95 or newer.
- Without optimisation, an analysis takes about a hundred times as long. The guide shows how to keep debug builds fast.
- Results do not depend on the number of threads.
- Until version 1.0, a new minor version may change the API. Modules that are hidden from the documentation may change at any time.

## Licence

MIT or Apache-2.0, at your option. Parts follow code by others under similar terms; see `NOTICE`.
