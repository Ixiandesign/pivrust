# PIVRust

Particle image velocimetry (PIV) in Rust: from pairs of particle images to checked vector fields with uncertainties.
One engine, three ways to use it:

| For | Package | Get it |
| --- | --- | --- |
| People who want windows and buttons | [`pivrust-app`](crates/pivrust-app) | Installer from the [releases](https://github.com/Ixiandesign/pivrust/releases) |
| Terminals, scripts and agents | [`pivrust-cli`](crates/pivrust-cli) | `cargo install pivrust-cli`, or from the releases |
| Developers | [`pivrust`](crates/pivrust) | `cargo add pivrust` |

All three read and write the same settings file. A recipe tried out in the app runs unchanged on a thousand images in
the terminal.

![The app with a vortex: settings on the left, vectors in the middle, numbers on the right](docs/images/app.png)

## What it does

- **Correlation**: several passes with shrinking windows, symmetric window deformation, circular, padded, repeated and
  robust phase correlation, ensemble correlation for thinly seeded steady flows.
- **Optical flow**: wavelet-based, with a vector at every pixel if wanted.
- **Images**: TIFF with many pages, PNG, BMP, JPEG in 8 and 16 bits; background removal, CLAHE, high-pass and other
  filters; masks; views from an angle made flat.
- **Checks**: normalised median test, limits, correlation and peak ratio. A vector that fails is marked, never silently
  replaced.
- **Uncertainty** of every vector from the correlation statistics.
- **Results**: vorticity, strain, swirl, mean flow, Reynolds stresses, profiles, circulation, streamlines, plots; CSV,
  NumPy, MATLAB, VTK, NetCDF, Tecplot and JSON files.
- **Settings suggested** from your images.
- **Metal cutting**: shear zones and slip lines, for PIV of chips.

Two-dimensional, two-component PIV only. Stereo PIV is planned; tomographic PIV, particle tracking and camera control are not.

## Can I trust it?

Check it yourself: one command downloads the open images of the International PIV Challenge and other published tests,
analyses them, and compares the results with the known flow and with PIVlab and OpenPIV.

```sh
cargo run --release -p pivrust-validation
```

The [validation report](docs/validation.md) is what it writes, including the cases where pivrust does worse and the
limits of its claimed uncertainties.

## Documentation

- [Guide](docs/guide.md): how to record, which settings to choose, how to judge a result
- [The app](docs/app.md), [the command line](crates/pivrust-cli/README.md), [the library](https://docs.rs/pivrust)
- [Methods](docs/methods.md): what is calculated, with the papers it comes from
- [Validation](docs/validation.md)
- [Benchmarks](docs/benchmarks.md) against eight other open PIV programs, for accuracy and speed
- [Design decisions](docs/design), [how to contribute](CONTRIBUTING.md), [changes](CHANGELOG.md)

## Citing

If PIVRust helps your research, please cite it as described in [CITATION.cff](CITATION.cff), and the papers behind the
methods that you used, listed in [Methods](docs/methods.md).

## Licence

[MIT](LICENSE-MIT) or [Apache-2.0](LICENSE-APACHE), at your option. Some parts follow code by others under similar terms;
see [NOTICE](crates/pivrust/NOTICE). Unless you state otherwise, any contribution you submit for inclusion, as defined in
the Apache-2.0 licence, is licensed in the same way without further conditions.
