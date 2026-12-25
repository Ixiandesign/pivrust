# PIVRust

[![Checks](https://github.com/Ixiandesign/pivrust/actions/workflows/ci.yml/badge.svg)](https://github.com/Ixiandesign/pivrust/actions/workflows/ci.yml)
[![crates.io](https://img.shields.io/crates/v/pivrust.svg)](https://crates.io/crates/pivrust)
[![docs.rs](https://img.shields.io/docsrs/pivrust)](https://docs.rs/pivrust)

Particle image velocimetry (PIV) measures how a fluid moves from two photographs of the particles in it. PIVRust turns such
pairs of images into checked vector fields with uncertainties. It is free, needs no MATLAB or Python, and is tested on open data.
One engine, three ways to use it:

| For | Package | Get it |
| --- | --- | --- |
| People who want windows and buttons | [`pivrust-app`](crates/pivrust-app) | Installer from the [releases](https://github.com/Ixiandesign/pivrust/releases) |
| Terminals, scripts and agents | [`pivrust-cli`](crates/pivrust-cli) | `cargo install pivrust-cli`, or from the releases |
| Developers | [`pivrust`](crates/pivrust) | `cargo add pivrust` |

All three read and write the same settings file. A recipe tried out in the app runs unchanged on a thousand images in
the terminal.

![The app with a vortex: settings on the left, vectors in the middle, numbers on the right](docs/images/app.png)

## Try it

In the app, press **Try an example**. On the command line, make two images of a vortex and analyse them:

```sh
pivrust synth -o demo --flow lamb-oseen=1500:45
pivrust run demo -o results -q vorticity --plot png
```

In Rust, with two images `first` and `second`:

```rust
let field = pivrust::piv::analyze(&first, &second, None, &pivrust::piv::Settings::default())?;
println!("{} vectors, {:.1} % valid", field.len(), 100.0 * field.valid_share());
```

With your own images, start with the [guide](docs/guide.md). `pivrust suggest a.tif b.tif` and **Suggest settings** in the app
look at them and propose settings.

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

The [validation report](docs/validation.md) is what it writes. Three of its results:

- On photographs of a rotating disc from the 4th PIV Challenge, vectors of 32 px windows are off by 0.04 px.
- Windows of 16 px with Gaussian weights and a vector every 4 px show 90 % of a wave 22 px long, as the best participant of the 3rd PIV
  Challenge did.
- The claimed uncertainties cover the random error only. They are a little too small on synthetic images, and two to three times too
  small on photographs of an air jet.

## How does it compare?

pivrust 0.1.0 and eight other open PIV programs analysed the same 819 image pairs from the literature, each with the settings that its
documentation names. The [benchmark report](docs/benchmarks.md) has all results, the rules and the limits.

**Accuracy.** Geometric mean errors, every program at its best setting for each kind of image:

<!-- summary -->
| Images | Kinds | pivrust [px] | Best other program [px] | Error of pivrust |
| --- | ---: | ---: | ---: | ---: |
| Fine turbulence | 4 | 0.199 | PaIRS, 0.108 | 84 % larger |
| Smoother flows | 3 | 0.054 | PaIRS, 0.054 | level |
| Standard images | 1 | 0.283 | PaIRS, 0.173 | 63 % larger |
| Waves | 2 | 0.375 | PaIRS, 0.223 | 68 % larger |
| Photographs | 3 | 0.133 | PaIRS, 0.116 | 15 % larger |
| Uniform motion | 7 | 0.057 | PaIRS, 0.059 | 4 % smaller |
<!-- /summary -->

**Speed and accuracy.** Each dot is one setting of a program, used for all images. Left is faster, down is more
accurate; 1 would be the smallest error of all on every kind of image:

![Time per image pair against error for every setting of nine programs](docs/charts/bench_speed.svg)

- **Best at:** uniform motion with noise, the flow behind a step, the wake of a cylinder, and photographs of a rotating disc.
- **Not best at:** fine turbulence and other structures of about the size of the windows. [PaIRS](https://www.pairs.unina.it/) is
  more accurate there, and overall.
- **Time per pair of 1 megapixel** on a processor with 10 cores: 26 ms with `fast`, 71 ms with `default`. PIVTOOLs (23 ms) and PaIRS (27 and
  56 ms) are as fast or faster, OpenPIV (90 ms) and PIVlab (126 ms) slower.
- **Optical flow** makes the same errors as PIVlab's on 8 of 9 kinds of images, 10 % larger ones on the standard images, and takes a fifth of its time.

Where pivrust loses, there is a [plan](docs/design/0004-benchmarks.md) to catch up.

## Documentation

- [Guide](docs/guide.md): how to record, which settings to choose, how to judge a result
- [The app](docs/app.md), [the command line](crates/pivrust-cli/README.md), [the library](https://docs.rs/pivrust)
- [Methods](docs/methods.md): what is calculated, with the papers it comes from
- [Validation](docs/validation.md): is it right?
- [Benchmarks](docs/benchmarks.md): how it compares with eight other open PIV programs, in accuracy and speed
- [Design decisions](docs/design), [how to contribute](CONTRIBUTING.md), [changes](CHANGELOG.md)

## Citing

If PIVRust helps your research, please cite it as described in [CITATION.cff](CITATION.cff), and the papers behind the
methods that you used, listed in [Methods](docs/methods.md).

## Licence

[MIT](LICENSE-MIT) or [Apache-2.0](LICENSE-APACHE), at your option. Some parts follow code by others under similar terms;
see [NOTICE](crates/pivrust/NOTICE). Unless you state otherwise, any contribution you submit for inclusion, as defined in
the Apache-2.0 licence, is licensed in the same way without further conditions.
