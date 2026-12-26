# pivrust

[![Checks](https://github.com/Ixiandesign/pivrust/actions/workflows/ci.yml/badge.svg)](https://github.com/Ixiandesign/pivrust/actions/workflows/ci.yml)
[![crates.io](https://img.shields.io/crates/v/pivrust.svg)](https://crates.io/crates/pivrust)
[![docs.rs](https://img.shields.io/docsrs/pivrust)](https://docs.rs/pivrust)

pivrust is open-source software for particle image velocimetry (PIV). It calculates the velocity field of a flow from pairs of
particle images. You can use it as a desktop app, from the command line, or as a Rust library. All three use the same code and the
same settings file.

pivrust measures two velocity components in one plane. It does not support stereo PIV, tomographic PIV or particle tracking.

![The pivrust app: settings on the left, the vector field of a vortex in the middle, results on the right](docs/images/app.png)

## How it works

With the default settings, pivrust analyses an image pair in five steps:

1. **Divide.** It divides both images into interrogation windows of 64 × 64 px that overlap by 50 %.
2. **Correlate.** It cross-correlates the windows of the two images. The highest correlation peak gives the displacement of the
   particles to a fraction of a pixel.
3. **Refine.** It deforms both images by the measured displacement and correlates them again with windows of 32 × 32 px. It repeats
   this pass twice.
4. **Check.** It compares each vector with its neighbours (normalised median test). If a vector fails, pivrust tries the
   second-highest peak. If that also fails, it rejects the vector and leaves a gap, unless you ask it to fill gaps. Between passes,
   it replaces vectors that fail this test so that they do not affect the next pass.
5. **Estimate the uncertainty.** It estimates the random error of each vector from the correlation statistics.

If you enter the image scale and the time between the images, the results are in physical units. pivrust can also calculate
vorticity, strain rate, mean flow, Reynolds stresses and other quantities.

For steady flows with few particles, you can use ensemble correlation. Wavelet-based optical flow is also available.
[Methods](docs/methods.md) describes each calculation and cites the papers behind it.

## Why use it in your research

- **You can examine the method.** The source code is open, and the algorithms are based on published papers.
- **You can judge each vector.** The results show its uncertainty, whether it was measured, filled or rejected, and why it was
  rejected.
- **You can repeat an analysis.** pivrust saves all settings with the results. The number of processor cores does not change the
  results.
- **You can process long recordings.** Choose the settings for one image pair in the app, then apply them to the whole series from
  the command line.
- **You do not need other software.** pivrust is written entirely in Rust and needs no MATLAB, Python or C libraries. It reads TIFF,
  PNG, BMP and JPEG images and writes CSV, NumPy, MATLAB, VTK, NetCDF, Tecplot and JSON files.

Consider another program in these cases:

- **You need stereo PIV.** PaIRS, PIVTOOLs and fluidimage offer it.
- **Your flow has structures about as small as the interrogation windows**, such as fine turbulence. PaIRS was more accurate in our
  tests.
- **You want to calculate on a graphics card.** OpenPIV-Python-GPU and TorchPIV can do this.

## Accuracy and speed

**Validation.** We tested pivrust on published images with a known flow. On photographs of a rotating disc from the 4th
International PIV Challenge, the root-mean-square error was 0.04 px. The [validation report](docs/validation.md) gives all results
and the command that repeats them.

**Uncertainty.** The reported uncertainty covers random error only. On photographs of an air jet, the actual errors were two to
three times larger. Treat the reported value as a lower limit.

**Comparison.** We ran pivrust and eight other open PIV programs on the same published images. PaIRS was the most accurate overall.
pivrust was about as accurate as PaIRS for smoother flows and uniform motion, and less accurate for the other images. The table
shows geometric mean errors. For each kind of image, it uses the documented setting of each program that gave the smallest error.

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

**Speed.** On a 10-core processor, pivrust analysed a pair of 1-megapixel images in 71 ms with the default settings and in 26 ms
with the `fast` settings. Some other programs, including PaIRS and PIVTOOLs, were as fast or faster.

We develop pivrust, so these tests are not independent. The [benchmark report](docs/benchmarks.md) gives the rules, the limits and
the scripts, so that you can check them.

## Get started

1. Install the version that you need:

   | Version | How to install it |
   | --- | --- |
   | [App](docs/app.md) for Windows and Linux | Download it from the [releases page](https://github.com/Ixiandesign/pivrust/releases) |
   | [Command line](crates/pivrust-cli/README.md) | Use the same page, or run `cargo install pivrust-cli` |
   | [Rust library](https://docs.rs/pivrust) | Run `cargo add pivrust` |

2. Try an example. In the app, select **Try an example**. On the command line, create two images of a vortex and analyse them:

   ```sh
   pivrust synth -o demo --flow lamb-oseen=1500:45
   pivrust run demo -o results -q vorticity --plot png
   ```

3. Analyse your own images. pivrust can suggest settings from one image pair:

   ```sh
   pivrust suggest a.tif b.tif -o settings.toml
   pivrust run images -c settings.toml -o my-results
   ```

The [user guide](docs/guide.md) explains how to record suitable images, choose settings and judge the results.

## Use it in your own software

- **In Rust**, call the library. The [developer guide](https://docs.rs/pivrust/latest/pivrust/guide/) includes a test that shows
  whether you pass the images correctly.
- **In other languages**, run the command line, which can
  [return results and errors as JSON](crates/pivrust-cli/README.md#for-scripts-and-agents).
- **With a coding agent**, such as Claude Code, Codex or Copilot, install the [pivrust skill](skills/pivrust/SKILL.md). It tells the
  agent how to add pivrust to your project and test the result:

  ```sh
  npx skills add Ixiandesign/pivrust --skill pivrust
  ```

To improve pivrust itself, read [how to contribute](CONTRIBUTING.md).

## Citation and licence

Cite pivrust as described in [CITATION.cff](CITATION.cff). Please also cite the [papers](docs/methods.md#references) behind the
methods that you use.

You may use pivrust under the [MIT](LICENSE-MIT) or the [Apache-2.0](LICENSE-APACHE) licence. Some parts are based on code by
others under similar terms; see [NOTICE](crates/pivrust/NOTICE).
