# pivrust

[![Checks](https://github.com/Ixiandesign/pivrust/actions/workflows/ci.yml/badge.svg)](https://github.com/Ixiandesign/pivrust/actions/workflows/ci.yml)
[![crates.io](https://img.shields.io/crates/v/pivrust.svg)](https://crates.io/crates/pivrust)
[![docs.rs](https://img.shields.io/docsrs/pivrust)](https://docs.rs/pivrust)

pivrust is open-source software for particle image velocimetry (PIV): it works out the velocity field of a flow from pairs of
particle images. There is a desktop app, a command-line program and a Rust library. All three run the same code and share one
settings file.

It measures two velocity components in one plane. Stereo PIV, tomographic PIV and particle tracking are not supported.

![The pivrust app: settings on the left, the vector field of a vortex in the middle, results on the right](docs/images/app.png)

## How it works

With the default settings, an image pair goes through five steps:

1. **Divide.** Both images are split into interrogation windows of 64 × 64 px that overlap by 50 %.
2. **Correlate.** The windows of the two images are cross-correlated. The position of the highest correlation peak gives the
   displacement of the particles to a fraction of a pixel.
3. **Refine.** Both images are deformed by the measured displacement and correlated again, now with windows of 32 × 32 px. This pass
   is repeated twice.
4. **Check.** Each vector is compared with its neighbours (normalised median test). If it does not fit, pivrust tries the
   second-highest peak. If that fails as well, the vector is rejected and leaves a gap, unless you ask for gaps to be filled. Between
   passes, bad vectors are always replaced so that they do not spoil the next pass.
5. **Estimate the uncertainty.** The correlation statistics give the random error of each vector.

Enter the image scale and the time between the images to get results in physical units. pivrust can also calculate vorticity,
strain rate, mean flow, Reynolds stresses and other quantities.

There is ensemble correlation for steady flows with few particles, and wavelet-based optical flow as an alternative to correlation.
[Methods](docs/methods.md) describes each calculation and cites the papers behind it.

## Why use it in your research

- **The method is open.** You can read the source code, and the algorithms come from published papers.
- **Every vector can be judged.** The results give its uncertainty and say whether it was measured, filled or rejected, and why.
- **An analysis can be repeated.** All settings are saved with the results, and the number of processor cores makes no difference.
- **Long recordings are no extra work.** Find the settings on one image pair in the app, then run them on the whole series from the
  command line.
- **Nothing else needs to be installed.** pivrust is written entirely in Rust, without MATLAB, Python or C libraries. It reads TIFF,
  PNG, BMP and JPEG images and writes CSV, NumPy, MATLAB, VTK, NetCDF, Tecplot and JSON files.

Another program may suit you better if:

- **you need stereo PIV**, which PaIRS, PIVTOOLs and fluidimage offer;
- **your flow has structures about as small as the interrogation windows**, such as fine turbulence, where PaIRS was more accurate
  in the tests below;
- **you want to use a graphics card**, as OpenPIV-Python-GPU and TorchPIV can.

## Accuracy and speed

**Validation.** pivrust was tested on published images with a known flow. On photographs of a rotating disc from the 4th
International PIV Challenge, the root-mean-square error was 0.04 px. The [validation report](docs/validation.md) has all the results
and the command that repeats them.

**Uncertainty.** The reported uncertainty covers random error only. On photographs of an air jet, the actual errors were two to
three times larger, so treat the reported value as a lower limit.

**Comparison.** pivrust and eight other open PIV programs analysed the same published images. PaIRS was the most accurate overall.
pivrust matched it for smoother flows and uniform motion and was less accurate for the other images. The table shows geometric mean
errors, with each program at whichever of its documented settings gave the smallest error for that kind of image.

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

**Speed.** On a 10-core processor, a pair of 1-megapixel images took 71 ms with the default settings and 26 ms with the `fast`
settings. Some other programs, including PaIRS and PIVTOOLs, were as fast or faster.

These tests were made by the developer of pivrust, so they are not independent. The [benchmark report](docs/benchmarks.md) gives
the rules, the limits and the scripts so that you can check them yourself.

## Get started

1. Install the version you need:

   | Version | How to install it |
   | --- | --- |
   | [App](docs/app.md) for Windows and Linux | Download it from the [releases page](https://github.com/Ixiandesign/pivrust/releases) |
   | [Command line](crates/pivrust-cli/README.md) | Download it from the same page, or run `cargo install pivrust-cli` |
   | [Rust library](https://docs.rs/pivrust) | Run `cargo add pivrust` |

2. Try an example. In the app, press **Try an example**. On the command line, make two images of a vortex and analyse them:

   ```sh
   pivrust synth -o demo --flow lamb-oseen=1500:45
   pivrust run demo -o results -q vorticity --plot png
   ```

3. Analyse your own images. pivrust can suggest settings after looking at one pair:

   ```sh
   pivrust suggest a.tif b.tif -o settings.toml
   pivrust run images -c settings.toml -o my-results
   ```

The [user guide](docs/guide.md) explains how to record suitable images, choose settings and judge the results.

## Use it in your own software

- **In Rust**, call the library. The [developer guide](https://docs.rs/pivrust/latest/pivrust/guide/) includes a test that shows
  whether you are passing the images correctly.
- **In other languages**, run the command-line program, which can
  [return results and errors as JSON](crates/pivrust-cli/README.md#for-scripts-and-agents).
- **With a coding agent**, such as Claude Code, Codex or Copilot, install the [pivrust skill](skills/pivrust/SKILL.md). It shows the
  agent how to add pivrust to your project and how to test the result:

  ```sh
  npx skills add Ixiandesign/pivrust --skill pivrust
  ```

If you would like to improve pivrust itself, see [Contributing](CONTRIBUTING.md).

## Citation and licence

If pivrust helps your research, please cite it as described in [CITATION.cff](CITATION.cff), along with the
[papers](docs/methods.md#references) behind the methods you used.

pivrust is available under the [MIT](LICENSE-MIT) or the [Apache-2.0](LICENSE-APACHE) licence, whichever you prefer. Some parts are
based on code by others under similar terms; see [NOTICE](crates/pivrust/NOTICE).
