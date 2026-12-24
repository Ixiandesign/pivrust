# First release: implementation plan

**Status:** carried out. The median test's defaults were changed during validation, see
[Finding wrong vectors](../validation.md#finding-wrong-vectors). What is left is publishing, see
[Releasing](../../CONTRIBUTING.md#releasing).

**Goal:** a library, a command line and an installable app for two-dimensional PIV that researchers can check against
open data themselves.

**Architecture:** one library crate holds all of the behaviour. The command line and the app only collect settings, call
the library and show results. See [structure](../design/0001-structure.md) and [features](../design/0002-features.md).

**Stack:** Rust 1.95+, rustfft, rayon, image, clap, egui/eframe, cargo-packager.

## Rules for every task

- Test first: write the test, see it fail for the expected reason, then write the code. Tests use known displacements,
  not values copied from an earlier run.
- Coordinates: pixel centres at whole numbers, first pixel (0, 0), x right, y down. Displacement in px per image pair,
  placed at the point midway between the two exposures.
- `NaN` marks a missing vector; `Status` says why. Nothing is silently replaced.
- `cargo fmt`, `cargo clippy --all-targets -- -D warnings` and all tests pass before each commit.
- No lab recordings, and no code from GPL or AGPL projects.

## Tasks

### 1. Data types - `image.rs`, `mask.rs`, `field.rs`, `error.rs`
`Image { width, height, data: Vec<f32> }`, `Mask` (true = excluded), `VectorField { x, y, u, v, status, correlation,
peak_ratio, uncertainty_u, uncertainty_v, units }`, `Error`.
Tests: wrong sizes are refused; polygon masks cover the expected pixels.

### 2. Synthetic images - `synthetic.rs`
`Scene` (size, density, diameter, noise, lost pairs, seed) and `Scene::render(flow) -> (Image, Image)`.
Tests: the same seed gives the same bytes; the centroid of one particle moves by the prescribed amount within 0.002 px;
the integrated intensity is conserved.

### 3. Correlation - `correlate.rs`
Circular and zero-padded planes, repeated correlation, robust phase filter, peak finding with four sub-pixel fits,
second peak, masked pixels replaced by the window mean.
Tests: a shifted texture gives its shift; the plane equals a direct sum; a Gaussian peak is located to 1e-6 px.

### 4. Multi-pass engine - `piv.rs`, `interpolate.rs`
`Settings { passes, correlation, subpixel, deformation, ... }`, `analyze(&Image, &Image, Option<&Mask>, &Settings)`,
`analyze_ensemble(...)`. Symmetric deformation, smoothed predictor, validation between passes.
Tests: uniform shift within 0.02 px RMS; solid rotation; shear; window edges; masked regions stay empty and vectors
next to a mask are not biased; ensemble beats single pairs at low seeding.

### 5. Vector checks and repair - `validate.rs`
Global limits, deviation filter, normalised median, minimum correlation and peak ratio, second peak, gap filling,
smoothing. Tests: planted outliers found, good vectors kept, reasons recorded.

### 6. Uncertainty - `uncertainty.rs`
Wieneke's correlation statistics. Test: over synthetic images the predicted value is within 30 % of the true RMS error.

### 7. Preprocessing - `preprocess.rs`
### 8. Derived quantities, statistics, extraction - `derive.rs`, `statistics.rs`, `sample.rs`
Tests: analytic vortex, strain and circulation; signs are right with y up and y down.
### 9. Calibration - `calibration.rs`: scale, time, origin, axis direction, rectification from point pairs.
### 10. Files - `io/`: images (PNG, TIFF incl. multi-page, BMP, JPEG), CSV, Tecplot, VTK, MAT, NPZ, NetCDF; `config.rs`, `batch.rs`, `render.rs`.
Tests: SciPy, NumPy and ncdump-compatible readers open the files.
### 11. Optical-flow front end - `wofv::analyze` returning a `VectorField`.

### 12. Command line - `pivrust` with `run`, `ensemble`, `flow`, `preprocess`, `clean`, `stats`, `derive`, `extract`,
`convert`, `plot`, `synth`, `suggest`, `config`, `info`. `--json` on every command, distinct exit codes, no prompts.

### 13. App - `pivrust-app`: load, mask, calibrate, set up, run, check, inspect, export. Then a Windows installer.

### 14. Validation - `pivrust-validation`: one command downloads the data (pinned by SHA-256), runs every case and writes
the report.

| Case | Data | Source | Pass when |
|---|---|---|---|
| Solid rotation | 4th Challenge case F, real images | Kähler 2016 | bias amplitude and scatter within the range of the published participants (scatter 0.05-0.1 px) |
| Sinusoidal shear, spatial resolution | 3rd Challenge case A4, regenerated from the paper's tables | Stanislas 2008 | wavelength at 90 % response comparable with the best published groups (20-30 px in 1-D) |
| Wall shear, eight variants | VSJ standard images 01-08 with true vectors | Okamoto 2000 | errors reported for all; reference case below 0.2 px |
| Bias and scatter against displacement, diameter, seeding, noise, lost pairs | synthetic | Raffel 2018; Thielicke 2021 | bias below 0.02 px, scatter 0.02-0.05 px at usual settings |
| Ensemble at 0.64 particles per window | synthetic | Thielicke 2021 | mean error smaller than averaging single pairs |
| Interpolation bias | synthetic | Astarita 2005 | sinc and B-spline better than linear |
| Uncertainty | synthetic, and the jet database of Neal 2015 | Sciacchitano 2015 | coverage reported |
| Real vortex, jet, impeller | 1st Challenge A, C | Stanislas 2003 | runs, plausible share of valid vectors |
| Same images in OpenPIV and PIVlab | all of the above | - | differences reported |

### 15. Documentation and release - README per package, guide, method reference, API docs with examples, CHANGELOG,
CONTRIBUTING, CITATION.cff, GitHub Actions for tests, installers and publishing. `cargo publish --dry-run` passes.
Publishing itself waits for the owner.
