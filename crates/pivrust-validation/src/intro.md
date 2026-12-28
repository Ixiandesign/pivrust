# Validation

How accurate is pivrust, and how do we know? This page answers these questions with tests from the literature. Some use published
photographs and images with a known flow, others use synthetic images made as described in the papers. PIVlab and OpenPIV analysed
the same images with the same windows.

This page is written by a program. To repeat everything, get the repository and run

```sh
cargo run --release -p pivrust-validation
```

The program downloads the images once (290 MB), verifies their checksums, runs for a few minutes and writes this page again. The
synthetic images use fixed random numbers, so everyone gets the same results.

## In short

- **Real photographs**: for the rotating disc of the 4th PIV Challenge, the rms error is 0.04 px with windows of 32 px.
- **Other programs**: the errors are about as large as those of PIVlab and OpenPIV, and in most cases a little smaller. For very
  noisy images, the standard settings of PIVlab leave slightly fewer wrong vectors than the default settings of pivrust. The
  `accurate` settings of pivrust leave fewer than the best settings of PIVlab. The [benchmarks](benchmarks.md) compare more
  programs on more images and show where others are better.
- **Small structures**: windows of 16 px show 90 % of the amplitude of a wave that is about 35 px long, or about 23 px long with
  Gaussian weights. The best participant of the 3rd PIV Challenge reached 22 px.
- **Reported uncertainties** are a little too small for synthetic images, and two to three times too small for the photographs of
  an air jet. They cover random error only, so do not mistake them for the whole error.

The tests do not cover stereo and volumetric PIV, which pivrust does not support, or photographs with reflections or walls.

## How to read the numbers

- Errors are given per component in px, with `rms² = bias² + scatter²`.
- Some programs assign a displacement to the first position of the particles, others to the point midway between both positions.
  Each vector is compared with the truth at the point where it belongs.
- Unless stated otherwise, PIVlab 3.14 ran with its best settings (correlation robustness "extreme", spline deformation), and
  OpenPIV 0.27.1 ran with symmetric deformation, cubic interpolation and linear correlation. Both use their own checks between
  passes. The final fields of all programs go through the same median test, again unless stated otherwise. The scripts and their results are
  in [`crates/pivrust-validation/others`](../crates/pivrust-validation/others).
