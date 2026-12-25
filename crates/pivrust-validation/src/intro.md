# Validation

How accurate is pivrust, and how do we know? This page answers with tests from the literature: photographs and images with
a known flow that others published, and synthetic images made like in the papers. PIVlab and OpenPIV analysed the same
images with the same windows.

The page is written by a program. To repeat everything, get the repository and run

```sh
cargo run --release -p pivrust-validation
```

It downloads the images once (290 MB), checks them against checksums, runs for a few minutes and writes this page anew. Synthetic
images come from fixed random numbers, so everybody gets the same results.

## In short

- **Real photographs**: on the rotating disc of the 4th PIV Challenge, vectors of 32 px windows are off by 0.04 px.
- **Against other programs**: errors are of the same size as those of PIVlab and OpenPIV, and mostly a little smaller. In
  very noisy images PIVlab's standard settings leave slightly fewer wrong vectors than the default settings of pivrust;
  the accurate settings leave fewer than PIVlab's best. The [benchmarks](benchmarks.md) compare more programs on more images,
  and say where others are better.
- **Small structures**: windows of 16 px show 90 % of a wave about 35 px long, with Gaussian weights about 23 px. The best
  participant of the 3rd PIV Challenge reached 22 px.
- **Claimed uncertainties** are a little too small on synthetic images and two to three times too small on the photographs
  of an air jet, because they cover the random error only. Do not take them for the whole error.

What the tests do not cover: stereo and volumetric PIV, which pivrust does not have, and photographs with reflections or
walls.

## How to read the numbers

- Errors are per component and in px: `rms² = bias² + scatter²`.
- A program may state a displacement at the first position of the particles or midway between the two. Each is compared with
  the truth where its vector belongs.
- PIVlab 3.14 ran with its best settings (correlation robustness "extreme", spline deformation) unless stated, and OpenPIV
  0.27.1 with symmetric deformation, cubic interpolation and linear correlation. The checks between the passes are their
  own; unless stated, the final fields of all programs go through the same median test. The scripts and their results are
  in [`crates/pivrust-validation/others`](../crates/pivrust-validation/others).
