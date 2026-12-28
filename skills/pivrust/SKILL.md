---
name: pivrust
description: Particle image velocimetry (PIV) with pivrust, as a Rust crate or as a command line called from any language. Use when a program has to measure a flow or displacement field from pairs of images, when code calls the `pivrust` crate or program, or when images have to be analysed by PIV and the vectors judged.
license: MIT OR Apache-2.0
compatibility: The crate needs Rust 1.95 or newer. The program runs on Windows and Linux without Rust, Python or MATLAB.
---

# pivrust

pivrust turns pairs of particle images into vector fields with checks and uncertainties. It measures two components in one plane. For
stereo or volumetric PIV, particle tracking, or work on a graphics card, tell the user that they need another tool.

There are two jobs: [build it into a program](#build-it-into-a-program), or [analyse images](#analyse-images) with the program that
exists.

## Build it into a program

1. **Choose the crate or the program.** A Rust program uses the crate: `cargo add pivrust`. Any other starts the program `pivrust` as a process
   with `--json`: `cargo install pivrust-cli`, or a file from https://github.com/Ixiandesign/pivrust/releases.

2. **Read the guide of the installed version** before you write code. Before 1.0, names may change between versions.
   - Crate: `src/guide.md` in its folder, which is that of `manifest_path` for `pivrust` in `cargo metadata --format-version 1`.
     Online: https://docs.rs/pivrust/latest/pivrust/guide/
   - Program: the section *From another language* of the same page, and `pivrust <command> --help`.

   Done when you know the memory layout of images and fields, the units, and how a missing vector is marked.

3. **Optimise debug builds** (crate only), with the two lines for `Cargo.toml` from the guide. Done when a pair of 1 megapixel takes
   tenths of a second in `cargo run`, not seconds.

4. **Write the test with a known displacement first**, then the code that makes it pass. The images take the user's own path: their
   pixel type, their memory layout, their way to hand over results. Done when the test passes with a width that differs from the
   height and a `u` that differs from `v`.

5. **Try the user's own images**, if there are any: follow [Analyse images](#analyse-images) for one pair, and use the settings found there.

6. **Report** the share of measured vectors, the settings used, and what was tested on synthetic images only.

## Analyse images

1. `pivrust suggest first.tif second.tif -o settings.toml --json` looks at a pair. Pass its `notes` on to the user: they say what is
   wrong with the recording, and no setting repairs that.
2. `pivrust run images/ -c settings.toml -o results --plot png --json` analyses all pairs. `--dry-run` shows first which images it pairs.
   Existing results stop it; choose a new folder rather than `--force`.
3. **Look at a plot**, and read `measured` and `reasons` of every result. Done when every result has at least 0.95 measured, or you can
   name the cause of what is missing:

   | Reason | Likely cause | Try |
   | --- | --- | --- |
   | `no_peak` | No particles there | A mask |
   | `correlation`, `peak_ratio` | Too few particles in common | Larger windows, or images closer in time |
   | `neighbours` | Wrong peaks, or structures as small as the windows | Larger windows for the first, `weighting = "gaussian"` for the second |

4. **Check that the settings did not create the result:** analyse again with a last window of another size, and tell the user what
   changes.
5. Units: `--scale 0.02 --unit mm --interval 0.001`. Ask the user for the scale and the time between the images; both cannot be seen
   in the images. Without them, results stay in px per pair.

More on settings and on judging results: https://github.com/Ixiandesign/pivrust/blob/main/docs/guide.md

## What to tell the user about accuracy

- The reported uncertainty covers the random error only and is a lower bound.
- Structures smaller than about twice the last window come out too weak.
- pivrust is compared with eight other programs in https://github.com/Ixiandesign/pivrust/blob/main/docs/benchmarks.md. In fine turbulence,
  PaIRS is more accurate.
