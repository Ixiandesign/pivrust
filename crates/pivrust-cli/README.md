# pivrust-cli

`pivrust` is a command-line program for particle image velocimetry (PIV). It turns pairs of particle images into vector
fields, checks and repairs them, and calculates vorticity, turbulence statistics, profiles and plots. It never opens a
window, so you can use it in scripts, on a cluster or through a coding agent.

It runs the same code as the [`pivrust`](https://crates.io/crates/pivrust) library and the graphical
[`pivrust-app`](https://crates.io/crates/pivrust-app). All three read and write the same settings file, so you can find
good settings in the app and then run them here on a thousand images.

## Install

```text
cargo install pivrust-cli
```

This needs [Rust](https://rustup.rs) 1.95 or newer. If you do not have Rust, download a ready-made program from the
[releases page](https://github.com/Ixiandesign/pivrust/releases). The Windows installer of the app also contains `pivrust.exe`.

## A first run

If you have no images at hand, make some with a known displacement:

```text
$ pivrust synth -o demo --flow lamb-oseen=1500:45 --noise 0.02 --pairs 2
wrote 4 image(s) and demo/truth.csv
```

Let `pivrust` look at one pair and suggest settings:

```text
$ pivrust suggest demo/image_0001_a.png demo/image_0001_b.png -o settings.toml
```

Then analyse all pairs. This command also calculates vorticity, plots each field, averages them and uses physical units:

```text
$ pivrust run demo -c settings.toml -o results -q vorticity --plot png --average \
      --scale 0.02 --unit mm --interval 0.001
```

To see how good the result is, run it again without units and compare it with the true displacement:

```text
$ pivrust run demo -o px
$ pivrust compare px/0001_image_0001_a.csv demo/truth.csv
points     961
bias       u +0.0010  v -0.0012 px/pair
rms error  u 0.0145  v 0.0164 px/pair
error      median 0.0159, 95 % below 0.0367, largest 0.1106 px/pair
```

## Commands

| Command | What it does |
| --- | --- |
| `run` | Analyse images by correlation, ensemble correlation or optical flow |
| `suggest` | Look at an image pair and suggest settings |
| `config` | Write a settings file, or check one |
| `preprocess` | Prepare images: subtract the background, filter |
| `synth` | Make particle images with a known displacement |
| `clean` | Check, fill and smooth saved fields |
| `derive` | Add vorticity, strain and other quantities to saved fields |
| `stats` | Calculate mean flow, Reynolds stresses and turbulence from several fields |
| `extract` | Get a profile, circulation, flux, region or streamline from a field |
| `convert` | Write a field in another format or in physical units |
| `compare` | Show how much two fields differ |
| `plot` | Draw a field as SVG or PNG |
| `info` | Describe images and fields |

`pivrust <command> --help` explains every option.

## Images

`run` takes files, folders and patterns such as `"images/*.tif"`. It reads PNG, BMP, JPEG and TIFF
images, including TIFF files with many pages or floating-point pixels. Files in a folder are sorted the way people count, so `img2` comes before `img10`. `--pairing` says which images
belong together:

| Pairing | Images |
| --- | --- |
| `pairs` | 1–2, 3–4: double exposures (the default) |
| `successive` | 1–2, 2–3: a film |
| `reference` | 1–2, 1–3: every image against the first |
| `skip=N` | 1–(1+N), 2–(2+N): a film of a slow flow |

`--dry-run` lists the pairs without analysing them.

## Results

`run` writes into the folder given by `-o`:

| File | Content |
| --- | --- |
| `0001_<image>.csv` | One field per pair. `-f` chooses other formats: `csv`, `npz`, `mat`, `vtk`, `nc`, `dat` (Tecplot), `json` |
| `0001_<image>.png` | A plot, with `--plot svg` or `--plot png` |
| `mean.csv` | With `--average`: mean flow, Reynolds stresses, turbulent kinetic energy and intensity |
| `settings.toml` | All settings. `pivrust run … -c settings.toml` repeats the analysis |
| `run.json` | A record of the run: version, images, share of accepted vectors, time |

Each table starts with its units and has one vector per line:

```text
# pivrust vector field; length=px; velocity=px/pair
x,y,u,v,status,reason,correlation,peak_ratio,uncertainty_u,uncertainty_v
15.5,15.5,0.482857299468464,-0.4934060861691543,valid,,0.9654219,6.185955,0.01744923,0.01690353
```

- `status` is `valid`, `second_peak`, `replaced`, `rejected` or `masked`. Only the first two are measurements.
- `reason` says which check the vector of the highest peak failed: `no_peak`, `limits`, `correlation`, `peak_ratio`,
  `deviation`, `neighbours` (the median test) or `by_hand`. It is empty if the vector passed.
- The uncertainty is one standard deviation, estimated from the correlation. It does not include bias.
- `y` and `v` point down, as in the image. `--y-up` turns both around.

`run` never replaces existing results unless you add `--force`.

## For scripts and agents

- `--json` prints one JSON document on standard output. Errors, including wrong options, are printed on standard error as
  `{"error": …, "code": …}`.
- The exit code is `0` for success, `1` if a file or an analysis failed, `2` for wrong usage or settings, and `130` if the run
  was interrupted.
- `--quiet` prints errors only. `--threads N` limits the number of threads, which does not change the results.
- `pivrust config` prints every setting with its default. `pivrust config --check FILE` checks a settings file without images.
- The guide shows how to [call it from Python](https://docs.rs/pivrust/latest/pivrust/guide/#from-another-language) or another
  language. Coding agents can use the [skill](https://github.com/Ixiandesign/pivrust/blob/main/skills/pivrust/SKILL.md).

## Accuracy

The [validation report](https://github.com/Ixiandesign/pivrust/blob/main/docs/validation.md) gives the errors on synthetic
images and on open images, such as those of the PIV Challenge. The
[benchmarks](https://github.com/Ixiandesign/pivrust/blob/main/docs/benchmarks.md) compare accuracy and speed with eight other
open programs and show where those are better.

## Licence

MIT or Apache-2.0, at your option.
