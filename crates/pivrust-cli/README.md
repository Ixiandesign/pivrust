# pivrust-cli

`pivrust` is a command-line program for particle image velocimetry (PIV): it turns pairs of particle images into
vector fields, checks and repairs them, and derives vorticity, turbulence statistics, profiles and plots. Everything
runs without a window, so it fits into scripts, clusters and the hands of an agent.

It shares its engine with the [`pivrust`](https://crates.io/crates/pivrust) library and the graphical
[`pivrust-app`](https://crates.io/crates/pivrust-app). All three read and write the same settings file, so a recipe
tried out in the app runs unchanged on a thousand images here.

## Install

```text
cargo install pivrust-cli
```

This needs [Rust](https://rustup.rs) 1.95 or newer. Programs without that need are attached to each
[release](https://github.com/Ixiandesign/pivrust/releases); the Windows installer of the app contains `pivrust.exe` too.

## A first run

No images at hand? Make some, with known displacements:

```text
$ pivrust synth -o demo --flow lamb-oseen=1500:45 --noise 0.02 --pairs 2
wrote 4 image(s) and demo/truth.csv
```

Let the program look at a pair and suggest settings:

```text
$ pivrust suggest demo/image_0001_a.png demo/image_0001_b.png -o recipe.toml
```

Analyse all pairs. Here with vorticity, a plot of each field, the mean, and in physical units:

```text
$ pivrust run demo -c recipe.toml -o results -q vorticity --plot png --average \
      --scale 0.02 --unit mm --interval 0.001
```

How good is it? Without units the result can be compared with the truth:

```text
$ pivrust run demo -o px
$ pivrust compare px/0001_image_0001_a.csv demo/truth.csv
points     961
bias       u +0.0010  v -0.0011 px/pair
rms error  u 0.0146  v 0.0167 px/pair
error      median 0.0159, 95 % below 0.0387, largest 0.1137 px/pair
```

## Commands

| Command | What it does |
| --- | --- |
| `run` | Analyse images by correlation, ensemble correlation or optical flow |
| `suggest` | Look at an image pair and suggest settings |
| `config` | Write a recipe with all settings, or check one |
| `preprocess` | Prepare images: subtract the background, filter |
| `synth` | Make particle images with a known displacement |
| `clean` | Check, fill and smooth saved fields |
| `derive` | Add vorticity, strain and other quantities to saved fields |
| `stats` | Mean flow, Reynolds stresses and turbulence from several fields |
| `extract` | Profile, circulation, flux, region or streamline of a field |
| `convert` | Write a field in another format or in physical units |
| `compare` | Differences between two fields |
| `plot` | Draw a field as SVG or PNG |
| `info` | Describe images and fields |

`pivrust <command> --help` explains every option.

## Images

`run` takes files, folders and patterns such as `"images/*.tif"`. TIFF (also with many pages), PNG, BMP, JPEG, GIF and
PNM are read, in 8 or 16 bits, whole numbers or floating point. Files are sorted the way people count: `img2` comes before `img10`.
`--pairing` says which images belong together:

| | |
| --- | --- |
| `pairs` | 1–2, 3–4: double exposures (the default) |
| `successive` | 1–2, 2–3: a film |
| `reference` | 1–2, 1–3: everything against the first image |
| `skip=N` | 1–(1+N), 2–(2+N): a film of a slow flow |

`--dry-run` lists the pairs without analysing them.

## Results

`run` writes into the folder given by `-o`:

| File | Content |
| --- | --- |
| `0001_<image>.csv` | One field per pair. `-f` chooses other formats: `csv`, `npz`, `mat`, `vtk`, `nc`, `dat` (Tecplot), `json` |
| `0001_<image>.png` | A plot, with `--plot svg` or `--plot png` |
| `mean.csv` | With `--average`: mean flow, Reynolds stresses, turbulent kinetic energy and intensity |
| `settings.toml` | The complete recipe. `pivrust run … -c settings.toml` repeats the analysis |
| `run.json` | What was done: version, images, share of accepted vectors, time |

A table starts with its units and holds one vector per line:

```text
# pivrust vector field; length=px; velocity=px/pair
x,y,u,v,status,correlation,peak_ratio,uncertainty_u,uncertainty_v
15.5,15.5,0.4828563853502849,-0.4934083278262695,valid,0.96542174,6.1859446,0.017452506,0.016903946
```

`status` is `valid`, `second_peak`, `replaced`, `rejected` or `masked`. Only the first two are measurements. The
uncertainty is one standard deviation, estimated from the correlation, and does not contain bias. In images `y` points
down, and so does `v`; `--y-up` turns both around.

Existing results are never replaced unless `--force` is given.

## For scripts and agents

- `--json` prints one JSON document on standard output; errors become `{"error": …}` on standard error.
- Exit codes: `0` done, `1` a file or an analysis failed, `2` wrong usage or settings, `130` interrupted.
- `--quiet` prints errors only. `--threads N` limits the processor cores; results do not depend on it.
- `pivrust config` prints every setting with its default, and `pivrust config --check FILE` tests a recipe without images.

## Accuracy

The methods and their errors on synthetic images and on the open images of the PIV Challenge are in the
[validation report](https://github.com/Ixiandesign/pivrust/blob/main/docs/validation.md).

## Licence

MIT or Apache-2.0, at your option.
