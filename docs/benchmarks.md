# Benchmarks

How does pivrust compare with similar tools? This page describes pivrust, eight other open PIV programs, the images they were all
tested on, and what came out: how large the errors are, and how long it takes. The images and their true displacements come from the literature.

Measured in December 2026 with pivrust 0.1.0. The [validation](validation.md) asks whether pivrust is right; this page asks whether something
else is better. The scripts and commands that repeat everything are in [`benchmarks/`](../benchmarks/README.md).

**Contents:** [In short](#in-short) · [pivrust](#pivrust) · [Similar tools](#similar-tools) · [The benchmarks](#the-benchmarks) · [Rules](#rules) ·
[Accuracy](#accuracy) · [Turbulent channel flow](#turbulent-channel-flow) · [Speed](#speed) · [Limits](#limits-of-this-comparison)

## In short

- **pivrust is among the most accurate, but not the best.** Of 20 kinds of images it has the smallest error in 4, is level with the best in 3 and is
  behind in 13. [PaIRS](https://doi.org/10.55037/lxlaser.21st.120) is the most accurate overall.
- **It is strongest in uniform motion with noise and in smooth flows**: behind a step, in the wake of a cylinder and on the photographs of a rotating disc.
- **It is weakest where the flow has structures of about the size of the windows**, as in fine turbulence. There, use PaIRS or give the windows of pivrust
  weights (`weighting = "gaussian"`).
- **It is fast, but not the fastest.** `fast` takes 26 ms for a pair of 1 megapixel, like PIVTOOLs and the fastest level of PaIRS, which make 12 % smaller
  errors. `default` takes 71 ms, against 56 and 80 ms for the levels of PaIRS that come closest in accuracy.
- **It is all Rust and ready for coding agents.** One program file or one line in `Cargo.toml` is all that a project needs. None of the other eight
  programs is written in one compiled language throughout. See [All in Rust](#all-in-rust) and [For coding agents](#for-coding-agents).
- **Its optical flow** makes the same errors as PIVlab's on 8 of 9 kinds of images, 10 % larger ones on the standard images, and takes a fifth of its time.

Every program at its best setting for each kind of image, geometric means:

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

The [plan](design/0004-benchmarks.md) says why pivrust loses where it does, and how it is to catch up.

## pivrust

pivrust turns pairs of particle images into vector fields. A Rust library does the work. A [command line](../crates/pivrust-cli/README.md) and an
[app](app.md) for Windows and Linux use it, and all three read the same settings files. It is free under the MIT or the Apache licence.

An analysis runs like this; [Methods](methods.md) has the details and the papers:

1. Both images are divided into windows. The correlation of two windows has a peak at their displacement, found to a fraction of a pixel.
2. The images are deformed by the displacement found so far, each by half, and correlated again with smaller windows.
3. Between these passes, vectors that do not fit their neighbours are replaced. In the result they are only marked, never silently replaced.
4. The statistics of the correlation give each vector an uncertainty.

Three presets cover most uses. They differ in care, not in kind:

| Preset | Windows [px] | Last pass repeated | Reading between pixels | Correlation | Uncertainty |
| --- | --- | --- | --- | --- | --- |
| `fast` | 64, 32 | no | linear | circular | no |
| `default` | 64, 32 | twice | sinc over 8 × 8 px | circular | yes |
| `accurate` | 64, 48, 32 | twice | sinc over 8 × 8 px | padded with zeros, and multiplied with that of four shifted windows | yes |

Besides, pivrust has ensemble correlation for steady flows with few particles, wavelet optical flow with a vector at every pixel, image filters and masks,
derived quantities and turbulence statistics, and files for NumPy, MATLAB, ParaView, Tecplot and NetCDF.

### All in Rust

The library, the command line and the app are Rust throughout, and so are the packages that they are built from, about 140 for the command line. A search of
all their files found no C, C++, Fortran or assembler code that is compiled into the programs, on Windows or on Linux. The only C inside is the runtime of the
operating system, which every Rust program uses. What follows from that, and what does not:

| Benefit | How far it goes |
| --- | --- |
| **Nothing else to install** | The command line is one file of 10 MB, the app one of 24 MB. The others need Python or MATLAB, and those for graphics cards CUDA as well |
| **Easy to build in** | `cargo add pivrust` in a Rust program. Other languages start the command line as a process; there is no published Python package |
| **All cores in one process** | 16 threads make it seven times as fast. In one process PaIRS gets three times, OpenPIV less than twice as fast; both do better with [many processes](#speed) |
| **The same digits on any number of threads** | A test checks it. Between operating systems the last digit may differ |
| **Fewer hidden faults** | The compiler rules out most memory errors and data races. The exceptions are marked `unsafe`, in five files of the library, for vector instructions and matrix products |
| **Speed** | Not from the language alone. PaIRS and PIVTOOLs have compiled parts, too, and are [as fast or faster](#speed) |

Not in Rust are the scripts that run the other programs for this comparison. The program that repeats the validation, which is not published, downloads its images with an
encryption library that contains C.

### For coding agents

Many programs are now extended with the help of coding agents, so pivrust is made for them, too:

- **A [skill](../skills/pivrust/SKILL.md)** leads an agent from an empty project to tested vectors. Each step says when it is done.
- **A [guide](https://docs.rs/pivrust/latest/pivrust/guide/)** comes with every version of the crate. Its Rust code is compiled and run with our tests.
- **A test with a known displacement** stands in the guide. We made four typical mistakes on purpose: images swapped, width and height swapped, picture transposed, wrong
  row length. The test found each of them.
- **The command line answers in JSON**, errors included, and names the values that it would accept.

The guide was tried in a new Rust project and from Python, but only by those who wrote it. How well other agents do with it has not been measured, and the other
programs were not examined for this.

## Similar tools

| Program | Version | Licence | Written in | Method |
| --- | --- | --- | --- | --- |
| pivrust | 0.1.0 | MIT or Apache-2.0 | Rust | Correlation in several passes with deformed windows; optical flow |
| [PaIRS-UniNa](https://doi.org/10.55037/lxlaser.21st.120) | 0.2.12 | LGPL-3.0 | Python, compiled core | The same, with weighted windows and up to 10 repeated passes |
| [PIVlab](https://doi.org/10.5334/jors.334) | 3.14.1 | MIT, needs MATLAB | MATLAB | The same; optical flow |
| [PIVTOOLs](https://doi.org/10.1016/j.softx.2026.102967) | 0.7.0 | GPL-3.0 | Python, C | The same; ensemble correlation with Reynolds stresses |
| [OpenPIV](https://github.com/OpenPIV/openpiv-python) | 0.27.1 with its Rust backend | GPL-3.0 | Python, Rust | The same |
| [OpenPIV-Python-GPU](https://github.com/ali-sh-96/openpiv-python-gpu) | d50d505 | GPL-3.0 | Python with CuPy | The same, on Nvidia graphics cards |
| [TorchPIV](https://doi.org/10.1016/j.cpc.2023.109009) | 0.1.18 | MIT | Python with PyTorch | Several passes, windows shifted by whole or part pixels, on graphics cards or the processor |
| [fluidimage](https://foss.heptapod.net/fluiddyn/fluidimage) | 0.5.5 | BSD-3-Clause | Python, partly compiled | Several passes, windows shifted |
| [ffpiv](https://github.com/localdevices/ffpiv) | 0.2.1 | AGPL-3.0 | Python with Numba | One pass |

What each offers beyond correlating image pairs, as found in the files of these versions. A dash means that none was found:

| Program | How to use it | Optical flow | Ensemble correlation | Stereo PIV | Uncertainty of vectors | Graphics card |
| --- | --- | --- | --- | --- | --- | --- |
| pivrust | App, command line, Rust | yes | mean flow | – | yes | – |
| PaIRS | App, Python | – | – | yes | – | – |
| PIVlab | App, MATLAB | yes | mean flow | – | yes, off by default | – |
| PIVTOOLs | App, command line | – | mean flow and Reynolds stresses | yes | – | – |
| OpenPIV | Python | – | – | – | – | – |
| OpenPIV-GPU | Python | – | – | – | – | needed |
| TorchPIV | App, Python | – | – | – | – | yes |
| fluidimage | Python, viewers | yes | – | yes | – | yes, did not run here |
| ffpiv | Python | – | – | – | – | – |

## The benchmarks

**Accuracy** is measured on 419 image pairs with a known flow, in 20 kinds. Each group asks a different question:

| Group | Images | What it tests | How the truth is known | Source |
| --- | --- | --- | --- | --- |
| Fine turbulence | 4 flows, 20 pairs each, 256 × 256 px | Structures as small as the windows | Synthetic, known at every pixel | [Cai et al. 2019](https://doi.org/10.1007/s00348-019-2717-2) |
| Smoother flows | Channel, step and cylinder, 20 pairs each, 256 × 256 px | Shear and vortices larger than the windows | The same | The same |
| Standard images | 7 pairs of a wall jet, 256 × 256 px | Few, many, large and lost particles, strong shear | Computed flow | [Okamoto et al. 2000](https://doi.org/10.1088/0957-0233/11/6/311) |
| Waves | 1 pair, 1100 × 1600 px, judged in a clean and a noisy part | The smallest structure that is still seen | Amplitudes of the waves | 3rd PIV Challenge, [Stanislas et al. 2008](https://doi.org/10.1007/s00348-008-0462-z) |
| Photographs | A rotating disc, 1 pair, 1024 × 1024 px | A real camera | Rigid rotation | 4th PIV Challenge, [Kähler et al. 2016](https://doi.org/10.1007/s00348-016-2173-1) |
| | An air jet with few and with many particles, 50 pairs each, 512 × 512 px | A real flow | A second camera with almost four times as many pixels per mm | [Neal et al. 2015](https://doi.org/10.1088/0957-0233/26/7/074003) |
| Uniform motion | 20 pairs, 256 × 256 px | The smallest possible error | Synthetic | [Cai et al. 2019](https://doi.org/10.1007/s00348-019-2717-2) |
| | 6 noise levels, 25 pairs each, 600 × 600 px | Noise, faint and lost particles | Synthetic | [Thielicke & Sonntag 2021](https://doi.org/10.5334/jors.334) |

**Turbulence statistics** come from another 400 pairs of 2048 × 2048 px by [PIVTOOLs' authors](https://doi.org/10.5258/SOTON/D3981), half of them noisy.
**Speed** is measured on parts and whole images of the same series, on the processor with one and with many threads, and on a graphics card where a program can use one.

## Rules

- **The same tests for all.** Every program gets the same image pairs and the same windows: 64, 32 and 16 px, or 64, 32 and 32 px where the
  images have fewer particles. Vectors are half a window apart.
- **Each as its documentation says.** Every program runs with the levels or presets that it documents, or with its defaults where it has none.
  Nothing was tuned beyond that, not for pivrust either.

  | Program | Settings |
  | --- | --- |
  | pivrust | Its presets `fast`, `default` and `accurate` with the windows above; optical flow with its defaults |
  | PaIRS | The levels of its Process tab: fast, standard, advanced, high resolution, adaptive |
  | PIVlab | Its three levels of robustness, with the contrast enhancement of its example script; optical flow with its defaults |
  | PIVTOOLs | The settings that its authors published for the turbulent channel, and those that it writes for a new project |
  | OpenPIV | The defaults of its window deformation |
  | OpenPIV-GPU | Its defaults, and its advanced tutorial |
  | TorchPIV | Its two ways to move the windows, CWS and DWS |
  | fluidimage | Its default parameters |
  | ffpiv | Its defaults, with windows of 64, 32 or 16 px |

- Where a program has several settings, the best one is chosen separately for each kind of image, on half of the data, and judged on the other
  half, so luck does not count as skill.
- **All vectors count**, those that a program has replaced included. The error is the root mean square of the distance from the true vector. A
  missing vector, or one that is off by more than 1 px, counts as 1 px. A strip of one last window at the border is left out.
- **Differences below 2 % are ties.**
- ffpiv correlates only once. In uniform motion larger windows always win, so there it is held to the last window of the others.

Most programs, pivrust included, have further options that can make them more accurate than this.

## Accuracy

![Error of each program for every kind of image](charts/bench_accuracy.svg)

Where no dot of PaIRS shows, it lies under that of pivrust.

Bold: smallest error by correlation, or within 2 % of it. Optical flow stands apart because it is another method: it was run on the
small synthetic images only, where it does well.

<!-- accuracy -->
| Error [px] | pivrust | PaIRS | PIVlab | PIVTOOLs | OpenPIV | OpenPIV-GPU | TorchPIV | fluidimage | ffpiv | Optical flow, pivrust | Optical flow, PIVlab |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| **Fine turbulence** |  |  |  |  |  |  |  |  |  |  |  |
| Ocean surface turbulence (SQG) | 0.297 | **0.132** | 0.390 | 0.293 | 0.363 | 0.310 | 0.419 | 0.440 | 0.409 | 0.132 | 0.132 |
| Two-dimensional turbulence | 0.285 | **0.137** | 0.399 | 0.318 | 0.390 | 0.320 | 0.439 | 0.469 | 0.441 | 0.137 | 0.137 |
| Magnetohydrodynamic turbulence | 0.143 | **0.081** | 0.203 | 0.148 | 0.198 | 0.164 | 0.222 | 0.289 | 0.234 | 0.070 | 0.069 |
| Isotropic turbulence | 0.129 | **0.094** | 0.169 | 0.134 | 0.175 | 0.150 | 0.199 | 0.275 | 0.221 | 0.066 | 0.066 |
| **Smoother flows** |  |  |  |  |  |  |  |  |  |  |  |
| Channel flow | 0.075 | **0.062** | 0.098 | 0.080 | 0.103 | 0.105 | 0.125 | 0.230 | 0.219 | 0.047 | 0.047 |
| Backward-facing step | **0.033** | 0.039 | 0.045 | 0.066 | 0.056 | 0.082 | 0.095 | 0.225 | 0.149 | 0.041 | 0.041 |
| Wake of a cylinder | **0.062** | 0.065 | 0.109 | 0.084 | 0.106 | 0.111 | 0.155 | 0.252 | 0.217 | 0.042 | 0.042 |
| **Standard images** |  |  |  |  |  |  |  |  |  |  |  |
| VSJ standard images 01, 03-08 | 0.283 | **0.173** | 0.317 | 0.234 | 0.309 | 0.312 | 0.420 | 0.441 | 0.442 | 0.183 | 0.167 |
| **Waves** |  |  |  |  |  |  |  |  |  |  |  |
| Waves of 400 to 20 px | 0.352 | **0.130** | 0.371 | 0.345 | 0.369 | 0.288 | 0.425 | 0.385 | 0.403 |  |  |
| Waves with noise and lost particles | 0.401 | **0.384** | 0.416 | 0.476 | 0.448 | 0.431 | 0.530 | 0.551 | 0.564 |  |  |
| **Photographs** |  |  |  |  |  |  |  |  |  |  |  |
| Rotating disc | **0.047** | 0.053 | 0.049 | 0.103 | 0.066 | 0.102 | 0.083 | 0.171 | 0.119 |  |  |
| Air jet, few particles | 0.206 | 0.255 | 0.249 | **0.196** | 0.227 | 0.207 | 0.280 | 0.337 | 0.217 |  |  |
| Air jet, many particles | 0.245 | **0.116** | 0.423 | 0.284 | 0.264 | 0.273 | 0.371 | 0.429 | 0.218 |  |  |
| **Uniform motion** |  |  |  |  |  |  |  |  |  |  |  |
| Uniform motion | 0.030 | 0.034 | **0.026** | 0.048 | 0.030 | 0.064 | 0.063 | 0.180 | 0.267 | 0.035 | 0.035 |
| Uniform motion, noise level 0 of 5 | 0.018 | 0.020 | **0.016** | 0.028 | 0.025 | 0.046 | 0.039 | 0.111 | 0.059 |  |  |
| Uniform motion, noise level 1 of 5 | **0.045** | **0.045** | 0.095 | 0.071 | 0.057 | 0.076 | 0.056 | 0.124 | 0.073 |  |  |
| Uniform motion, noise level 2 of 5 | **0.065** | 0.066 | 0.135 | 0.097 | 0.083 | 0.101 | 0.073 | 0.136 | 0.092 |  |  |
| Uniform motion, noise level 3 of 5 | **0.086** | **0.087** | 0.175 | 0.127 | 0.108 | 0.129 | 0.089 | 0.159 | 0.114 |  |  |
| Uniform motion, noise level 4 of 5 | **0.111** | **0.110** | 0.203 | 0.157 | 0.137 | 0.159 | **0.109** | 0.189 | 0.139 |  |  |
| Uniform motion, noise level 5 of 5 | 0.131 | **0.129** | 0.218 | 0.179 | 0.162 | 0.187 | **0.127** | 0.321 | 0.179 |  |  |
<!-- /accuracy -->

- **PaIRS is the most accurate program here.** Against pivrust its errors are 27 to 56 % smaller in fine turbulence, 39 % in the standard
  images, 53 % in the dense air jet and 63 % in the short waves. Its windows show 90 % of a wave 34 px long, those of pivrust one of 54 px.
  Its higher levels weight the windows and repeat the last pass. pivrust can do both, but none of its presets does.
- **pivrust** has the smallest errors behind the step, behind the cylinder, on the rotating disc and at one noise level, and is level
  with the best at three others.
- **PIVlab** is 10 to 11 % ahead of pivrust in uniform motion without noise. With noise its errors grow faster, because the contrast
  enhancement of its example script raises noise, too.
- **PIVTOOLs** is 5 % ahead in the air jet with few particles. Three of the five levels of PaIRS lose the core of that jet: they take it for wrong
  vectors and fill it in from outside. Its standard level does not.
- **Optical flow** is as good as the best correlation in the two finest turbulent flows and better in four of the other seven kinds. pivrust uses the
  method of PIVlab, with the same errors within 1 % except in the standard images. There one of seven images settles on a different solution.

<details>
<summary>The setting that each program was at its best with</summary>

<!-- chosen -->
| Images | pivrust | PaIRS | PIVlab | PIVTOOLs | OpenPIV | OpenPIV-GPU | TorchPIV | fluidimage | ffpiv |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| Ocean surface turbulence (SQG) | default | high resolution | high | published | default | tutorial | CWS | default | 16 px |
| Two-dimensional turbulence | default | high resolution | high | published | default | tutorial | CWS | default | 16 px |
| Magnetohydrodynamic turbulence | default | high resolution | high | published | default | tutorial | CWS | default | 16 px |
| Isotropic turbulence | default | high resolution | high | published | default | tutorial | CWS | default | 16 px |
| Channel flow | default | advanced | high | published | default | tutorial | CWS | default | 16 px |
| Backward-facing step | accurate | standard | extreme | default | default | default | CWS | default | 32 px |
| Wake of a cylinder | default | advanced | standard | published | default | tutorial | CWS | default | 16 px |
| VSJ standard images 01, 03-08 | default | advanced | extreme | published | default | tutorial | CWS | default | 32 px |
| Waves of 400 to 20 px | default | high resolution | extreme | default | default | tutorial | CWS | default | 16 px |
| Waves with noise and lost particles | accurate | adaptive | extreme | default | default | tutorial | CWS | default | 32 px |
| Rotating disc | accurate | standard | extreme | default | default | default | DWS | default | 32 px |
| Air jet, few particles | default | standard | standard | default | default | tutorial | CWS | default | 16 px |
| Air jet, many particles | default | adaptive | high | default | default | tutorial | DWS | default | 16 px |
| Uniform motion | accurate | standard | extreme | published | default | default | CWS | default | 16 px |
| Uniform motion, noise level 0 of 5 | accurate | standard | extreme | published | default | default | CWS | default | 32 px |
| Uniform motion, noise level 1 of 5 | accurate | standard | extreme | default | default | default | CWS | default | 32 px |
| Uniform motion, noise level 2 of 5 | accurate | standard | extreme | default | default | default | CWS | default | 32 px |
| Uniform motion, noise level 3 of 5 | accurate | fast | extreme | default | default | default | CWS | default | 32 px |
| Uniform motion, noise level 4 of 5 | accurate | fast | extreme | default | default | default | CWS | default | 32 px |
| Uniform motion, noise level 5 of 5 | accurate | fast | extreme | default | default | default | CWS | default | 32 px |
<!-- /chosen -->

</details>

### One setting for everything

With your own images you do not know the truth, so you cannot pick the best setting for each. This table keeps one setting for all of them. 1.00 would be the
smallest error of all programs and settings on every kind of image. The six groups count equally.

<!-- overall -->
| Program | Setting | Overall | Fine turbulence | Smoother flows | Standard images | Waves | Photographs | Uniform motion |
| --- | --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| PaIRS | adaptive | **1.33** | 1.06 | 1.32 | 1.15 | 1.02 | 1.67 | 2.00 |
| PaIRS | advanced | **1.36** | 1.22 | 1.21 | 1.00 | 1.16 | 1.94 | 1.89 |
| pivrust | accurate | **1.44** | 2.02 | 1.12 | 1.73 | 1.57 | 1.39 | 1.04 |
| pivrust | default | **1.49** | 1.94 | 1.16 | 1.66 | 1.63 | 1.39 | 1.27 |
| PaIRS | high resolution | **1.50** | 1.00 | 1.54 | 1.18 | 1.06 | 1.99 | 2.95 |
| PaIRS | standard | **1.58** | 2.24 | 1.36 | 1.93 | 1.58 | 1.53 | 1.09 |
| PaIRS | fast | **1.67** | 2.35 | 1.52 | 1.95 | 1.65 | 1.64 | 1.15 |
| PIVTOOLs | published | **1.68** | 2.00 | 1.49 | 1.36 | 1.72 | 1.92 | 1.68 |
| PIVTOOLs | default | **1.71** | 2.13 | 1.67 | 1.39 | 1.71 | 1.75 | 1.70 |
| OpenPIV | default | **1.74** | 2.52 | 1.76 | 1.82 | 1.72 | 1.53 | 1.29 |
| PIVlab | extreme | **1.81** | 2.59 | 1.61 | 1.80 | 1.69 | 1.72 | 1.61 |
| PIVlab | high | **1.84** | 2.57 | 1.63 | 1.78 | 1.70 | 1.76 | 1.76 |
| pivrust | fast | **1.91** | 2.72 | 2.11 | 1.74 | 1.76 | 1.76 | 1.58 |
| OpenPIV-GPU | tutorial | **1.91** | 2.15 | 2.03 | 1.90 | 1.53 | 1.83 | 2.12 |
| PIVlab | standard | **1.93** | 2.61 | 1.74 | 1.80 | 1.71 | 1.89 | 1.92 |
| OpenPIV-GPU | default | **2.00** | 2.64 | 2.18 | 1.93 | 1.70 | 1.85 | 1.81 |
| TorchPIV | CWS | **2.17** | 2.86 | 2.53 | 2.48 | 2.04 | 2.07 | 1.37 |
| TorchPIV | DWS | **2.41** | 3.27 | 3.30 | 2.47 | 2.09 | 2.05 | 1.72 |
| fluidimage | default | **2.98** | 3.36 | 4.61 | 2.66 | 1.95 | 2.84 | 3.09 |
| ffpiv | 16 px | **3.69** | 2.91 | 4.61 | 4.89 | 2.08 | 2.90 | 6.35 |
<!-- /overall -->

The order of the first places depends on the choice of images. Without the fine turbulence, `accurate` of pivrust would lead by 1.35 to 1.39. Without
any other group, PaIRS stays in front.

## Turbulent channel flow

Two series of 200 pairs of 2048 × 2048 px show particles in a simulated turbulent channel. The table compares the mean velocity *U* and the Reynolds stresses of all
fields with those of the particles themselves, from 30 to 950 wall units: 1.00 is right. The images of the second series have weaker particles, noise and
lost pairs.

<!-- channel -->
| Program | Setting | U, clean | uu, clean | vv, clean | uv, clean | U, noisy | uu, noisy | vv, noisy | uv, noisy |
| --- | --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| pivrust | default | 1.010 | 1.001 | 1.052 | 1.089 | 1.010 | 1.017 | 1.122 | 1.087 |
| pivrust | accurate | 1.010 | 1.001 | 1.053 | 1.089 | 1.010 | 1.014 | 1.111 | 1.089 |
| PaIRS | standard | 1.010 | 0.996 | 1.056 | 1.096 | 1.010 | 1.006 | 1.089 | 1.089 |
| PaIRS | high resolution | 1.010 | 1.003 | 1.060 | 1.089 | 1.010 | 1.119 | 1.550 | 1.089 |
| PIVlab | standard | 1.010 | 0.997 | 1.043 | 1.084 | 1.010 | 1.135 | 1.520 | 1.077 |
| PIVlab | high | 1.010 | 0.998 | 1.042 | 1.083 | 1.010 | 1.148 | 1.590 | 1.077 |
| PIVTOOLs | published | 1.010 | 1.000 | 1.052 | 1.088 | 1.004 | 0.981 | 1.053 | 1.028 |
| OpenPIV | default | 1.010 | 1.000 | 1.063 | 1.097 | 1.010 | 1.017 | 1.130 | 1.090 |
| OpenPIV-GPU | tutorial | 1.010 | 2.992 | 1.168 | 1.018 | 1.008 | 1.946 | 1.220 | 1.167 |
| TorchPIV | CWS | 1.010 | 1.011 | 1.148 | 1.126 | 1.010 | 1.040 | 1.250 | 1.136 |
| fluidimage | default | 1.004 | 1.053 | 1.418 | 1.318 | 1.005 | 1.054 | 1.433 | 1.373 |
| ffpiv | 32 px | 0.948 | 2.096 | 2.523 | 1.038 | 0.532 | 40.819 | 74.875 | 4.925 |
<!-- /channel -->

- In the clean images the programs with several passes agree within a few percent on *U*, *uu* and *uv*, but for OpenPIV-GPU and fluidimage. What they
  share, such as 5 % too much *vv*, most likely comes from the images or their statistics, not from a program.
- In the noisy images the scatter of the vectors adds to the stresses, first to *vv*, the smallest. PIVTOOLs adds least, then the standard level of
  PaIRS, then pivrust and OpenPIV. The finest level of PaIRS adds 55 %.
- PIVlab adds 52 to 59 % with the contrast enhancement of its example script. In a trial without it, it added 10 to 11 %.
- OpenPIV-GPU leaves about 0.05 % wild vectors, some of them hundreds of pixels long, in nearly every image. That is enough to spoil its
  stresses.
- fluidimage shifts its windows but does not deform them, and *vv* and *uv* come out 32 to 43 % too large. ffpiv correlates once, and in most of this
  flow particles move too far for windows of 32 px.

All pairs correlated together, which is how PIVTOOLs' authors reach closest to the wall:

<!-- ensemble -->
| Program | Setting | U, clean | uu, clean | vv, clean | uv, clean | U, noisy | uu, noisy | vv, noisy | uv, noisy |
| --- | --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| PIVlab | default | 1.024 |  |  |  | 1.023 |  |  |  |
| pivrust | default | 1.027 |  |  |  | 1.027 |  |  |  |
| PIVTOOLs | published | 1.019 | 0.944 | 1.050 | 1.067 | 1.019 | 0.936 | 1.268 | 1.028 |
<!-- /ensemble -->

Only PIVTOOLs gives Reynolds stresses here. pivrust and PIVlab give the mean flow, and PIVTOOLs is slightly closer in that, too, with its smaller
windows: its authors set 8 px for this, the others end with 16 px. Stresses from ensemble correlation are on the [plan](design/0004-benchmarks.md) for pivrust.

## Speed

Intel Core i5-12600KF (10 cores, 16 threads), 16 GB, Nvidia RTX 4060 Ti, Windows 11, from image files on disk to vectors in memory. Windows are 64, 32,
32 px at 1 megapixel and 64, 32, 16 px at 4 megapixels. Every program analyses the same 48 pairs, or 12 of them on one thread. The first
run does not count; the times are the median of three more, or one more where a run takes over a minute. PIVTOOLs can only be measured from
start to end, so its times are the difference between a long and a short run, at 1 megapixel with every pair five times.

The measured programs had priority over all others on the computer, which kept up to three of the 16 threads busy. pivrust ran with its presets as they are,
so the times of `default` and `accurate` contain the uncertainty of every vector.

![Time and error of every setting](charts/bench_speed.svg)

Time per pair in ms. "Processor" is the fastest of the numbers of threads and processes further down:

<!-- speed -->
| Program | Setting | 1 MP, one thread | 1 MP, processor | 1 MP, GPU | 4 MP, one thread | 4 MP, processor | 4 MP, GPU |
| --- | --- | ---: | ---: | ---: | ---: | ---: | ---: |
| pivrust | fast |  | 26 |  |  | 124 |  |
| pivrust | default | 498 | 71 |  | 2614 | 383 |  |
| pivrust | accurate |  | 301 |  |  | 1540 |  |
| PaIRS | fast |  | 27 |  |  | **118** |  |
| PaIRS | standard | 338 | 56 |  | 1402 | 241 |  |
| PaIRS | advanced |  | 80 |  |  | 332 |  |
| PaIRS | high resolution |  | 167 |  |  | 670 |  |
| PaIRS | adaptive |  | 305 |  |  | 1346 |  |
| PIVlab | standard | 540 | 126 |  | 2240 | 540 |  |
| PIVlab | high |  | 318 |  |  | 1596 |  |
| PIVlab | extreme |  | 1561 |  |  |  |  |
| PIVTOOLs | published | 175 | **23** |  | **822** | **120** |  |
| PIVTOOLs | default |  | 24 |  |  | 128 |  |
| OpenPIV | default | 453 | 90 |  | 1897 | 408 |  |
| OpenPIV-GPU | default |  |  | 109 |  |  | 665 |
| OpenPIV-GPU | tutorial |  |  | 149 |  |  | 1195 |
| TorchPIV | DWS |  |  | **21** |  |  | **163** |
| TorchPIV | CWS | 553 | 281 | 43 | 5059 | 2905 | 300 |
| fluidimage | default | 249 | 41 |  | 4113 | 2210 |  |
| ffpiv | 16 px | **89** | 89 |  | 1093 | 611 |  |
| ffpiv | 32 px | 216 | 216 |  | 3082 | 1823 |  |
<!-- /speed -->

- **The fastest on the processor** are PIVTOOLs, `fast` of PaIRS and `fast` of pivrust, with 23 to 27 ms at 1 megapixel and 118 to 128 ms at 4. The errors
  of the first two are 12 % smaller than those of pivrust.
- **At the usual settings** PaIRS is faster than pivrust, by a fifth at 1 megapixel and by 37 % at 4 (`standard` against `default`), and pivrust 6 % more
  accurate. `advanced` of PaIRS takes about as long as `default` of pivrust and is 9 % more accurate.
- **A quarter to a third of the time of `default`** goes into the uncertainty of the vectors. No other program reported one in these runs. Without it,
  `default` takes 49 and 295 ms.
- **`accurate` does not pay off outside noise and smooth flows.** It takes four times as long as `default` for 3 % smaller errors overall.
- **Graphics card**: TorchPIV with DWS takes 21 ms at 1 megapixel, about as long as PIVTOOLs on the processor, and a third longer than it at 4. OpenPIV-GPU
  is slower than OpenPIV on the processor. At 4 megapixels it nearly fills the 8 GB of the card.
- **Threads**: with 16 threads pivrust gets seven times as fast. PaIRS gets six and OpenPIV five times as fast with 16 processes; in one process
  with 16 threads PaIRS gets three times and OpenPIV less than twice as fast.

How the time falls with more threads. Two numbers are processes × threads:

<!-- scaling -->
| Program | Setting | Threads | 1 MP [ms] | 4 MP [ms] |
| --- | --- | --- | ---: | ---: |
| pivrust | default | 1 | 498 | 2614 |
| pivrust | default | 2 | 260 | 1352 |
| pivrust | default | 4 | 134 | 723 |
| pivrust | default | 6 | 108 | 565 |
| pivrust | default | 10 | 85 | 451 |
| pivrust | default | 16 | 71 | 383 |
| PaIRS | standard | 1 | 338 | 1402 |
| PaIRS | standard | 1 × 16 | 114 | 444 |
| PaIRS | standard | 16 × 1 | 56 | 241 |
| PIVlab | standard | 1 | 540 | 2240 |
| PIVlab | standard | 6 | 126 | 540 |
| PIVTOOLs | published | 1 | 175 | 822 |
| PIVTOOLs | published | 4 × 4 | 23 | 120 |
| OpenPIV | default | 1 | 453 | 1897 |
| OpenPIV | default | 1 × 16 | 274 | 1132 |
| OpenPIV | default | 16 × 1 | 90 | 408 |
| TorchPIV | CWS | 1 | 553 | 5059 |
| TorchPIV | CWS | 16 | 281 | 2905 |
| fluidimage | default | 1 | 249 | 4113 |
| fluidimage | default | 16 | 41 |  |
| fluidimage | default | 2 | 138 | 2210 |
| ffpiv | 32 px | 1 | 216 | 3082 |
| ffpiv | 32 px | 16 | 230 | 1823 |
| ffpiv | 16 px | 1 | 89 | 1093 |
| ffpiv | 16 px | 16 | 156 | 611 |
<!-- /scaling -->

Optical flow on pairs of 256 × 256 px:

<!-- flow -->
| Program | Setting | Images | Threads | Time per pair [ms] |
| --- | --- | --- | --- | ---: |
| pivrust | optical flow | 256 px | 16 | 48 |
| PIVlab | optical flow | 256 px | 6 | 219 |
<!-- /flow -->

## Limits of this comparison

- **The developer of pivrust made it.** The rules above are there to keep it fair, and the scripts to let you check. If a program of yours
  is not used as it should be, please open an [issue](https://github.com/Ixiandesign/pivrust/issues).
- **Some images were known before.** The validation of pivrust uses the standard images, waves, disc, jet and noise levels, too. The flows of Cai et al. and the
  turbulent channel were new to it. The noise levels come from PIVlab's authors and the channel from those of PIVTOOLs.
- **Vectors are half a window apart.** Many studies let their windows overlap by 75 %, which can change the order.
- **Most images are synthetic.** The disc and the waves are a single pair each.
- **One computer, one system.** Times differ elsewhere, and with them perhaps the order.

Not compared were:

- Stereo and volumetric PIV, which pivrust does not have.
- Graphics cards beyond OpenPIV-GPU and TorchPIV. The code of PIVTOOLs for that is a placeholder, that of PIVlab is commented out, and that of fluidimage uses
  a function that NumPy removed in version 1.24; with older versions the rest of it fails on Windows.
- What needs more than 16 GB of memory at 4 megapixels: ffpiv with windows of 64 px, PIVlab at its highest level, and fluidimage with more than two processes.
- Programs that are not open, such as DaVis, DynamicStudio or VidPIV, and open ones without a way to run them from a script.
- Optical flow on large images. PIVlab and pivrust share one method there and give the same vectors within a few thousandths of a pixel almost
  everywhere.

## Repeat it

[`benchmarks/README.md`](../benchmarks/README.md) lists the data with their terms, the exact versions, and the commands from the download to the tables of this page.

## What follows

Where pivrust loses, why, and what will be done about it: [plan](design/0004-benchmarks.md).
