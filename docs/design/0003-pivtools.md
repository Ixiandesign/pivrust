# 3. What to learn from PIVTOOLs, and what not to adopt

Date: 2026-12-24. Status: numbers 1 and 2 are done, the others are proposed.

[PIVTOOLs](https://github.com/MTT69/python-PIVTOOLs) (University of Southampton, GPL-3.0) is the newest open PIV
program. This page compares version 0.7.0 (16 September 2026) with pivrust 0.1.0 and decides what to add to pivrust.
The list is based on the settings, commands and modules of PIVTOOLs, not just on its manual. Its `main` branch was read as
well. Since 0.7.0, it has mostly changed the calibration and the file format of its own recorder.

PIVTOOLs is under the GPL, so none of its code may be copied into pivrust ([rule](../../CONTRIBUTING.md)). Everything
proposed below is based on a published method.

## In short

- **PIVTOOLs had three important features that pivrust lacked**: turbulence statistics from ensemble correlation, stereo PIV
  with calibration targets, and windows that are not square. The last one has since been added to pivrust.
- **Its correlation gives no reason to change ours.** With the same windows, the errors are similar. On real photographs, those
  of pivrust are smaller, and pivrust was faster in this first test.
- **pivrust has features that PIVTOOLs lacks**: an uncertainty for each vector, optical flow, suggested settings, nine file
  formats, a library to build on, and a licence that lets others use the code freely.

## Measured

Both programs analysed the same images with windows of 64, 32, 32 and 32 px that overlap by half and weight all pixels
equally. PIVTOOLs ran with its own checks and the better of its two image interpolations (Lanczos). The errors cover the
vectors that both programs found. These are first numbers from one computer (i5-12600KF), made with scripts that are not in
the repository, and PIVTOOLs was not tuned by people who know it well. The [benchmarks](../benchmarks.md) were made later and
are more thorough. There, PIVTOOLs is the faster program.

| Images | pivrust, default | PIVTOOLs |
| --- | ---: | ---: |
| Synthetic vortex, clean: rms error [px] | 0.016 | 0.017 |
| Synthetic vortex, 10 % noise, 20 % lost: rms error [px] | 0.086 | 0.109 |
| Photographs of a rotating disc: rms error [px] | 0.040 | 0.064 |
| 509 pairs of 512 × 512 px: time from start to files | 9.5 s | 22 s, of which 12 s correlation |

With Gaussian weights in both, pivrust is ahead on the clean vortex (0.010 against 0.014 px) and the disc (0.053 against
0.067 px), and PIVTOOLs on the noisy vortex (0.114 against 0.122 px).

Turbulence smaller than the windows is where PIVTOOLs is far ahead. In 300 synthetic pairs every particle moved by a
random step with known variances, and both programs used windows of 32 px:

| Variance [px²] | uu | vv | uv |
| --- | ---: | ---: | ---: |
| True | 1.000 | 0.250 | −0.200 |
| pivrust, statistics of single pairs | 0.067 | 0.018 | −0.012 |
| PIVTOOLs, ensemble correlation | 0.92 | 0.23 | −0.18 |
| Trial of the published method, 30 lines | 0.98 | 0.24 | −0.20 |

A window averages over its particles, so single pairs only show fluctuations larger than the window. In the ensemble, smaller
fluctuations make the correlation peak wider. This is an extreme case: all of its turbulence is smaller than a window, the
mean flow is uniform and the fluctuations are Gaussian. The trial shows that the method can be written without the code of
PIVTOOLs. It says nothing yet about shear and walls.

## Differences

"Same" means that both have it in a comparable form.

| Topic | PIVTOOLs 0.7.0 | pivrust 0.1.0 |
| --- | --- | --- |
| Multi-pass correlation, symmetric deformation, Gaussian weights, second peak | yes | same |
| Window shape | any height and width; 8 × 96 px in its paper | same, since this review |
| Peak fit | Gaussian, four kinds | 3-point Gaussian, 2-D Gaussian, two more for comparison |
| Padded, repeated and robust phase correlation | no | yes |
| Optical flow | no | yes |
| Uncertainty of each vector | no | yes |
| Ensemble correlation, mean flow | yes | same |
| Ensemble correlation, Reynolds stresses | yes, corrected for the mean gradient | **no** |
| Ensemble with a small window in the first image only | yes, down to 4 px | **no** |
| Reason why a vector is missing | a code for each step that can fail | same, since this review |
| Remove standing background | minimum over time, POD | minimum, mean, median |
| Even out the brightness of the laser pulses | yes | no |
| Other image filters | median, Gauss, local minimum and norms, CLAHE | similar, and Wiener |
| Suggested settings | no | yes |
| Stereo PIV, self-calibration on particle images | yes | **no** |
| Calibration targets found in the image | dots, ChArUco, two-level | **no**, points are entered |
| Lens model | pinhole with distortion, polynomials | plane view and polynomial |
| Several cameras joined into one field | yes | no |
| Mean, Reynolds stresses, kinetic energy, vorticity, divergence | yes | same |
| Vortex criteria Γ1 and Γ2 | yes | no |
| Strain, Q criterion, swirling strength | no | yes |
| Profiles, circulation, flow rate, streamlines | no | yes |
| Turn and mirror fields | yes | y axis only |
| Films of the results | MP4 | single pictures |
| Images | TIFF, PNG and others, DaVis `.im7` and `.set`, Phantom `.cine` | PNG, TIFF, BMP, JPEG |
| Results | MATLAB | CSV, NumPy, MATLAB, VTK, NetCDF, Tecplot, JSON, SVG, PNG |
| Computer clusters | Dask, Slurm | one computer |
| Runs on | Windows, Linux, Apple-silicon Macs | Windows, Linux |
| Installation | Python 3.12 and packages, 780 MB | one installer, 11 to 16 MB |

## Decision

### First, because they change the settings and result files

These changes are easier to make before other people depend on version 0.1.

| # | What | Why | Done when |
| --- | --- | --- | --- |
| 1 | **Windows with their own height and width** | Near a wall, the flow changes quickly across the wall and slowly along it. The same is true for a shear zone. Long, flat windows hold enough particles and still resolve the change | A thin synthetic shear layer is resolved with 16 × 64 px as well as with 16 × 16 px, with less scatter; square windows give the same numbers as before |
| 2 | **Reason for each missing vector** | "Rejected" does not say whether to change the light, the windows or the checks | The files and the app name the check that failed; the share per reason appears in the summary |

### Next version: turbulence

| # | What | Work from | Done when |
| --- | --- | --- | --- |
| 3 | **Reynolds stresses from ensemble correlation** | [Kähler et al. 2006](https://doi.org/10.1007/s00348-006-0167-0), [Scharnowski et al. 2012](https://doi.org/10.1007/s00348-011-1184-1) | Known variances come back within 5 % with noise and with mean shear; the channel flow below is compared with its true profiles |
| 4 | **Smaller windows for ensembles**, down to one pixel | [Westerweel et al. 2004](https://doi.org/10.1007/s00348-004-0826-y) | The profile near a synthetic wall is right closer to the wall than with 16 px windows |
| 5 | **Background removal by POD, equal brightness of all images** | [Mendez et al. 2017](https://doi.org/10.1016/j.expthermflusci.2016.08.021) | A moving reflection and a flickering laser added to known images no longer raise the error much |
| 6 | **Γ1 and Γ2** | [Graftieaux et al. 2001](https://doi.org/10.1088/0957-0233/12/9/307) | Centre and edge of a Lamb-Oseen vortex are found |
| 7 | **One colour scale for all pictures of a run** | – | Pictures of a series can be joined into a film; the guide shows how with ffmpeg |
| 8 | **Programs for macOS** | – | The checks run on a Mac at GitHub and the release holds a program for it |

Number 3 is the most important item on this page.

### The version after: stereo

Stereo was already planned ([decision 2](0002-features.md)). PIVTOOLs confirms the order of the work:

| # | What | Work from |
| --- | --- | --- |
| 9 | Find dot and ChArUco targets, fit a camera model. Useful with one camera too | [Zhang 2000](https://doi.org/10.1109/34.888718), [Soloff et al. 1997](https://doi.org/10.1088/0957-0233/8/12/008) |
| 10 | Three velocity components from two cameras | [Prasad 2000](https://doi.org/10.1007/s003480000143) |
| 11 | Correct the position of the light sheet from the particle images | [Wieneke 2005](https://doi.org/10.1007/s00348-005-0962-z) |
| 12 | Turn, mirror and join the fields of several cameras | – |

### When someone needs it and can provide a file

- DaVis `.im7` and `.set`, Phantom `.cine`. A reader can only be trusted if it was tried on real recordings. Until then,
  export TIFF from the camera's program.
- Two-level calibration targets.

### Not planned

| What | Why not |
| --- | --- |
| Its peak fits and image interpolation | No clear gain in the measurements above |
| Dask and Slurm | 50 pairs per second on one computer. A cluster can start one `pivrust run` per folder |
| A web page as the interface | The app is one file without a server; the command line works over a remote connection |
| Five ways to fill gaps | One good way is enough, and filled vectors do not count in statistics |
| Checks by divergence and vorticity | They reject real structures. The median test does this job |
| GPU | PIVTOOLs has dropped its own GPU version |
| Files of its own recorder (`.pivraw`) | Used by that group only |

## Open data for the tests

The [data of the PIVTOOLs paper](https://huggingface.co/datasets/MTT69/TurbulentChannel) (CC BY 4.0,
doi:[10.5258/SOTON/D3981](https://doi.org/10.5258/SOTON/D3981)) suits numbers 1, 3, 4, 9 and 10: synthetic images of a
turbulent channel, 4000 pairs each, clean and noisy, for one and for two cameras, with the true mean flow and stresses;
images of calibration targets with the true geometry; and 2100 real pairs beside hot-wire measurements. One image has
4 MB, so the validation should download a few hundred pairs, not all. The set also holds the results of PIVTOOLs, which
allows a comparison without running it.
