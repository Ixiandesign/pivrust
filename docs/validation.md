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

## Limits

Every run of the validation compares these numbers with their limits and fails if one is broken.

| Study | Number | Result | Limit |
| --- | --- | ---: | ---: |
| Photographs of a rotating disc | rms error, default [px] | 0.0403 | ≤ 0.045 |
| Photographs of a rotating disc | bias, default [px] | 0.00596 | ≤ 0.008 |
| Photographs of a rotating disc | rms error, accurate [px] | 0.0331 | ≤ 0.04 |
| Photographs of a rotating disc | claimed uncertainty over scatter, default | 0.908 | ≥ 0.75 |
| The smallest structures | amplitudes read from the images, largest deviation | 0.0157 | ≤ 0.02 |
| The smallest structures | cut-off, 32 px windows [px] | 59.3 | ≤ 65 |
| The smallest structures | cut-off, 32 px windows with Gaussian weights [px] | 39.1 | ≤ 45 |
| The smallest structures | cut-off, 16 px windows [px] | 33.9 | ≤ 40 |
| The smallest structures | cut-off, 16 px windows with Gaussian weights [px] | 22.4 | ≤ 27 |
| Standard images | rms error, reference case [px] | 0.168 | ≤ 0.2 |
| Standard images | rms error, small displacement [px] | 0.0728 | ≤ 0.1 |
| Standard images | right vectors, reference case | 0.994 | ≥ 0.98 |
| Photographs of an air jet | rms difference, few particles, default [px] | 0.146 | ≤ 0.18 |
| Photographs of an air jet | rms difference, many particles, default [px] | 0.174 | ≤ 0.21 |
| Finding wrong vectors | right vectors rejected, reference case | 0.0111 | ≤ 0.03 |
| Finding wrong vectors | right vectors rejected, rows of vortices | 0.000780 | ≤ 0.01 |
| Finding wrong vectors | wrong vectors left, poor images | 0.00530 | ≤ 0.01 |
| Displacements between whole pixels | largest bias, particle images of 2.5 px [px] | 0.00319 | ≤ 0.005 |
| Displacements between whole pixels | mean scatter, particle images of 2.5 px [px] | 0.00615 | ≤ 0.01 |
| Size of the particle images | best diameter, one correlation [px] | 1.50 | ≥ 1.5 |
| Size of the particle images | best diameter, one correlation [px] | 1.50 | ≤ 2.5 |
| Size of the particle images | error at 2.5 px, default settings [px] | 0.00780 | ≤ 0.015 |
| Particles per window | right vectors with 7 pairs, no particles lost | 0.994 | ≥ 0.95 |
| Particles per window | right vectors with 7 pairs, 25 % lost | 0.986 | ≥ 0.95 |
| Particles per window | right vectors with 10 pairs, 50 % lost | 0.963 | ≥ 0.95 |
| Noise and lost particles | wrong vectors in the poorest images, default | 0.0206 | ≤ 0.0462 |
| Noise and lost particles | wrong vectors in the poorest images, accurate | 0.00331 | ≤ 0.0213 |
| Very few particles: ensemble correlation | bias of the ensemble [px] | 0.0971 | ≤ 0.33 |
| Very few particles: ensemble correlation | scatter of the ensemble [px] | 0.324 | ≤ 0.57 |
| Uncertainty on synthetic images | lowest share within 1 σ | 0.557 | ≥ 0.55 |
| Uncertainty on synthetic images | highest share within 1 σ | 0.625 | ≤ 0.8 |
| Correlation and optical flow | optical flow, largest rms error [px] | 0.0775 | ≤ 0.1 |

## Photographs of a rotating disc

Case F of the 4th International PIV Challenge (Kähler et al. 2016): two photographs of a disc with particles that turns by 10π/9 rad/s, 4 ms apart. The camera, its noise and its pixels are real, and the displacement, up to 7 px, is known everywhere. As in the paper, the centre is fitted, and vectors within 32 to 992 px count. `u` is the same all along a row, so its mean deviation in a row is the **bias** and its standard deviation there the **scatter**. The paper reports a scatter of 0.05 to 0.1 px for its participants with their own settings, several with windows of similar size. Every program finds a vector everywhere.

| Analysis | Rms error [px] | Bias of u [px] | Scatter of u [px] | Claimed uncertainty [px] | Centre x, y [px] | Time |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| pivrust, fast | 0.0544 | 0.0369 | 0.0392 | – | 542.41, 508.64 | 0.03 s |
| pivrust, default | 0.0403 | 0.00596 | 0.0394 | 0.0358 | 542.34, 508.73 | 0.08 s |
| pivrust, accurate | 0.0331 | 0.00507 | 0.0331 | 0.0359 | 542.35, 508.74 | 0.34 s |
| PIVlab | 0.0421 | 0.00750 | 0.0412 | – | 542.36, 508.73 | – |
| OpenPIV | 0.0453 | 0.0138 | 0.0430 | – | 542.38, 508.74 | – |

All rows end with windows of 32 px every 16 px. The bias comes mostly from how images are read between pixels when windows are deformed. Astarita and Cardone (2005) give the largest bias of several methods on synthetic images; the order is the same here:

| Interpolation | Bias here [px] | Scatter here [px] | Bias in the paper [px] |
| --- | ---: | ---: | ---: |
| linear | 0.0431 | 0.0469 | 0.053 |
| cubic B-spline | 0.0117 | 0.0404 | 0.012 |
| sinc, 8 × 8 px | 0.00596 | 0.0394 | 0.0025 |

## The smallest structures

Case A4 of the 3rd International PIV Challenge (Stanislas et al. 2008) contains waves of 20 to 400 px in one image. Windows average over them, so an analysis sees only a part of the amplitude of short waves. The paper calls the wavelength at which 90 % are left the **cut-off**. It finds 22, 27, 28, 29 and 32 px for the best five of its participants, with iterative window deformation like here, 33 to 56 px for most others, and over 100 px for the last two.

The true field was not published in numbers. The wavelengths are in the paper, and the amplitudes were read from the images by matching each half period as a whole, without windows. They are whole tenths of a pixel to within 1.6 %.

![Share of the amplitude that is seen against wavelength](charts/resolution.svg)

The cut-off in px, and in brackets the scatter in px averaged over all wavelengths, for three blocks of the image. A vector every 4 px unless stated:

| Analysis | Clean | 3 % noise, 20 % lost | 3 % noise, 60 % lost |
| --- | ---: | ---: | ---: |
| pivrust, 32 px windows | 59 (0.28) | 58 (0.30) | 63 (0.46) |
| pivrust, 32 px, Gaussian weights | 39 (0.11) | 39 (0.18) | 39 (0.82) |
| pivrust, 16 px windows | 34 (0.11) | 36 (0.20) | 61 (0.66) |
| pivrust, 16 px, Gaussian weights | 22 (0.05) | 23 (0.19) | 60 (0.86) |
| pivrust, 16 px windows, every 8 px | 47 (0.16) | 47 (0.24) | 39 (0.46) |
| PIVlab, 16 px windows, every 8 px | 54 (0.18) | 53 (0.25) | 61 (0.41) |
| OpenPIV, 16 px windows, every 8 px | 57 (0.17) | 57 (0.22) | 69 (0.39) |

Smaller windows and Gaussian weights resolve more, but scatter more when many particles are lost. Uniform windows show waves a little shorter than themselves **upside down** (below 0 in the chart), as an average over one to two waves does; Gaussian weights do not. If you expect structures smaller than the window, use Gaussian weights or smaller windows. In a fourth block the particle images are 0.6 px wide. There displacements lock to whole pixels: waves of 110 px with an amplitude of 1.6 px come out 1.19 times as high. Blurring the images softens this at best; record larger particle images.

## Standard images

The standard images of the Visualization Society of Japan (Okamoto et al. 2000) show a plane wall jet from a large-eddy simulation in 256 × 256 px. In the reference case particles move by 7.5 px on average and 15 px at most; the others change one property each. The true velocities are given every 8 px and are interpolated linearly between, which adds to the errors below. Windows of 64, 32 and 24 px that overlap by half; for case 02 windows of 128 px come first. **Right** is the share of all vectors that are off by less than 1 px, before any check. The error is that of the vectors that pass the checks of pivrust, which are the same for all programs here.

| Case | pivrust, rms error [px] | pivrust, right | PIVlab, rms error [px] | PIVlab, right | OpenPIV, rms error [px] | OpenPIV, right |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| 01 reference | 0.168 | 99.4 % | 0.211 | 99.7 % | 0.225 | 98.2 % |
| 02 large displacement, up to 46 px | 1.00 | 79.2 % | 1.09 | 68.0 % | 14.0 | 20.8 % |
| 03 small displacement | 0.0728 | 100.0 % | 0.138 | 100.0 % | 0.0870 | 100.0 % |
| 04 many particles, 10000 | 0.274 | 98.3 % | 0.391 | 93.6 % | 0.304 | 96.0 % |
| 05 few particles, 1000 | 0.333 | 94.5 % | 0.358 | 93.6 % | 0.378 | 92.0 % |
| 06 particle images of one size | 0.275 | 98.1 % | 0.315 | 96.1 % | 0.304 | 97.2 % |
| 07 large particle images, 10 px | 0.281 | 97.8 % | 0.454 | 87.9 % | 0.372 | 95.0 % |
| 08 strong out-of-plane motion | 0.277 | 98.1 % | 0.348 | 96.1 % | 0.317 | 96.0 % |

Case 02 is beyond all three programs with these windows: particles move by up to a third of the largest window, with strong shear. Photograph such a flow with a shorter time between the images, as in case 03.

## Photographs of an air jet

Neal et al. (2015) photographed the same air jet with two PIV systems at once. The second had almost four times as many pixels per mm and averaged over five image pairs, so its error is several times smaller and it can stand for the truth. The images were made for judging claimed uncertainties (Sciacchitano et al. 2015) and are free to use (CC0, 4TU.ResearchData, doi:10.4121/13663376). Shown are 50 pairs of two series near the end of the jet's calm core, where vortices roll up at its edges and the air moves up to 4 px between two images. The particle images are only about 1.5 px wide. The light sheet ends inside the image; windows that reach beyond it are left out.

| Series and analysis | Rms difference [px] | Claimed uncertainty [px] | Within 1 σ (68 %) | Within 2 σ (95 %) |
| --- | ---: | ---: | ---: | ---: |
| few particles, pivrust default | 0.146 | 0.0661 | 39.2 % | 65.8 % |
| few particles, pivrust accurate | 0.167 | 0.0701 | 37.8 % | 61.7 % |
| few particles, PIVlab | 0.166 | – | – | – |
| few particles, OpenPIV | 0.237 | – | – | – |
| many particles, pivrust default | 0.174 | 0.0632 | 32.4 % | 54.7 % |
| many particles, pivrust accurate | 0.186 | 0.0603 | 30.5 % | 51.2 % |
| many particles, PIVlab | 0.219 | – | – | – |
| many particles, OpenPIV | 0.452 | – | – | – |

The difference contains the error of the reference and the small structures that a window of 32 px, almost half as wide as the jet, cannot resolve. The claimed uncertainty knows about neither, and not about peak locking. It is therefore too small here: **treat it as the random part of the error, not as all of it**.

## Finding wrong vectors

The normalised median test compares a vector with its neighbours (Westerweel & Scarano 2005). A strict test also rejects right vectors, mostly where the velocity has a maximum or a minimum; a lenient one keeps wrong ones. The authors recommend a threshold of 2 with an allowed scatter of 0.1 px. The defaults of pivrust are 2.5 and 0.2 px, chosen on synthetic images like those in the last rows. The standard images had no part in the choice. A vector is wrong here if it is off by 1 px or more.

| Images | Wrong before | 2 and 0.1 px: right ones rejected | Wrong after | 2.5 and 0.2 px: right ones rejected | Wrong after |
| --- | ---: | ---: | ---: | ---: | ---: |
| standard images 01 reference | 0.6 % | 14.5 % | 0.6 % | 1.1 % | 0.6 % |
| standard images 02 large displacement, up to 46 px | 20.8 % | 35.0 % | 16.6 % | 5.6 % | 15.9 % |
| standard images 03 small displacement | 0.0 % | 3.9 % | 0.0 % | 0.0 % | 0.0 % |
| standard images 04 many particles, 10000 | 1.7 % | 19.7 % | 1.0 % | 2.8 % | 1.7 % |
| standard images 05 few particles, 1000 | 5.5 % | 14.1 % | 3.9 % | 3.2 % | 5.4 % |
| standard images 06 particle images of one size | 1.9 % | 16.9 % | 1.0 % | 2.0 % | 2.0 % |
| standard images 07 large particle images, 10 px | 2.2 % | 17.6 % | 1.4 % | 0.6 % | 2.0 % |
| standard images 08 strong out-of-plane motion | 1.9 % | 14.7 % | 0.3 % | 2.3 % | 0.9 % |
| synthetic: rows of vortices | 0.0 % | 15.0 % | 0.0 % | 0.1 % | 0.0 % |
| synthetic: one vortex | 0.0 % | 0.0 % | 0.0 % | 0.0 % | 0.0 % |
| synthetic: rows of vortices, half of the particles lost, 10 % noise | 6.0 % | 20.9 % | 0.2 % | 1.4 % | 0.5 % |
| synthetic: one vortex, half of the particles lost, 10 % noise | 5.1 % | 11.6 % | 0.0 % | 0.5 % | 0.1 % |

## Displacements between whole pixels

Every PIV method must find displacements between whole pixels, and the usual fault is **peak locking**: results drift towards whole numbers when particle images are too small (Westerweel 1997). Images of 512 × 512 px with 0.04 particles per px and 1 % camera noise are displaced by 0 to 2 px and analysed with the default settings (windows of 64 and 32 px, two repetitions).

![Bias against displacement for particle images of 1.0 and 2.5 px](charts/subpixel_bias.svg)

| Particle images | Largest bias [px] | Mean scatter [px] |
| --- | ---: | ---: |
| 2.5 px | 0.00319 | 0.00615 |
| 1.0 px | 0.0464 | 0.0331 |

## Size of the particle images

The textbooks advise particle images of about 2 px: smaller ones lock to whole pixels, larger ones have blunt correlation peaks (Willert and Gharib 1991; Raffel et al. 2018). That holds for one correlation of undeformed windows, and it is what comes out here. Repeated deformation removes most of the error that grows with the diameter, so images up to 6 px do no harm any more, unless particles are lost between the images. Windows of 32 px, displacements of 0.1 to 3.5 px, 0.03 particles per px, 1 % camera noise.

![Error against particle image diameter for three analyses](charts/diameter.svg)

| Analysis | Best diameter [px] | Error there [px] | Error at 1 px | Error at 6 px |
| --- | ---: | ---: | ---: | ---: |
| one correlation | 1.5 | 0.0369 | 0.0774 | 0.179 |
| default settings | 4 | 0.00594 | 0.0640 | 0.00688 |
| default, 10 % lost particles | 2 | 0.0276 | 0.0702 | 0.102 |

## Particles per window

Keane and Adrian (1992) showed that the share of right vectors depends on one number, the particle **pairs** in a window: the particles in it, times the share that does not leave the window, times the share that does not leave the light sheet. More than seven give over 95 % right vectors. Here a single correlation of 32 px windows without any check looks for a displacement of 8 px (so 75.0 % of the particles stay in the window) with three shares of lost particles. A vector is right if it is off by less than 1 px.

![Share of right vectors against particle pairs per window](charts/particles.svg)

| Pairs | No particles lost | 25 % lost | 50 % lost |
| --- | ---: | ---: | ---: |
| 1 | 63.8 % | 59.5 % | 50.0 % |
| 2 | 84.5 % | 77.6 % | 65.2 % |
| 3 | 92.7 % | 87.6 % | 77.3 % |
| 4 | 95.7 % | 92.4 % | 81.6 % |
| 5 | 98.4 % | 95.6 % | 87.3 % |
| 6 | 98.9 % | 97.7 % | 91.3 % |
| 7 | 99.4 % | 98.6 % | 93.3 % |
| 8 | 99.9 % | 99.4 % | 94.0 % |
| 10 | 99.9 % | 99.6 % | 96.3 % |
| 12 | 99.9 % | 99.8 % | 97.7 % |

The rule holds with up to 25 % lost particles. With half of them lost, seven pairs give only 93.3 %, because every lost particle also adds noise to the correlation; ten pairs are needed then. In several passes the later ones follow the particles, and the median test repairs single wrong vectors, so fewer pairs suffice.

## Noise and lost particles

The test of PIVlab's correlation settings (Thielicke and Sonntag 2021, section 2.2). The images are made anew from the parameters in the scripts that belong to the paper: 600 × 600 px, 30000 particles of 3 ± 0.5 px, most of them faint, a displacement of 0 to 3.8 px along `y`, and six qualities. From the first to the last the noise grows to a variance of 0.025 (16 % of full scale) and the brightness of the particles changes more and more between the images, which the paper calls 25 % loss. Windows of 64, 32 and 24 px after contrast equalisation with tiles of 20 px. No vectors are rejected; those off by more than 1 px count as wrong. 25 pairs per quality, 500 in the paper; the faint glow behind the particles there is left out.

![Share of wrong vectors against image quality](charts/robustness.svg)

| Analysis | Bias, first quality [px] | Bias, last | Scatter, first [px] | Scatter, last | Wrong, last |
| --- | ---: | ---: | ---: | ---: | ---: |
| pivrust, fast | 0.0290 | 0.0364 | 0.0175 | 0.497 | 1.33 % |
| pivrust, default | 0.000837 | 0.0144 | 0.0205 | 0.575 | 2.06 % |
| pivrust, accurate | 0.000836 | 0.00962 | 0.0173 | 0.290 | 0.33 % |
| PIVlab, standard | 0.0149 | 0.0182 | 0.0189 | 0.552 | 1.72 % |
| PIVlab, high | 0.00243 | 0.0128 | 0.0183 | 0.425 | 1.31 % |
| PIVlab, extreme | 0.00241 | 0.0114 | 0.0168 | 0.295 | 0.63 % |
| published: PIVlab, standard | 0.0154 | 0.0311 | 0.0201 | 1.33 | 4.62 % |
| published: PIVlab, extreme | 0.00280 | 0.0121 | 0.0176 | 0.415 | 1.17 % |
| published: a commercial program | 0.0238 | 0.0483 | 0.0213 | 0.840 | 2.13 % |

## Very few particles: ensemble correlation

The test of PIVlab's ensemble correlation (Thielicke and Sonntag 2021, section 2.1). Again the images are made anew from the script of the paper: 75 pairs of 400 × 400 px with 39 particles each, less than one per window of 64 px, in a steady flow of two vortices of 5 px that turn against each other. No single pair can be analysed. Adding the correlations of all pairs before looking for the peak (Meinhart et al. 2000) recovers the flow. Windows of 64 px, twice, without any check.

| Error of the speed, mean ± standard deviation | pivrust | PIVlab, same images | PIVlab, published |
| --- | ---: | ---: | ---: |
| mean of the 75 fields | −0.65 ± 1.30 px | −1.11 ± 1.34 px | −1.58 ± 1.42 px |
| ensemble correlation | −0.10 ± 0.32 px | −0.14 ± 0.51 px | −0.33 ± 0.57 px |

## Uncertainty on synthetic images

Each vector comes with a standard uncertainty from the statistics of its correlation (Wieneke 2015). If it is right, 68 % of the errors are no larger than the uncertainty and 95 % are no larger than twice as much. Default settings, four image pairs per row; the usual images have 0.04 particles per px of 2.5 px and 2 % noise.

| Images | Actual rms error [px] | Claimed [px] | Within 1 σ (68 %) | Within 2 σ (95 %) |
| --- | ---: | ---: | ---: | ---: |
| usual images | 0.0117 | 0.0105 | 60.0 % | 88.2 % |
| no noise | 0.00456 | 0.00430 | 61.2 % | 91.2 % |
| noise of 10 % | 0.0587 | 0.0548 | 62.5 % | 91.6 % |
| 20 % lost particles | 0.0487 | 0.0432 | 58.4 % | 92.0 % |
| few particles, 0.015 per px | 0.0198 | 0.0166 | 55.7 % | 85.5 % |
| particle images of 5 px | 0.00932 | 0.00766 | 56.3 % | 85.2 % |
| shear of 0.03 px/px | 0.0116 | 0.0103 | 60.6 % | 90.0 % |
| vortex | 0.0116 | 0.0106 | 61.6 % | 90.5 % |

The claimed uncertainty follows the actual error over a factor of more than ten, and is 5 to 20 % too small.

## Correlation and optical flow

Wavelet-based optical flow (Schmidt and Sutton 2019, 2020) is the second method in pivrust, a port of the solver in PIVlab whose results are compared with that solver's in the tests of the library. Here both methods analyse the same vortex (peak 3.4 px, core radius 45 px) with their default settings. On this smooth flow correlation is more accurate at every noise level. Optical flow is for images whose structures are too small for windows, and gives a vector at every pixel.

| Camera noise | Correlation, rms error [px] | Optical flow, rms error [px] |
| --- | ---: | ---: |
| 0.0 % | 0.00462 | 0.0144 |
| 2.0 % | 0.0121 | 0.0365 |
| 5.0 % | 0.0289 | 0.0775 |

## References

Data:

- 3rd and 4th International PIV Challenge, cases A4 and F: [pivchallenge.org](http://www.pivchallenge.org/). No licence is
  stated, so the images are downloaded when needed and are not part of this repository.
- Standard images of the Visualization Society of Japan: [vsj.jp/~pivstd](http://www.vsj.jp/~pivstd/). Likewise.
- Neal D. R., Sciacchitano A., Smith B. L., Scarano F.: collaborative framework for PIV uncertainty quantification, the
  experimental database. 4TU.ResearchData, CC0. [doi:10.4121/13663376](https://doi.org/10.4121/13663376)
- Thielicke W.: test cases for the 2021 PIVlab paper. figshare, no licence stated; only the parameters and the published
  numbers are used. [doi:10.6084/m9.figshare.13668593](https://doi.org/10.6084/m9.figshare.13668593)

Papers:

- Astarita T., Cardone G. (2005). Analysis of interpolation schemes for image deformation methods in PIV. *Experiments in Fluids* 38, 233–243. [doi:10.1007/s00348-004-0902-3](https://doi.org/10.1007/s00348-004-0902-3)
- Keane R. D., Adrian R. J. (1992). Theory of cross-correlation analysis of PIV images. *Applied Scientific Research* 49, 191–215. [doi:10.1007/BF00384623](https://doi.org/10.1007/BF00384623)
- Kähler C. J., Astarita T., Vlachos P. P. et al. (2016). Main results of the 4th International PIV Challenge. *Experiments in Fluids* 57, 97. [doi:10.1007/s00348-016-2173-1](https://doi.org/10.1007/s00348-016-2173-1)
- Meinhart C. D., Wereley S. T., Santiago J. G. (2000). A PIV Algorithm for Estimating Time-Averaged Velocity Fields. *Journal of Fluids Engineering* 122, 285–289. [doi:10.1115/1.483256](https://doi.org/10.1115/1.483256)
- Neal D. R., Sciacchitano A., Smith B. L., Scarano F. (2015). Collaborative framework for PIV uncertainty quantification: the experimental database. *Measurement Science and Technology* 26, 074003. [doi:10.1088/0957-0233/26/7/074003](https://doi.org/10.1088/0957-0233/26/7/074003)
- Okamoto K., Nishio S., Saga T., Kobayashi T. (2000). Standard images for particle-image velocimetry. *Measurement Science and Technology* 11, 685–691. [doi:10.1088/0957-0233/11/6/311](https://doi.org/10.1088/0957-0233/11/6/311)
- Raffel M., Willert C. E., Scarano F., Kähler C. J., Wereley S. T., Kompenhans J. (2018). Particle Image Velocimetry. 3rd edition. *Springer*. [doi:10.1007/978-3-319-68852-7](https://doi.org/10.1007/978-3-319-68852-7)
- Schmidt B. E., Sutton J. A. (2019). High-resolution velocimetry from tracer particle fields using a wavelet-based optical flow method. *Experiments in Fluids* 60, 37. [doi:10.1007/s00348-019-2685-6](https://doi.org/10.1007/s00348-019-2685-6)
- Schmidt B. E., Sutton J. A. (2020). Improvements in the accuracy of wavelet-based optical flow velocimetry (wOFV) using an efficient and physically based implementation of velocity regularization. *Experiments in Fluids* 61, 32. [doi:10.1007/s00348-019-2869-0](https://doi.org/10.1007/s00348-019-2869-0)
- Sciacchitano A., Neal D. R., Smith B. L. et al. (2015). Collaborative framework for PIV uncertainty quantification: comparative assessment of methods. *Measurement Science and Technology* 26, 074004. [doi:10.1088/0957-0233/26/7/074004](https://doi.org/10.1088/0957-0233/26/7/074004)
- Stanislas M., Okamoto K., Kähler C. J., Westerweel J., Scarano F. (2008). Main results of the third international PIV Challenge. *Experiments in Fluids* 45, 27–71. [doi:10.1007/s00348-008-0462-z](https://doi.org/10.1007/s00348-008-0462-z)
- Thielicke W., Sonntag R. (2021). Particle Image Velocimetry for MATLAB: Accuracy and enhanced algorithms in PIVlab. *Journal of Open Research Software* 9, 12. [doi:10.5334/jors.334](https://doi.org/10.5334/jors.334)
- Westerweel J. (1997). Fundamentals of digital particle image velocimetry. *Measurement Science and Technology* 8, 1379–1392. [doi:10.1088/0957-0233/8/12/002](https://doi.org/10.1088/0957-0233/8/12/002)
- Wieneke B. (2015). PIV uncertainty quantification from correlation statistics. *Measurement Science and Technology* 26, 074002. [doi:10.1088/0957-0233/26/7/074002](https://doi.org/10.1088/0957-0233/26/7/074002)
- Willert C. E., Gharib M. (1991). Digital particle image velocimetry. *Experiments in Fluids* 10, 181–193. [doi:10.1007/BF00190388](https://doi.org/10.1007/BF00190388)
