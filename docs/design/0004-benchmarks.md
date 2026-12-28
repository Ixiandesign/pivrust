# 4. Where other programs beat pivrust, and how to change that

Date: 2026-12-25. Status: proposed. Nothing on this page is in pivrust yet.

The [benchmarks](../benchmarks.md) compare pivrust 0.1.0 with eight other open programs on the same images. This page looks at every
benchmark where pivrust falls behind, explains the cause and plans a fix. The causes were not guessed, but measured with a trial version.

## In short

Every program ran with its documented settings, and pivrust with its presets. Of 20 kinds of images, pivrust has the smallest error for 4, is
level with the best for 3 and is behind for 13.

- pivrust falls behind most for **structures as small as the last windows**: fine turbulence, short waves and small vortices.
  There, the errors of PaIRS are up to 63 % smaller. Without noise, PIVlab's errors in uniform motion are about 10 % smaller.
- **Part of the gap is only a missing preset.** pivrust can weight its windows and repeat its last pass more often, but no preset does
  so. PaIRS has a level for this.
- **The rest does not come from the correlation**, but from two things that pivrust does between passes. Its check for wrong vectors
  also rejects right ones, and it smooths more than necessary.
- **The fix was tried out.** It combines two fields, one with little noise and one with fine detail. The detail is kept only where
  it exceeds the reported uncertainty. With one setting for all images, the errors of the trial are on average 8 %
  smaller than those of the *best other program at its best setting for each case*. The best preset of pivrust 0.1.0 is 42 % above that mark.
- **pivrust is not the fastest either.** At the usual settings PaIRS takes 21 to 37 % less time. In a trial, three small changes made
  pivrust 8 to 15 % faster, but this is not enough.
- The accuracy trial is still behind in four of 18 cases, by 5 to 51 %. The worst is uniform motion, where the reported uncertainties are
  too small.

## Causes

| Cause | Evidence | Where it costs |
| --- | --- | --- |
| **The median test rejects right vectors.** Between passes a vector is replaced if it lies far from its neighbours ([Westerweel & Scarano 2005](https://doi.org/10.1007/s00348-005-0016-6)). With windows that overlap by half, the next vector is half a window away, and in a small structure it really is different | Of the vectors in waves 40 to 20 px long, 8 to 38 % are rejected. Kept, nearly all of them are right down to waves of 24 px. In turbulence 4 % are rejected, more than 90 % of them right; in the standard images 7 %, three quarters of them right | Fine turbulence, standard images, waves |
| **The displacement is always damped between passes**, by a parabola over five grid points. That keeps repeated passes stable with plain windows ([Schrijer & Scarano 2008](https://doi.org/10.1007/s00348-008-0511-7)). Weighted windows are stable without it ([Nogueira et al. 1999](https://doi.org/10.1007/s003480050335), [Astarita 2007](https://doi.org/10.1007/s00348-007-0314-2)) | Without damping the error in the waves falls from 0.15 to 0.06 px, but in uniform motion with the most noise it rises from 0.23 to 0.32 px | The same, and the dense air jet |
| **Repeated passes and weighted windows add noise** where there is nothing to resolve | Accurate settings with a single last pass: 0.022 px in uniform motion against 0.028 px with two repetitions | Uniform motion, only slightly |
| **Single pairs do not show turbulence smaller than a window** | Ensemble correlation can find it from the width of the peak; pivrust reports the mean only | Reynolds stresses near walls, see [page 3](0003-pivtools.md) |

The [validation](../validation.md) had not shown the first cause. It measures the waves with vectors a few px apart, where neighbours
are alike.

## What was tried

Error in px over all vectors of a case. The best other program is chosen for each case, with the documented setting that suits that case; every
column to the right of it has *one* setting for all cases. Bold: as good or better.

<!-- trial -->

| Images | Best other program | pivrust 0.1.0 | Step 1 | Steps 1, 2 | Steps 1 to 3 |
| --- | ---: | ---: | ---: | ---: | ---: |
| Ocean surface turbulence (SQG) | 0.134 (PaIRS) | 0.318 | 0.181 | 0.139 | 0.143 |
| Two-dimensional turbulence | 0.130 (PaIRS) | 0.284 | 0.159 | **0.128** | **0.130** |
| Magnetohydrodynamic turbulence | 0.092 (PaIRS) | 0.174 | 0.105 | **0.089** | **0.087** |
| Isotropic turbulence | 0.091 (PaIRS) | 0.154 | 0.097 | **0.088** | **0.084** |
| Channel flow | 0.066 (PaIRS) | 0.089 | **0.065** | 0.069 | **0.059** |
| Backward-facing step | 0.042 (PaIRS) | **0.036** | 0.057 | 0.073 | 0.045 |
| Wake of a cylinder | 0.062 (PaIRS) | **0.061** | **0.056** | 0.069 | **0.059** |
| VSJ standard images 01, 03-08 | 0.166 (PaIRS) | 0.288 | **0.167** | **0.165** | **0.156** |
| Waves of 400 to 20 px | 0.143 (PaIRS) | 0.340 | 0.153 | **0.108** | **0.126** |
| Waves with noise and lost particles | 0.385 (PaIRS) | 0.398 | 0.408 | 0.428 | **0.392** |
| Rotating disc | 0.049 (PIVlab) | **0.047** | 0.075 | 0.091 | **0.038** |
| Air jet, few particles | 0.197 (PIVTOOLs) | 0.235 | **0.135** | **0.119** | **0.118** |
| Air jet, many particles | 0.117 (PaIRS) | 0.263 | 0.149 | **0.117** | 0.122 |
| Uniform motion | 0.025 (PIVlab) | 0.028 | 0.046 | 0.061 | 0.037 |
| Uniform motion, noise level 0 of 5 | 0.016 (PIVlab) | 0.018 | 0.028 | 0.033 | **0.014** |
| Uniform motion, noise level 2 of 5 | 0.067 (PaIRS) | **0.066** | 0.115 | 0.139 | **0.052** |
| Uniform motion, noise level 4 of 5 | 0.107 (PaIRS) | **0.109** | 0.194 | 0.219 | **0.086** |
| Uniform motion, noise level 5 of 5 | 0.127 (TorchPIV) | 0.131 | 0.230 | 0.252 | **0.104** |
| Mean of the ratios to the best other program | 1.00 | 1.42 | 1.18 | 1.17 | 0.92 |

<!-- /trial -->

The two parameters of step 3 hardly matter: between 1 and 1.5 for the factor and 3 × 3 and 7 × 7 vectors for the neighbourhood, the
average stays within 5 %.

They were chosen on the images of the table, so its last column is too optimistic. As a check, they were fixed and then tried on
other image pairs from the same archives and on new noise. Of the other programs only PaIRS and PIVlab ran on these:

<!-- unseen -->

| Images not used before | Pairs | Best of PaIRS and PIVlab | pivrust 0.1.0, best for the case | Steps 1 to 3 |
| --- | ---: | ---: | ---: | ---: |
| Ocean surface turbulence (SQG) | 20 | 0.133 (PaIRS) | 0.302 | 0.140 |
| Two-dimensional turbulence | 20 | 0.148 (PaIRS) | 0.338 | 0.161 |
| Magnetohydrodynamic turbulence | 8 | 0.107 (PaIRS) | 0.205 | **0.100** |
| Isotropic turbulence | 20 | 0.086 (PaIRS) | 0.138 | **0.081** |
| Channel flow | 9 | 0.072 (PaIRS) | 0.084 | **0.069** |
| Backward-facing step | 20 | 0.038 (PaIRS) | **0.031** | 0.043 |
| Wake of a cylinder | 20 | 0.064 (PaIRS) | **0.061** | **0.059** |
| Uniform motion | 4 | 0.021 (PIVlab) | 0.022 | 0.027 |
| Uniform motion, noise level 0 of 5 | 25 | 0.016 (PIVlab) | 0.018 | **0.014** |
| Uniform motion, noise level 1 of 5 | 25 | 0.046 (PaIRS) | **0.045** | **0.036** |
| Uniform motion, noise level 2 of 5 | 25 | 0.067 (PaIRS) | **0.066** | **0.054** |
| Uniform motion, noise level 3 of 5 | 25 | 0.088 (PaIRS) | **0.087** | **0.069** |
| Uniform motion, noise level 4 of 5 | 25 | 0.109 (PaIRS) | **0.111** | **0.088** |
| Uniform motion, noise level 5 of 5 | 25 | 0.132 (PaIRS) | **0.132** | **0.105** |

<!-- /unseen -->

The picture is the same: a clear gain in noise, about level with PaIRS in turbulence, and a loss in uniform motion and behind the step.
In these two cases, the trial is also worse than the presets of pivrust 0.1.0. Step 4 has to fix this before the new method becomes a preset.

Other changes were tried and did not help: narrower weights, windows padded with zeros in addition to weights, a stricter median
test, and more than three repetitions.

## Plan

Each step is one change, tests first, with the benchmark run before and after. Version 0.2 needs steps 0 to 4.

### 0. A preset for fine structures, using existing settings

`piv.rs`: `Settings::high_resolution()`, the default with `weighting = "gaussian"` and `refinements = 8`; `high-resolution` in the command line, the
app and Python. Nothing in the method changes. Against the present presets this combination has 30 to 33 % smaller errors in the fine turbulence,
and 35 and 39 % smaller ones in the air jets. With it pivrust would have the smallest error in 7 of the 20 kinds of images instead of 4. In
uniform motion with noise its errors are about 1.7 times those of `accurate`, so it is a further preset and not a new default, and the
[guide](../guide.md) has to say so.

*Tests first:* the preset shows waves of 25 px in windows of 16 px at 90 % on images without noise; the command line, the app and Python
offer it under the same name.

### 1. Keep vectors with a clear correlation peak

`validate.rs`: `Checks` gets `sure_peak_ratio` (default 2). A vector that fails only the median test stays if its highest
correlation peak is at least that many times the second one. The ratio says how likely a peak is right
([Keane & Adrian 1992](https://doi.org/10.1007/BF00384623), [Charonko & Vlachos 2013](https://doi.org/10.1088/0957-0233/24/6/065301)).

*Tests first:* waves of 24 px measured with windows of 16 px keep 99 % of their right vectors; wrong vectors planted with a low ratio are
still found; in images with 20 % lost particles no more wrong vectors pass than now.
*Then:* the smallest wave shown at 90 % falls from 54 to about 30 px. PaIRS reaches 34 px.
*If the ratio proves too weak* on photographs with reflections: let the neighbourhood of the test follow the coherence of the flow
([Masullo & Theunissen 2016](https://doi.org/10.1007/s00348-015-2110-8)).

### 2. Smooth only the noise

`piv.rs`: with weighted windows, `Predictor::new` takes the mean of the damped and the undamped displacement at each vector. The undamped
one counts by `1 − (0.7 σ)² / d²`, not less than 0. Here `d²` is the mean squared difference between the two in the 3 × 3 vectors around
it, and `σ` the uncertainty from the correlation ([Wieneke 2015](https://doi.org/10.1088/0957-0233/26/7/074002)). This is Lee's filter
([1980](https://doi.org/10.1109/TPAMI.1980.4766994)): what exceeds the noise is kept. Uncertainties are then needed in every
pass, which costs time; `fast` and `default` stay as they are.

*Tests first:* a field without noise passes unchanged; a field of noise with known scatter comes out damped as now; twenty repetitions in
uniform motion settle.

### 3. Combine a low-noise field and a detailed field

`piv.rs`: a new setting `adaptive`, used by the `accurate` preset. Two analyses run: the quiet one with plain windows,
repeated correlation and no repeated pass, and the sharp one with weighted windows, steps 1 and 2 and three repetitions. The same rule
as in step 2 joins them, with a factor of 1.25 and 5 × 5 vectors.

Choosing the resolution locally is an established idea: by the correlation ([Astarita 2009](https://doi.org/10.1007/s00348-009-0618-5)), by
particles and gradients ([Theunissen et al. 2007](https://doi.org/10.1088/0957-0233/18/1/034)), or afterwards by the uncertainty
([Wieneke 2017](https://doi.org/10.1007/s00348-017-2376-0)). What is new here is only the combination, so the report
must show it by itself, against both of its parts.

*Tests first:* uniform motion with noise comes out within 5 % of the quiet field; waves of 30 px within 10 % of the sharp one; a step in the
flow gets no overshoot.
*Then:* on every case of the benchmark within 2 % of the better of its two parts or better; the uncertainty of the joined field follows from its parts and is checked like the present one.

### 4. Uncertainties that are large enough

The remaining loss in uniform motion comes from here. The images have dense, clean particles, where the reported uncertainty is
too small, so noise is taken for detail. The factor for repeated passes (`growth`) assumes the fixed damping and must follow step 2.

*Tests first:* reported uncertainty over actual scatter between 0.8 and 1.2 in uniform motion for 5 to 60 particles per window and noise of
0 to 20 %. The method and its limits are those of
[Sciacchitano et al. 2015](https://doi.org/10.1088/0957-0233/26/7/074004).

### 5. Reynolds stresses from ensemble correlation

Unchanged from [page 3](0003-pivtools.md), number 3, from [Kähler et al. 2006](https://doi.org/10.1007/s00348-006-0167-0) and
[Scharnowski et al. 2012](https://doi.org/10.1007/s00348-011-1184-1). The channel flow of the benchmark is its test: the present
result and that of PIVTOOLs are in the [table](../benchmarks.md#turbulent-channel-flow).

### 6. Less time

On one thread the correlation takes only 17 % of the time of `default` at 4 megapixels. Reading the images between their pixels takes 35 %, the
uncertainty of the vectors 24 %, and 8 % go into cutting out the windows.

Three small changes were tried together, on one thread. They change nothing but rounding, and all tests of the crate pass with them:

| Change | Where | Its stage, before and after [ms] |
| --- | --- | ---: |
| Add up the 8 × 8 pixels of an interpolation column by column, so that the compiler can do several additions at once | `Sampler::point` | 906, 744 |
| The same for the products of the uncertainty | `uncertainty::related` | 632, 540 |
| Look at the pixels of a window one by one only if one of them is masked or beyond the border | `Bench::cut` | 197, 61 |

| Time per pair, 4 megapixels, one thread [ms] | pivrust 0.1.0 | With the three changes |
| --- | ---: | ---: |
| `fast` | 771 | 697 |
| `default` | 2594 | 2204 |
| `accurate` | 9595 | 8831 |

Building for newer processors (AVX2) gained nothing, before or after. That is not enough to be level with PaIRS, whose `standard` takes 1402 ms. Next to try, in this
order, each measured before it is kept:

1. **Reuse for the uncertainty the images that the last pass has shifted already**, instead of shifting them once more. It must stay as close to the
   actual scatter as it is now.
2. **One inverse transform for two windows.** The correlation of a pair of windows is real, so two of them fit into one complex transform. That
   concerns only the correlation, but in `accurate` it is most of the time.
3. **Fewer passes over quiet regions**: where a pass changes a vector by less than its uncertainty, the next pass need not correlate there again.

Step 3 of this plan calculates two fields. By the number of correlations it should take no longer than `accurate` does now, 21 rounds instead of 25; that has to be
measured. A version for graphics cards can wait: here PIVTOOLs on the processor was as fast as the fastest program on the graphics card.

*Tests first:* the vectors stay within 0.001 px of those before the change on all images of the validation. The time is compared with the benchmark, not in a test,
as it depends on the computer.

## How to keep the comparison honest

- **One setting for all images.** No preset for a dataset, and none that recognises one.
- **Parameters stay fixed** at the values above unless a paper or a new kind of image gives a reason. A change is judged on pairs
  that were not used to choose it.
- **The benchmark guards the result.** Its images from the PIV Challenges, the VSJ, the air jet and PIVlab's authors are part of the validation
  already; steps 1 to 4 add their numbers there with limits, so a later change cannot undo them unnoticed.
- **Cases where pivrust is behind stay in the report**, and so does every case where one part of the method does better alone.
- **No code from other programs.** PaIRS, PIVlab, OpenPIV and PIVTOOLs showed what is possible. The methods come from the papers.
