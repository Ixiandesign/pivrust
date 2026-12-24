# Methods

What pivrust calculates, and the papers it comes from. Names in `code` are settings.

## Conventions

The centre of the first pixel is (0, 0); x points right and y down. A displacement is in px per image pair and belongs to the
point midway between the two positions of the particles. `NaN` marks a missing vector, and its status says why:

| Status | Meaning | Counts as measured |
| --- | --- | --- |
| `valid` | Passed all checks | yes |
| `second_peak` | The highest correlation peak failed the checks, the second one passed | yes |
| `replaced` | Filled in from its neighbours | no |
| `rejected` | Failed a check and is empty | no |
| `masked` | Under the mask | no |

## Correlation

**Windows.** Each pass correlates windows of the two images by FFT (Willert & Gharib 1991). `circular` treats a window as
periodic. `linear` pads it with zeros and divides by the overlapping area, which removes the bias towards zero. Pixels
from under the mask or beyond the border get the mean of the rest and so add nothing.

**Passes.** From the second pass on, both images are deformed by half of the displacement found so far, one forwards and one
backwards (Scarano 2002). This makes the result second-order accurate (Wereley & Meinhart 2001). The displacement between
grid points is a cubic spline. Before that, a local parabola fit (Savitzky & Golay 1964) over about one window damps what the windows cannot
resolve; without it, repeated passes amplify noise (Schrijer & Scarano 2008). The last pass is repeated `refinements` times.

**Reading between pixels.** `sinc` over 8 × 8 pixels (default), `cubic` B-spline (Unser 1999), `linear`, or `none`,
which shifts windows by whole pixels only.

**Peaks.** A Gaussian through three points along each axis finds the peak between pixels. `gauss2d` fits a slanted elliptic
Gaussian through nine points (Nobach & Honkanen 2005). `parabola` and `centroid` are biased and there for comparison.

**Options**

- `repeated_correlation` multiplies the correlation of a window with those of four windows shifted by a quarter (Hart 2000).
- `phase_filter` keeps the phase of the correlation and weights it by the spectrum of particle images of a given
  diameter (Eckstein & Vlachos 2009).
- `weighting = "gaussian"` weights the pixels of a window by a Gaussian that falls to e⁻² at the middle of its sides.
- `ignore_stationary` skips the correlation peak at zero displacement.

**Ensemble correlation** adds the correlation planes of all pairs before looking for the peak, in every pass (Meinhart et al.
2000).

## Uncertainty

If two windows match, their correlation falls off equally on both sides of the peak. Each pixel contributes to the
difference between the sides, and the scatter of the contributions tells how far the peak may have moved by chance (Wieneke
2015). Contributions up to 4 px apart are treated as related. The result is one standard deviation per component.

One addition to the paper: repeated deformation makes the scatter of the vectors grow, by a factor that follows from the
response of the window and of the damping. The uncertainty is multiplied by it.

## Checks and repair

- **Normalised median test** (Westerweel & Scarano 2005): the distance from the median of the neighbours, divided by their
  median deviation plus an allowed scatter. Two changes. The defaults are 2.5 and 0.2 px instead of 2 and 0.1 px, because
  the published values reject many good vectors where the velocity has an extremum; the
  [validation](validation.md#finding-wrong-vectors) compares both. And at edges and beside gaps, where the neighbours lie on one
  side, the local gradient is removed first.
- Distance from the mean of the field in standard deviations, limits for u and v, lowest correlation, lowest peak ratio.
- Between passes the median test always runs with its default values.
- **Filling** bends the field as little as possible: least squares on second differences.
- **Smoothing** is a penalised least-squares fit whose strength is chosen by cross-validation (Garcia 2010).

## Optical flow

Wavelet-based optical flow (wOFV) describes the displacement by wavelets and minimises the difference between the deformed
images plus a penalty from the viscous term of the flow (Schmidt & Sutton 2019, 2020; Nicolas et al. 2023). The code follows
PIVlab's and agrees with its MATLAB original on test images. `smoothness` weights the penalty. Large images are
solved in patches that are blended.

## Image preparation

Contrast-limited adaptive histogram equalisation (Zuiderveld 1994), subtraction of a blurred copy, intensity capping (Shavit
et al. 2007), an adaptive noise filter (Lee 1980), Gaussian blur, median filter, stretching, local normalisation, inversion,
and subtraction of the minimum, mean or median over the series.

**Flat views.** Known points of a target give the map from the image to a plane, either as a perfect lens sees it (4 points) or as
a cubic polynomial for bent views (10 points; Soloff et al. 1997 for one plane).

## Quantities

Derivatives are central differences or, with less than half the scatter, the slope of a line through five points (Raffel et al. 2018).
In two dimensions:

| Quantity | Definition |
| --- | --- |
| Vorticity | ∂v/∂x − ∂u/∂y |
| Divergence | ∂u/∂x + ∂v/∂y |
| Strain rates | ∂u/∂x, ∂v/∂y, (∂u/∂y + ∂v/∂x)/2 |
| Shear rate | √(2 S:S) |
| Q criterion | −((∂u/∂x)² + (∂v/∂y)²)/2 − ∂u/∂y ∂v/∂x (Hunt et al. 1988) |
| Swirling strength | Imaginary part of the eigenvalues of the velocity gradient (Zhou et al. 1999) |

**Statistics** are updated field by field (Welford 1962). Turbulent kinetic energy is that of the two measured components,
(u'u' + v'v')/2. Only measured vectors count.

## Suggested settings

The image's resemblance to itself when shifted gives the particle diameter, and the peaks that stand out from the noise give the
density. The last window holds about ten particles, since more than seven must appear in both images (Keane & Adrian 1992).
Two quick analyses find the largest displacement; the first window is four times as wide.

## Metal cutting

`machining` finds the shear zone in the velocity field of a chip, fits the profile of the strain rate across it, follows slip
lines, and gives shear angle, strain and forces after Merchant (1945), and temperatures by a heat balance. It was written for
high-speed recordings of orthogonal cutting. It has unit tests but **no validation on open data yet**.

## References

- Eckstein A., Vlachos P. P. (2009). Digital particle image velocimetry (DPIV) robust phase correlation. *Measurement Science and Technology* 20, 055401. [doi:10.1088/0957-0233/20/5/055401](https://doi.org/10.1088/0957-0233/20/5/055401)
- Garcia D. (2010). Robust smoothing of gridded data in one and higher dimensions with missing values. *Computational Statistics & Data Analysis* 54, 1167-1178. [doi:10.1016/j.csda.2009.09.020](https://doi.org/10.1016/j.csda.2009.09.020)
- Hart D. P. (2000). PIV error correction. *Experiments in Fluids* 29, 13-22. [doi:10.1007/s003480050421](https://doi.org/10.1007/s003480050421)
- Hunt J. C. R., Wray A. A., Moin P. (1988). Eddies, streams, and convergence zones in turbulent flows. *Center for Turbulence Research, Proceedings of the Summer Program*, 193-208.
- Keane R. D., Adrian R. J. (1992). Theory of cross-correlation analysis of PIV images. *Applied Scientific Research* 49, 191–215. [doi:10.1007/BF00384623](https://doi.org/10.1007/BF00384623)
- Lee J. S. (1980). Digital Image Enhancement and Noise Filtering by Use of Local Statistics. *IEEE Transactions on Pattern Analysis and Machine Intelligence* PAMI-2, 165-168. [doi:10.1109/TPAMI.1980.4766994](https://doi.org/10.1109/TPAMI.1980.4766994)
- Meinhart C. D., Wereley S. T., Santiago J. G. (2000). A PIV Algorithm for Estimating Time-Averaged Velocity Fields. *Journal of Fluids Engineering* 122, 285–289. [doi:10.1115/1.483256](https://doi.org/10.1115/1.483256)
- Merchant M. E. (1945). Mechanics of the Metal Cutting Process. I. Orthogonal Cutting and a Type 2 Chip. *Journal of Applied Physics* 16, 267-275. [doi:10.1063/1.1707586](https://doi.org/10.1063/1.1707586)
- Nicolas A., Zentgraf F., Linne M., Dreizler A., Peterson B. (2023). Assessment and application of wavelet-based optical flow velocimetry (wOFV) to wall-bounded turbulent flows. *Experiments in Fluids* 64, 50. [doi:10.1007/s00348-023-03594-y](https://doi.org/10.1007/s00348-023-03594-y)
- Nobach H., Honkanen M. (2005). Two-dimensional Gaussian regression for sub-pixel displacement estimation in particle image velocimetry or particle position estimation in particle tracking velocimetry. *Experiments in Fluids* 38, 511-515. [doi:10.1007/s00348-005-0942-3](https://doi.org/10.1007/s00348-005-0942-3)
- Raffel M., Willert C. E., Scarano F., Kähler C. J., Wereley S. T., Kompenhans J. (2018). Particle Image Velocimetry. 3rd edition. *Springer*. [doi:10.1007/978-3-319-68852-7](https://doi.org/10.1007/978-3-319-68852-7)
- Savitzky A., Golay M. J. E. (1964). Smoothing and Differentiation of Data by Simplified Least Squares Procedures. *Analytical Chemistry* 36, 1627-1639. [doi:10.1021/ac60214a047](https://doi.org/10.1021/ac60214a047)
- Scarano F. (2002). Iterative image deformation methods in PIV. *Measurement Science and Technology* 13, R1-R19. [doi:10.1088/0957-0233/13/1/201](https://doi.org/10.1088/0957-0233/13/1/201)
- Schmidt B. E., Sutton J. A. (2019). High-resolution velocimetry from tracer particle fields using a wavelet-based optical flow method. *Experiments in Fluids* 60, 37. [doi:10.1007/s00348-019-2685-6](https://doi.org/10.1007/s00348-019-2685-6)
- Schmidt B. E., Sutton J. A. (2020). Improvements in the accuracy of wavelet-based optical flow velocimetry (wOFV) using an efficient and physically based implementation of velocity regularization. *Experiments in Fluids* 61, 32. [doi:10.1007/s00348-019-2869-0](https://doi.org/10.1007/s00348-019-2869-0)
- Schrijer F. F. J., Scarano F. (2008). Effect of predictor–corrector filtering on the stability and spatial resolution of iterative PIV interrogation. *Experiments in Fluids* 45, 927-941. [doi:10.1007/s00348-008-0511-7](https://doi.org/10.1007/s00348-008-0511-7)
- Shavit U., Lowe R. J., Steinbuck J. V. (2007). Intensity Capping: a simple method to improve cross-correlation PIV results. *Experiments in Fluids* 42, 225-240. [doi:10.1007/s00348-006-0233-7](https://doi.org/10.1007/s00348-006-0233-7)
- Soloff S. M., Adrian R. J., Liu Z. C. (1997). Distortion compensation for generalized stereoscopic particle image velocimetry. *Measurement Science and Technology* 8, 1441-1454. [doi:10.1088/0957-0233/8/12/008](https://doi.org/10.1088/0957-0233/8/12/008)
- Unser M. (1999). Splines: a perfect fit for signal and image processing. *IEEE Signal Processing Magazine* 16, 22-38. [doi:10.1109/79.799930](https://doi.org/10.1109/79.799930)
- Welford B. P. (1962). Note on a Method for Calculating Corrected Sums of Squares and Products. *Technometrics* 4, 419-420. [doi:10.1080/00401706.1962.10490022](https://doi.org/10.1080/00401706.1962.10490022)
- Wereley S. T., Meinhart C. D. (2001). Second-order accurate particle image velocimetry. *Experiments in Fluids* 31, 258-268. [doi:10.1007/s003480100281](https://doi.org/10.1007/s003480100281)
- Westerweel J., Scarano F. (2005). Universal outlier detection for PIV data. *Experiments in Fluids* 39, 1096-1100. [doi:10.1007/s00348-005-0016-6](https://doi.org/10.1007/s00348-005-0016-6)
- Wieneke B. (2015). PIV uncertainty quantification from correlation statistics. *Measurement Science and Technology* 26, 074002. [doi:10.1088/0957-0233/26/7/074002](https://doi.org/10.1088/0957-0233/26/7/074002)
- Willert C. E., Gharib M. (1991). Digital particle image velocimetry. *Experiments in Fluids* 10, 181–193. [doi:10.1007/BF00190388](https://doi.org/10.1007/BF00190388)
- Zhou J., Adrian R. J., Balachandar S., Kendall T. M. (1999). Mechanisms for generating coherent packets of hairpin vortices in channel flow. *Journal of Fluid Mechanics* 387, 353-396. [doi:10.1017/S002211209900467X](https://doi.org/10.1017/S002211209900467X)
- Zuiderveld K. (1994). Contrast limited adaptive histogram equalization. In: Heckbert P. S. (ed.), *Graphics Gems IV*, Academic Press, 474-485.
