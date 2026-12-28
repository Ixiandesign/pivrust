# Changes

The library, the command line and the app share one version number and follow
[semantic versioning](https://semver.org). Before 1.0, a new minor version may change interfaces.

## 0.1.0 - 2026-12-28

First release: a library, a command line and an app for two-dimensional PIV.

- Multi-pass and ensemble correlation with symmetric window deformation; circular, padded, repeated and robust phase
  correlation; windows of any width and height
- Wavelet optical flow
- Image preparation, masks, regions and correction of images taken at an angle
- Checks that reject wrong vectors and give the reason, gap filling and smoothing
- Uncertainty of each vector from the correlation statistics
- Vorticity, strain, swirl, mean flow, Reynolds stresses, profiles, circulation, streamlines
- CSV, NumPy, MATLAB, VTK, NetCDF, Tecplot, JSON, SVG and PNG files
- Settings suggested from the images, and one settings file for all three programs
- Analysis of shear zones and slip lines in metal cutting
- Validation on open images, next to PIVlab and OpenPIV
- Benchmarks of accuracy and speed against eight other open programs
- For coding agents: a skill, a developer guide with tested code, and JSON output and errors from the command line

Known limits:

- One camera only: no stereo PIV, no volumes, no particle tracking.
- The reported uncertainty covers random error only and is too small for real photographs; see `docs/validation.md`.
- PaIRS is more accurate for fine turbulence and very small structures, and PaIRS and PIVTOOLs are faster at the usual settings; see
  `docs/benchmarks.md`.
- The Windows installer is not signed. There are no ready-made programs for macOS.
