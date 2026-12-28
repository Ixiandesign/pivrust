# 2. What to build, and what not to

Date: 2026-12-23. Status: accepted. Everything marked "build" or "keep" is in version 0.1.0.

Tools reviewed: PIVlab 3.14 (MATLAB, MIT), OpenPIV-python 0.25 (GPL), PIVTOOLs (GPL), FluidImage (BSD), JPIV, Prana
(GPL), ffpiv (AGPL), TorchPIV (MIT). Commercial packages (DaVis, DynamicStudio, Insight 4G, PIVview) were not surveyed
systematically. PaIRS and OpenPIV-Python-GPU were added later, with the [benchmarks](../benchmarks.md). [Page 4](0004-benchmarks.md) covers what they led to.

"Imported code" is the code that existed before this repository.

| Feature | Where it exists | In the imported code | Decision |
|---|---|---|---|
| Multi-pass FFT correlation with window deformation | all | no | build |
| Integer window offset | OpenPIV, Prana | no | build (deformation "none") |
| Symmetric (second-order) offset | PIVlab, OpenPIV | no | build, always on |
| Circular and zero-padded correlation | PIVlab, OpenPIV | circular, for suggestions only | build |
| Repeated correlation (Hart 2000) | PIVlab | for suggestions only | build |
| Robust phase correlation (Eckstein 2009) | Prana | no | build |
| Ensemble correlation (Meinhart 2000) | PIVlab, PIVTOOLs, JPIV | no | build |
| Auto-correlation suppression | PIVlab | no | build |
| 3-point Gauss, 2-D Gauss, centroid, parabola peak fits | PIVlab, OpenPIV | no | build |
| Image interpolation: linear, cubic B-spline, sinc | PIVlab, DaVis | cubic spline | build |
| Wavelet optical flow | PIVlab | **yes** | keep, compute its data files |
| CLAHE, high-pass, intensity cap, Wiener, stretch, background | PIVlab | CLAHE, stretch | build the rest |
| Masks and region of interest | all | machining only | build |
| Global, deviation, normalised-median, correlation, peak-ratio checks | all | partly | build |
| Try the second correlation peak | PIVlab, OpenPIV | no | build |
| Fill gaps, smooth (Garcia 2010) | PIVlab | **yes** | keep |
| Uncertainty from correlation statistics (Wieneke 2015) | DaVis, PIVlab | no | build |
| Vorticity, divergence, strain, Q, swirling strength | all | partly | build |
| Mean, Reynolds stresses, turbulent kinetic energy | PIVlab, PIVTOOLs | partly | build |
| Profiles, circulation, flow rate, streamlines | PIVlab | partly | build |
| Scale and time calibration, image rectification | PIVlab, PIVTOOLs | no | build |
| CSV, Tecplot, VTK, MAT, NPZ, NetCDF export | PIVlab, OpenPIV | no | build |
| Synthetic images | PIVlab, JPIV | no | build |
| Suggested settings | PIVlab | **yes** | keep |
| Shear-zone and slip-line analysis for metal cutting | none | **yes** | keep as `machining` |
| Stereo PIV | PIVlab 4 beta, PIVTOOLs, OpenPIV | no | later version, see [decision 3](0003-pivtools.md) |
| Tomographic PIV, particle tracking | OpenPIV, Prana | no | out of scope |
| Camera and laser control | PIVlab | no | out of scope |
| GPU, neural networks | TorchPIV, OpenPIV | no | out of scope; the CPU engine is fast enough |
