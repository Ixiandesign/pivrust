"""Analyse the images of the validation with OpenPIV-python and write the fields for pivrust-validation.

    uv run --no-project --with openpiv==0.27.1 --with imagecodecs python openpiv_fields.py DATA RESULTS

DATA is the folder that pivrust-validation downloads to (run it once before). OpenPIV is GPL software; this script calls it
and contains none of it.
"""

import pathlib
import sys

import imageio.v3 as iio
import numpy as np
from openpiv import windef


def analyse(first, second, windows, steps):
    settings = windef.PIVSettings()
    settings.windowsizes = windows
    settings.overlap = tuple(w - s for w, s in zip(windows, steps))
    settings.num_iterations = len(windows)
    settings.correlation_method = "linear"
    settings.deformation_method = "symmetric"
    settings.interpolation_order = 3
    settings.min_max_u_disp = settings.min_max_v_disp = (-60, 60)
    settings.sig2noise_validate = False
    settings.replace_vectors = True
    x, y, u, v, _ = windef.first_pass(first, second, settings)
    grid = np.zeros_like(u, dtype=bool)
    from openpiv import filters, validation

    flags = validation.typical_validation(u, v, np.ones_like(u), settings)
    u, v = filters.replace_outliers(u, v, flags, method="localmean", max_iter=4, kernel_size=2)
    u, v = np.ma.masked_array(u, grid), np.ma.masked_array(v, grid)
    for k in range(1, len(windows)):
        x, y, u, v, _, flags = windef.multipass_img_deform(first, second, k, x, y, u, v, settings)
    u, v = np.array(np.ma.filled(u, np.nan), float), np.array(np.ma.filled(v, np.nan), float)
    u[flags.astype(bool)] = np.nan
    v[flags.astype(bool)] = np.nan
    return x, y, u, v


def write(path, x, y, u, v):
    path.parent.mkdir(parents=True, exist_ok=True)
    with open(path, "w", newline="\n") as out:
        out.write("# pivrust vector field; length=px; velocity=px/pair\nx,y,u,v\n")
        for a, b, c, d in zip(x.ravel(), y.ravel(), u.ravel(), v.ravel()):
            out.write(f"{a:.1f},{b:.1f},{c:.4f},{d:.4f}\n" if np.isfinite(c) else f"{a:.1f},{b:.1f},,\n")


def main():
    data, results = map(pathlib.Path, sys.argv[1:3])

    def image(path):
        pixels = iio.imread(path).astype(np.float64)
        return pixels if pixels.ndim == 2 else pixels[:, :, 0]

    usual = (64, 32, 32), (32, 16, 16)
    jobs = [("case_f", data / "challenge/4th_PIV-Challenge_Case_F/F_{:05}.tif", (1, 2), usual)]
    jobs.append(("a4", data / "challenge/A4/A4001_{}.tif", ("a", "b"), ((64, 32, 16), (32, 16, 8))))
    for case in range(1, 9):
        windows = ((64, 32, 24), (32, 16, 12)) if case != 2 else ((128, 64, 32, 24), (32, 32, 16, 12))
        jobs.append((f"vsj_{case:02}", str(data / f"vsj/piv{case:02}_{{}}.bmp"), (1, 2), windows))
    for series, folder in (("F001", "MS_images_F001"), ("F005", "MS_Images_F005")):
        for k in range(10, 60):
            name = str(data / f"jet/Unsteady_Inviscid_core/{folder}/B{{:05}}.tif")
            jobs.append((f"jet_{series}_{k:05}", name, (k, k + 1), usual))
    for name, pattern, pair, (windows, steps) in jobs:
        first, second = (image(str(pattern).format(k)) for k in pair)
        if name == "a4":
            first, second = first[:1600, 900:], second[:1600, 900:]
        x, y, u, v = analyse(first, second, windows, steps)
        x = x + (900 if name == "a4" else 0)
        write(results / f"{name}.csv", x, y, u, v)
        print(name, u.shape, f"{np.isfinite(u).mean():.3f}", flush=True)


if __name__ == "__main__":
    main()
