# /// script
# requires-python = ">=3.11"
# dependencies = ["numpy", "scipy"]
# ///
"""Open the files that `pivrust` writes with independent readers and compare them with the CSV.

Usage: uv run scripts/check_formats.py FOLDER, where FOLDER holds field.csv, .npz, .mat, .nc and .vtk of one field.
"""

import csv
import sys
from pathlib import Path

import numpy as np
from scipy.io import loadmat, netcdf_file

folder = Path(sys.argv[1])
rows = list(csv.DictReader(line for line in open(folder / "field.csv", encoding="utf-8") if not line.startswith("#")))
x = np.unique([float(r["x"]) for r in rows])
shape = (len(rows) // len(x), len(x))
want = {name: np.array([float(r[name]) for r in rows]).reshape(shape) for name in ("u", "v", "correlation", "uncertainty_u")}


def check(label, read):
    for name, values in want.items():
        assert np.allclose(np.asarray(read(name)).reshape(shape), values, rtol=1e-6, atol=0, equal_nan=True), (label, name)
    print(f"{label}: {', '.join(want)} agree with the CSV")


with np.load(folder / "field.npz") as npz:
    check("NumPy", lambda name: npz[name])
mat = loadmat(folder / "field.mat")
assert mat["velocity_unit"][0]
check("MATLAB (read by SciPy)", lambda name: mat[name])
with netcdf_file(folder / "field.nc", mmap=False) as nc:
    assert nc.variables["u"].units
    check("NetCDF (read by SciPy)", lambda name: nc.variables[name][:].copy())

vtk = (folder / "field.vtk").read_bytes()


def scalars(name):
    start = vtk.index(f"SCALARS {name} double 1\nLOOKUP_TABLE default\n".encode())
    start = vtk.index(b"default\n", start) + len(b"default\n")
    return np.frombuffer(vtk, ">f8", shape[0] * shape[1], start)


check("VTK (layout of the legacy format)", scalars)
