# /// script
# requires-python = ">=3.11"
# dependencies = ["numpy", "scipy", "vtk"]
# ///
"""Open the files that `pivrust` writes with independent readers and compare them with the CSV.

Usage: uv run scripts/check_formats.py FOLDER, where FOLDER holds field.csv, .npz, .mat, .nc, .vtk and .dat of one field.
"""

import csv
import sys
from pathlib import Path

import numpy as np
from scipy.io import loadmat, netcdf_file
from vtkmodules.util.numpy_support import vtk_to_numpy
from vtkmodules.vtkCommonDataModel import vtkMultiBlockDataSet
from vtkmodules.vtkIOGeometry import vtkTecplotReader
from vtkmodules.vtkIOLegacy import vtkDataSetReader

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


def points(reader, file):
    """The values at the grid points as the readers of VTK, which ParaView uses, see them."""
    reader.SetFileName(str(file))
    reader.Update()
    output = reader.GetOutput()
    if isinstance(output, vtkMultiBlockDataSet):
        output = output.GetBlock(0)
    data = output.GetPointData()
    names = [data.GetArrayName(k) for k in range(data.GetNumberOfArrays())]
    # Tecplot has the unit in the name
    return lambda name: vtk_to_numpy(data.GetArray(next(n for n in names if n.split(" ")[0] == name)))


reader = vtkDataSetReader()
reader.ReadAllScalarsOn()
check("VTK (read by VTK)", points(reader, folder / "field.vtk"))
# in Tecplot files missing values are 0, which the status tells apart
want = {name: np.nan_to_num(values) for name, values in want.items()}
check("Tecplot (read by VTK)", points(vtkTecplotReader(), folder / "field.dat"))
