"""PIVTOOLs 0.7.0 through its command line, from the settings that its authors published for the turbulent channel."""

import copy
import os
import pathlib
import re
import shutil
import subprocess
import sys
import time

import common
import numpy as np
import scipy.io
import yaml

# how images are read between pixels, and whether displacements are smoothed between passes: in the settings that its authors published for
# the turbulent channel, and in those that the program writes for a new project. All else is the same in both.
SETTINGS = {"published": ("lanczos", False), "default": ("cubic", True)}


def run(case, setting, folder, count, workers, threads, kind="instantaneous"):
    (warp, smooth), windows = SETTINGS[setting], case.windows
    published = "planar_clean" if kind == "instantaneous" else "planar_noisy_ensemble"
    published = pathlib.Path(sys.argv[2]).resolve().parent / f"channel/configs/{published}.yaml"
    c = yaml.safe_load(published.read_text(encoding="utf8"))
    if folder.exists():
        shutil.rmtree(folder)
    folder.mkdir(parents=True)
    c["paths"].update(base_paths=[str(folder / "out")], source_paths=[str(case.folder.resolve())])
    c["images"].update(num_images=count, image_shape=list(case.shape))
    c["processing"].update(omp_threads=threads, dask_workers_per_node=workers, dask_memory_limit=f"{12 // workers}GB")
    c["processing"].update(instantaneous=kind == "instantaneous", ensemble=kind == "ensemble")
    c["batches"]["size"] = 5
    c[f"{kind}_piv"].update(window_size=[[w, w] for w in windows], overlap=[50] * len(windows), runs=[len(windows)])
    c[f"{kind}_piv"]["image_warp_interpolation"] = warp
    if kind == "instantaneous":
        c["instantaneous_piv"]["predictor_smoothing"] = smooth
    else:
        c["ensemble_piv"]["store_planes"] = False
    (folder / "config.yaml").write_text(yaml.safe_dump(c), encoding="utf8")
    program = pathlib.Path(sys.executable).with_name("pivtools-cli.exe" if os.name == "nt" else "pivtools-cli")
    start = time.perf_counter()
    done = subprocess.run([program, kind], cwd=folder, capture_output=True, text=True, encoding="utf8", errors="replace")
    took = time.perf_counter() - start
    (folder / "log.txt").write_text(done.stdout + done.stderr, encoding="utf8")
    if done.returncode:
        raise RuntimeError(done.stderr[-300:])
    return took, len(windows) - 1


def fields(results, folder, case, setting, last):
    files = sorted(p for p in (folder / "out").rglob("*.mat") if re.fullmatch(r"\d+\.mat", p.name))
    read = lambda f, name: np.atleast_1d(scipy.io.loadmat(f, squeeze_me=True, struct_as_record=False)[name])[last]
    grid = read(files[0].parent / "coordinates.mat", "coordinates")
    # its first pixel is number 1
    x, y = np.asarray(grid.x, float) - 1, np.asarray(grid.y, float) - 1
    for f in files:
        found = read(f, "piv_result")
        common.save(results, "PIVTOOLs", setting, case, int(f.stem) - 1, x, y, found.ux, found.uy)
    return len(files)


def main():
    what, bench, results, *chosen = sys.argv[1:]
    work = pathlib.Path(results).resolve() / "pivtools"
    if what == "fields":
        only = os.environ.get("ONLY")
        for setting in SETTINGS:
            if only and setting not in only.split(";"):
                continue
            for case in common.cases(bench, chosen):
                folder = work / re.sub(r"\W+", "_", f"{case.name} {setting}")
                try:
                    took, last = run(case, setting, folder, len(case.names), 4, 4)
                    n = fields(results, folder, case, setting, last)
                    print(f"PIVTOOLs {setting} {case.name} {n} pairs {took:.1f} s", flush=True)
                    shutil.rmtree(folder / "out")
                except Exception as error:
                    print("PIVTOOLs", setting, case.name, "FAILED", repr(error)[:300], flush=True)
        return
    if what == "ensemble":
        for case in common.cases(bench, chosen):
            # its authors' settings for the ensemble end with windows of 8 px that look for the second image in larger ones
            case.windows = [64, 32, 8]
            folder = work / f"ensemble_{case.name}"
            took, last = run(case, "published", folder, len(case.names), 2, 8, "ensemble")
            (file,) = (p for p in (folder / "out").rglob("ensemble_result.mat"))
            grid = scipy.io.loadmat(file.parent / "coordinates.mat", squeeze_me=True, struct_as_record=False)["coordinates"]
            grid = np.atleast_1d(grid)[last]
            found = np.atleast_1d(scipy.io.loadmat(file, squeeze_me=True, struct_as_record=False)["ensemble_result"])[last]
            target = pathlib.Path(results) / "ensemble/PIVTOOLs/published" / case.name
            target.mkdir(parents=True, exist_ok=True)
            keep = {k: getattr(found, n) for k, n in dict(u="ux", v="uy", uu="UU_stress", vv="VV_stress", uv="UV_stress").items()}
            np.savez(target / "00001.npz", x=np.asarray(grid.x, float) - 1, y=np.asarray(grid.y, float) - 1, **keep)
            print(f"PIVTOOLs {case.name} ensemble of {len(case.names)} pairs {took:.1f} s", flush=True)
        return
    # it can only be measured from start to end; the time of more pairs less that of fewer leaves the start out
    only = os.environ.get("ONLY")
    for setting, ways in (("published", [(1, 1), (4, 4)]), ("default", [(4, 4)])):
        for workers, threads in ways if not only or setting in only.split(";") else []:
            for label, name in common.SPEED:
                (case,) = common.cases(bench, [name])
                alone = workers * threads == 1
                few = 4 if alone else 16
                more = common.PAIRS_ONE if alone else common.PAIRS
                if label == "1 MP" and not common.QUICK:
                    # the usual number would take little more time than the start varies by
                    more *= 5
                case = repeated(case, few + more, work / "pairs")

                def once():
                    short, long = (run(case, setting, work / "speed", n, workers, threads)[0] for n in (few, few + more))
                    return long - short

                times = [once() for _ in range(common.runs(once()))]
                common.record(results, "PIVTOOLs", setting, label, [workers, threads], more, times)


def repeated(case, count, folder):
    """The same case with `count` pairs. A case with fewer is gone through again."""
    if folder.exists():
        shutil.rmtree(folder)
    folder.mkdir(parents=True)
    for k in range(count):
        for source, end in zip(case.files(k % len(case.names)), "AB"):
            os.link(source, folder / f"B{k + 1:05}_{end}.tif")
    longer = copy.copy(case)
    longer.folder = folder
    return longer


if __name__ == "__main__":
    main()
