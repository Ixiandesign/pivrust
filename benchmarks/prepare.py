"""Lay out the image pairs of every dataset in the same way for all programs.

    python prepare.py DATA

DATA is the folder that pivrust-validation, fetch_cai.py, fetch_channel.py and make_robustness.m fill. Written are
DATA/bench/CASE/B00001_A.tif, B00001_B.tif, ... with the grey levels as published, and DATA/bench/cases.json with the windows.
"""

import json
import pathlib
import sys

import numpy as np
from PIL import Image

# the same windows for every program; the vectors are half a window apart in every pass
USUAL, SMALL = [64, 32, 32], [64, 32, 16]


def main():
    data = pathlib.Path(sys.argv[1])
    bench = data / "bench"
    cases = {}

    def pixels(path):
        image = Image.open(path)
        # some files carry a palette of plain grey levels
        return np.asarray(image.convert("L") if image.mode in ("P", "RGB") else image)

    def add(case, windows, pairs, cut=None):
        folder = bench / case
        folder.mkdir(parents=True, exist_ok=True)
        names = []
        for k, (name, *files) in enumerate(pairs, 1):
            for end, file in zip("AB", files):
                target = folder / f"B{k:05}_{end}.tif"
                if not target.exists():
                    image = pixels(file)
                    Image.fromarray(image[cut] if cut else image).save(target)
            names.append(name)
        shape = pixels(folder / "B00001_A.tif").shape
        cases[case] = {"windows": windows, "names": names, "height": shape[0], "width": shape[1]}
        print(case, len(names), "pairs of", shape[1], "x", shape[0], pixels(folder / "B00001_A.tif").dtype, windows)

    for kind in sorted(p.name for p in (data / "cai").iterdir()):
        flows = sorted((data / "cai" / kind).glob("*_flow.flo"))
        stem = [str(f).replace("_flow.flo", "") for f in flows]
        add(f"cai_{kind}", SMALL, [(pathlib.Path(s).name, s + "_img1.tif", s + "_img2.tif") for s in stem])
    disc = data / "challenge/4th_PIV-Challenge_Case_F"
    add("disc", USUAL, [("disc", disc / "F_00001.tif", disc / "F_00002.tif")])
    waves = data / "challenge/A4"
    add("waves", SMALL, [("A4", waves / "A4001_a.tif", waves / "A4001_b.tif")], np.s_[:1600, 900:])
    standard = [(f"{k:02}", data / f"vsj/piv{k:02}_1.bmp", data / f"vsj/piv{k:02}_2.bmp") for k in range(1, 9) if k != 2]
    add("standard", USUAL, standard)
    for series, folder in (("F001", "MS_images_F001"), ("F005", "MS_Images_F005")):
        folder = data / "jet/Unsteady_Inviscid_core" / folder
        add(f"jet_{series}", USUAL, [(f"B{k:05}", folder / f"B{k:05}.tif", folder / f"B{k + 1:05}.tif") for k in range(10, 60)])
    made = sorted((data / "robustness").glob("*_A.jpg"))
    for quality in range(6):
        these = [p for p in made if p.name.startswith(f"{quality:02}__")]
        add(f"noise_{quality}", USUAL, [(p.name[4:9], p, p.with_name(p.name.replace("_A", "_B"))) for p in these])
    for kind, windows in (("clean", SMALL), ("noisy", USUAL)):
        firsts = sorted((data / f"channel/planar_{kind}").glob("*_A.tif"))
        add(f"channel_{kind}", windows, [(p.name[:6], p, p.with_name(p.name.replace("_A", "_B"))) for p in firsts])
    # for measuring time at 1 megapixel, with other particles in every pair
    clean = sorted((data / "channel/planar_clean").glob("*_A.tif"))[:80]
    add("speed_1mp", USUAL, [(p.name[:6], p, p.with_name(p.name.replace("_A", "_B"))) for p in clean], np.s_[:1024, :1024])
    (bench / "cases.json").write_text(json.dumps(cases, indent=1))


if __name__ == "__main__":
    main()
