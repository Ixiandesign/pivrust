"""Fetch the turbulent channel flow of the PIVTOOLs authors: 200 clean and 200 noisy pairs of 4 megapixels and their true statistics.

    python fetch_channel.py DATA

About 3 GB. The images show particles in a direct numerical simulation (doi 10.5258/SOTON/D3981, CC BY 4.0).
"""

import concurrent.futures
import pathlib
import sys
import urllib.request

HOME = "https://huggingface.co/datasets/MTT69/TurbulentChannel/resolve/main"
PAIRS = 200


def fetch(folder, name):
    target = folder / name
    if target.exists():
        return
    target.parent.mkdir(parents=True, exist_ok=True)
    part = target.with_name(target.name + ".part")
    for left in range(4, -1, -1):
        try:
            with urllib.request.urlopen(f"{HOME}/{name}", timeout=120) as answer:
                part.write_bytes(answer.read())
            break
        except OSError:
            if not left:
                raise
    part.replace(target)


def main():
    folder = pathlib.Path(sys.argv[1]) / "channel"
    names = [f"ground_truth/{k}/direct_stats.mat" for k in ("clean", "noisy")]
    names += [f"configs/planar_{k}.yaml" for k in ("clean", "noisy_ensemble")]
    names += [f"planar_{k}/B{i:05}_{e}.tif" for k in ("clean", "noisy") for i in range(1, PAIRS + 1) for e in "AB"]
    with concurrent.futures.ThreadPoolExecutor(8) as pool:
        for k, _ in enumerate(pool.map(lambda n: fetch(folder, n), names), 1):
            if k % 100 == 0:
                print(k, "of", len(names), flush=True)


if __name__ == "__main__":
    main()
