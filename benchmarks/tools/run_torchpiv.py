"""TorchPIV 0.1.18, its functions called as its class OfflinePIV does, without its reading of files."""

import contextlib
import io

import common
import numpy as np

# its two ways to move the windows between passes
SETTINGS = {"CWS": "CWS", "DWS": "DWS"}


def analyse(case, setting, device="cuda"):
    import torch
    from torchPIV import PIVbackend as lib

    device = torch.device(device)
    kind = SETTINGS[setting]
    # it halves the windows from pass to pass
    sizes = sorted(set(case.windows), reverse=True)
    steps = [lib.IterModMap.functions[kind](case.shape, w, w // 2, device) for w in sizes[1:]]

    def work(a, b):
        a, b = (torch.tensor(i, dtype=torch.uint8).to(device) for i in common.to_eight_bits((a, b)))
        with contextlib.redirect_stdout(io.StringIO()):
            u, v, x, y, wrong = lib.extended_search_area_piv(a, b, window_size=sizes[0], overlap=sizes[0] // 2, validate=True)
            for step in steps:
                u, v, x, y, wrong = step(a, b, x, y, u, v, wrong)
            x, y = (np.asarray(c, float) - 0.5 for c in (x, y))
            u, v = np.array(u, float), np.array(v, float)
            filled = u, v
            if wrong is not None:
                u[wrong] = v[wrong] = np.nan
                filled = [lib.fillMissingValues(lib.interpolate_boarders(c)) for c in (u, v)]
        # it gives up on a pair with too many wrong vectors; those that are left still count here
        return (x, y, u, v) if any(f is None for f in filled) else (x, y, *filled)

    return work


def series(case, setting, threads, count):
    import torch

    if threads != "GPU":
        torch.set_num_threads(threads)
    work = analyse(case, setting, "cuda" if threads == "GPU" else "cpu")
    return lambda: [work(*case.pair(k)) for k in common.numbered(case, count)]


if __name__ == "__main__":
    common.main("TorchPIV", SETTINGS, analyse, series, [(s, "GPU") for s in SETTINGS] + [("CWS", 1), ("CWS", 16)])
