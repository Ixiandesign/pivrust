"""The GPU version of OpenPIV that its authors maintain, github.com/ali-sh-96/openpiv-python-gpu at d50d505, with CuPy.

Set OPENPIV_GPU to the folder of the clone.
"""

import os
import sys

import common
import numpy as np

sys.path.append(os.environ["OPENPIV_GPU"])

# repetitions per window size and the rest: the defaults, and its advanced tutorial
SETTINGS = {"default": ((1, 1, 1), {}), "tutorial": ((1, 2, 2), dict(n_fft=2, smooth=True))}


def analyse(case, setting):
    import cupy
    from openpiv_gpu.gpu_process import piv_gpu

    times, options = SETTINGS[setting]
    # it halves the windows from size to size, so the last window is repeated where the case has it twice
    sizes = sorted(set(case.windows), reverse=True)
    times = times[: len(sizes) - 1] + (times[-1] + len(case.windows) - len(sizes),)
    # the number of windows at a time is that of its batching tutorial; the vectors do not depend on it
    process = piv_gpu(case.shape, min(sizes), search_size_iters=times, overlap_ratio=0.5, batch_size=2000, **options)
    x, y = (np.asarray(cupy.asnumpy(c), float) - 0.5 for c in process.coords)

    def work(a, b):
        u, v = process(a.astype(np.float32), b.astype(np.float32))
        return x, y, cupy.asnumpy(u), cupy.asnumpy(v)

    return work


def series(case, setting, threads, count):
    work = analyse(case, setting)
    return lambda: [work(*case.pair(k)) for k in common.numbered(case, count)]


if __name__ == "__main__":
    common.main("OpenPIV-GPU", SETTINGS, analyse, series, [(s, "GPU") for s in SETTINGS])
