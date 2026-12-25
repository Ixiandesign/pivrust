"""fluidimage 0.5.5, its Work classes called directly.

Its correlation on graphics cards ("cufft") does not run: it uses `np.float`, which NumPy 1.24 removed, and with NumPy 1.23 its compiled
functions fail on Windows, on the processor too.
"""

import os

# fluidimage refuses to run its own parallel way without this. The processes that are started later inherit it.
os.environ["OMP_NUM_THREADS"] = "1"

import common
import numpy as np

# its default parameters
SETTINGS = {"default": {}}


def analyse(case, setting):
    from fluidimage.data_objects.piv import ArrayCouple
    from fluidimage.piv import Work

    p = Work.create_default_params()
    # it halves the windows from pass to pass
    sizes = sorted(set(case.windows), reverse=True)
    p.piv0.shape_crop_im0 = sizes[0]
    p.piv0.grid.overlap = 0.5
    p.multipass.number = len(sizes)
    work = Work(params=p)

    def run(a, b):
        found = work.calcul(ArrayCouple(names=("a", "b"), arrays=(a.astype(np.float32), b.astype(np.float32))))
        last = getattr(found, f"piv{len(sizes) - 1}")
        x, y = np.asarray(last.xs, float) - 0.5, np.asarray(last.ys, float) - 0.5
        return x, y, np.asarray(last.deltaxs, float), np.asarray(last.deltays, float)

    return run


def series(case, setting, threads, count):
    return common.spread(analyse, case, setting, count, threads)


if __name__ == "__main__":
    common.main("fluidimage", SETTINGS, analyse, series, [("default", n) for n in (1, 2, 16)], skip=[(16, "4 MP")])
