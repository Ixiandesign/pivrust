"""OpenPIV-python 0.27.1 with its compiled backend, `openpiv[rust]`, which gives the same vectors in less time."""

import os

import common
import numpy as np

# the defaults of its window deformation
SETTINGS = {"default": {}}


def options(case, setting):
    from openpiv import windef

    windows = case.windows
    s = windef.PIVSettings()
    s.windowsizes, s.overlap, s.num_iterations = tuple(windows), tuple(w // 2 for w in windows), len(windows)
    s.min_max_u_disp = s.min_max_v_disp = (-40, 40)
    for name, value in SETTINGS[setting].items():
        setattr(s, name, value)
    return s


def analyse(case, setting):
    from openpiv import windef

    s = options(case, setting)

    def work(a, b):
        # the driver returns y and v upwards from the bottom of the image
        x, y, u, v, flags = windef.simple_multipass(a.astype(np.float32), b.astype(np.float32), s)
        return x - 0.5, case.shape[0] - 0.5 - y, u, -v

    return work


def limit(threads):
    os.environ["RAYON_NUM_THREADS"] = str(threads)


def series(case, setting, threads, count):
    # processes for image pairs, as its Multiprocesser does, which also divides the threads among them
    workers, each = threads
    return common.spread(analyse, case, setting, count, workers, start=limit, args=(each,))


if __name__ == "__main__":
    common.main("OpenPIV", SETTINGS, analyse, series, [("default", w) for w in ((1, 1), (1, 16), (16, 1))])
