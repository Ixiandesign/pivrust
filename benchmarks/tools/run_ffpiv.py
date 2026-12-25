"""ffpiv 0.2.1. It correlates once, without passes, so its window has to be large enough for the largest displacement."""

import common
import numpy as np

# the window
SETTINGS = {f"{size} px": size for size in (64, 32, 16)}


def analyse(case, setting):
    import ffpiv

    size, step = SETTINGS[setting], case.windows[-1] // 2
    window, overlap = (size, size), (size - step, size - step)
    x, y = (np.asarray(c, float) - 0.5 for c in ffpiv.coords(case.shape, window, overlap, center_on_field=True))

    def work(a, b):
        # the fastest of its engines, as its README says
        u, v = ffpiv.piv(a, b, window_size=window, overlap=overlap, engine="numba")
        return *np.meshgrid(x, y), u, v

    return work


def series(case, setting, threads, count):
    import numba

    numba.set_num_threads(threads)
    work = analyse(case, setting)
    return lambda: [work(*case.pair(k)) for k in common.numbered(case, count)]


if __name__ == "__main__":
    common.main("ffpiv", SETTINGS, analyse, series, [(s, n) for s in ("32 px", "16 px") for n in (1, 16)])
