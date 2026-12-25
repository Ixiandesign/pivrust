"""PaIRS-UniNa 0.2.12, its C library called as in its example scripts, with the levels of its Process tab."""

import common
import numpy as np

# interpolation of the images and of the velocity, repetitions, weighting, its half width, and iterations with adaptive windows, for the
# levels of its Process_Tab.py. With several threads "adaptive" does not always give the same vectors again.
SETTINGS = {
    "fast": (1, 1, 1, 0, 0, 0),
    "standard": (53, 52, 2, 0, 0, 0),
    "advanced": (57, 53, 2, 2, 0, 0),
    "high resolution": (57, 53, 10, 2, 3, 0),
    "adaptive": (57, 53, 20, 2, 3, 2),
}


def analyse(case, setting, threads=0):
    import PaIRS_UniNa.PaIRS_PIV as lib

    images, velocity, repeats, weights, half, adaptive = SETTINGS[setting]
    n = len(case.windows)
    p = lib.PIV()
    p.DefaultValues()
    i = p.Inp
    i.FlagNumThreads = threads
    i.FlagLog = 0
    sizes = np.array(case.windows, np.intc)
    p.SetVect([sizes, sizes // 2, sizes, sizes // 2])
    i.FlagBordo, i.NIterazioni = 1, repeats + adaptive
    i.IntIniz = i.IntFin = images
    i.FlagInt, i.IntCorr, i.IntVel = 0, 3, velocity
    # normalised median test, second peak, as set there by default
    i.FlagValid, i.SemiDimValid, i.SogliaMed, i.ErroreMed, i.jumpDimValid = 2, 1, 2.0, 0.5, 1
    i.FlagAttivaValSN, i.SogliaSN, i.SogliaFcl = 0, 1.5, 0.2
    i.FlagValidNog, i.SogliaMedia, i.SogliaNumVet, i.SogliaNoise, i.SogliaStd = 0, 0.25, 0.1, 2.0, 3.0
    i.FlagCorrHart, i.FlagSecMax, i.FlagCorrezioneVel, i.InfoSi, i.InfoNo = 0, 1, 1, 1, 0
    i.numInitIt = n + bool(adaptive)
    i.FlagWindowing = 0
    i.FlagDirectCorr = 1
    # one value for each window size, and one more for the adaptive iterations, whose windows shrink from LarMax to LarMin
    vector = lambda value: np.full(n + bool(adaptive), value, np.intc)
    direct, halves = vector(1), vector(half)
    direct[: n - 1] = 0
    if adaptive:
        halves[-1] = 16
    p.SetWindowingVect([vector(-4), vector(weights), vector(weights), halves, direct])
    i.FlagSommaProd, i.flagAdaptive, i.ItAtt = 0, adaptive, -1000
    i.MaxC, i.MinC, i.LarMin, i.LarMax = 0.75, 0.4, 1, 16
    # resolution and time that leave px per pair, as its own interface scales them
    i.RisX = i.RisY = 1.0
    i.dt = 10000.0
    i.ImgH, i.ImgW = case.shape
    real = np.float64 if lib.SizeOfReal() == 8 else np.float32

    class Go(lib.PyFunOutPIV):
        def FunOut(self, a, b, o):
            return 0

    go = Go()
    call = lib.GetPyFunction(go)
    keep = (go, call)

    def work(a, b, keep=keep):
        p.SetImg([np.ascontiguousarray(a, real), np.ascontiguousarray(b, real)])
        p.PIV_Run(call)
        return np.array(p.x) - 0.5, np.array(p.y) - 0.5, np.array(p.u), np.array(p.v)

    return work


def series(case, setting, threads, count):
    workers, each = threads
    return common.spread(analyse, case, setting, count, workers, options=(each,))


if __name__ == "__main__":
    common.main("PaIRS", SETTINGS, analyse, series, [("standard", (1, 1))] + [(s, w) for s in SETTINGS for w in ((1, 16), (16, 1))])
