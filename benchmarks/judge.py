"""Compare the fields of all programs with the truth.

    python judge.py DATA RESULTS [--places]

Every program is judged in the same way, on the vectors that it delivers, those that it replaced included, at least one last window
away from the border of the image:

  wrong   share of vectors that are missing or off by 1 px or more
  rms     root mean square of the error [px] of the others
  error   root mean square of all errors, where an error counts as 1 px at most and a missing vector as 1 px

Errors are lengths of the difference between two vectors, or its known component if only one is known. Programs differ in where a
vector belongs: midway between the two positions of the particle, or at one of them. The place that suits the program best counts.
The settings of a program are chosen on every other pair (or on every other tile of 128 px where there is one pair only), and
judged on the rest.
"""

import collections
import json
import pathlib
import sys
import zipfile

import numpy as np
import scipy.io
from scipy.ndimage import binary_dilation, map_coordinates

HALVES = [(200, 1, 2.7), (100, 1, 1.8), (55, 3, 1.6), (40, 3, 2.1), (30, 3, 1.9), (20, 5, 1.7), (14, 5, 1.8), (12, 7, 1.6), (10, 7, 1.5)]
ANGLE = 10 * np.pi / 9 * 0.004


def load(path):
    if path.suffix == ".mat":
        f = scipy.io.loadmat(path)
        x, y, u, v = (np.asarray(f[k], float) for k in "xyuv")
    else:
        f = np.load(path)
        x, y, u, v = (np.squeeze(np.asarray(f[k], float)) for k in "xyuv")
        # either one place per vector, or the columns and rows of a grid
        if x.shape != u.shape:
            x, y = np.meshgrid(x, y)
            u, v = u.reshape(x.shape), v.reshape(x.shape)
    return x, y, u, v


def dense(values, x, y, start=0.0, step=1.0):
    """A field on a regular grid read at any place, linearly; NaN outside."""
    return map_coordinates(values, [(y - start) / step, (x - start) / step], order=1, mode="constant", cval=np.nan)


class Truth:
    """The displacement of the particle that is at x, y midway between the two images."""

    def __init__(self, data, case, about):
        self.data, self.case, self.names = data, case, about["names"]
        self.kept = {}

    def __call__(self, k, x, y, u, v):
        case, name = self.case, self.names[k]
        if case.startswith("cai"):
            if k not in self.kept:
                raw = np.fromfile(self.data / "cai" / case[4:] / f"{name}_flow.flo", np.float32, offset=12)
                flow = raw.reshape(256, 256, 2).astype(float)
                # strips without particles or flow fill up some images; a window that reaches into one is not judged
                flow[binary_dilation((flow == 0).all(axis=2), np.ones((3, 3)), iterations=8)] = np.nan
                self.kept[k] = flow
            flow = self.kept[k]
            return dense(flow[..., 0], x, y), dense(flow[..., 1], x, y)
        if case == "disc":
            good = np.isfinite(u)
            best = None
            for w in (ANGLE, -ANGLE):
                # the centre that fits best, without the vectors that are far off
                x0, y0 = np.median((x - v / w)[good]), np.median((y + u / w)[good])
                near = good & (np.hypot(u + w * (y - y0), v - w * (x - x0)) < 1)
                if near.sum() > 10:
                    x0, y0 = np.mean((x - v / w)[near]), np.mean((y + u / w)[near])
                found = np.mean(np.minimum(np.hypot(u + w * (y - y0), v - w * (x - x0))[good], 1) ** 2)
                if best is None or found < best[0]:
                    best = found, -w * (y - y0), w * (x - x0)
            return best[1:]
        if case.startswith("waves"):
            # the first pixel of the cut image is number 900; the first of four blocks has no noise, the next two have
            blocks = (0, 400) if case == "waves" else (400, 1200)
            start, sign, wave = 99.0, -1.0, np.full(x.shape, np.nan)
            for half, count, amplitude in HALVES:
                for _ in range(count):
                    here = (x >= start) & (x < start + half)
                    wave[here] = sign * amplitude * np.sin(np.pi * (x[here] - start) / half)
                    start, sign = start + half, -sign
            block = (y % 400 >= 32) & (y % 400 <= 367) & (y >= blocks[0]) & (y < blocks[1])
            return None, np.where(block, wave, np.nan)
        if case == "standard":
            if "grid" not in self.kept:
                lines = (self.data / "vsj/vel.dat").read_text().splitlines()
                numbers = np.array([[float(n) for n in l.split()] for l in lines if l.strip() and not l.startswith(";")])
                grid = np.full((2, 32, 32), np.nan)
                i, j = (numbers[:, 0].astype(int) - 4) // 8, 31 - (numbers[:, 1].astype(int) - 4) // 8
                grid[0, j, i], grid[1, j, i] = numbers[:, 2], -numbers[:, 3]
                self.kept["grid"] = grid / 30
            grid = self.kept["grid"] / (3 if name == "03" else 1)
            return dense(grid[0], x, y, 4, 8), dense(grid[1], x, y, 4, 8)
        if case.startswith("jet"):
            if k not in self.kept:
                text = self.jet(case[4:], name).splitlines()
                at = next(n for n, l in enumerate(text) if l.startswith("ZONE"))
                rows = np.array([[float(n) for n in l.split()[:6]] for l in text[at + 1 :] if l.strip() and l.strip()[0] in "-0123456789."])
                xs, ys = np.unique(rows[:, 0]) - 1, np.unique(rows[:, 1]) - 1
                u_, v_ = (np.where(rows[:, 5] > 0, rows[:, n], np.nan).reshape(len(ys), len(xs)) for n in (2, 3))
                if rows[0, 1] > rows[-1, 1]:
                    u_, v_ = u_[::-1], v_[::-1]
                self.kept[k] = xs, ys, u_, v_
            xs, ys, u_, v_ = self.kept[k]
            place = [(y - ys[0]) / (ys[1] - ys[0]), (x - xs[0]) / (xs[1] - xs[0])]
            tu, tv = (map_coordinates(c, place, order=1, mode="constant", cval=np.nan) for c in (u_, v_))
            # the light sheet ends at 408 px
            tu[x > 392] = np.nan
            return tu, np.where(np.isnan(tu), np.nan, tv)
        if case.startswith("noise"):
            return None, np.full(x.shape, -0.0076 * int(name))
        raise ValueError(case)

    def jet(self, series, name):
        folder = self.data / "jet/Unsteady_Inviscid_core" / f"HDR_data_{series}"
        return (folder / f"{name}.dat").read_text()


def errors(field, truth, k, shape, margin, place):
    x, y, u, v = field
    inside = (x >= margin) & (x <= shape[1] - 1 - margin) & (y >= margin) & (y <= shape[0] - 1 - margin)
    x, y, u, v = (c[inside] for c in (x, y, u, v))
    missing = ~(np.isfinite(u) & np.isfinite(v))
    # half a displacement of a wild vector would leave the image
    du, dv = (np.clip(np.where(missing, 0, c), -40, 40) / 2 * place for c in (u, v))
    tu, tv = truth(k, x + du, y + dv, np.where(missing, np.nan, u), np.where(missing, np.nan, v))
    known = np.isfinite(tv)
    off = np.hypot(0 if tu is None else u - tu, v - tv)
    off[missing] = np.inf
    return x[known], y[known], off[known]


def summary(off):
    if not len(off):
        return None
    right = off < 1
    return {
        "error": float(np.sqrt(np.mean(np.minimum(off, 1) ** 2))),
        "wrong": float(1 - right.mean()),
        "rms": float(np.sqrt(np.mean(off[right] ** 2))) if right.any() else None,
        "vectors": int(len(off)),
    }


TRUTHS = {}


def judge(data, case, about, folder):
    files = sorted(folder.iterdir())
    if len(files) != len(about["names"]):
        return None
    truth = TRUTHS.setdefault(case, Truth(data, case, about))
    shape, margin = (about["height"], about["width"]), about["windows"][-1] - 1
    fields = [load(f) for f in files]
    best = None
    for place in (0, 1, -1):
        halves = [[], []]
        for k, field in enumerate(fields):
            x, y, off = errors(field, truth, k, shape, margin, place)
            if case.startswith("standard"):
                # seven kinds of flow, so half of the places of each
                part = np.round((x + y) / 32).astype(int) % 2 == 0
                halves[0].append(off[part])
                halves[1].append(off[~part])
            elif len(files) == 1:
                tile = ((x // 128) + (y // 128)) % 2 == 0
                halves[0].append(off[tile])
                halves[1].append(off[~tile])
            else:
                halves[k % 2].append(off)
        found = {"choice": summary(np.concatenate(halves[0])), "result": summary(np.concatenate(halves[1])), "all": summary(np.concatenate(sum(halves, []))), "place": place}
        if best is None or found["all"]["error"] < best["all"]["error"]:
            best = found
    return best


def cutoff(folder):
    """Length of the waves [px] that come out at 90 % of their height, from the part of the images without noise."""
    (file,) = folder.iterdir()
    x, y, u, v = load(file)
    lengths, response, start, sign = [], [], 99.0, -1.0
    rows = (y >= 32) & (y <= 367) & np.isfinite(v)
    for half, count, amplitude in HALVES:
        seen = true = 0.0
        for _ in range(count):
            for column in np.unique(x[(x >= start) & (x < start + half)]):
                wave = sign * np.sin(np.pi * (column - start) / half)
                # weighted by the wave itself, so that places where it is near zero hardly count
                seen += np.mean(v[rows & (x == column)]) * wave
                true += amplitude * wave**2
            start, sign = start + half, -sign
        lengths.append(2 * half)
        response.append(seen / true)
    for k in range(1, len(lengths)):
        if response[k] < 0.9 <= response[k - 1]:
            part = (response[k - 1] - 0.9) / (response[k - 1] - response[k])
            return lengths[k - 1] + part * (lengths[k] - lengths[k - 1]), response
    return None, response


class Wall:
    """Profiles over the distance from the wall, against the mean velocity and Reynolds stresses of the particles themselves."""

    def __init__(self, data, kind):
        self.truth = scipy.io.loadmat(data / f"channel/ground_truth/{kind}/direct_stats.mat", squeeze_me=True)
        self.unit = float(self.truth["u_tau"]) * float(self.truth["dt"]) / float(self.truth["mm_per_pixel"])

    def rows(self, y):
        """The distances from the wall [px], which is the lower border of the images, and which of them every vector has."""
        rows, at = np.unique(np.round(2048 - 0.5 - y, 2), return_inverse=True)
        return rows, at.reshape(y.shape)

    def compare(self, rows, found):
        truth, stress = self.truth, self.truth["stress_plus"]
        plus = rows * float(truth["mm_per_pixel"]) / float(truth["delta_nu"])
        true = {"U": truth["U_plus"][:, 0], "uu": stress[:, 0, 0], "vv": stress[:, 1, 1], "uv": stress[:, 0, 1]}
        # from a whole last window off the wall to near the centre
        here = (plus > 30) & (plus < 950)
        result = {"y_plus": plus.tolist()}
        for name, values in found.items():
            values = values / (self.unit if name == "U" else self.unit**2)
            result[name] = values.tolist()
            want = np.interp(plus[here], truth["y_plus"], true[name])
            result[name + "_ratio"] = float(np.sum(values[here] * want) / np.sum(want**2))
            result[name + "_rms"] = float(np.sqrt(np.mean((values[here] - want) ** 2) / np.mean(want**2)))
            near = (plus > 5) & (plus <= 30)
            want = np.interp(plus[near], truth["y_plus"], true[name])
            result[name + "_near"] = float(np.sqrt(np.mean((values[near] - want) ** 2) / np.mean(want**2)))
        return result


def channel(data, kind, folder, count):
    """The statistics of all fields. v is positive away from the wall."""
    wall, files = Wall(data, kind), sorted(folder.iterdir())
    # fluidimage leaves out vectors, and with them some rows of some fields
    sums = collections.defaultdict(lambda: np.zeros(6))
    if len(files) != count:
        return None
    for f in files:
        x, y, u, v = load(f)
        rows, at = wall.rows(y)
        good = np.isfinite(u) & np.isfinite(v)
        terms = (np.ones_like(u), u, -v, u * u, v * v, -u * v)
        found = np.array([np.bincount(at[good], value[good], len(rows)) for value in terms])
        for row, one in zip(rows, found.T):
            sums[row] += one
    rows = np.array(sorted(sums))
    total = np.array([sums[r] for r in rows]).T
    n, u, v, uu, vv, uv = total[0], *(total[1:] / np.maximum(total[0], 1))
    return wall.compare(rows, {"U": u, "uu": uu - u * u, "vv": vv - v * v, "uv": uv - u * v})


def ensemble(data, kind, folder):
    """What correlating all pairs together gives: one mean field, with the stresses if the program finds them."""
    (file,) = folder.iterdir()
    x, y, u, _ = load(file)
    wall = Wall(data, kind)
    rows, at = wall.rows(y)
    more = np.load(file) if file.suffix == ".npz" else {}
    fields = {"U": u, **{n: np.asarray(more[n], float).reshape(u.shape) for n in ("uu", "vv", "uv") if n in more}}
    mean = lambda c: np.array([np.nanmean(c[at == r]) if np.isfinite(c[at == r]).any() else np.nan for r in range(len(rows))])
    return wall.compare(rows, {n: mean(c) * (-1 if n == "uv" else 1) for n, c in fields.items()})


def places(data, cases, results):
    """Whether the places that the programs report agree with the images: the shift of all places that leaves the smallest error."""
    import scipy.optimize

    case = "cai_SQG"
    truth = Truth(data, case, cases[case])
    for program in sorted((results / "fields").iterdir()):
        for setting in sorted(program.iterdir())[:3]:
            fields = [load(f) for f in sorted((setting / case).iterdir())]
            for place in (0, 1):
                def cost(shift):
                    moved = [(x + shift[0], y + shift[1], u, v) for x, y, u, v in fields]
                    all_ = np.concatenate([errors(f, truth, k, (256, 256), 20, place)[2] for k, f in enumerate(moved)])
                    return np.sqrt(np.mean(np.minimum(all_, 1) ** 2))
                found = scipy.optimize.minimize(cost, [0, 0], method="Nelder-Mead", options={"xatol": 0.01, "fatol": 1e-5, "initial_simplex": [[-1, -1], [1, -1], [0, 1.4]]})
                print(f"{program.name:12} {setting.name:28} place {place}: shift {found.x.round(2)} error {cost([0, 0]):.4f} -> {found.fun:.4f}")


def main():
    data, results = map(pathlib.Path, sys.argv[1:3])
    cases = json.loads((data / "bench/cases.json").read_text())
    if "--places" in sys.argv:
        return places(data, cases, results)
    target = results / "accuracy.json"
    scores = json.loads(target.read_text()) if target.exists() and "--again" not in sys.argv else {}
    for program in sorted((results / "fields").iterdir()):
        for setting in sorted(program.iterdir()):
            for folder in sorted(setting.iterdir()):
                case = folder.name
                for view in {"waves": ["waves", "waves_noisy"]}.get(case, [case]):
                    key = f"{program.name}|{setting.name}|{view}"
                    if key in scores:
                        continue
                    if case.startswith("channel"):
                        found = channel(data, case[8:], folder, len(cases[case]["names"]))
                    else:
                        found = judge(data, view, cases[case], folder)
                        if found and view == "waves":
                            found["cutoff"], found["response"] = cutoff(folder)
                    if found:
                        scores[key] = found
                target.write_text(json.dumps(scores, indent=1))
    together = {}
    for folder in sorted((results / "ensemble").glob("*/*/*")):
        if any(folder.iterdir()):
            program, setting, case = folder.parts[-3:]
            together[f"{program}|{setting}|{case}"] = ensemble(data, case[8:], folder)
    (results / "ensemble.json").write_text(json.dumps(together, indent=1))
    table = collections.defaultdict(dict)
    for key, s in scores.items():
        program, setting, case = key.split("|")
        table[case][program, setting] = s
    for case, rows in table.items():
        print(f"\n{case}")
        if case.startswith("channel"):
            for (program, setting), s in sorted(rows.items()):
                print(f"  {program:12} {setting:32}", *(f"{n} {s[n + '_ratio']:.3f} +- {s[n + '_rms']:.3f} near {s[n + '_near']:.3f}" for n in ("U", "uu", "vv", "uv")))
            continue
        for (program, setting), s in sorted(rows.items(), key=lambda r: r[1]["all"]["error"]):
            a = s["all"]
            print(f"  {program:12} {setting:32} error {a['error']:.4f}  wrong {100 * a['wrong']:6.2f} %  rms {a['rms'] or 0:.4f}  n {a['vectors']}  place {s['place']}", f"cut-off {s['cutoff'] or np.nan:.1f} px" if "cutoff" in s else "")
    print("\nall pairs correlated together")
    for key, s in together.items():
        print(f"  {key:44}", *(f"{n} {s[n + '_ratio']:.3f} +- {s[n + '_rms']:.3f} near {s[n + '_near']:.3f}" for n in ("U", "uu", "vv", "uv") if n in s))


if __name__ == "__main__":
    main()
