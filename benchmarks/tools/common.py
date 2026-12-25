"""What the runners of all Python programs share: reading the cases, saving fields, and measuring time.

    python run_NAME.py fields BENCH RESULTS [CASE...]
    python run_NAME.py speed BENCH RESULTS [CASE...]

BENCH is the folder that prepare.py writes. Every program gets the same image pairs and window sizes. A field is saved as x, y in px
from the centre of the first pixel, with y down, and u, v in px per pair, with NaN where the program gives no vector. Many programs
count from the edge of the first pixel instead; the runners take half a pixel off their places, which `judge.py --places` confirms.
"""

import json
import multiprocessing
import os
import pathlib
import sys
import time

import numpy as np
from PIL import Image


class Case:
    def __init__(self, folder, name, about):
        self.name, self.folder = name, folder / name
        self.windows, self.names = about["windows"], about["names"]
        self.shape = about["height"], about["width"]

    def files(self, k):
        return tuple(self.folder / f"B{k + 1:05}_{end}.tif" for end in "AB")

    def pair(self, k):
        return tuple(np.asarray(Image.open(f)) for f in self.files(k))


def cases(bench, chosen=()):
    bench = pathlib.Path(bench)
    about = json.loads((bench / "cases.json").read_text())
    return [Case(bench, name, about[name]) for name in (chosen or [n for n in about if not n.startswith(("speed", "channel"))])]


def save(results, program, setting, case, k, x, y, u, v):
    folder = pathlib.Path(results) / "fields" / program / setting / case.name
    folder.mkdir(parents=True, exist_ok=True)
    np.savez(folder / f"{k + 1:05}.npz", **{n: np.asarray(a, np.float32) for n, a in dict(x=x, y=y, u=u, v=v).items()})


def to_eight_bits(pair):
    """For programs that take 256 grey levels only."""
    if pair[0].dtype == np.uint8:
        return pair
    top = max(p.max() for p in pair)
    return tuple(np.round(255.0 * p / top).astype(np.uint8) for p in pair)


# what the time is measured with: name, case, pairs. QUICK=1 only tries whether everything runs.
QUICK = bool(os.environ.get("QUICK"))
SPEED = [("1 MP", "speed_1mp"), ("4 MP", "channel_clean")]
# 48 pairs can be shared evenly among 2, 3, 4, 6, 8, 12 or 16 processes; with one thread fewer do
PAIRS, PAIRS_ONE = (4, 2) if QUICK else (48, 12)


def runs(first):
    """How often to measure, from the time of the first run, which does not count: once if that alone takes more than a minute."""
    return 1 if QUICK or first > 60 else 3


def main(program, settings, analyse, series=None, speed=None, skip=()):
    """`analyse(case, setting)` returns a function of two images that returns x, y, u, v. `series(case, setting, threads, count)` returns
    a function without arguments that analyses the first `count` pairs from their files, and `speed` lists the settings and the numbers of
    threads to measure. `skip` names those of them that need more memory than there is, as (threads, images)."""
    what, bench, results, *chosen = sys.argv[1:]
    only = os.environ.get("ONLY")
    if what == "fields":
        for setting in settings:
            if only and setting not in only.split(";"):
                continue
            for case in cases(bench, chosen):
                start = time.perf_counter()
                try:
                    work = analyse(case, setting)
                    for k in range(len(case.names)):
                        save(results, program, setting, case, k, *work(*case.pair(k)))
                except Exception as error:  # a program that fails on a case is a result, too
                    print(program, setting, case.name, "FAILED", repr(error)[:300], flush=True)
                    continue
                print(f"{program} {setting} {case.name} {len(case.names)} pairs {time.perf_counter() - start:.1f} s", flush=True)
        return
    for setting, threads in speed:
        if only and setting not in only.split(";"):
            continue
        for label, name in SPEED:
            if (threads, label) in skip:
                continue
            (case,) = cases(bench, [name])
            count = PAIRS_ONE if threads in (1, (1, 1)) else PAIRS
            work = series(case, setting, threads, count)
            start = time.perf_counter()
            work()
            times = []
            for _ in range(runs(time.perf_counter() - start)):
                start = time.perf_counter()
                work()
                times.append(time.perf_counter() - start)
            getattr(work, "close", lambda: None)()
            record(results, program, setting, label, threads, count, times)


def record(results, program, setting, label, threads, count, times):
    line = {"program": program, "setting": setting, "images": label, "threads": threads, "pairs": count, "seconds": times}
    folder = pathlib.Path(results)
    folder.mkdir(parents=True, exist_ok=True)
    with open(folder / "speed.jsonl", "a") as out:
        out.write(json.dumps(line) + "\n")
    print(f"{program} {setting} {label} {threads} threads: {1000 * sorted(times)[len(times) // 2] / count:.1f} ms per pair", flush=True)


KEPT = {}


def one(job):
    """Analyse one pair from its files in a process of its own, which prepares the program only once."""
    analyse, folder, about, setting, k, options = job
    key = about["name"], setting, options
    if key not in KEPT:
        case = object.__new__(Case)
        case.__dict__.update(about, folder=folder)
        KEPT[key] = case, analyse(case, setting, *options)
    case, work = KEPT[key]
    work(*case.pair(k))


def prepare(ready, start, args, job):
    """Every process analyses a pair before any time is measured."""
    if start:
        start(*args)
    one(job)
    ready.wait()


def spread(analyse, case, setting, count, workers, options=(), start=None, args=()):
    """A function that analyses `count` pairs with as many processes as `workers`."""
    about = {k: v for k, v in case.__dict__.items() if k != "folder"}
    jobs = [(analyse, case.folder, about, setting, k, options) for k in numbered(case, count)]
    context = multiprocessing.get_context("spawn")
    pool = context.Pool(workers, prepare, (context.Barrier(workers), start, args, jobs[0]))

    def work():
        pool.map(one, jobs, 1)

    work.close = pool.terminate
    return work


def numbered(case, count):
    """`count` pairs; a case with fewer is gone through again."""
    return [k % len(case.names) for k in range(count)]
