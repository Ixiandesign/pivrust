"""Write the tables of docs/benchmarks.md and README.md and the charts from RESULTS/accuracy.json and RESULTS/speed.jsonl.

    python report.py RESULTS DOCS
"""

import collections
import json
import math
import pathlib
import sys

PROGRAMS = ["pivrust", "PaIRS", "PIVlab", "PIVTOOLs", "OpenPIV", "OpenPIV-GPU", "TorchPIV", "fluidimage", "ffpiv"]
# families, which count equally in the overall score, and their cases
FAMILIES = {
    "Fine turbulence": {
        "cai_SQG": "Ocean surface turbulence (SQG)",
        "cai_DNS_turbulence": "Two-dimensional turbulence",
        "cai_JHTDB_mhd1024_hd": "Magnetohydrodynamic turbulence",
        "cai_JHTDB_isotropic1024_hd": "Isotropic turbulence",
    },
    "Smoother flows": {
        "cai_JHTDB_channel": "Channel flow",
        "cai_backstep": "Backward-facing step",
        "cai_cylinder": "Wake of a cylinder",
    },
    "Standard images": {"standard": "VSJ standard images 01, 03-08"},
    "Waves": {"waves": "Waves of 400 to 20 px", "waves_noisy": "Waves with noise and lost particles"},
    "Photographs": {"disc": "Rotating disc", "jet_F001": "Air jet, few particles", "jet_F005": "Air jet, many particles"},
    "Uniform motion": {
        "cai_uniform": "Uniform motion",
        **{f"noise_{k}": f"Uniform motion, noise level {k} of 5" for k in range(6)},
    },
}
NAMES = {c: n for family in FAMILIES.values() for c, n in family.items()}
# a larger window always wins where all particles move alike, so there every program keeps to the last window of the others
ALIKE = {"disc", *FAMILIES["Uniform motion"]}
INK, QUIET, GRID, OTHERS = "#191919", "#666666", "#e7e7e7", "#b4b4b4"
COLOURS = {"pivrust": "#257de0", "PaIRS": "#f47230", "PIVlab": "#00b894"}


def allowed(program, setting, case):
    if program != "ffpiv" or case not in ALIKE:
        return True
    return int(setting.split()[0]) <= (16 if case.startswith("cai") else 32)


def flow(setting):
    return setting.startswith("optical flow")


def table(head, rows, right=1):
    line = lambda cells: "| " + " | ".join(cells) + " |"
    return "\n".join([line(head), line(["---"] * right + ["---:"] * (len(head) - right)), *map(line, rows)])


def svg(width, height, parts):
    font = "font-family=\"system-ui, 'Segoe UI', Helvetica, Arial, sans-serif\" font-size=\"12\""
    size = f'viewBox="0 0 {width} {height}" width="{width}" height="{height}"'
    return "\n".join([f'<svg xmlns="http://www.w3.org/2000/svg" {size} {font}>', '<rect width="100%" height="100%" fill="#ffffff"/>', *parts, "</svg>\n"])


def text(x, y, words, anchor="start", fill=INK, more=""):
    return f'<text x="{x:.1f}" y="{y:.1f}" text-anchor="{anchor}" fill="{fill}" {more}>{words}</text>'


def dot(x, y, program):
    colour = COLOURS.get(program, OTHERS)
    return f'<circle cx="{x:.1f}" cy="{y:.1f}" r="{5 if program in COLOURS else 4}" fill="{colour}" stroke="#ffffff" stroke-width="1.5"><title>{program}</title></circle>'


def legend(x, y, others="other programs"):
    parts = []
    for name, wide in (("pivrust", 70), ("PaIRS", 62), ("PIVlab", 66), (others, 0)):
        parts += [dot(x, y - 4, name), text(x + 10, y, name)]
        x += wide
    return parts


def ticks(low, high):
    steps = [m * 10.0**e for e in range(-3, 6) for m in (1, 2, 5)]
    return [t for t in steps if low <= t <= high]


def dots(rows, label):
    """One row per name with a dot per program on a logarithmic scale."""
    left, right, top, pitch, width = 250, 620, 46, 24, 640
    values = [v for _, row in rows for v in row.values()]
    low, high = min(values) / 1.15, max(values) * 1.15
    at = lambda v: left + (right - left) * math.log(v / low) / math.log(high / low)
    height = top + pitch * len(rows) + 44
    bottom = height - 42
    parts = legend(left, 20)
    for t in ticks(low, high):
        parts += [f'<line x1="{at(t):.1f}" x2="{at(t):.1f}" y1="{top - 12}" y2="{bottom}" stroke="{GRID}"/>', text(at(t), bottom + 16, f"{t:g}", "middle", QUIET)]
    parts.append(text((left + right) / 2, height - 8, label, "middle"))
    for k, (name, row) in enumerate(rows):
        y = top + pitch * k
        parts.append(text(left - 14, y + 4, name, "end"))
        # the programs with a colour of their own lie on top
        for program in sorted(row, key=lambda p: (p in COLOURS, p == "pivrust")):
            parts.append(dot(at(row[program]), y, program))
    return svg(width, height, parts)


def cloud(points, across, up):
    """Time and error of every setting; `points` holds program, setting, time, error."""
    left, right, top, bottom, width, height = 58, 620, 44, 372, 640, 420
    range_ = lambda values: (min(values) / 1.25, max(values) * 1.25)
    (x0, x1), (y0, y1) = range_([p[2] for p in points]), range_([p[3] for p in points])
    ax = lambda v: left + (right - left) * math.log(v / x0) / math.log(x1 / x0)
    ay = lambda v: bottom - (bottom - top) * math.log(v / y0) / math.log(y1 / y0)
    parts = legend(left, 20)
    for t in ticks(x0, x1):
        parts += [f'<line x1="{ax(t):.1f}" x2="{ax(t):.1f}" y1="{top}" y2="{bottom}" stroke="{GRID}"/>', text(ax(t), bottom + 16, f"{t:g}", "middle", QUIET)]
    for t in [1, 1.2, 1.5, 2, 2.5, 3, 4, 5]:
        if y0 <= t <= y1:
            parts += [f'<line x1="{left}" x2="{right}" y1="{ay(t):.1f}" y2="{ay(t):.1f}" stroke="{GRID}"/>', text(left - 8, ay(t) + 4, f"{t:g}", "end", QUIET)]
    parts += [text((left + right) / 2, height - 8, across, "middle"), text(0, 0, up, "middle", INK, f'transform="translate(16 {(top + bottom) / 2}) rotate(-90)"')]
    placed = []
    for program, setting, x, y in sorted(points, key=lambda p: (p[0] in COLOURS, p[0] == "pivrust")):
        parts.append(dot(ax(x), ay(y), program))
    for program, setting, x, y in sorted(points, key=lambda p: (p[0] != "pivrust", p[0] not in COLOURS, p[3])):
        name = setting if program in COLOURS else program
        wide = 6.1 * len(name)
        spots = [(ax(x) + 9, ay(y) + 4, "start"), (ax(x) - 9, ay(y) + 4, "end"), (ax(x), ay(y) - 9, "middle"), (ax(x), ay(y) + 18, "middle")]
        for px, py, anchor in spots:
            start = px - {"start": 0, "end": wide, "middle": wide / 2}[anchor]
            box = (start, py - 10, start + wide, py + 3)
            free = all(box[2] < b[0] or box[0] > b[2] or box[3] < b[1] or box[1] > b[3] for b in placed)
            clear = all(not (box[0] - 5 < ax(q[2]) < box[2] + 5 and box[1] - 4 < ay(q[3]) < box[3] + 4) for q in points)
            if free and clear and box[0] > left and box[2] < right + 14 and box[1] > top - 14:
                placed.append(box)
                parts.append(text(px, py, name, anchor, QUIET))
                break
    return svg(width, height, parts)


def main():
    results, docs = map(pathlib.Path, sys.argv[1:3])
    scores = json.loads((results / "accuracy.json").read_text())
    by = collections.defaultdict(lambda: collections.defaultdict(dict))
    for key, s in scores.items():
        program, setting, case = key.split("|")
        by[case][program][setting] = s
    out = {}

    # every program at its best for each case: chosen on one half, judged on the other
    rows, chart, wins, chosen, summary = [], [], [], [], []
    ratio = collections.defaultdict(dict)
    for family, cases in FAMILIES.items():
        rows.append([f"**{family}**"] + [""] * (len(PROGRAMS) + 2))
        errors = collections.defaultdict(list)
        for case, name in cases.items():
            usable = {(p, s): r for p, t in by[case].items() for s, r in t.items() if allowed(p, s, case)}
            row, other = {}, {}
            for (program, setting), r in usable.items():
                into = other if flow(setting) else row
                if program not in into or r["choice"]["error"] < usable[program, into[program][1]]["choice"]["error"]:
                    into[program] = r["result"]["error"], setting
            least = min(v for v, _ in row.values())
            wins.append((case, sorted((v, p, s) for p, (v, s) in row.items()), sorted((v, p, s) for p, (v, s) in other.items())))
            # differences of 2 % mean nothing here
            show = lambda v: f"**{v:.3f}**" if v <= 1.02 * least else f"{v:.3f}"
            rows.append([name] + [show(row[p][0]) if p in row else "" for p in PROGRAMS] + [f"{other[p][0]:.3f}" if p in other else "" for p in ("pivrust", "PIVlab")])
            chosen.append([name] + [row[p][1] if p in row else "" for p in PROGRAMS])
            chart.append((name, {p: v for p, (v, _) in row.items()}))
            for program, (v, _) in row.items():
                errors[program].append(v)
            first = min(r["all"]["error"] for (_, s), r in usable.items() if not flow(s))
            for key, r in usable.items():
                if not flow(key[1]):
                    ratio[key][case] = r["all"]["error"] / first
        # the family in one line: geometric means, against the best other program that ran on all of its cases
        mean = {p: math.exp(sum(map(math.log, v)) / len(v)) for p, v in errors.items() if len(v) == len(cases)}
        rival = min((p for p in mean if p != "pivrust"), key=mean.get)
        more = mean["pivrust"] / mean[rival] - 1
        verdict = "level" if 1 / 1.02 <= 1 + more <= 1.02 else f"{abs(100 * more):.0f} % {'larger' if more > 0 else 'smaller'}"
        summary.append([family, str(len(cases)), f"{mean['pivrust']:.3f}", f"{rival}, {mean[rival]:.3f}", verdict])
    out["summary"] = table(["Images", "Kinds", "pivrust [px]", "Best other program [px]", "Error of pivrust"], summary)
    out["accuracy"] = table(["Error [px]"] + PROGRAMS + ["Optical flow, pivrust", "Optical flow, PIVlab"], rows)
    (docs / "charts/bench_accuracy.svg").write_text(dots(chart, "error [px], each program at its best setting"), encoding="utf8", newline="\n")

    out["chosen"] = table(["Images"] + PROGRAMS, chosen, 1 + len(PROGRAMS))
    tried = collections.Counter(p for p, _ in {(p, s) for case in NAMES for p, t in by[case].items() for s in t})
    print("settings:", dict(tried))

    # one setting for everything: how many times the smallest error, the families counting equally
    overall = {}
    for key, cases in ratio.items():
        if set(cases) != set(NAMES):
            continue
        logs = [sum(math.log(cases[c]) for c in family) / len(family) for family in FAMILIES.values()]
        overall[key] = math.exp(sum(logs) / len(logs)), [math.exp(l) for l in logs]
    ranked = sorted(overall, key=lambda k: overall[k][0])
    out["overall"] = table(
        ["Program", "Setting", "Overall", *FAMILIES],
        [[p, s, f"**{overall[p, s][0]:.2f}**", *(f"{f:.2f}" for f in overall[p, s][1])] for p, s in ranked],
        2,
    )

    # time
    speed = [json.loads(line) for line in (results / "speed.jsonl").read_text().splitlines()] if (results / "speed.jsonl").exists() else []
    time = {}
    for s in speed:
        threads = s["threads"]
        cores = threads if threads == "GPU" else math.prod(threads) if isinstance(threads, list) else threads
        time[s["program"], s["setting"], s["images"], json.dumps(threads)] = 1000 * sorted(s["seconds"])[len(s["seconds"]) // 2] / s["pairs"], cores
    fastest = {}
    for (program, setting, images, threads), (ms, cores) in time.items():
        # more threads can take longer than one, so one competes, too
        for kind in ["GPU"] if cores == "GPU" else ["one", "all"] if cores == 1 else ["all"]:
            key = program, setting, images, kind
            if key not in fastest or ms < fastest[key][0]:
                fastest[key] = ms, threads
    lines = []
    for program, setting in sorted({k[:2] for k in fastest}, key=lambda k: (PROGRAMS.index(k[0]), fastest.get((*k, "1 MP", "all"), fastest.get((*k, "1 MP", "GPU"), (0,)))[0])):
        found = [fastest.get((program, setting, i, k), (None,))[0] for i in ("1 MP", "4 MP") for k in ("one", "all", "GPU")]
        if any(found):
            lines.append([program, setting, *found])
    # the shortest time of each column in bold, with what comes within 2 %
    least = [min((line[c] for line in lines if line[c]), default=0) for c in range(2, 8)]
    show = lambda ms, first: "" if ms is None else f"**{ms:.0f}**" if ms <= 1.02 * first else f"{ms:.0f}"
    lines = [line[:2] + [show(*c) for c in zip(line[2:], least)] for line in lines]
    out["speed"] = table(["Program", "Setting", "1 MP, one thread", "1 MP, processor", "1 MP, GPU", "4 MP, one thread", "4 MP, processor", "4 MP, GPU"], lines, 2)
    out["threads"] = json.dumps({" ".join(map(str, k)): round(v[0], 1) for k, v in time.items()}, indent=1)
    points = []
    for (program, setting), (score, _) in overall.items():
        best = [(fastest[program, setting, "1 MP", kind][0], kind) for kind in ("all", "GPU") if (program, setting, "1 MP", kind) in fastest]
        if best:
            ms, kind = min(best)
            points.append((program + " (GPU)" if kind == "GPU" and "GPU" not in program else program, setting, ms, score))
    if points:
        (docs / "charts/bench_speed.svg").write_text(cloud(points, "time per pair of 1 megapixel [ms]", "error, times the smallest"), encoding="utf8", newline="\n")

    lines = [[p, s, i, str(json.loads(t)), f"{ms:.0f}"] for (p, s, i, t), (ms, _) in time.items() if i == "256 px"]
    out["flow"] = table(["Program", "Setting", "Images", "Threads", "Time per pair [ms]"], lines, 4)
    # every setting that was measured with one thread and with more
    ways = collections.defaultdict(dict)
    for (p, s, i, t), (ms, cores) in time.items():
        if cores != "GPU" and i != "256 px" and cores != 1 or (p, s, i, "all") in fastest and cores == 1:
            ways[p, s, t.strip("[]").replace(", ", " × ") if cores != 1 else "1"][i] = ms
    alone = {k[:2] for k in ways if k[2] == "1"}
    scale = [[*k, *(f"{ways[k][i]:.0f}" if i in ways[k] else "" for i in ("1 MP", "4 MP"))] for k in sorted(ways, key=lambda k: PROGRAMS.index(k[0])) if k[:2] in alone]
    out["scaling"] = table(["Program", "Setting", "Threads", "1 MP [ms]", "4 MP [ms]"], scale, 3)

    # the turbulent channel
    rows = []
    for program in PROGRAMS:
        for setting in by["channel_clean"].get(program, {}):
            a, b = by["channel_clean"][program][setting], by["channel_noisy"].get(program, {}).get(setting)
            rows.append([program, setting, *(f"{a[n + '_ratio']:.3f}" for n in ("U", "uu", "vv", "uv")), *(f"{b[n + '_ratio']:.3f}" if b else "" for n in ("U", "uu", "vv", "uv"))])
    out["channel"] = table(["Program", "Setting", *(f"{q}, {k}" for k in ("clean", "noisy") for q in ("U", "uu", "vv", "uv"))], rows, 2)

    together = json.loads((results / "ensemble.json").read_text())
    rows = []
    for key in dict.fromkeys(k.rsplit("|", 1)[0] for k in together):
        cell = lambda s, n: f"{s[n + '_ratio']:.3f}" if s and n + "_ratio" in s else ""
        pair = [together.get(f"{key}|channel_{k}") for k in ("clean", "noisy")]
        rows.append([*key.split("|"), *(cell(s, n) for s in pair for n in ("U", "uu", "vv", "uv"))])
    out["ensemble"] = table(["Program", "Setting", *(f"{q}, {k}" for k in ("clean", "noisy") for q in ("U", "uu", "vv", "uv"))], rows, 2)

    (results / "tables.md").write_text("\n\n".join(f"## {k}\n\n{v}" for k, v in out.items()), encoding="utf8")
    for page in (docs / "benchmarks.md", docs.parent / "README.md"):
        if not page.exists():
            continue
        words = page.read_text(encoding="utf8")
        for name in out:
            start, end = f"<!-- {name} -->\n", f"\n<!-- /{name} -->"
            if start in words:
                a, b = words.index(start) + len(start), words.index(end)
                words = words[:a] + out[name] + words[b:]
        page.write_text(words, encoding="utf8", newline="\n")
    print("pivrust against the best other program, each at its best:")
    for case, row, other in wins:
        mine = next((v, s) for v, p, s in row if p == "pivrust")
        v, p, s = next(r for r in row if r[1] != "pivrust")
        verdict = "wins" if mine[0] < v / 1.02 else "level" if mine[0] <= 1.02 * v else "LOSES"
        more = "; optical flow " + ", ".join(f"{p} {v:.4f}" for v, p, _ in other) if other else ""
        print(f"  {verdict:6} {NAMES[case]:40} {mine[0]:.4f} ({mine[1]})  against {v:.4f} ({p}, {s}){more}")


if __name__ == "__main__":
    main()
