"""Summarize frozen trials. Compare paired rounds and independent process medians."""

import csv
import sys
from collections import defaultdict
from pathlib import Path
from statistics import median

if not __debug__:
    raise SystemExit("Enable assertions")
root = Path(sys.argv[1])
modes = ["estimate", "measure", "patient", "exhaustive"]
data = defaultdict(lambda: defaultdict(dict))
errors = defaultdict(float)
with (root / "rows.csv").open() as f:
    for row in csv.DictReader(f):
        kind = row["layout"]
        key = int(row["seed"]), int(row["round"])
        name = row["method"]
        assert name not in data[kind][key] and int(row["loops"]) == 2048
        t = float(row["ns"])
        assert t > 0 and 0 <= float(row["rel_l2"]) < 1e-12
        data[kind][key][name] = t
        errors[kind, name] = max(errors[kind, name], float(row["rel_l2"]))
assert set(data) == {"interleaved", "split"}
with (root / "summary.csv").open("w") as f, (root / "processes.csv").open("w") as h:
    w = csv.writer(f, lineterminator="\n")
    u = csv.writer(h, lineterminator="\n")
    w.writerow(
        [
            "layout",
            "method",
            "median_ns",
            "paired_over_reflect",
            "reflect_faster_rounds",
            "reflect_faster_runs",
            "min_run_ratio",
            "max_run_ratio",
            "max_rel_l2",
        ]
    )
    u.writerow(["layout", "seed", "method", "median_ns", "paired_over_reflect"])
    for layout, d in data.items():
        names = ["reflect", "bridge", "bridge_tile", "fast_tile"] + modes
        if layout == "interleaved":
            names.append("initial")
        seeds = sorted({seed for seed, _ in d})
        assert len(seeds) == 8 and set(d) == {(s, i) for s in seeds for i in range(21)}
        assert all(set(x) == set(names) for x in d.values())

        def times(name, seed=None, d=d):
            return [a[name] for (s, i), a in d.items() if seed is None or seed == s]

        def ratios(name, seed=None, d=d):
            return [
                a[name] / a["reflect"]
                for (s, i), a in d.items()
                if seed is None or seed == s
            ]

        for name in names:
            runs = []
            for s in seeds:
                r = median(ratios(name, s))
                u.writerow(
                    [layout, s, name, round(median(times(name, s)), 4), round(r, 6)]
                )
                runs.append(r)
            vs = ratios(name)
            w.writerow(
                [
                    layout,
                    name,
                    round(median(times(name)), 4),
                    round(median(vs), 6),
                    sum(r > 1 for r in vs),
                    sum(r > 1 for r in runs),
                    round(min(runs), 6),
                    round(max(runs), 6),
                    errors[layout, name],
                ]
            )
        best = min(modes, key=lambda m: median(times(m)))
        by_run = {s: min(modes, key=lambda m: median(times(m, s))) for s in seeds}
        per = [median(ratios(by_run[s], s)) for s in seeds]
        print(
            layout,
            "best pooled FFTW",
            best,
            "ratios against each run’s best FFTW",
            *[round(v, 4) for v in per],
        )
