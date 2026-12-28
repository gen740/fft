"""Validate and compare all three processes for each power of two."""

import csv
import sys
from collections import defaultdict
from pathlib import Path
from statistics import median

if not __debug__:
    raise SystemExit("Enable assertions")
root = Path(sys.argv[1])
modes = ["estimate", "measure", "patient", "exhaustive"]
methods = ["reflect", "bridge", "tile", *modes]
trials = defaultdict(lambda: defaultdict(dict))
tiles = {}
errors = defaultdict(float)
with (root / "rows.csv").open() as f:
    for r in csv.DictReader(f):
        n, layout = int(r["n"]), r["layout"]
        key = n, layout
        seed = int(r["seed"])
        row = trials[key][seed, int(r["round"])]
        method = r["method"]
        assert int(r["loops"]) * n == 2097152 and method not in row
        assert float(r["ns"]) > 0 and 0 <= float(r["rel_l2"]) < 1e-12
        row[method] = float(r["ns"])
        errors[key, method] = max(errors[key, method], float(r["rel_l2"]))
        assert tiles.setdefault(key, r["tile"]) == r["tile"]
assert trials.keys() == {
    (1 << m, l) for m in range(5, 14) for l in ["interleaved", "split"]
}
with (root / "summary.csv").open("w") as f:
    writer = csv.writer(f, lineterminator="\n")
    writer.writerow(
        [
            "n",
            "layout",
            "tile",
            "mode",
            "reflect_ns",
            "bridge_ns",
            "tile_ns",
            "fftw_ns",
            "bridge_over_reflect",
            "tile_over_reflect",
            "fftw_over_reflect",
            "reflect_wins_fft_rounds",
            "reflect_wins_fft_processes",
            "max_rel_l2",
        ]
    )
    for key, d in sorted(trials.items()):
        seeds = {s for s, _ in d}
        assert len(seeds) == 3 and set(d) == {(s, i) for s in seeds for i in range(21)}
        assert all(set(a) == set(methods) for a in d.values())
        times = {m: median(a[m] for a in d.values()) for m in methods}
        best = min(modes, key=times.get)
        other = ["bridge", "tile", best]
        ratios = [median(a[m] / a["reflect"] for a in d.values()) for m in other]
        wins = sum(a[best] > a["reflect"] for a in d.values())
        # Reselect the fastest FFTW mode within each process as a robustness check.
        runs = 0
        for seed in seeds:
            sample = [a for (s, _), a in d.items() if s == seed]
            winner = min(modes, key=lambda m: median(a[m] for a in sample))
            runs += median(a[winner] / a["reflect"] for a in sample) > 1
        writer.writerow(
            [
                *key,
                tiles[key],
                best,
                *[round(times[m], 4) for m in ["reflect", *other]],
                *[round(t, 5) for t in ratios],
                wins,
                runs,
                errors[key, "reflect"],
            ]
        )
