"""Run fresh plans and matched timing rounds, alternating layout order."""

import csv
import subprocess
import sys
from pathlib import Path
from random import Random

root = Path(__file__).resolve().parents[3]
build = Path(sys.argv[1]).resolve()
dest = Path(sys.argv[2])
dest.mkdir()
with (root / "bridge/native/any/fixed_modes/plans.csv").open() as f:
    tiles = {
        (int(r["n"]), r["layout"]): (r["code"], r["plan"])
        for r in csv.DictReader(f)
        if r["method"] == "selected"
    }
with (dest / "rows.csv").open("w") as rows, (dest / "plans.csv").open("w") as plans:
    print("n,tile,layout,seed,round,slot,method,loops,ns,rel_l2", file=rows)
    print("n,fftw,layout,seed,mode,setup_ms", file=plans)
    for i, seed in enumerate([713503, 915144, 189437]):
        sizes = [1 << m for m in range(5, 14)]
        if i:
            Random(seed).shuffle(sizes)
        for j, n in enumerate(sizes):
            layouts = ["interleaved", "split"]
            if (i + j) % 2:
                layouts.reverse()
            for layout in layouts:
                mode, tag = tiles[n, layout]
                if n == 1024:
                    mode, tag = "0", "tile16px8x8"
                result = subprocess.run(
                    [
                        build / f"x{n}",
                        layout,
                        str(seed),
                        "21",
                        str(2097152 // n),
                        mode,
                        tag,
                    ],
                    check=False,
                    capture_output=True,
                    text=True,
                )
                if result.returncode:
                    print(n, layout, result.stderr, flush=True)
                    result.check_returncode()
                for line in result.stdout.splitlines():
                    print(n, tag, line, sep=",", file=rows)
                for line in result.stderr.splitlines():
                    print(n, line, sep=",", file=plans)
                rows.flush()
                plans.flush()
                print(n, layout, seed, flush=True)
