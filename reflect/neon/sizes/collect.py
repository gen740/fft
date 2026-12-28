"""Collect the per-executable validation reports and hash the assembly sources."""

import hashlib
import sys
from pathlib import Path

build = Path(sys.argv[1])
dest = build / "results"
sizes = [1 << m for m in range(5, 14)]
for prefix, output in [("audit", "instructions.csv"), ("check", "checks.csv")]:
    with (dest / output).open("w") as f:
        for n in sizes:
            header, *rows = (build / f"{prefix}{n}").read_text().splitlines()
            if n == sizes[0]:
                print("n," + header, file=f)
            assert len(rows) == 2
            for row in rows:
                print(n, row, sep=",", file=f)
with (dest / "assembly.sha256").open("w") as f:
    for n in sizes:
        path = build / f"r{n}.s"
        print(
            hashlib.sha256(path.read_bytes()).hexdigest(), path.name, sep="  ", file=f
        )
