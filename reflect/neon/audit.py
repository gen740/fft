"""Check straight-line arithmetic in the executable used for timings."""

import csv
import subprocess
import sys
from collections import Counter
from pathlib import Path

if not __debug__:
    raise SystemExit("Enable assertions")
lines = subprocess.check_output(["otool", "-tvV", sys.argv[1]], text=True).splitlines()
print("symbol,instructions,add_sub_vectors,fma_vectors,scalar_gates")
n = int(sys.argv[2]) if len(sys.argv) > 2 else 1024
names = [f"reflect{n}", f"reflect{n}_split"]
if len(sys.argv) == 2:
    names.append("initial1024")
with (Path(__file__).resolve().parents[1] / "reference.csv").open() as f:
    row = next(
        r
        for r in csv.DictReader(f)
        if int(r["n"]) == n and r["kind"] == "complex" and r["policy"] == "short"
    )
for name in names:
    count = Counter()
    for line in lines[lines.index("_" + name + ":") + 1 :]:
        opcode = line.split()[1]
        count[opcode] += 1
        if opcode == "ret":
            break
    assert count["ret"] == 1
    assert set(count) <= {
        "ldp",
        "ldr",
        "fneg.2d",
        "fmla.2d",
        "mov.16b",
        "mov.d",
        "eor.16b",
        "add",
        "ext.16b",
        "adrp",
        "stp",
        "str",
        "sub",
        "fsub.2d",
        "fmls.2d",
        "fadd.2d",
        "ret",
        "ld1.d",
        "st1.d",
        "ld1",
        "st1",
    }, count
    adds = count["fadd.2d"] + count["fsub.2d"]
    fmas = count["fmla.2d"] + count["fmls.2d"]
    assert (adds * 2, fmas * 2) == (int(row["add"]), int(row["fma"]))
    print(name, count.total(), adds, fmas, 2 * (adds + fmas), sep=",")
