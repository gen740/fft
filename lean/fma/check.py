"""Compile the FMA proofs in a fresh directory with Lean's standard library only."""
from pathlib import Path
from tempfile import TemporaryDirectory
import os
import subprocess
import sys

ROOT = Path(__file__).resolve().parent
MODULES = ("Split", "Butterfly", "Rotation", "Merge", "Count", "Recursive")
ALLOWED = {"propext", "Classical.choice", "Quot.sound"}


def main():
    pin = (ROOT.parent / "lean-toolchain").read_text().strip()
    with TemporaryDirectory() as build:
        env = dict(os.environ, LEAN_PATH=build, ELAN_TOOLCHAIN=pin)
        version = subprocess.check_output(["lean", "--version"], env=env, text=True)
        print(version.strip(), flush=True)
        if not version.startswith("Lean (version " + pin.split(":v")[-1] + ","):
            sys.exit("expected " + pin)
        for name in MODULES:
            file = name + ".lean"
            target = Path(build) / (name + ".olean")
            print("checking", file, flush=True)
            run = subprocess.run(
                ["lean", "-j1", "-DwarningAsError=true", "-o", str(target), file],
                cwd=ROOT, env=env, text=True, stdout=subprocess.PIPE, stderr=subprocess.STDOUT,
            )
            print(run.stdout, end="", flush=True)
            if run.returncode or "sorry" in run.stdout:
                sys.exit("proof failed in " + file)
            reports = [line for line in run.stdout.splitlines() if "depends on axioms:" in line]
            if not reports:
                sys.exit("missing axiom report for " + file)
            for line in reports:
                axioms = line.split("depends on axioms: ", 1)[1].strip("[]").split(", ")
                if not set(axioms) <= ALLOWED:
                    sys.exit("unexpected axioms in " + file)


if __name__ == "__main__":
    main()
