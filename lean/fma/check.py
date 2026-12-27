"""Compile the FMA proofs in a fresh directory with Lean's standard library only."""
import argparse
from pathlib import Path
from tempfile import TemporaryDirectory
import os
import subprocess
import sys

ROOT = Path(__file__).resolve().parent
MODULES = ("Split", "Butterfly", "Rotation", "Merge", "Count", "Recursive", "Reflect",
           "Circuit", "Join", "Assemble", "Witness", "Orientation", "Spectrum",
           "Pruned", "Links", "Eight", "ReflectPorts", "ReflectSpectrum",
           "ReflectMerge", "ReflectSeeds", "EightPorts", "ReflectCircuit", "AllPowers",
           "Indexed")
ALLOWED = {"propext", "Classical.choice", "Quot.sound"}


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--reflect-audit", action="store_true",
                        help="also compare generated graph inventories with Lean")
    args = parser.parse_args()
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
            if name == "Indexed" and not any(
                line.startswith("'ReflectFFT.Full.Circle.indexedDFT' depends on axioms:")
                for line in reports
            ):
                sys.exit("missing axiom report for the finite program theorem")
            for line in reports:
                axioms = line.split("depends on axioms: ", 1)[1].strip("[]").split(", ")
                if not set(axioms) <= ALLOWED:
                    sys.exit("unexpected axioms in " + file)

        if args.reflect_audit:
            for module, file in (("proof8", "Eight.lean"), ("proof_ports", "EightPorts.lean")):
                regenerated = subprocess.check_output(
                    [sys.executable, "-B", "-m", "reflect." + module], cwd=ROOT.parents[1])
                if regenerated != (ROOT / file).read_bytes():
                    sys.exit(file + " differs from the regenerated base circuit")
            audit = Path(build) / "Audit.lean"
            with audit.open("w") as out:
                subprocess.run([sys.executable, "-B", "-m", "reflect.audit"],
                               cwd=ROOT.parents[1], stdout=out, check=True)
            subprocess.run(["lean", "-j1", "-DwarningAsError=true", audit.name],
                           cwd=build, env=env, check=True)
            print("Reflect graph inventories verified.")


if __name__ == "__main__":
    main()
