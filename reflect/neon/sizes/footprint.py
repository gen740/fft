"""Vary the instruction footprint while keeping data and arithmetic fixed."""

import subprocess
import sys
from pathlib import Path

build = Path(sys.argv[1]).resolve()
# Each entry has different code addresses and uses the same coefficient table.
code = (build / "r512.s").read_text()
body, constants = code.split(".section __TEXT,__const", 1)
constants = constants.split(".text", 1)[0]
copies = "".join(body.replace("_reflect512", f"_copy{i}") for i in range(6))
asm = build / "copies.s"
asm.write_text(copies + ".section __TEXT,__const" + constants)
exe = build / "copies"
subprocess.run(
    [
        "clang++",
        "-std=c++20",
        "-O3",
        "-mcpu=native",
        Path(__file__).with_name("footprint.cpp"),
        asm,
        "-o",
        exe,
    ],
    check=True,
)
subprocess.run([exe], check=True)
