"""Plot the paired FFTW / Reflect ratios from a size sweep."""

import csv
import sys
from pathlib import Path

root = Path(sys.argv[1])
with (root / "summary.csv").open() as f:
    values = {
        (int(r["n"]), r["layout"]): float(r["fftw_over_reflect"])
        for r in csv.DictReader(f)
    }
ink, blue, rust = "#132e46", "#006ca8", "#b3430a"
print(
    f'<svg xmlns="http://www.w3.org/2000/svg" width="900" height="412" viewBox="0 0 900 412" font-family="Arial, sans-serif" fill="{ink}">'
)
print(
    "<title>FFTW execution time divided by Reflect execution time on Apple M3 Max</title>"
)
print('<rect width="900" height="412" fill="white"/>')


def label(x, y, string, size=15, color=ink, align="middle", weight=400):
    print(
        f'<text x="{x}" y="{y}" text-anchor="{align}" fill="{color}" font-size="{size}" font-weight="{weight}">{string}</text>'
    )


def mark(x, y, color):
    if color == blue:
        print(f'<circle cx="{x}" cy="{y}" r="5" fill="{color}"/>')
    else:
        print(
            f'<rect x="{x - 4.5}" y="{y - 4.5}" width="9" height="9" fill="{color}"/>'
        )


def height(r):
    return round(352 - 184 * r, 2)


label(24, 32, "FFTW time / Reflect time", 23, ink, "start", 700)
label(
    24,
    57,
    "Apple M3 Max   ·   double precision   ·   median of 63 paired rounds",
    15,
    "#436078",
    "start",
)
for x, name, c in [(650, "Interleaved", blue), (791, "Split", rust)]:
    mark(x, 32, c)
    label(x + 14, 38, name, 17, c, "start", 700)
print('<rect x="74" y="76" width="792" height="92" fill="#edf6fc"/>')
for i in range(7):
    y = height(i / 4)
    color = ink if i == 4 else "#c9d7e0"
    print(
        f'<path d="M74 {y} H866" stroke="{color}" stroke-width="{2 if i == 4 else 1}"/>'
    )
    label(62, y + 5, f"{i / 4:g}×", 14, ink, "end")
label(852, 103, "Reflect faster", 16, blue, "end", 700)
label(600, 250, "FFTW faster", 16, ink, "end", 700)
for i in range(9):
    x = 102 + 92 * i
    label(x, 377, f"{32 << i:,}", 15)
    for offset, layout, color in [(-10, "interleaved", blue), (10, "split", rust)]:
        v = values[32 << i, layout]
        y = height(v)
        print(f'<path d="M{x + offset} 168 V{y}" stroke="{color}" stroke-width="5"/>')
        mark(x + offset, y, color)
label(466, 402, "Complex points per transform", 15)
print("</svg>")
