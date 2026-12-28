#!/bin/sh
# Run from any directory with an unused output directory.
set -eu
: "${1:?Supply a new output directory}"
mkdir "$1"
output=$(cd "$1" && pwd)
cd "$(dirname "$0")"
root=$(cd ../.. && pwd)
: "${FFTW_INCLUDE:?Directory containing fftw3.h}"
: "${FFTW_LIBRARY:?Directory containing libfftw3.dylib}"
python3 -B generate.py --oracle "$output/oracle.txt" > "$output/reflect.s"
python3 -B generate.py --baseline > "$output/initial.s"
clang++ -O3 -std=c++20 -mcpu=native -ffp-contract=off -I"$root" -I"$FFTW_INCLUDE" \
  bridge.cpp benchmark.cpp "$output/reflect.s" "$output/initial.s" \
  -L"$FFTW_LIBRARY" -lfftw3 -o "$output/bench"
python3 -B audit.py "$output/bench" > "$output/instructions.csv"
"$output/bench" check "$output/oracle.txt" > "$output/checks.csv"
sh measure.sh "$output/bench" "$output"
python3 -B summarize.py "$output"
cat "$output/summary.csv"
