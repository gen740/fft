#!/bin/sh
# Build and measure the size sweep in a clean directory.
set -eu
: "${1:?Supply an unused directory}"
: "${FFTW_INCLUDE:?Set the directory containing fftw3.h}"
: "${FFTW_LIBRARY:?Set the directory containing libfftw3.dylib}"
mkdir "$1"
d=$(cd "$1" && pwd)
cd "$(dirname "$0")"
root=$(cd ../../.. && pwd)
native="$root/bridge/native"
compile() {
    clang++ -O3 -std=c++20 -mcpu=native -ffp-contract=off "$@"
}
compile -c "$native/any/power.cpp" -o "$d/power.o"
for m in 5 6 7 8 9 10 11 12 13; do
    n=$((1<<m))
    h="$native/exact.hpp"
    if [ "$m" != 10 ]; then
        h="$d/b$n.hpp"
        python3 -B "$native/lower.py" 2 "$m" > "$h"
    fi
    compile -DPOINTS="$n" -include "$h" -c bridge.cpp -o "$d/b$n.o"
    python3 -B ../generate.py --size "$n" --oracle "$d/o$n" > "$d/r$n.s"
    clang -c "$d/r$n.s" -o "$d/r$n.o"
    gates=$(($(wc -l < "$d/o$n") - n))
    compile -I"$root" -I"$FFTW_INCLUDE" -DPOINTS="$n" -DGATES="$gates" ../benchmark.cpp \
        "$d/r$n.o" "$d/b$n.o" "$d/power.o" -L"$FFTW_LIBRARY" -lfftw3 -o "$d/x$n"
    "$d/x$n" check "$d/o$n" > "$d/check$n"
    python3 -B ../audit.py "$d/x$n" "$n" > "$d/audit$n"
done
python3 -B measure.py "$d" "$d/results"
python3 -B collect.py "$d"
python3 -B summarize.py "$d/results"
python3 -B footprint.py "$d" > "$d/results/footprint.csv"
cat "$d/results/summary.csv"
