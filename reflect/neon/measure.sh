#!/bin/sh
set -eu
exe=$1
out=$2
mkdir -p "$out"
echo 'fftw,layout,seed,mode,setup_ms' > "$out/plans.csv"
echo 'layout,seed,round,slot,method,loops,ns,rel_l2' > "$out/rows.csv"
for seed in 713503 915144 189437 688812 458919 356732 797059 289972; do
    if [ $((seed % 2)) -eq 1 ]; then layouts='interleaved split'; else layouts='split interleaved'; fi
    for layout in $layouts; do
        "$exe" "$layout" "$seed" 21 2048 >> "$out/rows.csv" 2>> "$out/plans.csv"
    done
done
