#!/bin/sh
set -eu
cd "$(dirname "$0")"
work=$(mktemp -d)
trap 'rm -f "$work/demo"; rmdir "$work"' EXIT
export VECLIB_MAXIMUM_THREADS=1
"${CXX:-clang++}" -std=c++20 -O3 -mcpu=native -ffp-contract=off -Wno-deprecated-declarations example.cpp -framework Accelerate -o "$work/demo"
"$work/demo"
