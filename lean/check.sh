#!/bin/sh
# Use a fresh directory for each build. Pass a local Kartal v10 directory
# to skip the download. The Python driver verifies the inputs in either case.
set -eu
here=$(CDPATH='' cd "$(dirname "$0")" && pwd)
work=$(mktemp -d)
printf 'Build directory: %s\n' "$work"
src=${1:-}
if [ -z "$src" ]; then
    src="$work/v10"
    sh "$here/fetch.sh" "$src"
fi
for b in 5 8 16; do
    printf '\nChecking %s levels\n' "$b"
    python3 -B -S "$here/rate.py" "$src" "$work/$b" --levels "$b"
done
