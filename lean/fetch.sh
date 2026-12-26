#!/bin/sh
# Download only the thirteen Lean source files. rate.py checks upstream.sha256
# before writing or compiling any module.
set -eu
dest=${1:?usage: sh fetch.sh NEW_DIRECTORY}
rev=711db82178af98beddcb5a8b2be5a0ec9388b075
path=submissions/dft/halitziyakartal-halitziyav10-logception2/Submission
base="https://raw.githubusercontent.com/bigospeedrun/verifier/$rev/$path"
mkdir "$dest"
mkdir "$dest/Submission"
while read -r digest name; do
    printf 'Fetching %s\n' "$name"
    curl -fsSL --retry 3 --max-time 60 "$base/$name" -o "$dest/Submission/$name"
done < "$(dirname "$0")/upstream.sha256"
