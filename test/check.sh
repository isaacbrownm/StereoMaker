#!/bin/sh
# check.sh <ref dir> [<src dir>]: every test in one go.  The ray core against brute force, the unit checks, then every
# scene rendered from <src dir> (default: src) into out/ and compared bit for bit with <ref dir> (renders of the last
# good build).
set -e
HERE=$(cd "$(dirname "$0")" && pwd); REF=$1; SRC=${2:-$HERE/../src}
gcc -O2 -march=native -I"$SRC" "$HERE/coretest.c" -o "$HERE/../out_coretest" -lm
"$HERE/../out_coretest"
gcc -O2 -march=native -fopenmp -I"$SRC" "$HERE/unittest.c" -o "$HERE/../out_unittest" -lz -lm
"$HERE/../out_unittest"
"$HERE/run.sh" "$SRC" "$HERE/../out"
if "$HERE/compare.sh" "$REF" "$HERE/../out" > "$HERE/../out/compare.txt"; then
    echo "all scenes identical to $REF"
else
    grep -v " identical$" "$HERE/../out/compare.txt"
    exit 1
fi
