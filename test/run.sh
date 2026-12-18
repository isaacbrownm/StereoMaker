#!/bin/sh
# run.sh <src dir> <out dir>: build the library from <src dir>/stracer.c and render every test scene into <out dir>.
# compare.sh then checks two out dirs bit for bit.  Extra compiler flags may be passed in CFLAGS (e.g. --coverage).
set -e
SRC=$(cd "$1" && pwd); OUT=$2; HERE=$(cd "$(dirname "$0")" && pwd)
mkdir -p "$OUT"; OUT=$(cd "$OUT" && pwd)
gcc -O2 -march=native -fopenmp -shared -fPIC -Wall $CFLAGS "$SRC/stracer.c" -o "$OUT/libstracer.so" -lm
gcc -O2 "$HERE/harness.c" -o "$OUT/harness" -L"$OUT" -lstracer -lm -Wl,-rpath,"$OUT" $CFLAGS
gcc -O2 "$HERE/mharness.c" -o "$OUT/mharness" -L"$OUT" -lstracer -lm -Wl,-rpath,"$OUT" $CFLAGS
gcc -O2 "$HERE/xharness.c" -o "$OUT/xharness" -L"$OUT" -lstracer -lm -Wl,-rpath,"$OUT" $CFLAGS
nm -D --defined-only "$OUT/libstracer.so" | awk '$2 == "T" {print $3}' | sort > "$OUT/symbols.txt"
for s in 0 1 2 3 4 5 6 7; do
    # caustics gather photons in thread order: scene 2 runs on one thread so it can be compared exactly
    if [ $s = 2 ]; then T=1; else T=4; fi
    OMP_NUM_THREADS=$T "$OUT/harness" $s "$OUT/scene$s.bin" 2>>"$OUT/log.txt"
done
for s in 0 1 2 3 4 5 6 7 8 9 10 11 12 13; do
    # photon order (scenes 2, 9) and implicit stats (4) depend on thread scheduling: one thread
    case $s in 2|4|9) T=1;; *) T=4;; esac
    OMP_NUM_THREADS=$T "$OUT/xharness" $s "$OUT/xscene$s.bin" 2>>"$OUT/log.txt"
done
for s in 0 1 2 3 4 5 6 7 8 9 10; do
    OMP_NUM_THREADS=4 "$OUT/mharness" $s "$OUT/mscene$s.bin" 2>>"$OUT/log.txt"
done
grep scene "$OUT/log.txt" | head -7
