#!/bin/sh
# run.sh <src dir> <out dir>: build the library from <src dir>/stracer.c and render the test scenes into <out dir>.
# compare.sh then checks two out dirs bit for bit.  Extra compiler flags may be passed in CFLAGS (e.g. --coverage).
# The test scene is the example (example/lantern_lake.c), which uses every part of the engine, rendered small at three
# sizes and two sample counts (every length in it scales with the picture, so each size takes other paths' edges).
# Then the scene layer: the example of docs/scenes.md, through the stracer command (picture and report).
set -e
SRC=$(cd "$1" && pwd); OUT=$2; HERE=$(cd "$(dirname "$0")" && pwd)
mkdir -p "$OUT"; OUT=$(cd "$OUT" && pwd)
rm -f "$OUT"/scene*.bin "$OUT"/layer* "$OUT/log.txt"   # a run that stops early must leave no old renders to compare
gcc -O2 -march=native -fopenmp -shared -fPIC -Wall $CFLAGS "$SRC/stracer.c" -o "$OUT/libstracer.so" -lz -lm
gcc -O2 "$HERE/../example/lantern_lake.c" -o "$OUT/lantern_lake" -L"$OUT" -lstracer -lz -lm -Wl,-rpath,"$OUT" $CFLAGS
gcc -O2 "$SRC/main.c" -o "$OUT/stracer" -L"$OUT" -lstracer -lz -lm -Wl,-rpath,"$OUT" $CFLAGS
nm -D --defined-only "$OUT/libstracer.so" | awk '$2 == "T" {print $3}' | sort > "$OUT/symbols.txt"
s=0
for size in "320 180 1" "480 270 2" "640 360 1"; do
    set -- $size
    OMP_NUM_THREADS=4 "$OUT/lantern_lake" $1 $2 "$OUT/scene$s.png" $3 "$OUT/scene$s.bin" 2>>"$OUT/log.txt"
    s=$((s + 1))
done
sed -n '/^# a lake at dusk/,/^model/p' "$HERE/../docs/scenes.md" > "$OUT/layer.txt"
OMP_NUM_THREADS=4 "$OUT/stracer" "$OUT/layer.txt" "$OUT/layer.png" 480 270 --draft >/dev/null 2>>"$OUT/log.txt" || true
grep -c "^wrote" "$OUT/log.txt" | sed "s/$/ scenes rendered/"
