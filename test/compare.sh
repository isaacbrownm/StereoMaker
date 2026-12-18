#!/bin/sh
# compare.sh <ref dir> <new dir>: bit-for-bit comparison of every scene, plus the exported symbol list.
# For scenes that differ, the largest difference and the PSNR of the colour buffer are printed.
R=$1; N=$2; fail=0
for f in "$R"/scene*.bin; do
    b=$(basename "$f")
    if [ ! -f "$N/$b" ]; then echo "$b MISSING in $N"; fail=1
    elif cmp -s "$f" "$N/$b"; then echo "$b identical"
    else
        fail=1
        python3 - "$f" "$N/$b" <<'EOF'
import sys, struct, math
a = open(sys.argv[1], 'rb').read(); b = open(sys.argv[2], 'rb').read()
w, h = struct.unpack('2f', a[:8])                       # the header: width, height, E, D; then the colour buffer
n = int(w) * int(h) * 3
fa = struct.unpack('%df' % n, a[16:16 + 4 * n]); fb = struct.unpack('%df' % n, b[16:16 + 4 * n])
mx = max(abs(x - y) for x, y in zip(fa, fb)); mse = sum((min(x, 1) - min(y, 1)) ** 2 for x, y in zip(fa, fb)) / n
nd = sum(1 for x, y in zip(a, b) if x != y)
print('%s DIFFERS: max |rgb diff| %.3g, PSNR %s dB, %d bytes differ' % (sys.argv[1].split('/')[-1], mx,
      'inf' if mse == 0 else '%.1f' % (10 * math.log10(1 / mse)), nd))
EOF
    fi
done
# the scene layer: its picture, depth and report, byte for byte
for b in layer.png layer_depth.png layer_report.txt; do
    if cmp -s "$R/$b" "$N/$b"; then echo "$b identical"; else echo "$b DIFFERS (or is missing)"; fail=1; fi
done
# the exported API: the engine's st_* functions (test/symbols.expected), nothing else
EXP=$(dirname "$0")/symbols.expected
if diff -q "$EXP" "$N/symbols.txt" >/dev/null; then echo "exported symbols as expected"
else echo "exported symbols differ from test/symbols.expected:"; diff "$EXP" "$N/symbols.txt"; fail=1; fi
exit $fail
