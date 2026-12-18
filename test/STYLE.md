# Refactoring rules for the stracer sources

Goal: code that is extremely easy to read, with no mess, and output that does not change.

## Layout
- `src/stracer.c` is a unity build: it includes the parts (`vec.h`, `noise.h`, `scene.h`, `implicit.h`, `world.h`, ...)
  in order. Parts are never compiled on their own. A part may use anything defined in an earlier part.
- `src/sheartrace.h` is the ray core (BVH over a world that repeats under a shear). `src/implicit.h` holds the
  signed-distance surfaces.
- The library is loaded from Python with ctypes. Every exported function of the engine (`st_camera`, `st_geometry`,
  `st_render_aux`, ... see `out/symbols.txt` after a run) keeps its name, signature and behaviour.

## Style
- At most 120 columns. One statement per line, except for trivial one-line setters/getters.
- Blank lines between functions and between the stages of a long function.
- Comments explain WHY (the physics, the perception, the stereo geometry). Keep that content, but tighten it.
  Remove version history: no "v20", "v27:", "(v28)", "up to v26 ...", "was tried in ...". Git keeps history.
- No magic numbers for parameter slots: use the named constants from `scene.h`.
- Global state: ALLCAPS names, declared at the top of the part that owns it, with a one-line comment.
- Helpers: small `static inline` functions with plain names. No macros where a function will do.
- No dead code, no commented-out code, no unused parameters or variables (`-Wall -Wextra` should be quiet).

## Proving a change safe
    test/coretest.c                      # the ray core against brute force (see its header for the build line)
    test/run.sh <src dir> <out dir>      # builds the .so from <src dir>/stracer.c, renders 7 scenes
    test/compare.sh ref <out dir>        # bit-for-bit against the original renders
All seven scenes must stay identical (only expected exception: changes to which symbols are exported).
Keep the exact order of floating point operations when moving code into helpers (a + b + c is not a + (b + c)).
If a refactor cannot be made bit-identical, leave the original expression in place.
