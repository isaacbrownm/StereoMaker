# Patent ideas for stracer: ranked

Five read-only agents mined patents in five areas (a: autostereograms and SIRDS, b: depth remapping for lenticular
and print, c: 3D TV and VR comfort, d: depth from 2D cues, e: a wildcard that followed the best finds of a-d). Each
was given `docs/ideas/engine-map.md`, so nothing the engine already does is listed as new. They returned 74
techniques. After merging duplicates and dropping what the engine has, what needs video or hardware, and what would
plainly cost fusion, 20 remain. They are scored below.

**How the search was done.** No patent connector (Clerq, Patlytics) was available in this session, so every search
went through web search of Google Patents pages, and the "Cited By" and "Similar Documents" lists of strong hits
stood in for find_similar_patents. Each status is copied from the patent's Google Patents page on 2026-12-19. Google
marks these statuses as "an assumption, not a legal conclusion". **None of this is legal advice.** For an active
patent, do not implement its claimed method; such patents are listed at the end for you to decide.

**Scores** run from 1 (poor) to 5 (best):
- **Impact:** on ease of fusion and on beauty.
- **Universal:** works on every scene with no extra input.
- **Simple:** fits the existing code without a new subsystem.
- **Measurable:** with the report's fusion figures or the repo's meters.

A score marked * rests on a scratch probe (960x540 --good, five scenes, see "Probes" below), not only on judgement.

## Ranked table

| # | Idea | Source and status | Impact | Universal | Simple | Measurable | Total | Where it would go |
|---|------|-------------------|:-:|:-:|:-:|:-:|:-:|---|
| 1 | **Echo-free separation band.** Keep every separation at least half the farthest, so that no surface also matches its own copy two repeats over (an "echo" at 2s that the eyes can lock onto). Raise the far end a little to win back depth. | Thimbleby, Inglis & Witten, IEEE Computer 1994 (echoes; near/far ratio). This is a paper, not a patent: free prior art. Supporting: US5371627A (Expired - Lifetime), which notes that wide repeats are harder to view. | 5* | 5 | 5 | 5 | **20** | `compose.h`: NEAR_SEP, FAR_SEP (`fit_camera`) |
| 2 | **Broad-band (1/f) surface detail.** Detail with several sizes of grain, not one band, gives each match window one clear correlation peak. | US5371627A random dots of many sizes (Expired - Lifetime). Bruckstein, Onn & Richardson, "Improving the vision of Magic Eyes": 1/f patterns are easiest to lock (paper). | 3* | 5 | 5 | 5 | **18** | `material.h`: `det_octave`, `det_height` |
| 3 | **Shape-revealing light on the detail.** Exaggerate the shading of fine surface relief (as if lit more obliquely) so the texture the eyes match has more contrast, even in flat light. | US6654013B1 (Expired - Fee Related) | 3 | 5 | 5 | 4 | **17** | `material.h`: `surface_detail` |
| 4 | **Comfort meter in the report.** Vergence demand in diopters, plus "fuses comfortably up to X cm wide" for the picture's repeat. | US8284235B2 (Expired - Fee Related), US6005607A (Expired - Lifetime) | 2 | 5 | 5 | 5 | 17 | `check.h`: `scene_check` (report only) |
| 5 | **Texture uniqueness audit** of every preset (highest off-peak correlation in the match range). | US9754376B1 (Expired - Fee Related) | 2 | 5 | 5 | 5 | 17 | new test meter beside `test/fusesim.py` (no engine change) |
| 6 | **Shadow foot room.** A tone-curve toe that keeps grey-level detail in the darks (night scenes). | Idea only, after US9148645B2 (Expired - Fee Related) | 2 | 5 | 5 | 4 | 16 | `png.h`: `aces` |
| 7 | **Locally unique textures.** No regular sub-period inside the match range: jitter masonry joints, break tiled image textures aperiodically. | US7103212B2 (Expired - Lifetime), US7259766B1 (Expired - Lifetime), US9754376B1 (Expired - Fee Related) | 3 | 3 | 4 | 5 | 15 | `material.h`: `tex_masonry`; `world.h`: `tex_sample` |
| 8 | **Calm half-occlusion strips.** Where only one eye sees a surface (beside an outline), lower its detail contrast so the paired outline wins. | US8000521B2 (Expired - Fee Related) | 3 | 5 | 3 | 4 | 15 | `render.h`: `behind_sample`/`edge_pixel` |
| 9 | **Separation-dependent detail band.** Coarser detail where the separation is far from the main depth (Panum's area grows with grain size). | US9247227B2 (Expired - Fee Related) | 2 | 5 | 4 | 4 | 15 | `material.h`: `det_height` |
| 10 | **Frame-edge band.** Treat the outer half-repeat at each side, where pixels have one partner only, as a clean window. | US9832445B2 (Expired - Fee Related) | 2 | 5 | 4 | 4 | 15 | last pass in `compose.h` |
| 11 | **Content-adaptive depth curve.** Share out the separation budget by where the picture is (a histogram CDF of visible depths, weighted by depth edges and by things), not by the extremes only. | US8605994B2, US9460543B2, US10095953B2, US7557824B2 (all Expired) | 4 | 5 | 2 | 3 | 14 | `compose.h`: `fit_camera`; `world.h`: `vis_depth`/`real_depth` become a lookup table |
| 12 | **Guide dots** above the picture, one repeat apart. | US5002363A (Expired - Fee Related); Thimbleby 1994 | 3 | 5 | 5 | 1 | 14 | PNG writer |
| 13 | **Local "3D boost" tone step.** Edge-preserving local contrast before the tone curve, so shadows and highlights keep matchable detail. | US8457429B2 (Expired - Fee Related) | 3 | 5 | 3 | 3 | 14 | `png.h`/`compose.h`: after `auto_exposure` |
| 14 | **Constant-roundness global curve** for what has no rig (ground, terrain, water). | US8400496B2 (Expired - Fee Related) | 2 | 5 | 3 | 4 | 14 | `world.h`: `vis_depth`; `compose.h`: `fit_camera` |
| 15 | **Bulk-weighted anchor.** Place the area-weighted bulk of textured pixels mid-budget, not the nearest thing at NEAR_SEP. | US8019146B2 (Expired - Fee Related) | 2 | 5 | 3 | 3 | 13 | `compose.h`: `fit_camera` |
| 16 | **Depth-graded saturation and base contrast** (aerial perspective even without haze). Never lower the detail. | US9317957B2, US7483563B2, US5751927A (all Expired - Fee Related) | 2 | 5 | 4 | 1 | 12 | point-wise pass keyed on separation |
| 17 | **Rival-mask feedback**: low-pass the texture where the check finds a rival. | US10063830B2 (Expired - Fee Related) | 2 | 4 | 2 | 4 | 12 | `check.h` feeds `render.h` (a new loop) |
| 18 | **Cornsweet depth edges**: more apparent depth step at silhouettes for the same budget. | US20140218488A1 (Abandoned) | 3 | 4 | 1 | 3 | 11 | `round.h` rigs |
| 19 | **Depth-graded lightness** (near lighter). | US20150055217A1 (status not shown) | 1 | 5 | 4 | 1 | 11 | tone step |
| 20 | **Repeat width from the viewing size** (needs a print or screen size). | US5594841A (Expired - Fee Related), US10009590B2 (Expired - Fee Related) | 2 | 2 | 4 | 2 | 10 | `compose.h` |

Sorted by total; ties by impact, then simplicity.

### Dropped
- **Already in the engine:**
  - US8698805B1: ambient occlusion comes from path-traced bounce light.
  - US8228327B2, US20060152579A1, WO2010111191A1, US20160225157A1: covered by the non-linear global map plus per-thing rigs.
  - US8780173B2: the fit's shift and scale.
  - WO1995030968A1, US4135502A: the scene's texture is the pattern.
  - US5953014A, US6603475B1, US5594841A (gap fill), US8384763B2: true half-occlusions and the disparity-gradient cap.
- **Video or interactive only:** US6091421A, US9083948B2.
- **Hardware:** US5543965A (lenticular), US8405708B2 and JP5509487B2 (lenticular ringing).
- **Would cost fusion:** depth-dependent blur (US6295070B1, US8472786B2). Blur removes the texture the eyes match.
- **Not universal:** US8094927B2 (needs a per-viewer measurement).

### Active patents seen (note only, not implemented)
These are for you to decide. Do not implement their claimed methods; this is not legal advice.
- **Depth-weighted detail and contrast:** US9007435B2, US8059911B2, US10198794B2.
- **Depth-layered contrast and chromostereopsis:** US8265385B2, US8605105B2.
- **Depth-buffer unsharp masking:** US12793187B2.
- **Depth-placed film noise:** US9031356B2.
- **Saliency or region disparity mapping:** US10212407B2, US8711204B2, US9445074B2, US9041709B2 (likely active), US10250864B2.
- **Highlight disparity from a central view:** US11164375B1. Templin et al. 2012 "highlight microdisparity" is a free paper on the same goal.
- **Vertical disparity in curved reflections:** US9723294B2.
- **Pattern period versus matching range:** US10917628B2, US9826216B1.

## Probes (scratch builds, not in the tree)
The reports print whole percentages, so the probes used a measurement-only patch. The same patch went into both
builds: it prints the check's exact counts and dumps the meant separations. Five scenes were rendered at 960x540
--good: the docs/scenes.md example, a lake, plain models (Khronos Duck and Avocado), a crowd of 12 things, and a
night garden.

Size noise: rendering the same scenes at other sizes (896 and 1024 wide) moved "fuses at" by 1 to 5 points per
scene. So a gain counts only if it holds across the scenes, not in one.

| probe | fuses at (mean change) | rival share | perceived depth (roundness.md budget) | thing relief |
|---|---|---|---|---|
| 1: NEAR_SEP 0.40 -> 0.50 | +5.40 points, up in 5/5 scenes | -4.22 points | -16% | -5 to -14% |
| 1: NEAR 0.50, FAR 0.93 -> 0.95 | +5.14 points, up in 5/5 | -4.42 points | -9% | -1 to -14% |
| 2: one coarser octave added (weight 1.4) | +0.84 points, up in 5/5 | +0.18 points | unchanged | unchanged |

## The top three, with a plan each

### 1. Echo-free separation band
**Why.** In a stereogram a pixel equals its copy one separation s away, and so also its copy 2s away. Any surface
nearer than half the repeat (s < E/2) therefore offers the eyes a second, perfect match at 2s, inside the range they
can fuse. The fit puts the nearest thing at 0.40 E, so every near thing has such an echo. The check counts these as
rivals, and they are the largest single source of rivals in the five test scenes.

**Plan.** Raise NEAR_SEP to 0.50 and win back depth at the far end (FAR_SEP 0.93 -> 0.95, staying under the sky's
0.985). Sweep NEAR in {0.45, 0.47, 0.50} and FAR in {0.93, 0.95}. Measure fusion, rivals, perceived depth and relief.

**Keep rule.** Keep it only if fusion rises and perceived depth does not fall. If the trade cannot be avoided, it is
your decision, and I write down the numbers instead of opening a pull request.

### 2. Broad-band surface detail
**Why.** Surface detail today is two octaves of one size (24 px of an 8K picture). A narrow band of grain gives
correlation side lobes, and a 1/f spread gives one sharp peak (US5371627A; Bruckstein et al.).

**Plan.** Add coarser octaves with 1/f weights in `det_octave`, keeping the overall amplitude. Sweep the number of
octaves and the weights.

**Keep rule.** Fusion up in most scenes, and rivals and the look not worse (side-by-side check).

### 3. Shape-revealing light on the detail
**Why.** US6654013B1 exaggerates the light direction so that small relief reads more clearly. Here the relief is the
surface detail, and its shading is what the eyes match. In soft or frontal light (day, mist, night) that shading is
faint.

**Plan.** In `surface_detail`, scale the detail's normal tilt up where the light hits it nearly head-on (a formula,
no setting). Alternatively, raise the albedo share of the detail.

**Measure.** Textured share, fusion, rivals, and the look side by side.
