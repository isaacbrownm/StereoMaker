# Engine map: what stracer already does

One page, so that no idea is called new when the engine has it. Built from the Graphify index of
isaacbrownm/StereoMaker at commit 92cdef6 (query_graph, graphify_find, graphify_node) and the sources at that commit.
Paths are `file: function`.

## The core idea: a world that repeats under a shear
- A wall-eyed stereogram shows depth Z at separation s(Z) = E Z / (D + Z) (E: eye spacing, D: viewing distance, in
  picture pixels; E = W / 7). The world it shows is invariant under the shear T: X -> X + (E/D) Z, so the scene is
  modelled once and every ray is traced through all sheared copies of it. `stracer.c` (THE IDEA), `scene.h: sepZ,
  copyc, shear`, `sheartrace.h: st_trace, st_world, st_set_world` (8-wide BVH, AVX2/SSE/NEON).
- **There is no separate pattern or hidden depth map.** The scene's own rendered texture is the stereogram's
  pattern. Every pixel takes the light of its representative in the central repeat, so all repeats are identical:
  `render.h: row_shade_central, sample_light, borrow_light`; shading near a repeat edge is blended with the
  neighbouring copy (a partition of unity), so lighting is seamless across repeats.
- **Half-occlusions** (what one eye sees and the other does not) are shaded directly: `render.h: behind_sample,
  same_seen, samples_differ`; edge pixels get their own anti-aliasing: `render.h: is_edge, edge_pixel, row_edges`.
- Per-copy worlds (things present or tinted only in some repeats): `api.h: st_set_presence, st_set_tint`,
  `world.h: filter_vary, present`, `material.h: copy_tint`.

## Depth to separation, and the global squeeze
- Separation of an engine depth: `round.h: sep_at_d, d_at_sep`; fit side: `compose.h: fit_sep`.
- **Global depth squeeze (power law in depth from the eye):** `world.h: vis_depth, real_depth` (d' = dn (d/dn)^gamma),
  set by `api.h: st_warp_cw(gamma, dn)`. Two worlds: light, shadows, reflections and refraction are computed in the
  real (modelled) world; only the eyes trace the squeezed copy (`world.h: cw_real, cw_dir_real, cw_dir_vis`).
- Gamma is chosen by the fit so the farthest thing lands at FAR_SEP = 0.93 E (`compose.h: fit_camera`); the sky is at
  0.985 E; the cloud deck is a real sheet whose depth recedes to the horizon (`render.h: cloud_on_deck,
  cloud_deck_height`).

## Per-object roundness (st_round)
- A stereo homology per compact thing, 1/d' = alpha/d + beta: keeps the central picture, keeps straight lines, gives
  each thing its true depth-to-width ratio (rho = 1) under any global squeeze. `round.h: round_build, round_things,
  rig_fit, rig_order, rig_contacts, rig_gradients, perceived_d`; on by default (`round.h: round_auto`).
- Built-in comfort limits: disparity gradient <= RD_GMAX 0.5 over 90% of a thing (Burt & Julesz), separations <=
  0.97 E, depth order kept for things in the same rows (RD_GAP), contacts kept (a thing on the ground stays on it).
- Perceived-distance model (vergence 0.3, screen pull 0.15): `round.h: perceived_d`; theory in test/roundness.md.

## The fit (compose.h: scene_fit)
- `fit_camera`: scale so the nearest thing sits at NEAR_SEP = 0.40 E; gamma so the farthest reaches FAR_SEP.
- `fit_frame`, `fit_groups`, `group_excess`: widen the view up to 45 degrees until the widest group fits.
- Repeat collision: a thing wider than FIT_WIDTH 0.9 of its repeat (`repeat_width`) is shrunk about its middle
  (`thing_scale`); touching things shrink together; `fit=join` makes a thing run across the repeat (texture joins).
- Grounding, terrain (mountains, hills) built as land: `terrain_build, ground_build, snow_drift`.

## The self-check (check.h)
- `fuse_measure`: on a copy at most 960 wide, grey levels as shown (tone curve, sRGB), shading removed (detail only,
  CHECK_FINE blur), normalised cross-correlation of 9x9 windows at every separation 0.25 E..E. Best hump = depth seen,
  compared with the meant separation (tolerance 1 px); a second hump within 0.04 = a rival depth. Pixels with
  detail s.d. < 0.012 are "untextured".
- `scene_check`: "fuses at N%", per-thing ok / hard to fuse / almost no texture / tiny / not seen; rival share
  warning above 10%; blown-out and too-dark warnings.
- Offline meters: test/roundmeter.py (rho per thing), test/fusesim.py (decoder by block matching).

## Textures and materials
- Named presets, every opaque one with surface detail, because "the eyes fuse by matching texture": `look.h: PRESETS,
  EXTRAS, look_material`.
- Procedural textures (stone, marble, masonry, fibrous, paper), periodic in the copy coordinate when the thing joins
  its copies: `material.h: procedural_texture, tex_stone, tex_marble, tex_masonry, tex_fibrous`, `noise.h: fbm_tex,
  fbmp` (periodic noise).
- **Surface detail sized in picture pixels at every depth** (two octaves, scale chosen from depth, blended between
  powers of two; fades where finer than the pixel footprint): `material.h: det_octave, det_height, surface_detail`.
- Image textures with mip levels and footprints, normal maps, metal/rough maps, alpha cut-outs: `world.h: tex_sample,
  alpha_cut`, `material.h: img_tex, normal_map, image_maps`. Glitter, thin film, sheer cloth, phantom (depth only).
- GGX BRDF, glass with dispersion, mirrors traced per eye (`bounce.h: shade, glass_meet, shade_mirror_mat`).

## Water, sky, fog, lights
- Water: a horizontal mirror whose reflections sit at the depth of the virtual image; ripples periodic per repeat;
  lilies, shore, glints (`water.h: water_normal, shade_mirror, wsurf_*`; `render.h: see_water, see_reflection`).
- Sky: gradient, HDRI, clouds (columns, layers, stratus), stars, Milky Way, aurora, sky irradiance (`sky.h`), all laid
  out in the copy coordinate so the sky joins its copies.
- Fog and haze (aerial perspective): height fog and shaped volumes on a froxel grid, applied per sample with its
  separation (`media.h: fog_density_rw, fog_table, fog_apply`); amounts per mood (`look.h: MOODS`: mist, haze).
- Lights: sun with soft disc, sphere lamps and all their copies, a light grid, importance-sampled budgets
  (`light.h`); path-traced bounce light with an a-trous denoiser done in "twin space" so repeats stay alike
  (`denoise.h: st_denoise_twin`); caustics photon map (`caustics.h`); dappled light (`world.h: dapple_at`).
- Exposure: `compose.h: auto_exposure`; tone curve ACES + sRGB (`png.h: aces, lin2srgb`).

## What the engine does NOT do (as of 92cdef6)
- No post-render image processing of the stereogram for fusion (no contrast or texture boost driven by the check).
- No depth-dependent contrast, blur or colour cue beyond physical fog/haze and true lighting.
- Separation budget [NEAR_SEP, FAR_SEP] is fixed, not adapted to the picture's size or viewing distance.
- The check reports but never feeds back into the render.
