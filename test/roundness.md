# Roundness: what st_round does, how it is measured, and where the floor is

Roundness is the perceived depth-to-width ratio of a thing over its true one: rho = 1 looks exactly as deep as it is,
rho < 1 looks flattened ("cardboard"). The error is |ln rho|, so being 2x too flat and 2x too deep count the same.

## The model

A depth step seen with angular disparity eta is read as eta Dh^2 / I, and the thing's width as theta Dh. Here Dh is
the distance the viewer believes the thing is at and I is the eye spacing. So a thing that its separation puts at
distance d is perceived with roundness Dh / d times its rendered relief. In a stereogram the eyes focus on the screen
whatever they converge on, so Dh follows the vergence distance d only weakly:

    Dh = D0^(1 - c - a) D^a d^c,   c = 0.3 (vergence), a = 0.15 (the screen's pull), D0 = 1.33 D

The sources are Johnston 1991 (the distance seen true is near 80 cm, with flattening beyond it), Glennerster et al.
1996/1998, Watt et al. 2005 (fixed focus pulls perceived distance toward the screen) and Ranson et al. 2025. Under this
model plain stereo leaves a thing at 10 viewing distances about 5x too flat, and a depth warp with exponent gamma
flattens it by a further factor of gamma.

## The invention: a stereo homology per thing

For a compact thing at true separation s_a, st_round renders the map 1/d' = alpha/d + beta, which in separations is
s' = s'_a + alpha (s - s_a). This is a perspective collineation centred on the eye, and it has these properties:

- Every eye ray is kept, so the central picture is unchanged.
- Planes map to planes and spheres to quadrics. Straight edges stay straight.
- Light is computed on the real thing.
- The thing's own relief is exactly alpha times the true relief.

So alpha = d_a / Dh(d'_a) gives rho = 1 at any distance and under any warp. Things that touch share one rig, so what
rests on another stays on it. Extended surfaces (ground, terrain) keep the global map.

A thing is a connected part of the geometry, not an object id: corners that coincide join their triangles, and each
sphere stands alone. So an importer's merged object (a grove, a crowd, a whole glTF scene) still splits into the
things the eye sees. A thing may move forward at most RD_MOVE = 0.5 of its own new relief to make room; past that
it is flattened instead, so things stay near where the global map puts them. st_round works on both kinds of warped
world: with st_warp_cw it reads the real geometry directly, and with st_warp it first maps the already-warped
geometry back to real depths (exactly, along eye rays, normals and tangents too) and undoes that when turned off.

The gain is limited so that the picture stays easy to fuse:

- **Disparity gradient.** It stays under RD_GMAX = 0.5 over 90% of each thing (comfortable). The fusion limit is about
  1 (Burt & Julesz 1980).
- **Separation budget.** Separations stay within RD_SMAX = 0.97 E.
- **Order.** Things in line in the same picture rows keep their order and a share RD_GAP of the gap between them.
  Where the budget squeezes such a pair, both are flattened by one factor. Each is placed again from its ideal anchor
  at every trial, so a pair never collapses to nothing.

## Measurements (test/roundmeter.py, test/fusesim.py)

The scenes measured here are no longer in the tree: the example (example/lantern_lake.c) is now the engine's one
scene, and the regression suite renders it. They remain in the history, as of commit f0e9712: the roundness scene
`test/rharness.c`, the import harness `test/rimport.py`, and the 36 former regression scenes `test/harness.c`,
`test/mharness.c` and `test/xharness.c` (`git show f0e9712:test/rharness.c > rharness.c`).

The scene has 16 things (spheres, icospheres, boxes, a torus, a box with a sphere on it, and a mountain range) from
0.5 D to 400 D on a ground that runs to the horizon. The meter compares the rendered separation gradient with the
modelled-depth gradient at every inner pixel. The decoder recovers depth from the stereogram alone by block matching,
as a viewer's eyes must.

| mode (W 960, gamma 0.45)                  | rho median | rho min | \|ln rho\| median | \|ln rho\| mean | gradient p90 max |
|-------------------------------------------|-----------:|--------:|------------------:|----------------:|-----------------:|
| 0 true stereo                             | 0.195      | 0.018   | 1.636             | 1.854           | 0.078            |
| 1 smooth warp                             | 0.276      | 0.070   | 1.289             | 1.326           | 0.080            |
| 2 per-thing similarity (KH, best before)  | 0.459      | 0.159   | 0.778             | 0.875           | 0.083            |
| 3 warp + st_round                         | 1.001      | 0.333   | 0.001             | 0.073           | 0.107            |
| 4 st_round, no warp (gamma 1)             | 0.982      | 0.018   | 0.018             | 0.389           | 0.094            |

- **The 15 compact things that float free** all reach rho 0.960 to 1.003. Their mean |ln rho| is 0.0048, against
  0.811 for KH (169x lower) and 1.708 for true stereo (356x lower). The median error over all 16 things is 780x lower
  than KH's.
- **The mountain stands on the ground** at 400 D, and the ground there is already at 0.948 E. It is anchored where it
  touches (it may not float off its contact), so its relief gets only the 0.022 E left below RD_SMAX = 0.97. That
  gives rho 0.333, against 0.159 for KH, which pulled it off the ground and showed the ground-hidden skirt in black.
  This is the separation floor (limit 4 below). The mountain sets the all-thing mean of 0.073, which is 12x lower
  than KH's.
- **Decoded from the stereogram alone** (W 1920), the median rho is 0.071 for true stereo, 0.218 for KH and 0.966
  for st_round. The median |ln rho| is 2.647, 1.526 and 0.141 respectively. Here the decoder's own noise, about 0.14
  on things a few pixels deep, sets the floor of the measurement.
- **Fusibility is unchanged.** In every mode the decoder's match error is about 0.13 to 0.14 px and its false-match
  share is 0.15 to 0.18. Over 90% of each thing the disparity gradient stays at most 0.12, well under the
  comfortable 0.5.
- **Gamma sweep, mode 3:**
  - At gamma 0.3 every thing is within 3% of rho = 1.
  - At gamma 0.6 the free things reach 0.85 to 1.00.
  - At gamma 1 (no compression), the five free things beyond 30 D crowd into the last 5% of E and reach 0.50 to
    0.84, against 0.02 to 0.03 for true stereo. Their relief is then 0.3 to 0.6 arcmin, at the acuity floor
    (limit 3).
  - The mountain falls to the global map's own value (0.050 at gamma 0.6) once the ground under it is past the
    budget.

The work also fixed two pre-existing two-world (CW warp) defects that blacked out parts of things, with and without
st_round:

- **Repeat drift.** The lighting blend ran over the repeats around the visible point, not the modelled one.
- **Buried copies.** Where a thing overlaps its own copies, a copy the modelled world hides was lit from inside its
  neighbour.

In this scene the black pixels fall from 4310 to 55 for the plain warp at gamma 0.3, and to 0 for st_round at
gamma 0.45.

## On any scene: existing scenes and real imports

st_round is on by default. A scene whose caller never calls st_round gets it, with the default parameters, at its
first render, and it is built again after the camera, the geometry, the implicits, the warp or the water change. A
caller that calls st_round (on or off) or hands over its own visible world (st_visible_geometry, st_cw_shapes) keeps
its choice; st_round_auto(0) turns the default off from the next render on (a global depth map, st_warp_cw, stays on
its own), and st_round_auto(1) turns it back on. A scene with nothing compact to round gets the global map alone, or
one world.

No thing comes out flatter than it would without st_round: a thing's gain is never below what keeps it as round as the
global map alone shows it. Without any compression (the import, nothing set, W 480), st_round by default takes the
models from rho 0.164 to 0.785 (median; geo-mean 0.160 to 0.418): every model up to 0.95 E of separation reaches 0.96
to 1.00. Those at 0.955 to 0.965 E, next to the eyes' comfort limit (0.97 E), have little room for relief and reach
0.07 to 0.61, about what they had; compression (st_warp_cw) is what makes room for them. Across the 36 regression
scenes with the default left on, no scene gains black pixels.

It is tested two ways.

- **The 36 regression scenes** (harness, mharness, xharness), each rendered with st_round on against the same
  two-world global map with every thing kept on it.
  - Every scene keeps its relief within the metric's noise (x0.99 to x1.00), and none gains black pixels except
    mscene10 (34 to 47 of 15360). The metric is a local separation contrast on 160 x 96 pictures; three scenes read
    lower for reasons that are not relief: mscene7 (x0.76) differs in glitter sparkles on its water, xscene10 and
    xscene11 (x0.91, x0.95) in 130 to 324 pixels by about 0.1 px of separation.
  - The global map itself is now right for spheres: one that keeps it was left at its real place while the
    triangles around it were warped, so warped geometry passed in front of it. That fix took the global map's black
    pixels down from 111 to 18 (scene5), 125 to 22 (mscene5) and 155 to 34 (mscene10).
  - Water under st_round: see "Water under st_round" below; it was the known limit of the first version (xscene10
    and xscene11 lost about half their relief), and those scenes now match the global map.
  - With st_round off, every scene renders as before. The one change is scene5, by at most 4.5e-8: alpha cut-outs
    seen in the visible world now read their texture at the modelled triangle.
- **Real imports** (test/rimport.py, models from the Khronos glTF sample assets and the common 3D test models): Duck,
  teapot, ToyCar, Stanford bunny, Lantern, Avocado, armadillo and a far Duck from 0.9 D to 150 D. There is also a
  "grove" of four bunnies at 4, 9, 20 and 45 D merged into one object, as an importer would merge them, all with
  578k triangles on a ground to the horizon. Measured with roundmeter.py --parts (each picture piece of an object on
  its own):

| mode (W 960, gamma 0.45)  | rho median | rho min | rho geo-mean | \|ln rho\| median | gradient p90 max |
|---------------------------|-----------:|--------:|-------------:|------------------:|-----------------:|
| 0 true stereo             | 0.144      | 0.035   | 0.140        | 1.938             | 0.151            |
| 1 warp, global map        | 0.180      | 0.096   | 0.178        | 1.714             | 0.100            |
| 2 warp + st_round         | 1.000      | 0.161   | 0.884        | 0.001             | 0.274            |

  - Every model placed on its own reaches rho 0.980 to 1.002. So do the grove's bunnies at 4, 9 and 20 D, each with
    its own gain, though they are one object.
  - The fourth grove bunny, at 45 D, stays at rho 0.16 (0.16 on the global map too). In the picture it is in the same
    rows as the armadillo at 60 D behind it, so the order rule leaves it only a share of that small gap.
  - The ground keeps the global map (rho 0.051).
  - The disparity gradient stays at most 0.27 over 90% of each thing, under the comfortable 0.5.

## Water under st_round

The first st_round treated the water as a plane of the visible world, as the plain warp does. But each thing now
has its own map, so the copies a reflection must land under are no longer spaced as the global map spaces them; the
reflections came out in pieces, and xscene10 and xscene11 lost about half their relief. The water is now done as
the rest of the visible world is (render.h, bounce.h, water.h, media.h):

- **The water stays the real plane y = WY.** The eyes see it at its global-map place, as they see the ground.
- **It hides what is deeper than it in the real world:** a hit in the visible world is carried back to the modelled
  world and dropped if it is under the water there, so a rounded thing's base is cut at its true waterline.
- **Its reflections follow the real reflected ray, met as the global map's image of that ray.** That image is a
  curve, traced as chords through the visible world. The shear maps this family of curves into itself (x is linear
  in visible depth, y depends only on the row and depth), so every reflection repeats with the visible separations,
  right under its object in every copy. A chord spanning a real depth ratio e^l sags by (1 - gamma) l^2 / 8 of
  F = 2 |WY - eye y| D / d pixels, so each chord is as long as keeps the sag under a quarter pixel. A trace with
  0.03-long chords differs from this one in 1.7% of pixels (W 320), all of them sub-pixel shifts of reflection edges.
- **What pierces the water is anchored at its waterline** (round.h), as a thing on the ground is anchored at its
  contact, so the thing and its reflection meet.
- Fog over the water is cut at the water's visible distance.

| lake (rimport.py ... water, W 960, gamma 0.45) | rho median | rho min | rho geo-mean | black px | time |
|------------------------------------------------|-----------:|--------:|-------------:|---------:|-----:|
| 0 true stereo                                  | 0.134      | 0.035   | 0.140        | 180      | 7 m  |
| 1 warp, global map                             | 0.180      | 0.096   | 0.178        | 190      | 19 m |
| 2 warp + st_round                              | 0.999      | 0.165   | 0.877        | 268      | 17 m |

  - Every model reaches rho 0.978 to 1.001 standing in the water, as on dry ground; the 45 D grove bunny stays at
    0.165, for the same reason as on dry ground.
  - In every mode the black pixels fall only on the ToyCar model.
  - xscene10 and xscene11 now match the global map, up to 130 to 324 pixels that differ by about 0.1 px.

Checking the lake found one more fault, also on dry ground. A rounded thing sinks its base a little behind the
ground, and the ground seen through that gap was lit as in the real world, where it lies inside the thing's shadow,
so it came out black. The real light is now taken from the thing in front (cw_unbury). On the dry import the
black ground pixels fall from 10719 to 53 (W 960), and the separations are unchanged.

Building the example found two more faults:

- **A tall thing far in front was painted onto what stands behind it.** cw_unbury took any rounded occluder, however
  far in front, so the pagoda streaked the mountains behind it and copies of a model showed as ghosts on the ground.
  The occluder now counts only within UNBURY_NEAR (0.9) of the point's real depth: the gap at a sunk base is a few
  per cent deep. The 36 former scenes and the lake import are unchanged. On the dry import, 10179 ground pixels lose
  their ghosts, and the black pixels, separations and rho stay as they were.
- **Mist over the water was thick under st_round.** The height fog read its height at the visible point, which the
  global map lifts or lowers, so low mist spread far above the real water. It is now read at the real point
  (fog_density_rw), and the fog grid is built again when st_round's default builds the visible world. In the
  example's foreground, the edge contrast is 0.120 with st_round off, and 0.086 before / 0.130 after the fix with
  it on.

## The floor

Four limits hold for any renderer that keeps the picture and keeps the eyes off the parallel limit.

**1. The budget theorem (continuous surfaces).** Let u = s/E. A separation step du moves perceived log-depth by
Dh du / D = k (1 - u)^(-c) du, where k = (D0/D)^(1-c-a) = 1.170. So the perceived log-depth that the whole separation
range [u0, u1] can show is

    Lambda_p = k ((1 - u0)^(1-c) - (1 - u1)^(1-c)) / (1 - c)

This gives 1.466 for [0, 0.95] and 1.528 for [0, 0.97]. Even with perfect distance constancy (Dh = d) it would only
be -ln(1 - u1) = 3.5. A continuous surface spanning a true log-depth Lambda_t is seen with mean roundness (averaged
over its log-depth)

    mean rho <= Lambda_p / Lambda_t

whatever the mapping. The test ground runs from 1.15 D to 22 000 D (Lambda_t = 9.88, budget [0.13, 0.97]), so
Lambda_p = 1.372 and its mean rho is at most 0.139. True stereo gives it 0.038 and st_round gives 0.099 to 0.106,
which is 71 to 76% of the floor. These figures were checked symbolically: the closed form above is the integral.
Things stacked in line in the same rows share one budget in the same way, which is the order rule above.

**2. The gradient bound.** A surface slanted by sigma from frontal at perceived distance Dh, shown with roundness rho,
has disparity gradient of about rho E tan(sigma) / Dh. Fusion therefore needs rho <= G_max Dh / (E tan sigma). Near a
silhouette tan(sigma) grows without bound, so no renderer can keep a limb fully round. st_round caps the 90th
percentile and accepts the thin rim.

**3. The acuity bound.** A thing of angular width theta shown with roundness rho carries a relief disparity of
I rho theta / Dh. At I = 6.3 cm and Dh = 80 cm, the 0.5 arcmin stereo threshold needs theta >= 0.1 deg / rho. A
smaller thing cannot look round at any gain: its relief is invisible.

**4. The separation cap.** Separations must stay below E, so things near infinity at weak compression all crowd into
[smax - 2(E - smax), smax]. Their alphas are limited by that sliver, which is what binds at gamma 1.

Free compact things therefore reach rho = 1 (the 100x is met there). What remains is set by limits 1 to 4: the
ground by limit 1, things standing far off on it by limit 4, rims by limit 2 and tiny things by limit 3. In each
case st_round uses the room that is left and stops at the limit.
