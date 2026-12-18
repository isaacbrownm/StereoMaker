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

The gain is limited so that the picture stays easy to fuse:

- **Disparity gradient.** It stays under RD_GMAX = 0.5 over 90% of each thing (comfortable). The fusion limit is about
  1 (Burt & Julesz 1980).
- **Separation budget.** Separations stay within RD_SMAX = 0.97 E.
- **Order.** Things in line in the same picture rows keep their order and a share RD_GAP of the gap between them.
  Where the budget squeezes such a pair, both are flattened by one factor. Each is placed again from its ideal anchor
  at every trial, so a pair never collapses to nothing.

## Measurements (test/rharness.c, test/roundmeter.py, test/fusesim.py)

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
