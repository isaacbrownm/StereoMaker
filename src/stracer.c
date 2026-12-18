// stracer.c - a stereogram-native ray tracer.
//
// THE IDEA
// A wallpaper autostereogram (viewed wall-eyed) repeats every depth at its own separation: a point at depth Z behind
// the picture is seen by the two eyes s(Z) = E Z / (D + Z) pixels apart (E = eye separation, D = viewing distance,
// both in picture pixels).  The 3D world such a picture shows is therefore invariant under the shear
//        T : (X, Y, Z) -> (X + a Z, Y, Z),        a = E / D,
// because T moves a point's position in the picture by exactly one separation.  So the scene is modelled once (the
// canonical copy) and the world is the whole family of sheared copies T^n(scene).  Every ray - from the eye, toward a
// light, off a mirror, through glass - is traced against that whole world: to test copy n the ray is mapped by T^-n
// (a linear map, so the ray parameter t is unchanged) and tested against one BVH of the canonical scene.  Light,
// shadow and reflection may therefore cross between depths and still agree in every repeat.
//
// SHADING ONCE, REUSED EVERYWHERE
// Every point the eye sees has a representative in the central repeat (domain 0: copy coordinate c = X / (a Z) in
// [-1/2, 1/2)).  A pixel's colour is the shading of that representative, so every repeat shows identical light and the
// copies fuse exactly.  Shading near a domain edge is blended with the neighbouring copy's (a partition of unity in c),
// which makes the lighting seamless across repeat boundaries even though a shear is not a rigid motion.  Within each
// sample row the central repeat is shaded first; every other sample looks its colour up there (falling back to shading
// it directly where the two views differ: half-occlusions).
//
// MIRRORS WITH DEPTH
// A horizontal water plane commutes with T, so a reflection can be placed at the depth of its virtual image (under the
// water, exactly as far away as the thing reflected): mirror samples carry the separation of the reflected point.
//
// Coordinates: X right, Y down, Z into the picture.  Cyclopean eye at (0, 0, -D).  Picture pixel (x, y) lies at
// (x - XC, y - YH, 0): YH is the horizon row (the camera looks level).  World units = picture pixels at the picture
// plane.
//
// THE PARTS (a unity build: each is included once, in this order, and may use anything defined before it)
//   sheartrace.h  the ray core: one BVH of the canonical scene, traced through every sheared copy
//   vec.h         vectors, scalar helpers, hashes, random numbers
//   noise.h       gradient noise and fbm (periodic in x so patterns join their copies); Perlin noise for callers
//   scene.h       every scene array and setting, and the named slots of the parameter arrays
//   implicit.h    signed distance fields, sphere-traced inside sheartrace
//   world.h       the depth map and the two worlds, image textures, the hit filter, tracing, hit geometry
//   sky.h         the sky: gradient, panorama, clouds, stars, sky irradiance
//   material.h    material evaluation, the BRDF, shadows, mirror surfaces
//   light.h       sphere lights and their copies, direct light
//   bounce.h      reflection, refraction, the path tracer, shade()
//   water.h       the water mirror, the eye sample record, the floating layer, the light of a sample's twin
//   media.h       height fog and volumes, carried by a froxel grid; the fog in front of each sample
//   render.h      what each eye sample sees, light shared between repeats, highlights, edges: one sample row
//   caustics.h    a photon map of sunlight through glass and off mirrors
//   api.h         the exported st_* functions
//   round.h       roundness: a stereo homology per compact thing, so it looks as round as it is
//   denoise.h     the bounce-light denoiser, in twin space
// and the scene layer, which makes a scene described in metres and words into a stereogram (st_scene_render):
//   png.h         reading and writing PNG files
//   look.h        names: colours, material presets, moods, quality levels
//   compose.h     the scene being made, the fit (camera, scale, depth, what is too wide), and the engine calls
//   import.h      models from glTF and OBJ files
//   check.h       the self-check: what the render shows, in words
//   scenefile.h   the scene file: a line per thing, read into compose.h

#include <math.h>
#include <stdlib.h>
#include <string.h>
#include <strings.h>
#include <stdint.h>
#include <stdio.h>
#include <stdarg.h>
#include <omp.h>
#include <time.h>
#include <unistd.h>
#include <zlib.h>
#define SHEARTRACE_IMPLEMENTATION
#include "sheartrace.h"

#include "vec.h"
#include "noise.h"
#include "scene.h"
#include "implicit.h"
#include "world.h"
#include "sky.h"
#include "material.h"
#include "light.h"
#include "bounce.h"
#include "water.h"
#include "media.h"
#include "render.h"
#include "caustics.h"
#include "api.h"
#include "round.h"
#include "denoise.h"
#include "png.h"
#include "look.h"
#include "compose.h"
#include "import.h"
#include "check.h"
#include "scenefile.h"
