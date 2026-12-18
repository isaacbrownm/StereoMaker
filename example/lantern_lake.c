// lantern_lake.c - the stracer example: one scene that uses every part of the engine, rendered as a stereogram that is
// also meant to stand as a picture on its own.
//
//     gcc -O2 -march=native -fopenmp example/lantern_lake.c src/stracer.c -o lantern_lake -lz -lm
//     ./lantern_lake                      # 3840 x 2160 -> lantern_lake.png (about seven minutes on four cores)
//     ./lantern_lake 960 540 small.png    # a quick look
//
// Arguments: [width] [height] [out.png] [samples per pixel side, default 2] [raw.bin, optional: a header (width,
// height, E, D) and the linear colour, separation and depth-probe buffers, as test/roundmeter.py and fusesim.py read].
// To see the depth, relax the eyes as if looking through the picture until two neighbouring repeats meet.
//
// THE SCENE.  A lake at dusk.  Every object is built once, in the central repeat, and the engine repeats the world
// with the stereogram: near things repeat often, far things about seven times across the picture.
//   * sky: twilight gradient, the rose afterglow opposite a low sun behind the viewer, lit cirrus on a deck that has
//     depth, stars, the Milky Way and an aurora (st_sky), plus an HDRI panorama that lights the scene without being
//     shown (st_env)
//   * far shore: three ranges of karst hills made with the noise tools (st_perlin2), snow that thickens across the
//     picture (drift fields), haze, and the global depth map that brings them within reach of the eyes (st_warp_cw)
//   * the island: a masonry embankment that joins its copies into one wall (clipped primitives, texture cells), wet
//     and mossy at the waterline, with a reflecting pool (a rippled mirror) let into its top; a five-tier lacquered
//     pagoda with glazed roofs, tall enough to rise past the horizon (things may be any height; only their width is
//     bound to the repeat), its eaves hung with lanterns; a paper lantern on a cord that lights the island (a sphere
//     light tied to its object, its glow tinted per copy); a stone moon gate (an implicit torus carved with relief)
//     holding a sheer veil; a carved stele with colour, normal, metal/roughness and glowing emission maps, capped by
//     a glittering aventurine slab; before it, on a post of the same stone, a dispersive glass orb with true per-eye
//     optics that focuses the low sun into a rainbow caustic on the stele's face
//   * the lake: rippled water with sun and lamp glints, lily pads that gather near the shores, foam rings where things
//     pierce it, low mist in soft lumps and a glowing haze (height fog, shaped volumes, the froxel fog grid), dappled
//     light; paper lanterns float on it, one carrying a second lamp, their colours changing from copy to copy
//   * a rock in the water carrying a gold Mandelbulb with a thin-film sheen; its power changes slightly from copy to
//     copy (implicit morph), and the rock is carved with cobble relief that moves the separation, not only the shading
//   * the foreground: stepping stones and reeds (alpha cut-outs, translucent), whose colour turns from spring to
//     autumn across the picture (drift fields)
//   * fireflies that come and go between repeats (per-copy presence) and a phantom star among the real ones that has
//     no colour of its own: it shows only in depth, when the picture is fused
//   * every compact thing is seen through its own stereo homology, so it looks as round as it is (st_round, on by
//     default); the bounce light is path traced, then filtered across twins (st_denoise_twin)
//
// WHAT IT LEAVES OUT, and why: the calls it has a better choice for, and the ones for looking inside a render.
//   * st_render is st_render_aux without the channels st_denoise_twin needs; st_denoise is the plain filter that
//     st_denoise_twin improves on (it also averages the copies of each point)
//   * st_warp compresses depth by moving the geometry itself, where st_warp_cw keeps the modelled world real;
//     st_round and st_round_auto choose or turn off the homologies by hand, where the default (on, chosen per object)
//     is what a scene wants; st_visible_geometry and st_cw_shapes set the visible world by hand, which st_round
//     builds; st_set_percopy shades every copy alone, without the light its twin found (slower, noisier); st_fog_off
//     drops the fog grid
//   * st_set_varbuf and st_set_sep2buf: how much each pixel sees what differs per copy, and the separation of what a
//     sheer surface shows behind it, for tools that read the render
//   * st_probe, st_trace_ray, st_relief_eval, st_implicit_eval, st_caustic_probe: questions to the engine about one
//     point or ray, for tools and tests (the example asks only for the counts that st_implicit_stats and
//     st_caustic_dump report)
#include <math.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>
#include <zlib.h>

// ------------------------------------------------------------------------------------------------------------------
// THE ENGINE'S API (src/api.h and the parts it names)

void st_camera(int w, int h, float e, float d, float xc, float yh);
int st_geometry(int ntri, const float *tri, const float *tnrm, const int *tmat, const int *tobj, int nsph,
                const float *sph, const int *smat, const int *sobj, const unsigned char *pflag, const float *tuv);
void st_bounds(float *out);
void st_materials(int n, const float *m);
int st_texture_add(int w, int h, const unsigned char *rgba);
int st_texture_add2(int w, int h, const unsigned char *rgba, int linear);
void st_tangents(const float *tan, const float *sgn);
void st_set_footprints(int on);
void st_set_drift(int nmat, const int *mdrift, int ndrift, const float *lut);
void st_sun(const float *dir, float ang_radius, const float *col);
void st_sky(const float *p);
void st_cloud_aspect(float a);
void st_env(int w, int h, const unsigned char *rgbe, float rot, float strength, int backdrop, float blend, float disc);
void st_lights(int n, const float *l);
void st_water(int on, float y, const float *p);
void st_light_budget(int n);
void st_light_budget2(int gi, int sec, int adapt);
void st_quality(int ns_sun, int ns_ao, int ns_light, int ns_gloss, float blend, float ao_range, float tol);
void st_gi(int bounces, float clamp);
void st_aa(int edge);
void st_aa_borrow(int on);
void st_highlights(float k);
void st_warp_cw(float gamma, float dn);
void st_optics_warp(int on);
void st_set_presence(int nobj, const uint64_t *masks, const unsigned char *vary);
void st_set_tint(int nobj, const float *tint);
void st_set_light_objects(int nl, const int *objs);
void st_set_optics(int on, float gain);
void st_implicits(int n, const float *objs, int np, const float *prog, const int *sphi);
void st_fog_params(const float *p);
void st_volumes(int n, const float *p);
void st_fog_grid(int nc, int ny, int ns, float s0, float s1);
void st_dapple(const float *p);
void st_caustics(int on, float rpx, float kdisc, int copies);
void st_perlin2(long n, const double *X, const double *Y, long long seed, int px, int py, double *out);
void st_perlin3(long n, const double *X, const double *Y, const double *Z, long long seed, int px, int py, int pz,
                double *out);
void st_field_eval(const float *prog, int n, const float *pts, float *out);
void st_implicit_stats(double *out);
void st_caustic_dump(float *out, int nmax, int *n);
void st_textures_clear(void);
void st_set_depthbuf(float *buf);
void st_render_aux(int y0, int y1, int osx, int osy, float *rgb, float *sep, float *aux, long *stats);
void st_denoise_twin(int w, int h, int y0, int y1, float *rgb, const float *sep, const float *aux, int iters,
                     float sig_l, float sig_n, float sig_s, float xc, float tol, const float *src, int bx0, int bx1);

// the engine's parameter slots used here (named as in src/scene.h)
enum { MS = 52 };
enum {
    MAT_ALB = 0, MAT_ROUGH = 3, MAT_METAL = 4, MAT_F0 = 5, MAT_TYPE = 6, MAT_IOR = 7, MAT_ABSORB = 8, MAT_EMIS = 11,
    MAT_TEX = 14, MAT_TEX_SCALE = 15, MAT_COL2 = 16, MAT_BUMP = 19, MAT_TRANSL = 20, MAT_WET = 21, MAT_MOSS = 22,
    MAT_MOSS_COL = 23, MAT_TEX_CONTRAST = 26, MAT_TEX_CELLS = 27, MAT_COURSE = 28, MAT_BLOCKS = 29, MAT_JOINT = 30,
    MAT_IMG_COL = 31, MAT_IMG_NORMAL = 32, MAT_NORMAL_STR = 33, MAT_IMG_MR = 34, MAT_IMG_EMIS = 35,
    MAT_ALPHA_CUT = 36, MAT_DETAIL = 37, MAT_DETAIL_PX = 38, MAT_MIRROR_REFL = 39, MAT_MIRROR_RIPPLE = 40,
    MAT_OPTIC = 41, MAT_FILM = 42, MAT_GLITTER = 43, MAT_FLAKE_PX = 44, MAT_DISP = 45, MAT_FLAKE_ROUGH = 46,
    MAT_SHEER = 47, MAT_PHANTOM = 48
};
enum { MT_STD = 0, MT_GLASS = 1, MT_EMIT = 2, MT_MIRROR = 3 };
enum { PT_NONE = 0, PT_MARBLE = 1, PT_STONE = 2, PT_FIBROUS = 3, PT_PAPER = 4, PT_MASONRY = 5 };
enum { F_SHADOW = 1, F_GLASS = 2, F_ALPHA = 8, F_CLIP = 16, F_VARY = 32, F_IMPL = 64 };
enum {
    SKY_ZENITH = 0, SKY_HORIZON = 3, SKY_GROUND = 6, SKY_GLOW = 9, SKY_GLOW_WIDTH = 12, SKY_GLOW_STR = 13,
    SKY_GLOW_WIDE = 14, SKY_GRADIENT = 15, SKY_GLOW_HUG = 16, SKY_SUN_DISC = 17, SKY_CLOUD_COVER = 20,
    SKY_CLOUD_R = 22, SKY_CLOUD_SOFT = 23, SKY_CLOUD_ALPHA = 25, SKY_CLOUD_SEED = 27, SKY_CLOUD_LIT = 30,
    SKY_CLOUD_SHADE = 33, SKY_HORIZON_AWAY = 37, SKY_STARS = 40, SKY_STAR_CELLS = 41, SKY_STAR_CELL_EL = 42,
    SKY_STAR_SHARE = 43, SKY_STAR_SIZE = 44, SKY_STAR_FADE0 = 45, SKY_STAR_FADE1 = 46, SKY_CLOUD_TYPE = 47,
    SKY_DECK_H = 48, SKY_CLOUD_SIGMA = 49, SKY_MILKY = 50, SKY_MILKY_EL = 51, SKY_AURORA = 52, SKY_AURORA_LO = 53,
    SKY_AURORA_HI = 56, SKY_AURORA_BASE = 59, SKY_AURORA_HEIGHT = 60, SKY_DECK_SEP = 61, SKY_DOME = 62,
    SKY_TOWER_H = 63
};
enum {
    WAT_RIPPLE_Z = 0, WAT_RIPPLE_X = 1, WAT_WAVELEN = 2, WAT_CELLS = 3, WAT_REFL = 4, WAT_F0 = 5, WAT_TINT = 6,
    WAT_BODY = 9, WAT_WIND = 12, WAT_WIND_FREQ = 13, WAT_MICRO = 14, WAT_GLINT_ROUGH = 15, WAT_GLOW = 16,
    WAT_COVER = 17, WAT_PIECE = 18, WAT_PIECE_COL = 19, WAT_PIECE_TYPE = 22, WAT_GATHER = 23,
    WAT_GATHER_REACH = 24, WAT_SEED = 25, WAT_PIECE_MIN = 26, WAT_RING = 27, WAT_BLUR = 28, WAT_PIECE_COL2 = 29,
    WAT_RING_COL = 32, WAT_SHEEN = 35, WAT_PATCHY = 36, WAT_SKY_SURF = 37
};
enum { PIECE_PADS = 0 };
enum {
    FOG_MIST = 0, FOG_MIST_H = 1, FOG_HAZE = 2, FOG_LUMP_SIZE = 3, FOG_LUMP_CELLS = 4, FOG_LUMP_LEVEL = 5,
    FOG_LUMP_FLOOR = 6, FOG_G = 7, FOG_SKY_LIGHT = 8, FOG_DENSITY = 9, FOG_ALBEDO = 10, FOG_ISO = 11,
    FOG_FADE_Z0 = 12, FOG_FADE_Z1 = 13, FOG_HAZE_H = 14, FOG_GLOW = 15, FOG_GLOW_G = 18, FOG_SELF_SHADOW = 20,
    FOG_OCTAVES = 21, FOG_SHADOW_LEN = 22, FOG_VOL_SHADOW = 23
};
enum {
    VS = 24, VOL_SHAPE = 0, VOL_CENTRE = 1, VOL_HALF = 4, VOL_SIGMA = 7, VOL_NOISE = 8, VOL_BAND = 9, VOL_SOFT = 10,
    VOL_ALB = 11, VOL_EMIS = 14, VOL_SEED = 17, VOL_FEATURE = 19
};
enum { DAP_DEPTH = 0, DAP_CELLS = 1, DAP_SOFT = 2, DAP_LIT = 3, DAP_SEED = 4, DAP_SLANT = 5, DAP_ZSCALE = 6 };
enum { DNU = 160, DCH = 9, DCONST = 8 };
enum { DR_TINT = 0, DR_GLOW = 3, DR_KEEP = 4, DR_COVER = 5, DR_COVER_COL = 6 };
enum { DK_SCALE = 0, DK_TOPS = 1, DK_ROUGH = 2, DK_EDGE = 3, DK_ALT_Y = 4, DK_ALT_RISE = 5, DK_RECOLOUR = 6 };
enum { OV_PRESENCE = 1, OV_TINT = 2 };
enum { IM_TORUS = 3, IM_ELLIPSOID = 7, IM_XFORM = 40, IM_DISP = 60, IM_MBULB = 80 };
enum { IMPN = 16 };

// ------------------------------------------------------------------------------------------------------------------
// LAYOUT.  World units are picture pixels at the picture plane of a 1920-wide picture; KS scales them to the picture
// asked for, so every size renders the same picture.  The eye is at (0, 0, -D), y points down, the lake lies at y = GY.

static float KS;                                         // picture width / 1920
static const float E0 = 1920 / 7.0f, D0 = 12 * 1920 / 7.0f;
#define GY (0.30f * D0)                                  // the lake's surface, below the eye
#define ZI (1.55f * D0)                                  // the island
#define ZR (1.0f * D0)                                   // the rock with the Mandelbulb
#define ZN (0.62f * D0)                                  // the foreground stones and reeds
#define ZP (1.25f * D0)                                  // the phantom star, in the sky

static inline float rep_at(float z) { return z * E0 / D0; }      // one repeat's width at depth z

// materials
enum {
    M_MASONRY, M_GATE, M_VEIL, M_WOOD, M_PAPER, M_AVENTURINE, M_GLASS, M_GOLD, M_ROCK, M_POOL, M_REED, M_MOUNTAIN,
    M_FIREFLY, M_PHANTOM, M_STELE, M_STONE, M_LACQUER, M_ROOF, M_EAVE_LAMP, M_FLOAT, NMATS
};
// objects (presence, tints, lights and the roundness rig all go by object)
enum { O_LAND, O_ISLAND, O_GATE, O_STELE, O_LANTERN, O_PAGODA, O_ORB, O_PEDESTAL, O_ROCK, O_BULB, O_PHANTOM,
       O_REEDS, O_STONES, O_EAVE_LAMPS, O_FLOATERS, O_FIREFLY0, NOBJ = O_FIREFLY0 + 6 };

// ------------------------------------------------------------------------------------------------------------------
// GEOMETRY BUFFERS

typedef struct { float x, y, z; } P3;
static inline P3 p3(float x, float y, float z) { return (P3){x, y, z}; }
static inline P3 psub(P3 a, P3 b) { return p3(a.x - b.x, a.y - b.y, a.z - b.z); }
static inline P3 padd(P3 a, P3 b) { return p3(a.x + b.x, a.y + b.y, a.z + b.z); }
static inline P3 pmul(P3 a, float k) { return p3(a.x * k, a.y * k, a.z * k); }
static inline P3 pcross(P3 a, P3 b) { return p3(a.y * b.z - a.z * b.y, a.z * b.x - a.x * b.z, a.x * b.y - a.y * b.x); }
static inline float pdot(P3 a, P3 b) { return a.x * b.x + a.y * b.y + a.z * b.z; }
static inline P3 pnorm(P3 a) { float l = sqrtf(pdot(a, a)); return l > 0 ? pmul(a, 1 / l) : p3(0, -1, 0); }

static float *TRI, *TNM, *TUV;
static int *TMAT, *TOBJ, NT, CAP;
static unsigned char *TFL;
static float SPH[64 * 4];
static int SMAT[64], SOBJ[64], SIMP[64], NS;
static unsigned char SFL[64];

// a triangle (corners in reference units) with its corner normals and texture coordinates
static void tri_n(P3 a, P3 b, P3 c, P3 na, P3 nb, P3 nc, const float *uv, int mat, int obj, int flags) {
    if (NT == CAP) {
        CAP = CAP ? CAP * 2 : 4096;
        TRI = realloc(TRI, sizeof(float) * 9 * CAP);
        TNM = realloc(TNM, sizeof(float) * 9 * CAP);
        TUV = realloc(TUV, sizeof(float) * 6 * CAP);
        TMAT = realloc(TMAT, sizeof(int) * CAP);
        TOBJ = realloc(TOBJ, sizeof(int) * CAP);
        TFL = realloc(TFL, CAP + 64);
    }
    P3 v[3] = {a, b, c}, n[3] = {na, nb, nc};
    for (int k = 0; k < 3; k++) {
        float *t = TRI + NT * 9 + k * 3, *m = TNM + NT * 9 + k * 3;
        t[0] = v[k].x * KS;
        t[1] = v[k].y * KS;
        t[2] = v[k].z * KS;
        m[0] = n[k].x;
        m[1] = n[k].y;
        m[2] = n[k].z;
    }
    static const float uv0[6] = {0, 0, 1, 0, 0, 1};
    memcpy(TUV + NT * 6, uv ? uv : uv0, sizeof(float) * 6);
    TMAT[NT] = mat;
    TOBJ[NT] = obj;
    TFL[NT] = (unsigned char)flags;
    NT++;
}

// a flat quad a b c d (counter-clockwise seen from the side its normal n faces), texture u along a-b, v along a-d
static void quad(P3 a, P3 b, P3 c, P3 d, float us, float vs, int mat, int obj, int flags) {
    P3 n = pnorm(pcross(psub(b, a), psub(d, a)));
    float uv1[6] = {0, 0, us, 0, us, vs}, uv2[6] = {0, 0, us, vs, 0, vs};
    tri_n(a, b, c, n, n, n, uv1, mat, obj, flags);
    tri_n(a, c, d, n, n, n, uv2, mat, obj, flags);
}

// an axis-aligned box from (x0, y0, z0) to (x1, y1, z1); texture scale: world units per texture unit (0: 1 per face)
static void box(float x0, float y0, float z0, float x1, float y1, float z1, float ts, int mat, int obj, int flags) {
    P3 v[8] = {p3(x0, y0, z0), p3(x1, y0, z0), p3(x1, y1, z0), p3(x0, y1, z0),
               p3(x0, y0, z1), p3(x1, y0, z1), p3(x1, y1, z1), p3(x0, y1, z1)};
    int f[6][4] = {{0, 1, 2, 3}, {5, 4, 7, 6}, {4, 0, 3, 7}, {1, 5, 6, 2}, {4, 5, 1, 0}, {3, 2, 6, 7}};
    for (int i = 0; i < 6; i++) {
        P3 a = v[f[i][0]], b = v[f[i][1]], d = v[f[i][3]];
        float us = ts > 0 ? sqrtf(pdot(psub(b, a), psub(b, a))) / ts : 1;
        float vs = ts > 0 ? sqrtf(pdot(psub(d, a), psub(d, a))) / ts : 1;
        quad(a, b, v[f[i][2]], d, us, vs, mat, obj, flags);
    }
}

// a sphere (centre, radius in reference units); imp: the implicit object it bounds (-1: a plain sphere)
static void sphere(P3 c, float r, int mat, int obj, int flags, int imp) {
    SPH[NS * 4] = c.x * KS;
    SPH[NS * 4 + 1] = c.y * KS;
    SPH[NS * 4 + 2] = c.z * KS;
    SPH[NS * 4 + 3] = r * KS;
    SMAT[NS] = mat;
    SOBJ[NS] = obj;
    SFL[NS] = (unsigned char)(flags | (imp >= 0 ? F_IMPL : 0));
    SIMP[NS] = imp;
    NS++;
}

// ------------------------------------------------------------------------------------------------------------------
// SMALL HELPERS

static uint32_t RNG = 12345u;
static float frand(void) {
    RNG = RNG * 1664525u + 1013904223u;
    return (RNG >> 8) / 16777216.0f;
}
static inline float clamp01(float x) { return x < 0 ? 0 : x > 1 ? 1 : x; }
static inline float smooth(float a, float b, float x) {
    float t = clamp01((x - a) / (b - a));
    return t * t * (3 - 2 * t);
}
static inline unsigned char byte(float x) { return (unsigned char)(clamp01(x) * 255 + 0.5f); }

// periodic noise from the engine's own tool (st_perlin2), n points at once
static void perlin2(int n, const double *x, const double *y, long long seed, int px, double *out) {
    st_perlin2(n, x, y, seed, px, 0, out);
}

// ------------------------------------------------------------------------------------------------------------------
// THE FAR SHORE: three ranges of steep karst hills one behind the other (foothills, a ridge, the high peaks), each a
// profile across the repeat that rises and falls again in depth, made as one mesh over (copy coordinate, depth).  The
// copy coordinate c = x / (A z) repeats with period 1, so a mesh over c in [-0.5, 0.5] that is periodic in c, clipped
// to its repeat, joins its copies into one range with no seam.  Heights are set in picture pixels, so the haze grades
// the ranges.

static void mountains(void) {
    enum { NC = 192, NZ = 90, NL = 3 };
    const float z0 = 6.5f * D0, z1 = 60 * D0;
    static const float tl[NL] = {0.12f, 0.4f, 0.78f}, wl[NL] = {0.07f, 0.11f, 0.14f}, amp[NL] = {38, 78, 150};
    static const int cells[NL] = {7, 5, 3};
    static double X[NC + 1], Y[NC + 1], F[(NC + 1) * (NZ + 1)], G[(NC + 1) * (NZ + 1)], P[NL][NC + 1], N[NC + 1];
    for (int l = 0; l < NL; l++) {
        for (int i = 0; i <= NC; i++) { X[i] = (double)i / NC * cells[l]; Y[i] = 3.7 * l + 0.5; }
        perlin2(NC + 1, X, Y, 11 + l, cells[l], N);
        for (int i = 0; i <= NC; i++) {
            float r = clamp01(0.5f + 0.75f * (float)N[i]);                    // rounded crowns, steep flanks
            P[l][i] = 0.1f + 0.9f * powf(r, 3.2f);
        }
    }
    for (int j = 0; j <= NZ; j++) for (int i = 0; i <= NC; i++) {
        F[j * (NC + 1) + i] = (double)i / NC * 16;
        G[j * (NC + 1) + i] = (double)j / NZ * 12;
    }
    double *fine = malloc(sizeof(double) * (NC + 1) * (NZ + 1));
    perlin2((NC + 1) * (NZ + 1), F, G, 17, 16, fine);
    static P3 V[(NC + 1) * (NZ + 1)];
    for (int j = 0; j <= NZ; j++) {
        float t = (float)j / NZ, z = z0 * powf(z1 / z0, t);
        for (int i = 0; i <= NC; i++) {
            int k = j * (NC + 1) + i;
            float c = (float)i / NC - 0.5f, px = 0;
            for (int l = 0; l < NL; l++) {
                float u = (t - tl[l]) / wl[l];
                px = fmaxf(px, amp[l] * (float)P[l][i] * expf(-u * u));
            }
            px *= 1 + 0.06f * (float)fine[k];                                   // height on screen
            V[k] = p3(c * rep_at(z), GY + 12 * (1 - smooth(0, 0.03f, t)) - px * (D0 + z) / D0, z);
        }
    }
    free(fine);
    for (int j = 0; j < NZ; j++) for (int i = 0; i < NC; i++) {
        P3 a = V[j * (NC + 1) + i], b = V[j * (NC + 1) + i + 1], c = V[(j + 1) * (NC + 1) + i + 1],
           d = V[(j + 1) * (NC + 1) + i];
        float s = 1.0f / 40;
        float uv1[6] = {a.x * s, a.z * s * 0.1f, b.x * s, b.z * s * 0.1f, c.x * s, c.z * s * 0.1f};
        float uv2[6] = {a.x * s, a.z * s * 0.1f, c.x * s, c.z * s * 0.1f, d.x * s, d.z * s * 0.1f};
        P3 n1 = pnorm(pcross(psub(c, a), psub(b, a))), n2 = pnorm(pcross(psub(d, a), psub(c, a)));
        if (n1.y > 0) n1 = pmul(n1, -1);
        if (n2.y > 0) n2 = pmul(n2, -1);
        tri_n(a, c, b, n1, n1, n1, uv1, M_MOUNTAIN, O_LAND, F_SHADOW | F_CLIP);
        tri_n(a, d, c, n2, n2, n2, uv2, M_MOUNTAIN, O_LAND, F_SHADOW | F_CLIP);
    }
}

// ------------------------------------------------------------------------------------------------------------------
// THE ISLAND

#define TOPY (GY - 0.034f * D0)                         // the embankment's top
#define PX 140.0f                                       // the pagoda's axis
#define PZ (ZI + 0.03f * D0)
#define PH0 150.0f                                      // its lowest tier's height
#define LAMP p3(61, TOPY - 100, PZ - 79)                // the paper lantern and the lamp in it, under the lowest eave

static void island(void) {
    float R = rep_at(ZI);
    // the embankment: wider than its repeat and clipped to it, so its copies join into one wall
    box(-0.75f * R, TOPY, ZI - 0.16f * D0, 0.75f * R, GY + 60, ZI + 0.3f * D0, 60, M_MASONRY, O_ISLAND,
        F_SHADOW | F_CLIP);
    // the reflecting pool: a strip of still mirror let into the embankment's top
    quad(p3(-0.75f * R, TOPY - 0.6f, ZI - 0.12f * D0), p3(0.75f * R, TOPY - 0.6f, ZI - 0.12f * D0),
         p3(0.75f * R, TOPY - 0.6f, ZI - 0.05f * D0), p3(-0.75f * R, TOPY - 0.6f, ZI - 0.05f * D0), 4, 1,
         M_POOL, O_ISLAND, F_CLIP);

    // the stele: a carved pillar, its front face carrying the four image maps (colour, normal, metal/roughness,
    // glowing runes), capped with a slab of glittering aventurine; the glass orb stands before it on a post, where the
    // low sun from the left focuses through it onto the stele's face (a ball lens focuses about 1.5 radii from its
    // centre, so the orb stands that far from the face along the light)
    float sx = 20, sw = 52, sh = 118, sz = ZI - 0.025f * D0, sd = 40;
    box(sx - sw / 2, TOPY - sh, sz, sx + sw / 2, TOPY, sz + sd, 0, M_STONE, O_STELE, F_SHADOW);
    quad(p3(sx - sw / 2, TOPY, sz - 0.5f), p3(sx + sw / 2, TOPY, sz - 0.5f), p3(sx + sw / 2, TOPY - sh, sz - 0.5f),
         p3(sx - sw / 2, TOPY - sh, sz - 0.5f), 1, 1, M_STELE, O_STELE, F_SHADOW);
    box(sx - sw / 2 - 6, TOPY - sh - 12, sz - 6, sx + sw / 2 + 6, TOPY - sh, sz + sd + 6, 0, M_AVENTURINE, O_PEDESTAL,
        F_SHADOW);
    box(sx - 60, TOPY - 34, sz - 42, sx - 32, TOPY, sz - 14, 0, M_AVENTURINE, O_PEDESTAL, F_SHADOW);
    sphere(p3(sx - 46, TOPY - 70, sz - 28), 36, M_GLASS, O_ORB, F_SHADOW | F_GLASS, -1);
}

// ------------------------------------------------------------------------------------------------------------------
// THE PAGODA: five lacquered tiers under glazed roofs with lifted corners, a gilded spire.  Things may rise as high as
// they like (only their width is bound to the repeat), so it climbs past the horizon into the sky.  The paper lantern
// hangs from the lowest eave; smaller lanterns from the others.

// one roof: eave square of half-width we at height y (its corners lifted by lift), rising by rh to half-width wt
static void roof(float y, float we, float wt, float rh, float lift) {
    for (int f = 0; f < 4; f++) {
        // corners of this side in turn (x, z offsets), seen from outside, counter-clockwise from above-left
        static const float cx[5] = {-1, 1, 1, -1, -1}, cz[5] = {-1, -1, 1, 1, -1};
        P3 a = p3(PX + cx[f] * we, y - lift, PZ + cz[f] * we);
        P3 b = p3(PX + cx[f + 1] * we, y - lift, PZ + cz[f + 1] * we);
        P3 m = p3((a.x + b.x) / 2, y, (a.z + b.z) / 2);
        P3 ta = p3(PX + cx[f] * wt, y - rh, PZ + cz[f] * wt), tb = p3(PX + cx[f + 1] * wt, y - rh, PZ + cz[f + 1] * wt);
        P3 tm = p3((ta.x + tb.x) / 2, y - rh, (ta.z + tb.z) / 2);
        float u = we / 12, v = 3;
        quad(a, m, tm, ta, u, v, M_ROOF, O_PAGODA, F_SHADOW);
        quad(m, b, tb, tm, u, v, M_ROOF, O_PAGODA, F_SHADOW);
    }
    // the underside, dark wood seen from below
    float yu = y - lift * 0.5f;
    quad(p3(PX - we, yu, PZ + we), p3(PX + we, yu, PZ + we), p3(PX + we, yu, PZ - we), p3(PX - we, yu, PZ - we), 2, 2,
         M_WOOD, O_PAGODA, F_SHADOW);
}

static void pagoda(void) {
    box(PX - 58, TOPY - 14, PZ - 58, PX + 58, TOPY, PZ + 58, 30, M_STONE, O_PAGODA, F_SHADOW);
    float yb = TOPY - 14, h = PH0;
    for (int i = 0; i < 5; i++) {
        float hw = 46 - 4.5f * i, we = hw + 36 - 2.5f * i;
        box(PX - hw, yb - h, PZ - hw, PX + hw, yb, PZ + hw, 24, M_LACQUER, O_PAGODA, F_SHADOW);
        float yr = yb - h;
        roof(yr, we, hw - 4, 32, 12);
        // lanterns at the front corners of the eaves (the paper lantern hangs from the lowest one's left)
        for (int sgn = -1; sgn <= 1; sgn += 2) {
            if (i == 0 && sgn < 0) continue;
            P3 c = p3(PX + sgn * (we - 3), yr - 12 + 16, PZ - we + 3);
            box(c.x - 0.6f, c.y - 16, c.z - 0.6f, c.x + 0.6f, c.y - 6, c.z + 0.6f, 30, M_WOOD, O_PAGODA, 0);
            sphere(c, 7 - 0.6f * i, M_EAVE_LAMP, O_EAVE_LAMPS, 0, -1);
        }
        yb = yr - 22;
        h *= 0.9f;
    }
    // the spire: a gilded mast with rings
    box(PX - 3, yb - 190, PZ - 3, PX + 3, yb + 22, PZ + 3, 30, M_GOLD, O_PAGODA, F_SHADOW);
    for (int k = 0; k < 4; k++) sphere(p3(PX, yb - 40 - 38 * k, PZ), 9 - 1.4f * k, M_GOLD, O_PAGODA, F_SHADOW, -1);
    // the paper lantern on its cord from the lowest eave's left corner
    box(LAMP.x - 0.8f, TOPY - 14 - PH0 - 12, LAMP.z - 0.8f, LAMP.x + 0.8f, LAMP.y - 22, LAMP.z + 0.8f, 30, M_WOOD,
        O_PAGODA, 0);
    sphere(LAMP, 22, M_PAPER, O_LANTERN, 0, -1);                  // casts no shadow: the lamp inside shines out
}

// the veil hanging in the moon gate (the gate itself is implicit: see implicits())
#define GX (-95.0f)
#define GR 92.0f
#define GZ (ZI + 0.02f * D0)
static void veil(void) {
    P3 c = p3(GX, TOPY - GR - 18, GZ), n = p3(0, 0, -1);
    float r = 0.86f * GR;
    for (int k = 0; k < 32; k++) {
        float a0 = k * 6.2832f / 32, a1 = (k + 1) * 6.2832f / 32;
        P3 q0 = p3(c.x + r * cosf(a0), c.y + r * sinf(a0), c.z), q1 = p3(c.x + r * cosf(a1), c.y + r * sinf(a1), c.z);
        float uv[6] = {0.5f, 0.5f, 0.5f + 0.5f * cosf(a0), 0.5f + 0.5f * sinf(a0), 0.5f + 0.5f * cosf(a1),
                       0.5f + 0.5f * sinf(a1)};
        tri_n(c, q1, q0, n, n, n, uv, M_VEIL, O_GATE, F_SHADOW);
    }
}

// ------------------------------------------------------------------------------------------------------------------
// THE FOREGROUND: reeds (cut-out blades on crossed quads) and stepping stones that pierce the water

static void reeds(float x, float z, float h, float w) {
    for (int k = 0; k < 3; k++) {
        float a = k * 1.047f + 0.3f, dx = cosf(a) * w, dz = sinf(a) * w;
        quad(p3(x - dx, GY + 10, z - dz), p3(x + dx, GY + 10, z + dz), p3(x + dx, GY - h, z + dz),
             p3(x - dx, GY - h, z - dz), 1, 1, M_REED, O_REEDS, F_SHADOW | F_ALPHA);
    }
}

static void foreground(void) {
    float R = rep_at(ZN);
    sphere(p3(-0.18f * R, GY + 12, ZN), 30, M_STONE, O_STONES, F_SHADOW, -1);
    sphere(p3(0.22f * R, GY + 16, ZN + 0.06f * D0), 34, M_STONE, O_STONES, F_SHADOW, -1);
    reeds(0.42f * R, ZN - 0.03f * D0, 150, 38);
    reeds(-0.40f * R, ZN + 0.1f * D0, 120, 32);
}

// paper lanterns floating on the lake; the nearest carries a lamp, lighting the rock and its Mandelbulb from in front
#define FLOAT0 p3(62, GY - 9, 0.86f * D0)
static void floaters(void) {
    static const float at[6][2] = {{0.86f, 0}, {0.74f, -0.34f}, {1.12f, 0.36f}, {1.3f, -0.2f}, {0.97f, -0.4f},
                                   {1.42f, 0.12f}};
    for (int k = 0; k < 6; k++) {
        float z = at[k][0] * D0, x = k ? at[k][1] * rep_at(z) : FLOAT0.x, r = 10 + 2 * frand();
        box(x - r, GY - 1.7f * r, z - r, x + r, GY + 3, z + r, 2 * r, M_FLOAT, O_FLOATERS, 0);
    }
}

// fireflies: tiny glowing spheres over the water in six small swarms, each present in some copies only.  A swarm
// strings out along a path through 3D noise (st_perlin3), as a swarm drifts.
static void fireflies(void) {
    enum { NF = 4 };
    double X[NF], Y[NF], Z[NF], dx[NF], dy[NF];
    for (int g = 0; g < 6; g++) {
        float z = (1.0f + 1.0f * frand()) * D0, R = rep_at(z), x0 = (frand() - 0.5f) * 0.6f * R;
        float y0 = GY - 90 - 220 * frand();
        for (int k = 0; k < NF; k++) { X[k] = 0.4 * k; Y[k] = 1.7 * g; Z[k] = 0.5; }
        st_perlin3(NF, X, Y, Z, 21, 0, 0, 0, dx);
        st_perlin3(NF, X, Y, Z, 22, 0, 0, 0, dy);
        for (int k = 0; k < NF; k++)
            sphere(p3(x0 + 30 * k + 90 * (float)dx[k], y0 + 70 * (float)dy[k], z), 3.2f, M_FIREFLY, O_FIREFLY0 + g,
                   F_VARY, -1);
    }
}

// the phantom star: a five-pointed slab with no colour of its own, seen only in depth.  It hangs in front of the stars,
// whose fine, irregular field hides the shift a phantom makes in its background from repeat to repeat.
static void phantom(void) {
    P3 c = p3(0, -720, ZP);
    float ro = 95, ri = 40, t = 6;
    for (int k = 0; k < 10; k++) {
        float a0 = -1.5708f + k * 0.6283f, a1 = a0 + 0.6283f;
        float r0 = k & 1 ? ri : ro, r1 = k & 1 ? ro : ri;
        P3 q0 = p3(c.x + r0 * cosf(a0), c.y + r0 * sinf(a0), c.z - t);
        P3 q1 = p3(c.x + r1 * cosf(a1), c.y + r1 * sinf(a1), c.z - t);
        P3 n = p3(0, 0, -1);
        tri_n(p3(c.x, c.y, c.z - t), q0, q1, n, n, n, 0, M_PHANTOM, O_PHANTOM, 0);
    }
}

// ------------------------------------------------------------------------------------------------------------------
// IMPLICIT SURFACES: the moon gate, the carved rock and the Mandelbulb (each bounded by a sphere flagged F_IMPL).  The
// programs are made before the geometry: the Mandelbulb is seated on the rock by evaluating both fields
// (st_field_eval), and its bounding sphere goes into the geometry.

static float PROG[32 * IMPN], OBJS[3 * 16];
static int NPROG, P0;                                    // nodes made; where the program being made starts
static P3 BULB;                                          // the Mandelbulb's centre, seated on the rock

static float *node(int op, int ca, int cb) {
    float *n = PROG + NPROG * IMPN;
    memset(n, 0, sizeof(float) * IMPN);
    n[0] = (float)op;
    n[1] = (float)ca;
    n[2] = (float)cb;
    NPROG++;
    return n + 3;
}

// the index of the next node within its own program (an object's nodes are numbered from its program's start)
static inline int next_node(void) { return NPROG + 1 - P0; }

// a transform node: field point = R (p - c) / s, with R the rotation about x by ax then about y by ay
static void xform(int child, P3 c, float s, float ax, float ay) {
    float *q = node(IM_XFORM, child, 0);
    float cx = cosf(ax), sx = sinf(ax), cy = cosf(ay), sy = sinf(ay);
    float Rm[9] = {cy, sy * sx, sy * cx, 0, cx, -sx, -sy, cy * sx, cy * cx};
    for (int i = 0; i < 9; i++) q[i] = Rm[i] / (s * KS);
    q[9] = c.x * KS;
    q[10] = c.y * KS;
    q[11] = c.z * KS;
    q[12] = s * KS;
}

// the field of the program that starts at node first, at point p (reference units)
static float field_at(int first, P3 p) {
    float pt[3] = {p.x * KS, p.y * KS, p.z * KS}, f;
    st_field_eval(PROG + first * IMPN, 1, pt, &f);
    return f;
}

// where the vertical line through (x, z) crosses the surface between heights ya (outside) and yb (inside)
static float surface_y(int first, float x, float z, float ya, float yb) {
    for (int it = 0; it < 40; it++) {
        float ym = 0.5f * (ya + yb);
        if (field_at(first, p3(x, ym, z)) > 0) ya = ym;
        else yb = ym;
    }
    return 0.5f * (ya + yb);
}

static void rock_prog(void) {                                    // an ellipsoid carved into cobbles
    P0 = NPROG;
    xform(next_node(), p3(0, GY + 12, ZR), 125, 0, 0.4f);
    float *d = node(IM_DISP, next_node(), 0);
    d[0] = 0.06f; d[1] = 0.22f; d[2] = 2; d[3] = 2; d[7] = 0.7f;
    float *e = node(IM_ELLIPSOID, 0, 0);
    e[0] = 1; e[1] = 0.42f; e[2] = 0.75f;
}

static void bulb_prog(P3 c) {                                    // a power 8 Mandelbulb, turned
    P0 = NPROG;
    xform(next_node(), c, 78, -0.5f, 0.6f);
    float *m = node(IM_MBULB, 0, 0);
    m[0] = 8; m[1] = 8;
}

static void gate_prog(void) {                                    // a torus standing upright, carved with fine relief
    P0 = NPROG;
    xform(next_node(), p3(GX, TOPY - GR - 18, GZ), GR, 1.5708f, 0);
    float *d = node(IM_DISP, next_node(), 0);
    d[0] = 0.025f; d[1] = 0.07f; d[2] = 3; d[3] = 0; d[7] = 0.6f;
    float *t = node(IM_TORUS, 0, 0);
    t[0] = 1; t[1] = 0.15f;
}

static void programs(void) {
    NPROG = 0;
    rock_prog();
    float top = surface_y(0, 0, ZR, GY - 200, GY + 12);          // the rock's crown
    P3 c0 = p3(0, GY - 120, ZR);
    bulb_prog(c0);
    float low = surface_y(3, 0, ZR, c0.y + 1.4f * 78, c0.y);    // the Mandelbulb's underside, below its centre
    NPROG = 3;
    BULB = p3(0, top - (low - c0.y) + 6, ZR);                    // resting on the crown, sunk a little into it
    bulb_prog(BULB);
    gate_prog();
    // object rows: program start, march step, precision, colours, then the morph
    memset(OBJS, 0, sizeof OBJS);
    float *o = OBJS;                                             // 0: the moon gate
    o[0] = 5; o[1] = 0.9f;
    o[3] = o[4] = o[5] = 1;
    o[6] = 0.8f; o[7] = 0.74f; o[8] = 0.66f;
    o = OBJS + 16;                                               // 1: the rock (relief that moves the separation)
    o[0] = 0; o[1] = 0.8f;
    o[3] = 0.9f; o[4] = 0.88f; o[5] = 0.84f;
    o[6] = 0.55f; o[7] = 0.52f; o[8] = 0.5f;
    o = OBJS + 32;                                               // 2: the Mandelbulb, its power 0.1 more per copy
    o[0] = 3; o[1] = 0.65f;
    o[3] = 1.0f; o[4] = 0.9f; o[5] = 0.75f;
    o[6] = 0.75f; o[7] = 0.32f; o[8] = 0.38f;
    o[9] = 1.3f;
    o[10] = 1 + 1; o[11] = 0; o[12] = 0.1f;                      // MORPH: its node 1 (the power), parameter 0
}

static void implicit_bounds(void) {
    sphere(p3(GX, TOPY - GR - 18, GZ), GR * 1.2f, M_GATE, O_GATE, F_SHADOW, 0);
    sphere(p3(0, GY + 12, ZR), 140, M_ROCK, O_ROCK, F_SHADOW, 1);
    sphere(BULB, 78 * 1.25f, M_GOLD, O_BULB, F_SHADOW, 2);
}

static void implicits(void) {
    int sphi[64];
    for (int i = 0; i < NS; i++) sphi[i] = SIMP[i];
    st_implicits(3, OBJS, NPROG, PROG, sphi);
}

// ------------------------------------------------------------------------------------------------------------------
// MATERIALS

static float MATS[NMATS * MS];

static float *mat(int i, float r, float g, float b, float rough) {
    float *m = MATS + i * MS;
    m[MAT_ALB] = r;
    m[MAT_ALB + 1] = g;
    m[MAT_ALB + 2] = b;
    m[MAT_ROUGH] = rough;
    m[MAT_F0] = 0.04f;
    m[MAT_IOR] = 1.5f;
    return m;
}
static inline void set3(float *m, int slot, float a, float b, float c) {
    m[slot] = a;
    m[slot + 1] = b;
    m[slot + 2] = c;
}

static void materials(int tex_reed, int tex_col, int tex_nrm, int tex_mr, int tex_emis) {
    float *m;
    m = mat(M_MASONRY, 0.5f, 0.5f, 0.52f, 0.8f);
    m[MAT_TEX] = PT_MASONRY; m[MAT_TEX_SCALE] = 22 * KS; set3(m, MAT_COL2, 0.28f, 0.29f, 0.32f);
    m[MAT_COURSE] = 26 * KS; m[MAT_BLOCKS] = 9; m[MAT_JOINT] = 0.09f; m[MAT_TEX_CELLS] = 9; m[MAT_BUMP] = 0.6f;
    m[MAT_WET] = 34 * KS; m[MAT_MOSS] = 0.7f; set3(m, MAT_MOSS_COL, 0.16f, 0.26f, 0.07f);
    m[MAT_DETAIL] = 0.35f; m[MAT_DETAIL_PX] = 5 * KS;

    m = mat(M_GATE, 0.78f, 0.7f, 0.6f, 0.75f);
    m[MAT_TEX] = PT_STONE; m[MAT_TEX_SCALE] = 30 * KS; set3(m, MAT_COL2, 0.62f, 0.52f, 0.44f); m[MAT_BUMP] = 0.3f;

    m = mat(M_VEIL, 0.82f, 0.66f, 0.92f, 0.6f);
    m[MAT_SHEER] = 0.55f; m[MAT_TRANSL] = 0.6f;

    m = mat(M_WOOD, 0.34f, 0.2f, 0.11f, 0.65f);
    m[MAT_TEX] = PT_FIBROUS; m[MAT_TEX_SCALE] = 10 * KS; set3(m, MAT_COL2, 0.2f, 0.11f, 0.05f);

    m = mat(M_PAPER, 1.0f, 0.86f, 0.62f, 0.9f);
    m[MAT_TYPE] = MT_EMIT; set3(m, MAT_EMIS, 1.9f, 0.8f, 0.24f);
    m[MAT_TEX] = PT_PAPER; m[MAT_TEX_SCALE] = 8 * KS; m[MAT_TRANSL] = 0.8f;

    m = mat(M_AVENTURINE, 0.04f, 0.05f, 0.08f, 0.25f);
    m[MAT_GLITTER] = 0.7f; m[MAT_FLAKE_PX] = 8; m[MAT_FLAKE_ROUGH] = 0.18f;

    m = mat(M_GLASS, 1, 1, 1, 0);
    m[MAT_TYPE] = MT_GLASS; m[MAT_IOR] = 1.52f; m[MAT_DISP] = 0.03f; m[MAT_OPTIC] = 1;
    set3(m, MAT_ABSORB, 0.0016f / KS, 0.0004f / KS, 0.0009f / KS); set3(m, MAT_COL2, 0.6f, 0.95f, 0.85f);

    m = mat(M_GOLD, 1.0f, 0.78f, 0.42f, 0.28f);
    m[MAT_METAL] = 1; m[MAT_F0] = 0.9f; m[MAT_FILM] = 380;

    m = mat(M_ROCK, 0.5f, 0.48f, 0.45f, 0.85f);
    m[MAT_TEX] = PT_STONE; m[MAT_TEX_SCALE] = 25 * KS; set3(m, MAT_COL2, 0.35f, 0.33f, 0.31f);
    m[MAT_WET] = 26 * KS; m[MAT_MOSS] = 0.8f; set3(m, MAT_MOSS_COL, 0.14f, 0.24f, 0.06f);
    m[MAT_DETAIL] = 0.4f; m[MAT_DETAIL_PX] = 5 * KS;

    m = mat(M_POOL, 0.1f, 0.1f, 0.12f, 0.05f);
    m[MAT_TYPE] = MT_MIRROR; m[MAT_MIRROR_REFL] = 0.85f; m[MAT_MIRROR_RIPPLE] = 0.12f;
    set3(m, MAT_COL2, 0.85f, 0.92f, 1.0f);

    m = mat(M_REED, 1, 1, 1, 0.7f);
    m[MAT_IMG_COL] = (float)(tex_reed + 1); m[MAT_ALPHA_CUT] = 0.5f; m[MAT_TRANSL] = 0.7f;

    m = mat(M_MOUNTAIN, 0.2f, 0.25f, 0.36f, 0.9f);
    m[MAT_TEX] = PT_STONE; m[MAT_TEX_SCALE] = 400 * KS; set3(m, MAT_COL2, 0.12f, 0.15f, 0.24f); m[MAT_BUMP] = 0.5f;

    m = mat(M_FIREFLY, 0, 0, 0, 1);
    m[MAT_TYPE] = MT_EMIT; set3(m, MAT_EMIS, 6.0f, 7.0f, 2.2f);

    m = mat(M_PHANTOM, 0.5f, 0.5f, 0.5f, 1);
    m[MAT_PHANTOM] = 1;

    m = mat(M_STELE, 1, 1, 1, 1);
    m[MAT_IMG_COL] = (float)(tex_col + 1); m[MAT_IMG_NORMAL] = (float)(tex_nrm + 1); m[MAT_NORMAL_STR] = 1.2f;
    m[MAT_IMG_MR] = (float)(tex_mr + 1); m[MAT_IMG_EMIS] = (float)(tex_emis + 1); set3(m, MAT_EMIS, 1.2f, 1.2f, 1.2f);

    m = mat(M_STONE, 0.46f, 0.45f, 0.44f, 0.8f);
    m[MAT_TEX] = PT_STONE; m[MAT_TEX_SCALE] = 14 * KS; set3(m, MAT_COL2, 0.3f, 0.3f, 0.3f);
    m[MAT_WET] = 18 * KS; m[MAT_MOSS] = 0.6f; set3(m, MAT_MOSS_COL, 0.16f, 0.25f, 0.06f); m[MAT_BUMP] = 0.4f;

    m = mat(M_LACQUER, 0.5f, 0.08f, 0.05f, 0.35f);
    m[MAT_TEX] = PT_FIBROUS; m[MAT_TEX_SCALE] = 14 * KS; set3(m, MAT_COL2, 0.36f, 0.05f, 0.04f); m[MAT_F0] = 0.05f;

    m = mat(M_ROOF, 0.07f, 0.17f, 0.16f, 0.3f);
    m[MAT_TEX] = PT_MASONRY; m[MAT_TEX_SCALE] = 12 * KS; set3(m, MAT_COL2, 0.04f, 0.1f, 0.1f);
    m[MAT_COURSE] = 7 * KS; m[MAT_BLOCKS] = 14; m[MAT_JOINT] = 0.18f; m[MAT_TEX_CELLS] = 14; m[MAT_BUMP] = 0.5f;
    m[MAT_F0] = 0.06f;

    m = mat(M_FLOAT, 1.0f, 0.85f, 0.6f, 0.9f);
    m[MAT_TYPE] = MT_EMIT; set3(m, MAT_EMIS, 1.5f, 0.55f, 0.13f);
    m[MAT_TEX] = PT_PAPER; m[MAT_TEX_SCALE] = 6 * KS; m[MAT_TRANSL] = 0.8f;

    m = mat(M_EAVE_LAMP, 1.0f, 0.8f, 0.5f, 0.9f);
    m[MAT_TYPE] = MT_EMIT; set3(m, MAT_EMIS, 1.6f, 0.62f, 0.16f);

    st_materials(NMATS, MATS);
}

// ------------------------------------------------------------------------------------------------------------------
// IMAGE TEXTURES, made here: reed blades (colour with alpha), and the stele's colour, normal, metal/roughness and
// emission maps (a border and rows of runes, carved, gilded and glowing)

static int tex_reeds(void) {
    enum { TW = 64, TH = 256 };
    static unsigned char px[TW * TH * 4];
    memset(px, 0, sizeof px);
    for (int b = 0; b < 9; b++) {
        float x0 = 6 + 52 * frand(), lean = (frand() - 0.5f) * 30;
        float top = 0.05f + 0.35f * frand(), w = 2 + 2.5f * frand();
        float g = frand();
        for (int y = 0; y < TH; y++) {
            float v = (float)y / TH;                                  // 0 at the top
            if (v < top) continue;
            float k = (v - top) / (1 - top), cx = x0 + lean * (1 - k) * (1 - k), hw = w * (0.25f + 0.75f * sqrtf(k));
            for (int x = 0; x < TW; x++) {
                float dx = fabsf(x - cx);
                if (dx > hw + 1) continue;
                unsigned char *p = px + (y * TW + x) * 4;
                float shade = 0.75f + 0.25f * (1 - dx / (hw + 1));
                p[0] = byte((0.32f + 0.2f * g) * shade);
                p[1] = byte((0.45f + 0.15f * g) * shade * (0.8f + 0.2f * k));
                p[2] = byte(0.12f * shade);
                p[3] = byte(hw + 1 - dx);
            }
        }
    }
    return st_texture_add(TW, TH, px);
}

// the rune pattern: 1 inside a stroke.  A grid of glyphs, each a few strokes between the points of a 3 x 4 lattice.
static float RUNE[128 * 256];
static void runes(void) {
    enum { TW = 128, TH = 256 };
    memset(RUNE, 0, sizeof RUNE);
    for (int gy = 0; gy < 6; gy++) for (int gx = 0; gx < 2; gx++) {
        float cx0 = 30 + gx * 46, cy0 = 40 + gy * 33;
        int ns = 3 + (int)(frand() * 3);
        for (int s = 0; s < ns; s++) {
            float ax = cx0 + 12 * (int)(frand() * 3) - 12, ay = cy0 + 8 * (int)(frand() * 4) - 12;
            float bx = cx0 + 12 * (int)(frand() * 3) - 12, by = cy0 + 8 * (int)(frand() * 4) - 12;
            for (int y = (int)fminf(ay, by) - 4; y <= (int)fmaxf(ay, by) + 4; y++)
                for (int x = (int)fminf(ax, bx) - 4; x <= (int)fmaxf(ax, bx) + 4; x++) {
                    if (x < 0 || y < 0 || x >= TW || y >= TH) continue;
                    float vx = bx - ax, vy = by - ay, l2 = vx * vx + vy * vy;
                    float t = l2 > 0 ? clamp01(((x - ax) * vx + (y - ay) * vy) / l2) : 0;
                    float dx = x - (ax + t * vx), dy = y - (ay + t * vy), dd = sqrtf(dx * dx + dy * dy);
                    float v = clamp01(2.2f - dd);
                    if (v > RUNE[y * TW + x]) RUNE[y * TW + x] = v;
                }
        }
    }
}

static void tex_stele(int *col, int *nrm, int *mr, int *emis) {
    enum { TW = 128, TH = 256 };
    static unsigned char c[TW * TH * 4], n[TW * TH * 4], m[TW * TH * 4], e[TW * TH * 4];
    static float h[TW * TH];
    static double X[TW * TH], Y[TW * TH], N[TW * TH];
    runes();
    for (int y = 0; y < TH; y++) for (int x = 0; x < TW; x++) {
        X[y * TW + x] = x / 16.0;
        Y[y * TW + x] = y / 16.0;
    }
    perlin2(TW * TH, X, Y, 5, 8, N);
    for (int y = 0; y < TH; y++) for (int x = 0; x < TW; x++) {
        int i = y * TW + x;
        float border = (x < 8 || x >= TW - 8 || y < 8 || y >= TH - 8) ? 1.0f : 0.0f;
        float groove = (x == 11 || x == TW - 12 || y == 11 || y == TH - 12) ? 1.0f : 0.0f;
        h[i] = 0.5f + 0.5f * border - 0.6f * groove - 0.7f * RUNE[i] + 0.05f * (float)N[i];
    }
    for (int y = 0; y < TH; y++) for (int x = 0; x < TW; x++) {
        int i = y * TW + x;
        float dx = h[y * TW + (x + 1) % TW] - h[y * TW + (x + TW - 1) % TW];
        float dy = h[((y + 1) % TH) * TW + x] - h[((y + TH - 1) % TH) * TW + x];
        P3 nn = pnorm(p3(-dx * 3, -dy * 3, 1));
        n[i * 4] = byte(nn.x * 0.5f + 0.5f);
        n[i * 4 + 1] = byte(nn.y * 0.5f + 0.5f);
        n[i * 4 + 2] = byte(nn.z * 0.5f + 0.5f);
        n[i * 4 + 3] = 255;
        float s = 0.42f + 0.08f * (float)N[i], r = RUNE[i];
        c[i * 4] = byte(s * (1 - r) + 0.85f * r);
        c[i * 4 + 1] = byte(s * 1.02f * (1 - r) + 0.66f * r);
        c[i * 4 + 2] = byte(s * 1.08f * (1 - r) + 0.3f * r);
        c[i * 4 + 3] = 255;
        m[i * 4] = 0;
        m[i * 4 + 1] = byte(0.85f - 0.55f * r);                      // roughness (glTF: green)
        m[i * 4 + 2] = byte(r);                                       // metal (glTF: blue): gilded runes
        m[i * 4 + 3] = 255;
        e[i * 4] = byte(0.25f * r);
        e[i * 4 + 1] = byte(0.85f * r);
        e[i * 4 + 2] = byte(0.95f * r);
        e[i * 4 + 3] = 255;
    }
    *col = st_texture_add(TW, TH, c);
    *nrm = st_texture_add2(TW, TH, n, 1);
    *mr = st_texture_add2(TW, TH, m, 1);
    *emis = st_texture_add(TW, TH, e);
}

// per-corner tangents along texture u, for the normal map
static void tangents(void) {
    float *tan = malloc(sizeof(float) * 9 * NT), *sg = malloc(sizeof(float) * NT);
    for (int t = 0; t < NT; t++) {
        const float *v = TRI + t * 9, *q = TUV + t * 6;
        P3 e1 = p3(v[3] - v[0], v[4] - v[1], v[5] - v[2]), e2 = p3(v[6] - v[0], v[7] - v[1], v[8] - v[2]);
        float du1 = q[2] - q[0], dv1 = q[3] - q[1], du2 = q[4] - q[0], dv2 = q[5] - q[1];
        float det = du1 * dv2 - du2 * dv1;
        P3 tg = fabsf(det) > 1e-12f ? pnorm(pmul(psub(pmul(e1, dv2), pmul(e2, dv1)), 1 / det)) : pnorm(e1);
        P3 bt = fabsf(det) > 1e-12f ? pmul(psub(pmul(e2, du1), pmul(e1, du2)), 1 / det) : p3(0, 0, 0);
        P3 nn = p3(TNM[t * 9], TNM[t * 9 + 1], TNM[t * 9 + 2]);
        sg[t] = pdot(pcross(nn, tg), bt) < 0 ? -1.0f : 1.0f;
        for (int k = 0; k < 3; k++) {
            tan[t * 9 + k * 3] = tg.x;
            tan[t * 9 + k * 3 + 1] = tg.y;
            tan[t * 9 + k * 3 + 2] = tg.z;
        }
    }
    st_tangents(tan, sg);
    free(tan);
    free(sg);
}

// ------------------------------------------------------------------------------------------------------------------
// SKY, LIGHT AND AIR

// The sun is low behind the viewer, on the left: the scene is lit from the front, and the visible sky is the side
// away from the sun, in rose afterglow.  (A sun in the picture would light only the faces turned from the eyes, and
// cast the orb's caustic where no one can see it.)
static void sky_and_sun(void) {
    float sd[3] = {-0.85f, -0.1f, -0.52f}, sc[3] = {3.0f, 1.55f, 0.75f};
    st_sun(sd, 0.0093f, sc);
    float s[64];
    memset(s, 0, sizeof s);
    set3(s, SKY_ZENITH, 0.01f, 0.026f, 0.1f);
    set3(s, SKY_HORIZON, 0.6f, 0.25f, 0.12f);
    set3(s, SKY_HORIZON_AWAY, 0.6f, 0.3f, 0.36f);
    set3(s, SKY_GROUND, 0.04f, 0.05f, 0.08f);
    set3(s, SKY_GLOW, 0.5f, 0.18f, 0.05f);
    s[SKY_GLOW_WIDTH] = 0.012f; s[SKY_GLOW_STR] = 0.6f; s[SKY_GLOW_WIDE] = 0.6f; s[SKY_GRADIENT] = 20;
    s[SKY_GLOW_HUG] = 30; s[SKY_SUN_DISC] = 0.6f;
    s[SKY_CLOUD_COVER] = 0.34f; s[SKY_CLOUD_R] = 2.5f; s[SKY_CLOUD_SOFT] = 0.5f; s[SKY_CLOUD_ALPHA] = 0.85f;
    s[SKY_CLOUD_SEED] = 4; s[SKY_CLOUD_TYPE] = 3; s[SKY_DECK_H] = 1; s[SKY_CLOUD_SIGMA] = 4;
    set3(s, SKY_CLOUD_LIT, 1.0f, 0.42f, 0.3f);
    set3(s, SKY_CLOUD_SHADE, 0.05f, 0.05f, 0.13f);
    s[SKY_DECK_SEP] = 0.985f; s[SKY_DOME] = 1;
    s[SKY_STARS] = 1.2f; s[SKY_STAR_CELLS] = 40; s[SKY_STAR_CELL_EL] = 0.006f; s[SKY_STAR_SHARE] = 0.5f;
    s[SKY_STAR_SIZE] = 0.7f * KS; s[SKY_STAR_FADE0] = 0.045f; s[SKY_STAR_FADE1] = 0.11f;
    s[SKY_MILKY] = 0.25f; s[SKY_MILKY_EL] = 0.1f;
    s[SKY_AURORA] = 0.5f; set3(s, SKY_AURORA_LO, 0.1f, 0.9f, 0.55f); set3(s, SKY_AURORA_HI, 0.5f, 0.25f, 0.8f);
    s[SKY_AURORA_BASE] = 0.06f; s[SKY_AURORA_HEIGHT] = 0.07f;
    st_sky(s);
    st_cloud_aspect(0.45f);

    // an HDRI of the dusk, made here: it lights the scene (sky light from every side), the procedural sky is shown
    enum { EW = 128, EH = 64 };
    static unsigned char env[EW * EH * 4];
    for (int y = 0; y < EH; y++) for (int x = 0; x < EW; x++) {
        float el = (0.5f - (y + 0.5f) / EH) * 3.14159f, az = ((x + 0.5f) / EW - 0.5f) * 6.2832f;
        float toward = 0.5f + 0.5f * cosf(az + 0.43f), up = el > 0 ? powf(sinf(el), 0.5f) : 0;
        float r, g, b;
        if (el < 0) { r = 0.05f; g = 0.05f; b = 0.07f; }
        else {
            r = (0.6f + 0.8f * toward) * (1 - up) + 0.06f * up;
            g = (0.32f + 0.3f * toward) * (1 - up) + 0.09f * up;
            b = (0.3f + 0.05f * toward) * (1 - up) + 0.25f * up;
        }
        float mx = fmaxf(r, fmaxf(g, b));
        int ex;
        float f = frexpf(mx, &ex) * 256 / mx;
        unsigned char *p = env + (y * EW + x) * 4;
        p[0] = (unsigned char)(r * f);
        p[1] = (unsigned char)(g * f);
        p[2] = (unsigned char)(b * f);
        p[3] = (unsigned char)(ex + 128);
    }
    st_env(EW, EH, env, 0, 0.6f, 0, 0.25f, 0);
}

static void water(void) {
    float w[48];
    memset(w, 0, sizeof w);
    w[WAT_RIPPLE_Z] = 0.07f; w[WAT_RIPPLE_X] = 0.04f; w[WAT_WAVELEN] = 70 * KS; w[WAT_CELLS] = 6;
    w[WAT_REFL] = 1; w[WAT_F0] = 0.02f; set3(w, WAT_TINT, 0.92f, 0.95f, 1.0f); set3(w, WAT_BODY, 0.03f, 0.06f, 0.07f);
    w[WAT_WIND] = 0.55f; w[WAT_WIND_FREQ] = 0.35f; w[WAT_MICRO] = 0.02f; w[WAT_GLINT_ROUGH] = 0.12f; w[WAT_GLOW] = 0.3f;
    w[WAT_COVER] = 0.035f; w[WAT_PIECE] = 30 * KS; set3(w, WAT_PIECE_COL, 0.16f, 0.32f, 0.1f);
    w[WAT_PIECE_TYPE] = PIECE_PADS; w[WAT_GATHER] = 0.9f; w[WAT_GATHER_REACH] = 260 * KS; w[WAT_SEED] = 3;
    w[WAT_PIECE_MIN] = 2.5f * KS; w[WAT_RING] = 6 * KS; w[WAT_BLUR] = 0.004f;
    set3(w, WAT_PIECE_COL2, 0.85f, 0.45f, 0.6f); set3(w, WAT_RING_COL, 0.85f, 0.85f, 0.85f);
    w[WAT_SHEEN] = 0.4f; w[WAT_PATCHY] = 0.5f; w[WAT_SKY_SURF] = 1;
    st_water(1, GY * KS, w);
}

static void air(float E, float H) {
    float f[32];
    memset(f, 0, sizeof f);
    f[FOG_MIST] = 0.00014f / KS; f[FOG_MIST_H] = 40 * KS; f[FOG_HAZE] = 0.000005f / KS; f[FOG_HAZE_H] = 1400 * KS;
    f[FOG_LUMP_SIZE] = 120 * KS; f[FOG_LUMP_CELLS] = 3; f[FOG_LUMP_LEVEL] = 0.4f; f[FOG_LUMP_FLOOR] = 0.35f;
    f[FOG_G] = 0.55f; f[FOG_SKY_LIGHT] = 0.5f; f[FOG_DENSITY] = 1; f[FOG_ALBEDO] = 0.9f; f[FOG_ISO] = 0.25f;
    f[FOG_FADE_Z0] = 40 * D0 * KS; f[FOG_FADE_Z1] = 120 * D0 * KS;
    set3(f, FOG_GLOW, 0.22f, 0.1f, 0.06f); f[FOG_GLOW_G] = 0.6f;
    f[FOG_SELF_SHADOW] = 1; f[FOG_OCTAVES] = 2; f[FOG_SHADOW_LEN] = 600 * KS; f[FOG_VOL_SHADOW] = 1;
    st_fog_params(f);

    // a glowing haze along the island's waterline (a band across the whole repeat) and a cool mist bank far off
    float v[2 * VS];
    memset(v, 0, sizeof v);
    float *a = v;
    a[VOL_SHAPE] = 0; set3(a, VOL_CENTRE, 0, (GY - 25) * KS, (ZI - 0.22f * D0) * KS);
    set3(a, VOL_HALF, 400 * KS, 55 * KS, 0.2f * D0 * KS); a[VOL_SIGMA] = 0.0005f / KS; a[VOL_NOISE] = 0.85f;
    a[VOL_BAND] = 4; a[VOL_SOFT] = 0.8f; set3(a, VOL_ALB, 0.7f, 0.75f, 0.95f); set3(a, VOL_EMIS, 0.03f, 0.07f, 0.1f);
    a[VOL_SEED] = 2; a[VOL_FEATURE] = 60 * KS;
    float *b = v + VS;
    b[VOL_SHAPE] = 0; set3(b, VOL_CENTRE, 0, (GY - 40) * KS, 5.5f * D0 * KS);
    set3(b, VOL_HALF, 600 * KS, 90 * KS, 1.2f * D0 * KS); b[VOL_SIGMA] = 0.0001f / KS; b[VOL_NOISE] = 0.9f;
    b[VOL_BAND] = 3; b[VOL_SOFT] = 0.7f; set3(b, VOL_ALB, 0.85f, 0.8f, 0.9f); b[VOL_SEED] = 5;
    b[VOL_FEATURE] = 250 * KS;
    st_volumes(2, v);

    float dp[8] = {0};
    dp[DAP_DEPTH] = 0.3f; dp[DAP_CELLS] = 2; dp[DAP_SOFT] = 0.25f; dp[DAP_LIT] = 0.65f; dp[DAP_SEED] = 7;
    dp[DAP_SLANT] = 0.3f; dp[DAP_ZSCALE] = 1;
    st_dapple(dp);
    st_fog_grid(32, (int)(H / 6), 24, 0.3f * E, 0.995f * E);
}

// ------------------------------------------------------------------------------------------------------------------
// WHAT CHANGES ACROSS THE PICTURE AND FROM COPY TO COPY

// drift fields: the reeds turn from spring green to autumn rust across the picture, and the snow on the mountains
// comes down from the peaks
static void drifts(void) {
    enum { DL = DCONST + DNU * DCH };
    static float lut[2 * DL];
    int md[NMATS];
    for (int i = 0; i < NMATS; i++) md[i] = -1;
    md[M_REED] = 0;
    md[M_MOUNTAIN] = 1;
    float *r = lut, *s = lut + DL;
    r[DK_SCALE] = 1;
    s[DK_SCALE] = 300 * KS; s[DK_TOPS] = 0.85f; s[DK_ROUGH] = 0.6f; s[DK_EDGE] = 0.5f;
    s[DK_ALT_Y] = (GY - 300) * KS; s[DK_ALT_RISE] = -1500 * KS;                // snow from the shoulders up
    for (int i = 0; i < DNU; i++) {
        float u = -0.5f + 2.0f * i / (DNU - 1), k = smooth(-0.1f, 1.1f, u);
        float *o = r + DCONST + i * DCH;
        set3(o, DR_TINT, 0.85f + 0.75f * k, 1.15f - 0.35f * k, 0.9f - 0.5f * k);
        o[DR_GLOW] = 1; o[DR_KEEP] = 1;
        float *q = s + DCONST + i * DCH;
        set3(q, DR_TINT, 1, 1, 1);
        q[DR_GLOW] = 1; q[DR_KEEP] = 1;
        q[DR_COVER] = 0.35f * k;
        set3(q, DR_COVER_COL, 0.95f, 0.93f, 1.0f);
    }
    st_set_drift(NMATS, md, 2, lut);
}

// fireflies come and go between repeats; the lantern's glow shifts in colour from copy to copy
static void per_copy(void) {
    static uint64_t pres[NOBJ];
    static unsigned char vary[NOBJ];
    static float tint[NOBJ * 64 * 6];
    for (int o = 0; o < NOBJ; o++) {
        pres[o] = ~0ull;
        for (int c = 0; c < 64; c++) for (int k = 0; k < 6; k++) tint[(o * 64 + c) * 6 + k] = 1;
    }
    for (int g = 0; g < 6; g++) {
        int o = O_FIREFLY0 + g;
        uint64_t m = 0;
        for (int c = 0; c < 64; c++) if (frand() < 0.55f) m |= 1ull << c;
        pres[o] = m;
        vary[o] = OV_PRESENCE | OV_TINT;
        for (int c = 0; c < 64; c++) {
            float k = 0.6f + 0.8f * frand();
            for (int j = 3; j < 6; j++) tint[(o * 64 + c) * 6 + j] = k;
        }
    }
    vary[O_FLOATERS] = OV_TINT;                                   // the floating lanterns: amber to rose
    for (int c = 0; c < 64; c++) {
        float k = frand(), *t = tint + (O_FLOATERS * 64 + c) * 6;
        t[3] = 1.0f;
        t[4] = 0.9f - 0.25f * k;
        t[5] = 0.8f + 0.9f * k;
    }
    vary[O_LANTERN] = OV_TINT;
    for (int c = 0; c < 64; c++) {
        float ph = (c - 32) * 0.35f;
        float *t = tint + (O_LANTERN * 64 + c) * 6;
        t[3] = 1.0f + 0.12f * sinf(ph);
        t[4] = 0.95f + 0.15f * sinf(ph + 2.0f);
        t[5] = 0.9f + 0.3f * sinf(ph + 4.0f);
    }
    st_set_presence(NOBJ, pres, vary);
    st_set_tint(NOBJ, tint);
}

// ------------------------------------------------------------------------------------------------------------------
// OUTPUT: a filmic tone curve, then an 8-bit sRGB PNG

static float aces(float x) { return clamp01((x * (2.51f * x + 0.03f)) / (x * (2.43f * x + 0.59f) + 0.14f)); }
static float srgb(float x) { return x <= 0.0031308f ? 12.92f * x : 1.055f * powf(x, 1 / 2.4f) - 0.055f; }

static void put32(unsigned char *p, uint32_t v) { p[0] = v >> 24; p[1] = v >> 16; p[2] = v >> 8; p[3] = v; }
static void chunk(FILE *f, const char *type, const unsigned char *data, uint32_t n) {
    unsigned char h[8];
    put32(h, n);
    memcpy(h + 4, type, 4);
    fwrite(h, 1, 8, f);
    if (n) fwrite(data, 1, n, f);
    uint32_t crc = crc32(0, (const unsigned char *)type, 4);
    crc = crc32(crc, data, n);
    put32(h, crc);
    fwrite(h, 1, 4, f);
}

static int write_png(const char *path, int w, int h, const float *rgb, float exposure) {
    size_t row = (size_t)w * 3 + 1, n = row * h;
    unsigned char *raw = malloc(n);
    for (int y = 0; y < h; y++) {
        raw[y * row] = 0;
        for (int x = 0; x < w; x++) for (int c = 0; c < 3; c++) {
            float v = rgb[((size_t)y * w + x) * 3 + c] * exposure;
            float dither = ((((x * 73 + y * 151 + c * 37) * 2654435761u) >> 24) / 255.0f - 0.5f) / 255.0f;
            raw[y * row + 1 + x * 3 + c] = byte(srgb(aces(v > 0 && isfinite(v) ? v : 0)) + dither);
        }
    }
    uLongf zn = compressBound(n);
    unsigned char *z = malloc(zn);
    compress2(z, &zn, raw, n, 6);
    FILE *f = fopen(path, "wb");
    if (!f) return 0;
    static const unsigned char sig[8] = {137, 80, 78, 71, 13, 10, 26, 10};
    unsigned char ih[13];
    put32(ih, w);
    put32(ih + 4, h);
    ih[8] = 8; ih[9] = 2; ih[10] = 0; ih[11] = 0; ih[12] = 0;
    fwrite(sig, 1, 8, f);
    chunk(f, "IHDR", ih, 13);
    chunk(f, "IDAT", z, (uint32_t)zn);
    chunk(f, "IEND", 0, 0);
    fclose(f);
    free(raw);
    free(z);
    return 1;
}

// ------------------------------------------------------------------------------------------------------------------

int main(int argc, char **argv) {
    int W = argc > 1 ? atoi(argv[1]) : 3840, H = argc > 2 ? atoi(argv[2]) : 2160;
    const char *out = argc > 3 ? argv[3] : "lantern_lake.png";
    int os = argc > 4 ? atoi(argv[4]) : 2;
    const char *raw = argc > 5 ? argv[5] : 0;
    KS = W / 1920.0f;
    float E = W / 7.0f, D = 12 * E;
    st_camera(W, H, E, D, W / 2.0f, H * 0.40f);

    // the world
    programs();
    mountains();
    island();
    pagoda();
    veil();
    phantom();
    foreground();
    floaters();
    implicit_bounds();
    fireflies();
    int ntri = NT;
    unsigned char *flags = malloc(ntri + NS);
    memcpy(flags, TFL, ntri);
    memcpy(flags + ntri, SFL, NS);
    int nodes = st_geometry(ntri, TRI, TNM, TMAT, TOBJ, NS, SPH, SMAT, SOBJ, flags, TUV);
    implicits();
    tangents();
    float bounds[7];
    st_bounds(bounds);
    fprintf(stderr, "%d x %d: %d triangles, %d spheres, %d BVH nodes, reaching %.2f copies\n", W, H, ntri, NS, nodes,
            bounds[6]);

    // what it is made of
    st_textures_clear();                                          // (a scene made again starts from no textures)
    int t_reed = tex_reeds(), t_col, t_nrm, t_mr, t_emis;
    tex_stele(&t_col, &t_nrm, &t_mr, &t_emis);
    materials(t_reed, t_col, t_nrm, t_mr, t_emis);
    st_set_footprints(1);
    drifts();

    // light, water and air
    sky_and_sun();
    // (a sphere light's intensity is per unit area at unit distance: it scales with the square of the picture's size)
    float k2 = KS * KS;
    float lamps[16] = {LAMP.x * KS, LAMP.y * KS, LAMP.z * KS, 16 * KS, 3.0e4f * k2, 1.4e4f * k2, 4.2e3f * k2, 1400 * KS,
                       FLOAT0.x * KS, FLOAT0.y * KS, FLOAT0.z * KS, 7 * KS, 1.1e5f * k2, 4.8e4f * k2, 1.4e4f * k2,
                       1000 * KS};
    st_lights(2, lamps);
    int lamp_objs[2] = {O_LANTERN, O_FLOATERS};
    st_set_light_objects(2, lamp_objs);
    st_light_budget(0);
    st_light_budget2(1, 1, 1);
    water();

    per_copy();

    // depth: the global map brings the far shore within reach; every compact thing keeps its own roundness
    st_warp_cw(0.55f, 2.4f * D);
    st_set_optics(1, 1);
    st_optics_warp(1);
    air(E, H);
    st_caustics(1, 2.5f, 150, 1);

    // quality
    st_quality(6, 6, 3, 3, 0.06f, 1e9f, 0.75f);
    st_gi(2, 6.0f);
    st_aa(2);
    st_aa_borrow(1);
    st_highlights(1);

    float *rgb = calloc((size_t)W * H * 3, sizeof(float)), *sep = calloc((size_t)W * H, sizeof(float));
    float *aux = calloc((size_t)W * H * 9, sizeof(float));
    // with the raw buffers, the depth probe too: the modelled depth each pixel sees, for test/roundmeter.py
    float *dep = raw ? calloc((size_t)W * H * 3, sizeof(float)) : 0;
    st_set_depthbuf(dep);
    long st[4], total[4] = {0};
    time_t t0 = time(0);
    int band = H > 270 ? H / 54 : H;
    for (int y = 0; y < H; y += band) {
        int y1 = y + band < H ? y + band : H;
        st_render_aux(y, y1, os, os, rgb, sep, aux, st);
        for (int k = 0; k < 4; k++) total[k] += st[k];
        double el = difftime(time(0), t0);
        fprintf(stderr, "\rrows %d / %d, %.0f s, about %.0f s left   ", y1, H, el, el * (H - y1) / y1);
    }
    fprintf(stderr, "\nshaded %ld, reused %ld, missed %ld, cached %ld\n", total[0], total[1], total[2], total[3]);
    double ims[2];
    st_implicit_stats(ims);
    static float photons[3 * 4096];
    int nph;
    st_caustic_dump(photons, 4096, &nph);
    fprintf(stderr, "implicit surfaces: %.0f marches, %.1f steps each; caustic photons stored: %d%s\n", ims[0],
            ims[1] / (ims[0] > 0 ? ims[0] : 1), nph, nph == 4096 ? " or more" : "");
    st_denoise_twin(W, H, 0, H, rgb, sep, aux, 3, 4, 32, 1 * KS, W / 2.0f, 0.75f, 0, 0, 0);
    if (raw) {
        FILE *f = fopen(raw, "wb");
        float hd[4] = {(float)W, (float)H, E, D};
        fwrite(hd, 4, 4, f);
        fwrite(rgb, 4, (size_t)W * H * 3, f);
        fwrite(sep, 4, (size_t)W * H, f);
        fwrite(dep, 4, (size_t)W * H * 3, f);
        fclose(f);
    }
    if (!write_png(out, W, H, rgb, 1.0f)) {
        fprintf(stderr, "cannot write %s\n", out);
        return 1;
    }
    fprintf(stderr, "wrote %s\n", out);
    return 0;
}
