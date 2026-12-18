// stracer.c - a stereogram-native ray tracer.
//
// THE IDEA
// A wallpaper autostereogram (viewed wall-eyed) repeats every depth at its own separation: a point at depth Z behind the
// picture is seen by the two eyes s(Z) = E Z / (D + Z) pixels apart (E = eye separation, D = viewing distance, both in
// picture pixels).  The 3D world such a picture shows is therefore invariant under the shear
//        T : (X, Y, Z) -> (X + a Z, Y, Z),        a = E / D,
// because T moves a point's position in the picture by exactly one separation.  So the scene is modelled once (the
// canonical copy) and the world is the whole family of sheared copies T^n(scene).  Every ray - from the eye, toward a
// light, off a mirror, through glass - is traced against that whole world: to test copy n the ray is mapped by T^-n (a
// linear map, so the ray parameter t is unchanged) and tested against one BVH of the canonical scene.  Light, shadow and
// reflection may therefore cross between depths and still agree in every repeat.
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
// (x - XC, y - YH, 0): YH is the horizon row (the camera looks level).  World units = picture pixels at the picture plane.

#include <math.h>
#include <stdlib.h>
#include <string.h>
#include <stdint.h>
#include <stdio.h>
#include <omp.h>
#define SHEARTRACE_IMPLEMENTATION
#include "sheartrace.h"

#define PI 3.14159265358979f

// ------------------------------------------------------------------------------------------------------------------
// vectors
typedef struct { float x, y, z; } V3;
static inline V3 V(float x, float y, float z) { V3 r = {x, y, z}; return r; }
static inline V3 add(V3 a, V3 b) { return V(a.x + b.x, a.y + b.y, a.z + b.z); }
static inline V3 sub(V3 a, V3 b) { return V(a.x - b.x, a.y - b.y, a.z - b.z); }
static inline V3 mul(V3 a, float s) { return V(a.x * s, a.y * s, a.z * s); }
static inline V3 vm(V3 a, V3 b) { return V(a.x * b.x, a.y * b.y, a.z * b.z); }
static inline float dot(V3 a, V3 b) { return a.x * b.x + a.y * b.y + a.z * b.z; }
static inline V3 cross(V3 a, V3 b) { return V(a.y * b.z - a.z * b.y, a.z * b.x - a.x * b.z, a.x * b.y - a.y * b.x); }
static inline float len(V3 a) { return sqrtf(dot(a, a)); }
static inline V3 nrm(V3 a) { float l = len(a); return l > 1e-20f ? mul(a, 1.0f / l) : V(0, 0, 1); }
static inline V3 mix3(V3 a, V3 b, float t) { return add(a, mul(sub(b, a), t)); }
static inline V3 refl(V3 d, V3 n) { return sub(d, mul(n, 2.0f * dot(d, n))); }
static inline float clampf(float x, float a, float b) { return x < a ? a : (x > b ? b : x); }
static inline float smooth01(float t) { t = clampf(t, 0, 1); return t * t * (3 - 2 * t); }
static inline float sstep(float a, float b, float x) { return smooth01((x - a) / (b - a)); }
static inline float maxf(float a, float b) { return a > b ? a : b; }
static inline float minf(float a, float b) { return a < b ? a : b; }
static inline float lum(V3 c) { return 0.2126f * c.x + 0.7152f * c.y + 0.0722f * c.z; }
static inline void basis(V3 n, V3 *t, V3 *b) {
    float s = n.z >= 0 ? 1.0f : -1.0f, a = -1.0f / (s + n.z), bb = n.x * n.y * a;
    *t = V(1 + s * n.x * n.x * a, s * bb, -s * n.x); *b = V(bb, s + n.y * n.y * a, -n.y);
}

// ------------------------------------------------------------------------------------------------------------------
// random numbers: deterministic per sample (a sample and its copies must get identical light)
typedef struct { uint32_t s; } Rng;
static inline uint32_t hash32(uint32_t x) { x ^= x >> 16; x *= 0x7feb352dU; x ^= x >> 15; x *= 0x846ca68bU; x ^= x >> 16; return x; }
static inline float rnd(Rng *r) { r->s = hash32(r->s + 0x9e3779b9U); return (r->s >> 8) * (1.0f / 16777216.0f); }
// R2 low-discrepancy pair, offset per shading point
static inline void r2(int i, float o1, float o2, float *u, float *v) {
    float a = o1 + i * 0.7548776662f, b = o2 + i * 0.5698402910f; *u = a - floorf(a); *v = b - floorf(b);
}

// ------------------------------------------------------------------------------------------------------------------
// gradient noise (Perlin), fbm, and a variant periodic in x (period px, integer)
static int PERM[512];
static void noise_init(uint32_t seed) {
    int p[256]; for (int i = 0; i < 256; i++) p[i] = i;
    uint32_t s = seed * 747796405u + 2891336453u;
    for (int i = 255; i > 0; i--) { s = hash32(s); int j = s % (i + 1); int t = p[i]; p[i] = p[j]; p[j] = t; }
    for (int i = 0; i < 512; i++) PERM[i] = p[i & 255];
}
static inline float fade(float t) { return t * t * t * (t * (t * 6 - 15) + 10); }
static inline float grad(int h, float x, float y, float z) {
    h &= 15; float u = h < 8 ? x : y, v = h < 4 ? y : (h == 12 || h == 14 ? x : z);
    return ((h & 1) ? -u : u) + ((h & 2) ? -v : v);
}
static float noise3p(float x, float y, float z, int px) {     // px > 0: periodic in x with period px
    float fx = floorf(x), fy = floorf(y), fz = floorf(z);
    int X = (int)fx, Y = ((int)fy) & 255, Z = ((int)fz) & 255;
    x -= fx; y -= fy; z -= fz;
    int X0, X1;
    if (px > 0) { X0 = ((X % px) + px) % px; X1 = (X0 + 1) % px; } else { X0 = X & 255; X1 = (X + 1) & 255; }
    X0 &= 255; X1 &= 255;
    float u = fade(x), v = fade(y), w = fade(z);
    int A0 = PERM[X0] + Y, A1 = PERM[X1] + Y;
    int AA = PERM[A0 & 511] + Z, AB = PERM[(A0 + 1) & 511] + Z, BA = PERM[A1 & 511] + Z, BB = PERM[(A1 + 1) & 511] + Z;
    float r =
        (1 - w) * ((1 - v) * ((1 - u) * grad(PERM[AA & 511], x, y, z) + u * grad(PERM[BA & 511], x - 1, y, z)) +
                   v * ((1 - u) * grad(PERM[AB & 511], x, y - 1, z) + u * grad(PERM[BB & 511], x - 1, y - 1, z))) +
        w * ((1 - v) * ((1 - u) * grad(PERM[(AA + 1) & 511], x, y, z - 1) + u * grad(PERM[(BA + 1) & 511], x - 1, y, z - 1)) +
             v * ((1 - u) * grad(PERM[(AB + 1) & 511], x, y - 1, z - 1) + u * grad(PERM[(BB + 1) & 511], x - 1, y - 1, z - 1)));
    return r;
}
static inline float noise3(V3 p) { return noise3p(p.x, p.y, p.z, 0); }
static float fbm(V3 p, int oct) { float s = 0, a = 0.5f; for (int i = 0; i < oct; i++) { s += a * noise3(p); p = mul(p, 2.03f); a *= 0.5f; } return s; }
static float turb(V3 p, int oct) { float s = 0, a = 0.5f; for (int i = 0; i < oct; i++) { s += a * fabsf(noise3(p)); p = mul(p, 2.01f); a *= 0.5f; } return s; }
static float fbm_aa(V3 p, int oct, float fw) {
    float s = 0, a = 0.5f, f = 1;
    for (int i = 0; i < oct; i++) {
        float w = 1 - sstep(0.25f, 0.5f, f * fw); if (w <= 0) break;
        s += a * w * noise3(p); p = mul(p, 2.03f); a *= 0.5f; f *= 2.03f;
    }
    return s;
}
static float turb_aa(V3 p, int oct, float fw) {
    float s = 0, a = 0.5f, f = 1;
    for (int i = 0; i < oct; i++) {
        float w = 1 - sstep(0.25f, 0.5f, f * fw);
        s += a * (w * fabsf(noise3(p)) + (1 - w) * 0.3f); p = mul(p, 2.01f); a *= 0.5f; f *= 2.01f;
    }
    return s;
}
static inline float gradh(uint32_t h, float x, float y, float z) { return grad((int)(h & 15), x, y, z); }
static float noise3q(float x, float y, float z, int px) {      // periodic in x with period px (any integer >= 1)
    float fx = floorf(x), fy = floorf(y), fz = floorf(z);
    int X = (int)fx, Y = (int)fy, Z = (int)fz;
    x -= fx; y -= fy; z -= fz;
    int X0 = ((X % px) + px) % px, X1 = (X0 + 1) % px;
    float u = fade(x), v = fade(y), w = fade(z);
    #define HH(a, b, c) hash32((uint32_t)(a) * 0x8da6b343u ^ (uint32_t)(b) * 0xd8163841u ^ (uint32_t)(c) * 0xcb1ab31fu)
    float n000 = gradh(HH(X0, Y, Z), x, y, z), n100 = gradh(HH(X1, Y, Z), x - 1, y, z);
    float n010 = gradh(HH(X0, Y + 1, Z), x, y - 1, z), n110 = gradh(HH(X1, Y + 1, Z), x - 1, y - 1, z);
    float n001 = gradh(HH(X0, Y, Z + 1), x, y, z - 1), n101 = gradh(HH(X1, Y, Z + 1), x - 1, y, z - 1);
    float n011 = gradh(HH(X0, Y + 1, Z + 1), x, y - 1, z - 1), n111 = gradh(HH(X1, Y + 1, Z + 1), x - 1, y - 1, z - 1);
    #undef HH
    return (1 - w) * ((1 - v) * ((1 - u) * n000 + u * n100) + v * ((1 - u) * n010 + u * n110)) +
           w * ((1 - v) * ((1 - u) * n001 + u * n101) + v * ((1 - u) * n011 + u * n111));
}
// texture noise: periodic in x when TX_PER > 0 (the x coordinate is then the copy coordinate times the cell count)
static int TX_PER_T;
#pragma omp threadprivate(TX_PER_T)
static inline float tnoise(V3 p, int per) { return per > 0 ? noise3q(p.x, p.y, p.z, per) : noise3(p); }
static float fbmt(V3 p, int oct, float fw) {
    float s = 0, a = 0.5f, f = 1; int per = TX_PER_T;
    for (int i = 0; i < oct; i++) {
        float w = 1 - sstep(0.25f, 0.5f, f * fw); if (w <= 0) break;
        s += a * w * tnoise(p, per); p = mul(p, 2.0f); a *= 0.5f; f *= 2.0f; per *= 2;
    }
    return s;
}
static float turbt(V3 p, int oct, float fw) {
    float s = 0, a = 0.5f, f = 1; int per = TX_PER_T;
    for (int i = 0; i < oct; i++) {
        float w = 1 - sstep(0.25f, 0.5f, f * fw);
        s += a * (w * fabsf(tnoise(p, per)) + (1 - w) * 0.3f); p = mul(p, 2.0f); a *= 0.5f; f *= 2.0f; per *= 2;
    }
    return s;
}
static float fbmp(float x, float y, float z, int px, int oct) {   // periodic in x
    float s = 0, a = 0.5f;
    for (int i = 0; i < oct; i++) { s += a * noise3p(x, y, z, px); x *= 2; y *= 2.03f; z *= 2.03f; px *= 2; a *= 0.5f; }
    return s;
}

// the same, band-limited: an octave whose features fall under two pixels fades out (mn: the first octave's feature in
// picture pixels).  A cloud deck near the horizon carried octaves far finer than a pixel: they showed as dark specks.
static float fbmp_bl(float x, float y, float z, int px, int oct, float mn) {
    float s = 0, a = 0.5f;
    for (int i = 0; i < oct; i++) {
        float w = (mn - 1.0f) / 1.5f; if (w <= 0) break; if (w > 1) w = 1;
        s += a * w * noise3p(x, y, z, px); x *= 2; y *= 2.03f; z *= 2.03f; px *= 2; a *= 0.5f; mn *= 0.5f;
    }
    return s;
}

// ------------------------------------------------------------------------------------------------------------------
// the scene (one per process)
static int W, H; static float E, D, A, XC, YH;
static int NTRI, NSPH, NPRIM;
static float *TV;            // NTRI*9: v0, e1, e2
static float *TN;            // NTRI*9: vertex normals n0, n1, n2
static int *TM, *TO;         // material, object id
static float *SPH;           // NSPH*4
static int *SM, *SO;
static unsigned char *PF;    // per primitive: 1 casts shadow, 2 glass, 4 emitter, 8 alpha-tested, 16 clipped to its repeat
static float *TUV;           // NTRI*6: texture coordinates of the three corners
static float *TUVS;          // NTRI: texture units per world unit (for picking a mip level)
static float *TTAN;          // NTRI*9: tangents (along texture u) of the three corners, for normal maps (0: none)
static float *TTSG;          // NTRI: +-1, whether the texture's v runs along cross(normal, tangent) or against it
typedef struct { int w, h; unsigned char *px; } TexLev;           // RGBA8, sRGB colour (or linear data: normal maps)
typedef struct { int nlev, lin, aw, ah, aopaque; TexLev lev[16]; unsigned char *alpha; } Tex;   // alpha: level 1's alpha alone (cut-out tests)
static int NTEX; static Tex *TEXS;
static float SRGB2LIN[256];
static float BMIN[3], BMAX[3], CEXT;
#define MS 52
static int NMAT; static float *MAT;
static V3 SUN_D, SUN_C; static float SUN_COS, SUN_TAN;
static float SKYP[64];
static int NL; static float *LT;     // NL*8: x, y, z, radius, r, g, b, range
static int WATER; static float WY; static float WP[48];
static int NS_SUN = 8, NS_AO = 8, NS_LIGHT = 3, NS_GLOSS = 2;
static float BLEND = 0.06f, AO_RANGE = 1e9f, TOL = 0.75f;
static int GI_BOUNCES = 3; static float GI_CLAMP = 6.0f;      // path traced bounce light: bounces, brightest path kept

static st_scene *SCN;           // the canonical scene, for sheartrace
// v28 TWO WORLDS: the picture's light comes from the world as modelled (SCN), but what the eyes see, and so the depth
// of every surface in the stereogram, may come from a depth-edited copy of it (SCNV: the same primitives in the same
// order, moved along their eye rays - roundness.py).  Only the eye's own rays meet SCNV; a hit on primitive p at (u, v)
// is then lit, shadowed, reflected and textured as the same (p, u, v) of the modelled world.  The central repeat shows
// exactly the modelled picture; every repeat's depth (its separation) is the edited one.
static st_scene *SCNV;
static float *TVV;              // the visible triangles (v0, e1, e2), for the original point of a visible hit
static float *SPHV;             // the visible spheres (centre, radius), when they differ from the modelled ones (CW)
static int HAS_GLASS;

static inline float sepZ(float z) { return E * z / (D + z); }
static inline float copyc(V3 p) { return p.x / (A * p.z); }
static inline V3 shear(V3 p, float n) { return V(p.x + n * A * p.z, p.y, p.z); }
static int VOFF;                                       // the copy offset of the sample being shaded (its representative is in copy 0)
#pragma omp threadprivate(VOFF)
#include "implicit.h"            // v28: implicit (signed distance) surfaces

// DAPPLE (v27): the sun's light carries a coarse pattern of shade fixed to the world - the shadows of clouds, or of
// trees out of the picture - one patch per repeat at EVERY depth.  Why: the reflex that pulls relaxing eyes into an
// autostereogram reads only coarse structure (peak 0.22 cycles/degree, nothing above 1: Sheliga, FitzGibbon & Miles
// 2006), and a repeat of 3-7 degrees puts its fundamental exactly there; a scene whose every surface carries one
// patch of light per repeat gives that reflex something to pull on at every depth (tools/lock_sim.py measures it).
// The pattern lives in the repeat's own coordinates: u = copy coordinate (period 1), slanted with height along the
// sun's direction as a cast shadow is, and ln z / A in depth (a cell is as deep as the repeat is wide there, at any
// distance).  DAPPLE: 0 depth of the shade (0 off .. 1 black), 1 patches per repeat, 2 edge softness, 3 share of the
// world in light, 4 seed, 5 x slant per unit of height, 6 depth scale.
static float DAPPLE[8];
void st_dapple(const float *p) { memcpy(DAPPLE, p, sizeof(DAPPLE)); }
static float dapple_at(V3 P) {
    if (DAPPLE[0] <= 0) return 1.0f;
    float z = maxf(P.z, 1.0f);
    int n = DAPPLE[1] < 1 ? 1 : (int)(DAPPLE[1] + 0.5f);
    float u = (P.x - DAPPLE[5] * P.y) / (A * z);
    float w = logf(z) / A * DAPPLE[6];
    // streets of light running into the picture, one per repeat, wandering and breaking up as cloud shadows do (a
    // checker of patches was tried: its rows cancel each other for the reflex; a regular meander reads as a pattern)
    float sd = DAPPLE[4] * 17.13f;
    float mnd = 0.55f * noise3p(0.5f, 0.31f * w, sd, 0) + 0.25f * noise3p(0.5f, 0.83f * w, sd + 31.7f, 0);      // the street wanders
    float wob = 0.22f * noise3p(2 * n * u, 0.9f * w, sd + 77.1f, 2 * n);                                       // its edges are ragged
    float q = cosf(2 * PI * (n * u - mnd - wob));
    float gap = noise3p(2 * n * u, 0.42f * w, sd + 130.3f, 2 * n);                                              // and it breaks up
    float f = 0.5f + 0.5f * q * (0.55f + 0.45f * sstep(-0.25f, 0.15f, gap)) + 0.18f * gap;
    float th = 0.5f + 0.5f * cosf(PI * clampf(DAPPLE[3], 0.02f, 0.98f));        // the level a share DAPPLE[3] lies above (about)
    float lit = sstep(th - DAPPLE[2], th + DAPPLE[2], f);
    return 1.0f - DAPPLE[0] * (1.0f - lit);
}
static inline V3 shearN(V3 n, float k) { return nrm(V(n.x, n.y, n.z - k * A * n.x)); }
static inline float projx(V3 p) { return XC + p.x * D / (D + p.z); }
static const V3 EYE = {0, 0, 0};    // filled in at camera time (z = -D)
static V3 EYEP;

// ------------------------------------------------------------------------------------------------------------------
// DEPTH COMPRESSION.  A world brought in with set_view(depth=gamma) is warped along every line of sight from the eye:
// a point at engine depth d (= D + Z) moves along its own eye ray to depth d' = dn (d / dn)^gamma, so the flat picture is
// exactly the same and only the depths (the separations) change.  Everything is traced in the warped world (the world
// the stereogram shows), but light is computed with the real world's normals and directions: the warp's Jacobian is
//        J = f (I + (gamma - 1) q e_z^T),    q = (P - eye) / (P - eye).z  (the eye ray through P, scaled to z = 1)
// so a real direction v becomes J v in the warped world, a warped normal n is the real normal J^T n, and both depend
// only on the eye ray and gamma.  Dot products are kept exactly (n_real . v_real ~ n_warped . v_warped).
// With gamma = 1 (no compression) every conversion below is the identity and the engine is unchanged.
static int WARP; static float WG = 1.0f, WDN = 1.0f;     // on, gamma, the depth that keeps its place (dn = D + Z_near)
static int OPT_WARP;      // v28: per-eye optics under depth compression too (each eye traces the compressed world)
#define OPTW (!WARP || OPT_WARP)
static inline V3 wq(V3 P) { float dz = maxf(P.z - EYEP.z, 1e-3f); return V((P.x - EYEP.x) / dz, (P.y - EYEP.y) / dz, 1.0f); }
static inline V3 r2w(V3 P, V3 v) { if (!WARP) return v; V3 q = wq(P); return nrm(add(v, mul(q, (WG - 1) * v.z))); }
static inline V3 w2r(V3 P, V3 w) { if (!WARP) return w; V3 q = wq(P); return nrm(sub(w, mul(q, (WG - 1) / WG * w.z))); }
static inline V3 n2r(V3 P, V3 n) { if (!WARP) return n; V3 q = wq(P); return nrm(V(n.x, n.y, n.z + (WG - 1) * dot(q, n))); }
static inline V3 n2w(V3 P, V3 n) { if (!WARP) return n; V3 q = wq(P); return nrm(V(n.x, n.y, n.z - (WG - 1) / WG * dot(q, n))); }
static inline float real_depth(float dw) { return WDN * powf(maxf(dw, 1e-3f) / WDN, 1.0f / WG); }    // engine depth D+Z, real
static inline float wfac(V3 P) { if (!WARP) return 1.0f; float dw = maxf(P.z - EYEP.z, 1e-3f); return dw / real_depth(dw); }
static inline V3 unwarp(V3 P) { if (!WARP) return P; return add(EYEP, mul(sub(P, EYEP), 1.0f / wfac(P))); }
static inline float real_len(V3 a, V3 b) { if (!WARP) return len(sub(b, a)); return len(sub(unwarp(b), unwarp(a))); }
// v28 COMPRESSION IN TWO WORLDS (CW).  The modelled world (SCN) stays real - true perspective depth - so light, shadows,
// reflections and refraction are all computed exactly; the eyes trace a compressed copy of it (SCNV: the warp above
// applied to the canonical scene, which the shear then repeats).  WARP stays 0, so every conversion above is the
// identity on the modelled world.  Only what depends on the eyes needs the warp:
//  * an eye m eye-spacings aside sees canonical point P along a visible ray which, at P, is the real ray from an eye
//    kc m E aside, kc = gamma rho_real / rho_visible (the warp's Jacobian; rho = depth from the eye);
//  * reflections the stereo layout follows (water, mirror planes) are found in the visible world, then lit as the
//    modelled point they hit (VIS_FIRST); the fog's light uses the real point of each visible fog cell.
static int CW;
static int VIS_FIRST;       // per-thread: the next trace_rad starts in the visible world (CW)
#pragma omp threadprivate(VIS_FIRST)
static inline float vis_depth(float dr) { return WDN * powf(maxf(dr, 1e-3f) / WDN, WG); }
// SHAPE-PRESERVING COMPRESSION (v28): a compact thing may instead be scaled about the eye as a whole (KH[prim] = k, the
// visible thing is eye + k (real - eye)): the central picture is the same, the thing keeps its true proportions (the
// smooth warp flattens every thing by gamma: the cardboard look), only the gaps between things are compressed.  A
// similarity keeps directions, so its eye offset is m E / k and no direction needs converting.
static float *KH; static int NKH;
static inline float kh_of(int prim) { return (KH && prim >= 0 && prim < NKH) ? KH[prim] : 0.0f; }
static inline float cw_kc(int prim, V3 Pr) {
    if (!CW) return 1.0f;
    float kh = kh_of(prim); if (kh > 0) return 1.0f / kh;
    float dr = maxf(Pr.z - EYEP.z, 1e-3f); return WG * dr / vis_depth(dr);
}
static inline V3 cw_real(V3 Pv) { if (!CW) return Pv; float dv = maxf(Pv.z - EYEP.z, 1e-3f); return add(EYEP, mul(sub(Pv, EYEP), real_depth(dv) / dv)); }
// a visible-world direction at visible point Pv (on any copy) -> the real direction at its modelled point
static inline V3 cw_dir_real(V3 Pv, V3 w) {
    if (!CW) return w;
    float c = floorf(copyc(Pv) + 0.5f); V3 Pc = shear(Pv, -c), wc = shear(w, -c);       // the canonical copy (shear is linear)
    V3 q = wq(Pc); wc = sub(wc, mul(q, (WG - 1) / WG * wc.z));
    return nrm(shear(wc, c));
}
static inline V3 cw_dir_vis(V3 Pv, V3 v) {     // and back: a real direction -> the visible one at Pv
    if (!CW) return v;
    float c = floorf(copyc(Pv) + 0.5f); V3 Pc = shear(Pv, -c), vc = shear(v, -c);
    V3 q = wq(Pc); vc = add(vc, mul(q, (WG - 1) * vc.z));
    return nrm(shear(vc, c));
}

// ------------------------------------------------------------------------------------------------------------------
// BVH build (binned SAH)
static void prim_bounds(int p, float *mn, float *mx, float *c) {
    if (p < NTRI) {
        const float *t = TV + p * 9;
        float v[3][3] = {{t[0], t[1], t[2]}, {t[0] + t[3], t[1] + t[4], t[2] + t[5]}, {t[0] + t[6], t[1] + t[7], t[2] + t[8]}};
        for (int a = 0; a < 3; a++) {
            mn[a] = fminf(v[0][a], fminf(v[1][a], v[2][a])); mx[a] = fmaxf(v[0][a], fmaxf(v[1][a], v[2][a]));
            c[a] = (v[0][a] + v[1][a] + v[2][a]) / 3;
        }
    } else {
        const float *s = SPH + (p - NTRI) * 4;
        for (int a = 0; a < 3; a++) { mn[a] = s[a] - s[3]; mx[a] = s[a] + s[3]; c[a] = s[a]; }
    }
}
static float *PB_MN, *PB_MX, *PB_C;

// ------------------------------------------------------------------------------------------------------------------
// intersection
static int alpha_cut(int p, float u, float v);

static void tex_sample(int ti, float u, float v, float lod, float *out) {
    const Tex *T = &TEXS[ti];
    int L = (int)lod; if (L < 0) L = 0; if (L > T->nlev - 1) L = T->nlev - 1;
    const TexLev *l = &T->lev[L];
    float fx = (u - floorf(u)) * l->w - 0.5f, fy = (1 - (v - floorf(v))) * l->h - 0.5f;     // OBJ: v runs upward
    int x0 = (int)floorf(fx), y0 = (int)floorf(fy); float tx = fx - x0, ty = fy - y0;
    int xa = ((x0 % l->w) + l->w) % l->w, xb = (xa + 1) % l->w, ya = ((y0 % l->h) + l->h) % l->h, yb = (ya + 1) % l->h;
    const unsigned char *p00 = l->px + ((size_t)ya * l->w + xa) * 4, *p10 = l->px + ((size_t)ya * l->w + xb) * 4;
    const unsigned char *p01 = l->px + ((size_t)yb * l->w + xa) * 4, *p11 = l->px + ((size_t)yb * l->w + xb) * 4;
    int lin = T->lin;
    for (int c = 0; c < 4; c++) {
        int sr = c < 3 && !lin;
        float a = sr ? SRGB2LIN[p00[c]] : p00[c] / 255.0f, b = sr ? SRGB2LIN[p10[c]] : p10[c] / 255.0f;
        float e = sr ? SRGB2LIN[p01[c]] : p01[c] / 255.0f, f = sr ? SRGB2LIN[p11[c]] : p11[c] / 255.0f;
        out[c] = (a * (1 - tx) + b * tx) * (1 - ty) + (e * (1 - tx) + f * tx) * ty;
    }
}
static inline void tri_uv(int p, float u, float v, float *uv) {
    const float *q = TUV + p * 6; float w = 1 - u - v;
    uv[0] = w * q[0] + u * q[2] + v * q[4]; uv[1] = w * q[1] + u * q[3] + v * q[5];
}
// SHEER (v27): a surface with holes finer than a pixel - net curtain, tulle, gauze, insect screen, a veil of rain or
// dust on glass.  Light passes straight through its open share; the eye's ray meets it as a surface AND goes on to
// what lies behind, and the pixel is the two blended by that share.  Each layer keeps its own repeat, so one pixel
// carries two depths: a single depth map cannot hold this, a periodic world gets it for free (stereo transparency,
// Akerstrom & Todd 1988; Tsirlin, Allison & Wilcox 2008: two depths read at once when the nearer layer is sparse).
// Seen at a slant the threads close the holes (open share ^ (1 / cos)), so folds of a sheer curtain read as denser
// bands - the cue painters use for net curtains.  Shadow and bounce rays pass its holes by a world-locked dither
// (stochastic transparency, Enderton et al. 2010): the shadow of a net is a fine pattern fixed in the world.
static inline int xnan(float f) { union { float f; uint32_t u; } q = {f}; return (q.u & 0x7f800000u) == 0x7f800000u; }
static __thread int SHEER_HIT;          // 1 while the eye's own ray is traced: a sheer surface is met as a surface
static float tex_cover(int p, float u, float v) {      // sheer: 0..1 thread from the texture's alpha (0: no alpha)
    if (p >= NTRI) return 0;
    int ti = (int)MAT[TM[p] * MS + 31] - 1; if (ti < 0 || ti >= NTEX) return 0;
    const Tex *T = &TEXS[ti];
    if (T->aopaque) return 0;
    float uv[2]; tri_uv(p, u, v, uv);
    float fx = (uv[0] - floorf(uv[0])) * T->aw - 0.5f, fy = (1 - (uv[1] - floorf(uv[1]))) * T->ah - 0.5f;
    int x0 = (int)floorf(fx), y0 = (int)floorf(fy); float tx = fx - x0, ty = fy - y0;
    int xa = ((x0 % T->aw) + T->aw) % T->aw, xb = xa + 1 == T->aw ? 0 : xa + 1, ya = ((y0 % T->ah) + T->ah) % T->ah, yb = ya + 1 == T->ah ? 0 : ya + 1;
    const unsigned char *Al = T->alpha;
    return ((Al[(size_t)ya * T->aw + xa] * (1 - tx) + Al[(size_t)ya * T->aw + xb] * tx) * (1 - ty) +
            (Al[(size_t)yb * T->aw + xa] * (1 - tx) + Al[(size_t)yb * T->aw + xb] * tx) * ty) / 255.0f;
}
static inline float mat_sheer(int p) { int mi = p < NTRI ? TM[p] : SM[p - NTRI]; return MAT ? MAT[(size_t)mi * MS + 47] : 0; }
// v29 PHANTOM: a surface only the eye rays meet (no shadow, reflection, bounce or light ray does), shaded as what lies
// behind it on the central repeat's line of sight - so it is not in the flat picture, only in its repeat (see eye_sample_from)
static int PHANTOM;                     // some material is a phantom
static __thread int PH_EYE;             // 1 while the eye's own first ray is traced: a phantom is met as a surface
static inline float mat_phantom(int p) { int mi = p < NTRI ? TM[p] : SM[p - NTRI]; return MAT ? MAT[(size_t)mi * MS + 48] : 0; }
// the share of light that passes a sheer surface at this point (0: none, or not sheer); cosv: cosine of the ray to it
static float sheer_open(int p, float u, float v, float cosv) {
    float sh = mat_sheer(p); if (sh <= 0) return 0;
    float open = sh * (1 - tex_cover(p, u, v));        // the open share, less the thread a lace texture draws
    if (xnan(open) || open <= 1e-6f) return 0;          // (fast-math powf(0, y) is not 0)
    float c = fabsf(cosv); if (xnan(c) || c > 1) c = 1; if (c < 0.05f) c = 0.05f;      // (a sliver triangle has no normal)
    return open >= 1 ? 1 : powf(open, 1.0f / c);
}
static int alpha_cut(int p, float u, float v) {        // 1: this point of the triangle is cut out
    if (p >= NTRI) return 0;
    int ti = (int)MAT[TM[p] * MS + 31] - 1; if (ti < 0 || ti >= NTEX) return 0;
    const Tex *T = &TEXS[ti];
    if (T->aopaque) return 0;
    float uv[2]; tri_uv(p, u, v, uv);
    // bilinear on the alpha alone (as tex_sample's level 1 would give it, at a quarter of the cost)
    float fx = (uv[0] - floorf(uv[0])) * T->aw - 0.5f, fy = (1 - (uv[1] - floorf(uv[1]))) * T->ah - 0.5f;
    int x0 = (int)floorf(fx), y0 = (int)floorf(fy); float tx = fx - x0, ty = fy - y0;
    int xa = ((x0 % T->aw) + T->aw) % T->aw, xb = xa + 1 == T->aw ? 0 : xa + 1, ya = ((y0 % T->ah) + T->ah) % T->ah, yb = ya + 1 == T->ah ? 0 : ya + 1;
    const unsigned char *A = T->alpha;
    float a = (A[(size_t)ya * T->aw + xa] * (1 - tx) + A[(size_t)ya * T->aw + xb] * tx) * (1 - ty) +
              (A[(size_t)yb * T->aw + xa] * (1 - tx) + A[(size_t)yb * T->aw + xb] * tx) * ty;
    float cut = MAT[TM[p] * MS + 36]; return a < 255.0f * (cut > 0 ? cut : 0.5f);
}

typedef struct { float t, u, v; int prim, copy; } Hit;
// clipped primitives count only inside the central slice; alpha-tested ones only where their texture is opaque
// PER-COPY WORLDS (v23).  An object flagged ST_F_VARY exists only in the copies its presence mask holds (bit n + 32
// for copy n, copies -32..31; copies beyond that take the nearest end).  So no two repeats need be alike: things come and
// go across the picture, a few between neighbouring repeats (which the eyes compare), many across the whole picture.
static int NOBJ_P; static uint64_t *OPRES;            // per object: its presence mask (0 entries: always there)
static unsigned char *OVARY;                          // per object: 1 if it varies per copy
static float *OTINT;                                  // per object x 64 copies: albedo tint (3) and glow gain (3), when OVARY & 2
static int *LOBJ; static int NLOBJ;                   // per light: the object it belongs to (-1: none), so it comes and goes with it
static int OPTICS;                                     // v27: 1 glass and polished metal are traced from each repeat's own eye (2: all traced gloss)
static float OPT_GAIN = 1.0f;                           // the eye shift per repeat, in eye spacings (1: physical)
static __thread float IOR_SHIFT; static __thread int IOR_SPLIT;      // v27 dispersion: the colour band being traced
// v27 RAY FOOTPRINTS.  A pixel seen in a curved mirror or through a lens covers far more of the world than a pixel seen
// directly (a chrome ball holds the whole street).  Shaded at one point, that minified texture is noise, and with
// optics on the noise differs in every repeat: the two eyes get different static (the first Critic's top defect).
// Each reflected or refracted ray now carries its footprint (its width where it starts, and how fast it widens: the
// paraxial optics: a mirror of curvature kappa turns a bundle of width w by 2 kappa w, a refracting face takes its
// spread s to eta s - kappa w (1 - eta); Igehy's ray differentials reduced to one signed number), and textures met by it are filtered to that footprint.
static __thread float FOOT_W, CUR_SP, NEXT_F0, NEXT_SP;          // signed: a bundle that has crossed its focus has negative width
static __thread int FOOT_SEC, NEXT_ON;
static int FOOT_ON = 1, WL_DICE = 1;
static inline float foot_px(V3 P) { float f = (D + maxf(P.z, 0)) / D; return FOOT_SEC ? maxf(fabsf(FOOT_W), 0.25f * f) : f; }
static int PERCOPY;                                    // 1: every copy is shaded in its own world (no light borrowed from the twin)
// DRIFT FIELDS (v23).  A material's look as a smooth function of where the shaded point shows across the picture (u =
// its picture column / W, from the copy it really is in), so the world can change across the picture - colour, glow,
// snow or blossom cover, leaves thinning out - while neighbouring repeats (which the eyes compare) stay nearly alike.
// Per drift: DC_ constants, then DNU samples over u in [-0.5, 1.5] of DCH channels:
//   tint r, g, b | glow gain | keep (share of the faces kept: dissolve) | cover (share covered) | cover colour r, g, b
#define DNU 160
#define DCH 9
#define DCONST 8                                       // cover noise scale (engine units), cover on tops only (0..1), cover roughness, edge,
                                                       // altitude: the height (engine Y, down) where it adds nothing, and the rise that adds 1,
                                                       // recolour (1: tint is a colour per unit of the surface's own luminance),
                                                       // lustre (v24: brighter by that share in even copies, darker in odd)
static int NMD; static int *MDRIFT;                    // per material: its drift (-1 none)
static int NDR; static float *DRL;                     // per drift: DCONST + DNU * DCH floats
static inline int mat_drift(int mi) { return (MDRIFT && mi >= 0 && mi < NMD) ? MDRIFT[mi] : -1; }
static inline void drift_at(int di, float u, float *o) {
    const float *L = DRL + (size_t)di * (DCONST + DNU * DCH) + DCONST;
    float f = (u + 0.5f) * 0.5f * (DNU - 1); if (f < 0) f = 0; if (f > DNU - 1.001f) f = DNU - 1.001f;
    int i = (int)f; float t = f - i;
    for (int c = 0; c < DCH; c++) o[c] = L[i * DCH + c] * (1 - t) + L[(i + 1) * DCH + c] * t;
}
static inline int present(int obj, int n) {
    if (!OPRES || obj < 0 || obj >= NOBJ_P) return 1;
    int b = n + 32; if (b < 0) b = 0; if (b > 63) b = 63;
    return (int)((OPRES[obj] >> b) & 1u);
}
static inline float pic_u(V3 Pw) { return projx(Pw) / (float)W; }     // where a world point shows across the picture
static int engine_filter(void *user, int p, float t, float u, float v, const float o[3], const float d[3]) {
    (void)user;
    unsigned char f = PF[p];
    if (f & 32) {
        int ob = p < NTRI ? TO[p] : SO[p - NTRI]; int cp = st_current_copy() + VOFF;
        if (!present(ob, cp)) return 1;
        int di = mat_drift(p < NTRI ? TM[p] : SM[p - NTRI]);
        if (di >= 0) {                                 // dissolve: each card (two triangles) has its own threshold
            V3 q = V(o[0] + d[0] * t, o[1] + d[1] * t, o[2] + d[2] * t);
            float dr[DCH]; drift_at(di, pic_u(shear(q, (float)cp)), dr);
            if (dr[4] < 0.999f && (hash32((uint32_t)(p >> 1) * 747796405u + 2891336453u) >> 8) * (1.0f / 16777216.0f) >= dr[4]) return 1;
        }
    }
    if (f & 16) { float qx = o[0] + d[0] * t, qz = o[2] + d[2] * t, cq = qx / (A * maxf(qz, 1e-3f)); if (cq < -0.5f || cq >= 0.5f) return 1; }
    if (f & 8) {
        if (PHANTOM && mat_phantom(p) > 0) return !PH_EYE;
        if (mat_sheer(p) > 0) {
            if (SHEER_HIT) return sheer_open(p, u, v, 1) >= 0.999f;
            V3 q = V(o[0] + d[0] * t, o[1] + d[1] * t, o[2] + d[2] * t);      // the canonical point: a fixed dither
            float cs = 0.5f * (D + maxf(q.z, 0)) / D;
            // the ray's direction joins the hash: the several rays of a soft shadow see different holes, so a net's
            // shadow is its open share, softened, instead of a frozen grit (each is still fixed in the world)
            uint32_t hd = hash32((uint32_t)(int)floorf(d[0] * 4096.0f) * 2654435761u ^ (uint32_t)(int)floorf(d[1] * 4096.0f) * 40503u ^ (uint32_t)(int)floorf(d[2] * 4096.0f));
            uint32_t hh = hash32((uint32_t)(int)floorf(q.x / cs) * 73856093u ^ (uint32_t)(int)floorf(q.y / cs) * 19349663u ^ (uint32_t)(int)floorf(q.z / cs) * 83492791u ^ (uint32_t)p * 2654435761u ^ hd);
            return (hh >> 8) * (1.0f / 16777216.0f) < sheer_open(p, u, v, 1);
        }
        if (alpha_cut(p, u, v)) return 1;
    }
    return 0;
}
// Trace in the sheared world: every copy of the canonical scene the ray crosses (sheartrace.h)
static inline int world_trace(V3 o, V3 d, float tmin, float tmax, int mode, Hit *h) {
    float oo[3] = {o.x, o.y, o.z}, dd[3] = {d.x, d.y, d.z}; st_hit sh;
    int f = st_world(SCN, oo, dd, tmin, tmax, mode, &sh);
    if (f) { h->t = sh.t; h->u = sh.u; h->v = sh.v; h->prim = sh.prim; h->copy = sh.copy; }
    return f;
}

static inline int eye_trace(V3 o, V3 d, float tmin, float tmax, int mode, Hit *h) {
    if (!SCNV) return world_trace(o, d, tmin, tmax, mode, h);
    float oo[3] = {o.x, o.y, o.z}, dd[3] = {d.x, d.y, d.z}; st_hit sh;
    int f = st_world(SCNV, oo, dd, tmin, tmax, mode, &sh);
    if (f) { h->t = sh.t; h->u = sh.u; h->v = sh.v; h->prim = sh.prim; h->copy = sh.copy; }
    return f;
}
// the modelled point of a visible hit (two worlds): the same primitive at the same (u, v), on the same copy
static inline V3 model_point(int prim, float *pu, float *pv, int copy, V3 Pvis) {
    if (!SCNV) return Pvis;
    float u = *pu, v = *pv;
    if (prim >= NTRI) {                             // a sphere: the same point of it, by its own centre and radius
        int si = prim - NTRI; if (!SPHV || si >= NSPH) return Pvis;
        const float *Sm = SPH + (size_t)si * 4, *Sv = SPHV + (size_t)si * 4;
        V3 Pc = shear(Pvis, (float)-copy); float k = Sm[3] / maxf(Sv[3], 1e-9f);
        return shear(V(Sm[0] + (Pc.x - Sv[0]) * k, Sm[1] + (Pc.y - Sv[1]) * k, Sm[2] + (Pc.z - Sv[2]) * k), (float)copy);
    }
    const float *T = TV + (size_t)prim * 9;
    if (CW) {
        // v28: compression in two worlds moves every point only along its central eye ray (the warp, the things scaled
        // about the eye, the contact patches), so the modelled point is where that ray meets the modelled triangle.
        // (The visible triangle's barycentrics alone are an affine guess, off by a fraction of the triangle's width:
        // on a long ground strip that put shadows and textures metres away - the black wedges.)  Double precision:
        // triangles can be hundreds of thousands of units long.
        V3 Pc = shear(Pvis, (float)-copy);
        double ox = EYEP.x, oy = EYEP.y, oz = EYEP.z, dx = Pc.x - ox, dy = Pc.y - oy, dz = Pc.z - oz;
        double ax = T[3], ay = T[4], az = T[5], bx = T[6], by = T[7], bz = T[8];
        double nx = ay * bz - az * by, ny = az * bx - ax * bz, nz = ax * by - ay * bx;
        double dn = nx * dx + ny * dy + nz * dz, nn = sqrt(nx * nx + ny * ny + nz * nz), dd = sqrt(dx * dx + dy * dy + dz * dz);
        if (fabs(dn) > 1e-9 * nn * dd) {
            double t = (nx * (T[0] - ox) + ny * (T[1] - oy) + nz * (T[2] - oz)) / dn;
            double px = ox + dx * t - T[0], py = oy + dy * t - T[1], pz = oz + dz * t - T[2];
            double d00 = ax * ax + ay * ay + az * az, d01 = ax * bx + ay * by + az * bz, d11 = bx * bx + by * by + bz * bz;
            double d20 = px * ax + py * ay + pz * az, d21 = px * bx + py * by + pz * bz, den = d00 * d11 - d01 * d01;
            if (t > 0 && den > 0) {
                double u2 = (d11 * d20 - d01 * d21) / den, v2 = (d00 * d21 - d01 * d20) / den;
                if (u2 > -0.25 && v2 > -0.25 && u2 + v2 < 1.25) {
                    *pu = (float)u2; *pv = (float)v2;
                    return shear(V((float)(ox + dx * t), (float)(oy + dy * t), (float)(oz + dz * t)), (float)copy);
                }
            }
        }
    }
    return shear(V(T[0] + u * T[3] + v * T[6], T[1] + u * T[4] + v * T[7], T[2] + u * T[5] + v * T[8]), (float)copy);
}
// geometry at a hit (canonical primitive, then sheared to copy k): position on that copy, normals, material, texture point
typedef struct { V3 P, Ng, N, Pc, T; int mat, obj, prim, copy; float uv[2], tsgn, curv, trap; int imp; } Geo;
static void hit_geo(int prim, float u, float v, int copy, V3 Pworld, Geo *g) {
    V3 Pc = shear(Pworld, (float)-copy);        // the canonical primitive's own point: textures live here
    V3 Ngc, Nc, tanc = V(0, 0, 0); float tsg = 1.0f;
    g->imp = -1; g->trap = 0.5f;
    if (prim < NTRI) {
        const float *T = TV + prim * 9, *N = TN + prim * 9;
        Ngc = nrm(cross(V(T[3], T[4], T[5]), V(T[6], T[7], T[8])));
        float w = 1 - u - v;
        Nc = nrm(V(w * N[0] + u * N[3] + v * N[6], w * N[1] + u * N[4] + v * N[7], w * N[2] + u * N[5] + v * N[8]));
        if (dot(Ngc, Nc) < 0) Ngc = mul(Ngc, -1);
        g->mat = TM[prim]; g->obj = TO[prim];
        {   // curvature from how the vertex normals turn along the edges (0 on a flat face)
            float l1 = sqrtf(T[3] * T[3] + T[4] * T[4] + T[5] * T[5]), l2 = sqrtf(T[6] * T[6] + T[7] * T[7] + T[8] * T[8]);
            float d1 = dot(sub(V(N[3], N[4], N[5]), V(N[0], N[1], N[2])), V(T[3], T[4], T[5])) / maxf(l1 * l1, 1e-12f);
            float d2 = dot(sub(V(N[6], N[7], N[8]), V(N[0], N[1], N[2])), V(T[6], T[7], T[8])) / maxf(l2 * l2, 1e-12f);
            g->curv = fabsf(d1) > fabsf(d2) ? d1 : d2;           // signed: positive where the normals fan out (convex)
        }
        tri_uv(prim, u, v, g->uv);
        if (TTAN) {
            const float *Tt = TTAN + prim * 9;
            V3 tc = V(w * Tt[0] + u * Tt[3] + v * Tt[6], w * Tt[1] + u * Tt[4] + v * Tt[7], w * Tt[2] + u * Tt[5] + v * Tt[8]);
            tanc = V(tc.x + copy * A * tc.z, tc.y, tc.z);          // a direction: sheared like the points
            tsg = TTSG[prim];
        }
    } else if (imp_of(prim) >= 0) {                  // v28: an implicit surface - its normal travels in the hit's u, v
        int k = imp_of(prim);
        Nc = Ngc = oct_dec(u, v);
        g->curv = 0; g->mat = SM[prim - NTRI]; g->obj = SO[prim - NTRI];
        g->trap = imp_trap(k, Pc, copy + VOFF); g->imp = k;
        g->uv[0] = g->trap; g->uv[1] = 0.5f;
    } else {
        const float *S = SPH + (prim - NTRI) * 4;
        Nc = Ngc = nrm(sub(Pc, V(S[0], S[1], S[2])));
        g->curv = 1.0f / maxf(S[3], 1e-6f);
        g->mat = SM[prim - NTRI]; g->obj = SO[prim - NTRI];
        g->uv[0] = 0.5f + atan2f(Nc.z, Nc.x) / (2 * PI); g->uv[1] = 0.5f - asinf(clampf(Nc.y, -1, 1)) / PI;
    }
    g->P = Pworld; g->Pc = Pc; g->prim = prim; g->copy = copy; g->T = tanc; g->tsgn = tsg;
    g->Ng = shearN(Ngc, (float)copy); g->N = shearN(Nc, (float)copy);
}

// ------------------------------------------------------------------------------------------------------------------
// sky: gradient, sun glow, sun disc, a cloud deck (radiance by direction; Y is down so "up" is -Y)
// HDRI SKY: an equirectangular panorama (RGBE), camera-relative: its middle column is straight ahead, turned by ENV_ROT
// to the right.  It lights the scene from the whole sphere.  The visible sky is its true slice straight ahead (one
// repeat is about E / D radians wide), tiled like every other part of the backdrop, with a wider blend across the repeat
// edges (ENV_BLEND) so the slice's two ends cross-fade instead of meeting at a seam.  ENV_BACK = 0: the procedural sky is
// shown instead, and the panorama only lights.
static int ENV, ENV_W, ENV_H, ENV_BACK = 1; static unsigned char *ENVPX; static float ENV_ROT, ENV_STR = 1, ENV_BLEND = 0.25f, ENV_DISC;
#define ENV_LW 128
#define ENV_LH 64
static float ENV_LR[ENV_LW * ENV_LH * 3];         // the panorama averaged down, for irradiance and bounce light
static inline V3 rgbe_px(const unsigned char *p) { if (!p[3]) return V(0, 0, 0); float f = ldexpf(1.0f, (int)p[3] - 136); return V((p[0] + 0.5f) * f, (p[1] + 0.5f) * f, (p[2] + 0.5f) * f); }
static inline void env_uv(V3 d, float *u, float *v) {
    float az = atan2f(d.x, d.z) + ENV_ROT, el = asinf(clampf(-d.y, -1, 1));
    *u = az / (2 * PI) + 0.5f; *u -= floorf(*u); *v = 0.5f - el / PI;
}
static V3 env_at(V3 d) {
    float u, v; env_uv(d, &u, &v);
    float fx = u * ENV_W - 0.5f, fy = clampf(v * ENV_H - 0.5f, 0, ENV_H - 1.001f);
    int x0 = (int)floorf(fx), y0 = (int)fy; float tx = fx - x0, ty = fy - y0;
    int xa = ((x0 % ENV_W) + ENV_W) % ENV_W, xb = (xa + 1) % ENV_W, y1 = y0 + 1 < ENV_H ? y0 + 1 : y0;
    V3 a = mix3(rgbe_px(ENVPX + ((size_t)y0 * ENV_W + xa) * 4), rgbe_px(ENVPX + ((size_t)y0 * ENV_W + xb) * 4), tx);
    V3 b = mix3(rgbe_px(ENVPX + ((size_t)y1 * ENV_W + xa) * 4), rgbe_px(ENVPX + ((size_t)y1 * ENV_W + xb) * 4), tx);
    return mul(mix3(a, b, ty), ENV_STR);
}
static V3 env_lr(V3 d) {
    float u, v; env_uv(d, &u, &v);
    float fx = u * ENV_LW - 0.5f, fy = clampf(v * ENV_LH - 0.5f, 0, ENV_LH - 1.001f);
    int x0 = (int)floorf(fx), y0 = (int)fy; float tx = fx - x0, ty = fy - y0;
    int xa = ((x0 % ENV_LW) + ENV_LW) % ENV_LW, xb = (xa + 1) % ENV_LW, y1 = y0 + 1 < ENV_LH ? y0 + 1 : y0;
    const float *p = ENV_LR;
    V3 a = mix3(V(p[(y0 * ENV_LW + xa) * 3], p[(y0 * ENV_LW + xa) * 3 + 1], p[(y0 * ENV_LW + xa) * 3 + 2]), V(p[(y0 * ENV_LW + xb) * 3], p[(y0 * ENV_LW + xb) * 3 + 1], p[(y0 * ENV_LW + xb) * 3 + 2]), tx);
    V3 b = mix3(V(p[(y1 * ENV_LW + xa) * 3], p[(y1 * ENV_LW + xa) * 3 + 1], p[(y1 * ENV_LW + xa) * 3 + 2]), V(p[(y1 * ENV_LW + xb) * 3], p[(y1 * ENV_LW + xb) * 3 + 1], p[(y1 * ENV_LW + xb) * 3 + 2]), tx);
    return mul(mix3(a, b, ty), ENV_STR);
}
static V3 sky_dir0x(V3 d, int with_sun, int proc);
static int SKY_LITE;                         // per-thread: bounce rays see the clouds' average, not their detail
#pragma omp threadprivate(SKY_LITE)
static float CL_UOVR = 1e30f, SKY_SEP = 0;    // per-thread: a cloud deck point's own copy coordinate; the sky sample's separation
#pragma omp threadprivate(CL_UOVR, SKY_SEP)
// the water's mirror of the sky for rays heading down; proc: the procedural sky even when a panorama is set; lr: the
// panorama averaged down (bounce light, irradiance)
static V3 sky_dirx(V3 d, int with_sun, int proc, int lr) {
    if (WATER && d.y > 0) {
        float c = d.y, F = clampf((WP[5] + (1 - WP[5]) * powf(1 - c, 5)) * WP[4], 0, 1);
        V3 dr = V(d.x, -d.y, d.z);
        V3 r = (ENV && lr && !proc) ? env_lr(dr) : sky_dir0x(dr, 0, proc);
        return add(mul(vm(r, V(WP[6], WP[7], WP[8])), F), mul(V(WP[9], WP[10], WP[11]), (1 - F) * 0.6f));
    }
    if (ENV && lr && !proc) return env_lr(d);
    if (lr) { SKY_LITE = 1; V3 r = sky_dir0x(d, with_sun, proc); SKY_LITE = 0; return r; }
    return sky_dir0x(d, with_sun, proc);
}
static V3 sky_dir(V3 d, int with_sun) { return sky_dirx(d, with_sun, 0, 0); }

// CLOUDS v12: a lit cloud layer in true perspective, still at infinity (every repeat shows the same sky).  The layer is
// a sheet of cloud seen from below; a direction at elevation e meets it at ground distance Z ~ 1/e.  Its pattern lives
// in (copy coordinate u, log Z): periodic in u, so the sky joins its own copies.  Cells per repeat double each time Z
// doubles (two levels blended, as surface detail does), so a cloud keeps its world size: wide and tall overhead,
// small and flattened toward the horizon, as a real deck in perspective.  Light: a phase function with a strong forward
// lobe (silver linings toward the sun), self-shadowing along the layer toward the sun (dark cores, lit edges), the
// "powder" darkening of thin edges facing away from the sun, multiple scattering in octaves, sky light from above and
// the afterglow from below at dusk, and aerial perspective (far clouds fade into the horizon haze).
// type (SKYP[47]): 1 cumulus (heaped, billowing), 2 stratocumulus (a broken deck of rolls), 3 cirrus (high wisps)

// periodic cellular noise (F1, about 0..1), period px in x: the billows of a cloud deck that joins its own copies
static float worley2p(float x, float y, int px, float seed) {
    int ix = (int)floorf(x), iy = (int)floorf(y); float best = 9;
    uint32_t sd = hash32((uint32_t)(seed * 1000.0f));
    for (int a = -1; a <= 1; a++) for (int b = -1; b <= 1; b++) {
        int cx = ix + a, cy = iy + b, wx = px > 0 ? ((cx % px) + px) % px : cx;
        uint32_t h = hash32((uint32_t)wx * 73856093u ^ (uint32_t)cy * 19349663u ^ sd);
        float fx = cx + (h & 0xffff) / 65536.0f, fy = cy + (hash32(h) & 0xffff) / 65536.0f;
        float dx = x - fx, dy = y - fy, d2 = dx * dx + dy * dy;
        if (d2 < best) best = d2;
    }
    return sqrtf(best);
}
// CLOUD BODY (v27).  A flat sheet in perspective is squashed by the sine of its elevation: low in the sky - which is
// all the sky a landscape picture shows - every cloud became a horizontal dash, and horizontal dashes carry no
// horizontal disparity: nothing for two eyes to match.  Real clouds are not flat: below the elevation where the
// squash would pass their own height-to-width ratio (CL_ASPECT) one sees their sides, and they stop flattening.  So
// past that distance the pattern's depth coordinate grows with the logarithm of distance (a conformal map: a cell
// keeps the aspect CL_ASPECT on screen while it goes on shrinking toward the horizon).  0: the flat sheet of v12-v26.
static float CL_ASPECT = 0.5f;
static __thread int CL_FLAT;                 // the marched columns have real height: they keep the true sheet
void st_cloud_aspect(float a) { CL_ASPECT = a; }
static float cloud_dens(float u, float Zh, int type, float seed, float R, float cov, float soft) {
    // Zh: ground distance to the point of the layer, in layer heights; R: layer height / cloud size.  Cells per
    // repeat at that distance: the repeat's width there over the cloud size (A Zh R), in whole powers of two, blended
    float pc = maxf(A * Zh * R, 1.0f), L = log2f(pc); if (L > 8) L = 8;
    int k = (int)floorf(L); float fr = L - k; fr = fr * fr * (3 - 2 * fr);
    float out = 0, Zq = Zh;
    if (CL_ASPECT > 0 && !CL_FLAT) {
        float Za = maxf(SKYP[48] > 0 ? SKYP[48] : 1.0f, 0.05f) / CL_ASPECT;
        if (Zh > Za) Zq = Za * (1 + logf(Zh / Za));
    }
    // a cell's smaller side on the picture, pixels: its width, times the squash of its height (the sheet's own
    // perspective, sin of the elevation, or the cloud body's aspect where that holds it up)
    float hsq = maxf(SKYP[48] > 0 ? SKYP[48] : 1.0f, 0.05f) / maxf(Zh, 1e-3f);
    if (CL_FLAT) hsq = 1; else if (CL_ASPECT > 0 && hsq < CL_ASPECT) hsq = CL_ASPECT;
    if (hsq > 1) hsq = 1;
    for (int j = 0; j < 2; j++) {
        int per = 1 << (k + j);
        float qx = u * per, qy = Zq * R;                           // isotropic on the layer (exactly so at pc = per)
        float mn = E / per * hsq;
        float n;
        if (type == 3) {                                          // cirrus: long streaks, combed sideways
            float w = fbmp_bl(qx * 0.5f, qy * 2.2f, seed + 3.3f, per / 2 > 0 ? per / 2 : 1, 4, mn / 2.2f);
            n = 0.5f + 0.9f * w + 0.35f * fbmp_bl(qx * 2.0f + 2.0f * w, qy * 6.0f, seed + 9.1f, per * 2, 3, mn / 6.0f);
        } else {
            float a = fbmp_bl(qx, qy, seed, per, 5, mn);
            // billows: inverted cellular noise, the 'cauliflower' of cumulus (Perlin-Worley, as in Schneider's Nubis
            // and Singh & Kumar 2025, arXiv 2502.08107), eroded at a finer scale so edges fray instead of blur
            float wb = clampf((mn / 2.0f - 1.5f) / 2.5f, 0, 1), we = clampf((mn / 6.0f - 1.5f) / 2.5f, 0, 1);
            float b = 0.55f;
            if (wb > 0) {
                b = 1 - worley2p(qx * 2.0f + 1.7f, qy * 2.0f, per * 2, seed + 4.4f) * 1.35f;
                if (we > 0) b -= we * 0.35f * (1 - worley2p(qx * 6.0f, qy * 6.0f, per * 6, seed + 9.7f)) * (type == 1 ? 1.0f : 0.5f);
                b = 0.55f + (b - 0.55f) * wb;
            }
            n = 0.5f + (type == 2 ? 0.95f * a + 0.10f * (b - 0.55f) : 0.85f * a + 0.28f * (b - 0.55f));
            if (type == 2) n += 0.15f * sinf(qy * 2.2f + 3.0f * a);                                  // rolls across the view
        }
        float d = sstep(1 - cov, 1 - cov + soft, n);
        out += (j ? fr : 1 - fr) * d;
    }
    return out;
}
// CLOUD COLUMNS v24: cumulus with a body.  The v12 deck is a sheet: seen from below every cloud is a flat cut-out and
// toward the horizon they shrink into thin dashes.  Here each cloud of the deck's pattern is a column standing on the
// deck - a flat base and a domed top Hc deck heights higher where its coverage is thickest - and the eye ray is
// marched through the slab: overhead it meets flat grey bases with bright rims; low in the sky it runs nearly level
// and passes the sides of towers, so far clouds stack into a bank of heads, lit on the sun's side, as real cumulus
// do.  Light inside a column comes down from its top toward the sun (the path to the top or to its side, whichever is
// shorter), with multiple-scattering octaves and the dual-lobe phase of the deck; sky light is weaker low in the
// column (dark bases).  Same pattern, same copy coordinate (periodic: the sky still joins its copies), same depth.
static float sclouds_T(float den, float Hc) { float d = clampf(den * 1.6f, 0, 1); return Hc * sqrtf(d * (2.0f - d)); }   // a dome over the coverage ramp
// lumps: cellular bumps a third of a cloud across, whose pattern shifts with height - the cauliflower of a cumulus
// head; periodic in u (two levels blended by distance, as cloud_dens)
static float cloud_lumps(float u, float t, float h, float R, float seed) {
    float pc = maxf(A * t * R * 3.0f, 1.0f), L = log2f(pc); if (L > 9) L = 9;
    int k = (int)floorf(L); float fr = L - k, out = 0; fr = fr * fr * (3 - 2 * fr);
    for (int j = 0; j < 2; j++) {
        int per = 1 << (k + j);
        float v = 1 - worley2p(u * per, t * R * 3.0f + h * R * 2.4f, per, seed + 2.2f) * 1.2f;
        out += (j ? fr : 1 - fr) * v;
    }
    return clampf(out, 0, 1);
}
// occupancy of the column field at (u, t, h): t the pattern's ground distance (deck heights), h height above the base
static inline float sclouds_occ(float u, float t, float h, int type, float seed, float R, float cov, float soft, float Hc) {
    if (h < 0 || h > Hc * 1.3f) return 0;
    float den = cloud_dens(u, t, type, seed, R, cov, soft * 3.5f);
    if (den < 0.002f) return 0;
    float lp = cloud_lumps(u, t, h, R, seed);
    den = clampf(den + 0.22f * (lp - 0.45f) * sstep(0.0f, 0.15f, den), 0, 1);
    float T = sclouds_T(den, Hc) * (0.8f + 0.4f * lp) * (type == 2 ? 0.5f : 1.0f);
    return sstep(-0.03f, 0.03f, T - h) * sstep(0.0f, 0.04f, den);
}
static void cloud_columns(float u, float e, float mu, float Zb, float R, float cov, float soft, float seed, int type,
                          float sig, V3 *ccol, float *calpha) {
    float Hc = SKYP[63];                                   // tower height, in deck heights
    float size = 1.0f / R;                                 // a cloud's width, in deck heights
    float sigm = sig * 5.0f / size;                        // extinction per deck height of path (~20 across a cloud)
    float sun_e = -SUN_D.y, sh = sqrtf(maxf(SUN_D.x * SUN_D.x + SUN_D.z * SUN_D.z, 1e-8f));
    float sx = SUN_D.x / sh, sz = SUN_D.z / sh, sun_h = sh;
    float t0 = Zb, t1 = Zb * (1 + Hc);                     // path along the ray (deck heights): base .. top of the slab
    float dtc = minf(size * 0.05f, (t1 - t0) / 24.0f), dt = dtc, Tv = 1.0f;
    // a jittered start, periodic in u (the sky must join its copies): no stair steps between samples
    float fu = u - floorf(u);
    uint32_t hj = hash32((uint32_t)(fu * 8192.0f) * 2654435761u ^ (uint32_t)(e * 65536.0f) * 40503u);
    float jit = 0.5f + 0.0f * (hj & 0xffff) / 65536.0f;
    V3 Ls = V(0, 0, 0);
    V3 lit = V(SKYP[30], SKYP[31], SKYP[32]), shade = V(SKYP[33], SKYP[34], SKYP[35]);
    float sunup = sstep(-0.02f, 0.06f, -SUN_D.y);
    V3 litc = add(mul(lit, 0.45f), mul(SUN_C, 0.13f * sunup));
    float g1 = 0.78f, g2 = -0.25f;
    float hg1 = (1 - g1 * g1) / powf(1 + g1 * g1 - 2 * g1 * mu, 1.5f), hg2 = (1 - g2 * g2) / powf(1 + g2 * g2 - 2 * g2 * mu, 1.5f);
    float ph = 0.30f * hg1 + 0.70f * hg2;
    if (sunup < 0.05f) { litc = mul(lit, 0.6f); ph = 1.0f; }       // after sunset: lit from above by the afterglow, no lobe
    int n = 0, inside = 0; float tprev = t0;
    for (float t = t0 + dt * jit; t < t1 * 1.04f && n < 128; t += dt, n++) {
        float h = (t - t0) / Zb;                           // height above the base, deck heights
        float rho = sclouds_occ(u, t, h, type, seed, R, cov, soft, Hc);
        if (rho < 0.01f) { tprev = t; dt = minf(dt * 1.1f, size * 0.035f); continue; }   // clear air: stride on
        if (!inside) {                                     // the cloud's surface: find it (bisection), then walk in
            float a0 = tprev, a1 = t;
            for (int b = 0; b < 6; b++) {
                float tm = 0.5f * (a0 + a1);
                if (sclouds_occ(u, tm, (tm - t0) / Zb, type, seed, R, cov, soft, Hc) > 0.5f) a1 = tm; else a0 = tm;
            }
            t = a1; h = (t - t0) / Zb; rho = maxf(rho, 0.5f); inside = 1; dt = dtc;
        }
        float tau = sigm * rho * dt;
        // light from the sun: march toward it through the column field (4 growing steps, in cloud sizes)
        // (after sunset the afterglow lights them from above: march straight up)
        float tl = 0, stp = size * 0.08f, ds = 0;
        int up = sunup < 0.05f;
        for (int k = 0; k < 4; k++) {
            ds += stp;
            float uk = up ? u : u + sx * ds / (A * t), tk = up ? t : t + sz * ds, hk = h + (up ? 1.0f : sun_e / maxf(sun_h, 0.05f)) * ds;
            tl += sigm * stp * sclouds_occ(uk, tk, hk, type, seed, R, cov, soft, Hc);
            stp *= 2.0f;
        }
        float ms = 0, ea = 1, eb = 1;
        for (int o = 0; o < 4; o++) { ms += eb * expf(-tl * ea) * (o == 0 ? ph : 1.0f + (ph - 1) * 0.3f); ea *= 0.3f; eb *= 0.55f; }
        float powder = 1 - expf(-0.5f * tl - 0.2f);
        float pw = 0.65f + 0.35f * (mu > 0 ? 1.0f : powder);
        float Tt = Hc;                                     // sky light: weaker low in the column (dark bases)
        float amb = 0.35f + 0.65f * clampf(h / maxf(Tt * 0.7f, 1e-3f), 0, 1);
        V3 Lp = add(mul(litc, ms * pw), mul(shade, 0.45f + 0.6f * amb));
        float a = 1 - expf(-tau);
        Ls = add(Ls, mul(Lp, Tv * a)); Tv *= 1 - a;
        if (Tv < 0.02f) break;
    }
    float alpha = 1 - Tv;
    if (alpha < 0.003f) { *calpha = 0; *ccol = V(0, 0, 0); return; }
    V3 c = mul(Ls, 1.0f / alpha);
    float lowsun = sstep(0.12f, -0.02f, -SUN_D.y) * sstep(-0.25f, 0.4f, mu);
    c = add(c, mul(V(SKYP[9], SKYP[10], SKYP[11]), SKYP[13] * lowsun * 0.35f));
    // aerial perspective: the far deck dissolves into the sky BEHIND it (v27; up to v26 into the plain horizon
    // colour, so against a sunset glow far clouds stayed dark and their pixel-sized cores showed as specks)
    float haze = expf(-e * 28.0f);
    *ccol = c; *calpha = alpha * SKYP[25] * (1 - 0.6f * haze) * (1 - 0.75f * haze) * sstep(0.0005f, 0.006f, e);
}
static void cloud_layer(V3 d, float e, float mu, V3 *ccol, float *calpha) {
    *calpha = 0; *ccol = V(0, 0, 0);
    int type = (int)SKYP[47];
    float cov = SKYP[20], soft = maxf(SKYP[23], 0.05f), seed = SKYP[27], sig = SKYP[49] > 0 ? SKYP[49] : 4.0f;
    int per0 = (int)SKYP[28] > 0 ? (int)SKYP[28] : 2;
    float u = CL_UOVR < 1e29f ? CL_UOVR : d.x / (A * d.z);
    float R = SKYP[22] > 0 ? SKYP[22] : 2.5f;
    float Zh = maxf(SKYP[48] > 0 ? SKYP[48] : 1.0f, 0.05f) / maxf(e, 0.003f);     // ground distance, layer heights
    if (SKY_LITE) {                                                 // bounce light: the layer's mean, smooth
        float a = cov * 0.85f * sstep(0.0f, 0.05f, e);
        *ccol = mix3(V(SKYP[33], SKYP[34], SKYP[35]), V(SKYP[30], SKYP[31], SKYP[32]), 0.45f); *calpha = a * SKYP[25];
        return;
    }
    (void)per0;
    if (SKYP[63] > 0 && type != 3) { CL_FLAT = 1; cloud_columns(u, e, mu, Zh, R, cov, soft, seed, type, sig, ccol, calpha); CL_FLAT = 0; return; }
    float den = cloud_dens(u, Zh, type, seed, R, cov, soft);
    if (den < 0.003f) return;
    // optical depth along the view: thicker toward the horizon, where the line of sight runs along the deck
    float thick = type == 3 ? 0.25f : 1.0f;
    float tv = sig * thick * den * (0.6f + 0.4f / sqrtf(maxf(e * 4, 0.08f)));
    float alpha = 1 - expf(-tv);
    // self-shadow: march toward the sun along the layer, a few growing steps (in cloud sizes)
    V3 sh = V(SUN_D.x, 0, SUN_D.z); float shl = len(sh);
    float tau_s = 0;
    if (type != 3 && shl > 1e-4f) {
        sh = mul(sh, 1.0f / shl);
        float stp = 0.18f, hs = maxf(SKYP[48] > 0 ? SKYP[48] : 1.0f, 0.05f);
        for (int i = 1; i <= 3; i++) {
            float dX = sh.x * stp / R, dZ = sh.z * stp / R;         // layer heights
            if (CL_ASPECT > 0 && Zh * CL_ASPECT > hs) dZ *= Zh * CL_ASPECT / hs;   // cloud body: a cloud is that much deeper there
            tau_s += cloud_dens(u + dX / (A * Zh), Zh + dZ, type, seed, R, cov, soft) * stp * 3.0f;
            stp *= 1.9f;
        }
        float sel = clampf(-SUN_D.y, 0.02f, 1.0f);                  // a low sun crosses more cloud
        tau_s *= sig * 0.5f / sqrtf(sel) * thick;
    }
    tau_s += sig * 0.25f * den * thick;                             // and its own depth
    // phase: forward lobe (silver lining) + a soft back lobe
    float g1 = 0.78f, g2 = -0.25f;
    float hg1 = (1 - g1 * g1) / powf(1 + g1 * g1 - 2 * g1 * mu, 1.5f), hg2 = (1 - g2 * g2) / powf(1 + g2 * g2 - 2 * g2 * mu, 1.5f);
    float ph = 0.30f * hg1 + 0.70f * hg2;                           // ~1 on average, up to ~3 near the sun
    // multiple scattering in octaves: weaker extinction, flatter phase, smaller share (clouds glow, never go grey)
    float ms = 0, ea = 1, eb = 1;
    for (int o = 0; o < 3; o++) { ms += eb * expf(-tau_s * ea) * (o == 0 ? ph : 1.0f + (ph - 1) * 0.3f); ea *= 0.35f; eb *= 0.5f; }
    float powder = 1 - expf(-2.2f * tv);                            // thin edges facing away from the sun stay darker
    float pw = 0.55f + 0.45f * (mu > 0 ? 1.0f : powder);
    V3 lit = V(SKYP[30], SKYP[31], SKYP[32]), shade = V(SKYP[33], SKYP[34], SKYP[35]);
    float sunup = sstep(-0.02f, 0.06f, -SUN_D.y);
    V3 litc = add(mul(lit, 0.45f), mul(SUN_C, 0.13f * sunup));     // the sky's lit-cloud colour plus the sun itself
    // toward the sun, cores thicker than about one optical depth go dark and thin edges glow (silver linings)
    float back = sstep(0.55f, 0.95f, mu);
    float core = 1 - back * 0.75f * (1 - expf(-0.6f * maxf(tv - 1.0f, 0.0f)));
    float rim = back * 1.6f * tv * expf(1 - tv) * (1 - den * 0.5f);
    V3 c = add(mul(litc, ms * pw * core + rim * 0.5f), mul(shade, (0.5f + 0.5f * (1 - den)) * (1 - 0.35f * back)));
    // the afterglow / low sun lights the undersides from the horizon (dusk)
    float lowsun = sstep(0.12f, -0.02f, -SUN_D.y) * sstep(-0.25f, 0.4f, mu);
    c = add(c, mul(V(SKYP[9], SKYP[10], SKYP[11]), SKYP[13] * lowsun * 0.35f * (0.4f + 0.6f * den)));
    // aerial perspective: the far deck fades into the horizon
    // aerial perspective: the far deck dissolves into the sky BEHIND it (v27; up to v26 into the plain horizon
    // colour, so against a sunset glow far clouds stayed dark and their pixel-sized cores showed as specks)
    float haze = expf(-e * 28.0f);
    *ccol = c; *calpha = alpha * SKYP[25] * (1 - 0.6f * haze) * (1 - 0.75f * haze) * sstep(0.0005f, 0.006f, e);
}
static V3 sky_dir0x(V3 d, int with_sun, int proc) {
    if (ENV && !proc) {
        V3 c = env_at(d);
        if (with_sun && lum(SUN_C) > 0) {
            float mu = dot(d, SUN_D);
            if (mu > SUN_COS) { float r = (1 - mu) / (1 - SUN_COS); c = add(c, mul(SUN_C, ENV_DISC * (1 - 0.6f * r * r))); }
        }
        return c;
    }
    float e = -d.y;
    V3 zen = V(SKYP[0], SKYP[1], SKYP[2]), hor = V(SKYP[3], SKYP[4], SKYP[5]), gnd = V(SKYP[6], SKYP[7], SKYP[8]);
    V3 c;
    float mu0 = dot(d, SUN_D);
    if (SKYP[37] + SKYP[38] + SKYP[39] > 0) hor = mix3(V(SKYP[37], SKYP[38], SKYP[39]), hor, sstep(-0.6f, 0.95f, mu0));
    if (e >= 0) { float t = powf(1 - e, SKYP[15]); c = mix3(zen, hor, t); }
    else { float t = sstep(0, 0.08f, -e); c = mix3(hor, gnd, t); }
    float mu = dot(d, SUN_D);
    V3 glow = V(SKYP[9], SKYP[10], SKYP[11]);
    float hz = expf(-fabsf(e) * SKYP[16]);                       // the glow hugs the horizon
    float g = SKYP[13] * (expf((mu - 1) / SKYP[12]) + 0.3f * powf(maxf(mu, 0), 6) * hz) + SKYP[14] * hz * powf(maxf(mu, 0), 2);
    c = add(c, mul(glow, g));
    // clouds: stratus streaks low over the horizon, laid out per repeat (periodic in the copy coordinate
    // u = dx / (a dz)) so the sky is seamless from repeat to repeat; their undersides catch the afterglow
    if (SKYP[20] > 0 && SKYP[47] > 0 && e > 0.0005f && d.z > 0.05f) {      // v12 lit cloud layers
        V3 cc; float ca; cloud_layer(d, e, mu0, &cc, &ca);
        if (ca > 0) c = mix3(c, cc, clampf(ca, 0, 1));
    } else if (SKYP[20] > 0 && e > 0.0015f && d.z > 0.05f) {
        float u = d.x / (A * d.z);
        int per = (int)SKYP[28] > 0 ? (int)SKYP[28] : 2;
        float qx = u * per;
        float qy = logf(e) * SKYP[22];                       // bands crowd toward the horizon like a deck in perspective
        float zf = 1 - sstep(SKYP[21] * 0.5f, SKYP[21], e);  // only low over the horizon
        float n = fbmp(qx, qy, SKYP[27], per, 5) * 0.5f + 0.5f;
        float m = fbmp(qx * 0.5f + 3.1f, qy * 0.35f, SKYP[27] + 5.7f, per, 3) * 0.5f + 0.5f;
        float cov = SKYP[20] * (0.6f + 0.8f * m);
        float den = sstep(1 - cov, 1 - cov + SKYP[23], n) * zf;
        if (den > 0.002f) {
            float hy = 0.12f;
            float ny = fbmp(qx, qy + hy, SKYP[27], per, 4) - fbmp(qx, qy - hy, SKYP[27], per, 4);
            float lit = clampf(0.5f - ny / (2 * hy) * SKYP[29], 0, 1.3f);   // the underside faces the glow below
            float glow = powf(maxf(mu, 0), 8) * 0.6f + 0.4f;
            V3 sunc = V(SKYP[30], SKYP[31], SKYP[32]), shad = V(SKYP[33], SKYP[34], SKYP[35]);
            V3 cc = mix3(shad, mul(sunc, glow), lit * (1 - sstep(0.0f, SKYP[21], e) * 0.5f));
            c = mix3(c, cc, den * SKYP[25]);
        }
    }
    // stars: one per cell of a grid in (u, elevation), each a small soft spot; they fade into the glow
    if (SKYP[40] > 0 && e > 0.01f && d.z > 0.05f) {
        float u = CL_UOVR < 1e29f ? CL_UOVR : d.x / (A * d.z), el = asinf(clampf(e, -1, 1));   // on the dome: its own copy coordinate
        int nu = (int)SKYP[41];
        float cu = 1.0f / nu, ce = SKYP[42];                 // cell size: u units, radians
        float fu = (u + 0.5f) / cu, fe = el / ce;
        int iu = (int)floorf(fu), ie = (int)floorf(fe);
        float star = 0;
        for (int a = -1; a <= 1; a++) for (int b = -1; b <= 1; b++) {
            int ju = ((iu + a) % nu + nu) % nu, je = ie + b;
            uint32_t hsh = hash32((uint32_t)ju * 73856093u ^ (uint32_t)je * 19349663u ^ 0x5bd1e995u);
            float p = (hsh & 0xffff) / 65536.0f;
            if (p > SKYP[43]) continue;
            uint32_t h2 = hash32(hsh), h3 = hash32(h2);
            float su = (iu + a + 0.1f + 0.8f * (h2 & 0xffff) / 65536.0f) * cu - 0.5f;
            float se = (ie + b + 0.1f + 0.8f * (h3 & 0xffff) / 65536.0f) * ce;
            float dxp = (u - su) * E, dyp = (el - se) * D;            // picture pixels
            float br = powf((h3 >> 16) / 65536.0f, 6.0f);
            float sg = SKYP[44];
            star += br * expf(-(dxp * dxp + dyp * dyp) / (2 * sg * sg));
        }
        float vis = sstep(SKYP[45], SKYP[46], e);
        c = add(c, mul(V(0.9f, 0.95f, 1.0f), star * SKYP[40] * vis));
    }
    // v12 NIGHT SKY.  The Milky Way: a band of unresolved starlight with dark dust lanes and a dusting of faint stars,
    // laid along a gentle wave so it joins its copies; and aurora: folded curtains of light, green below and red-violet
    // above, with fine vertical rays.  Both at infinity (they fuse with the stars); both periodic in the copy coordinate.
    if ((SKYP[50] > 0 || SKYP[52] > 0) && e > 0.0f && d.z > 0.05f && !SKY_LITE) {
        float u = d.x / (A * d.z), el = asinf(clampf(e, -1, 1));
        float vis = sstep(0.0f, 0.03f, e);
        if (SKYP[50] > 0) {
            float ec = SKYP[51] + 0.035f * sinf(6.2832f * u + 1.3f), w = 0.05f;
            float dd = (el - ec) / w, band = expf(-dd * dd);
            if (band > 0.01f) {
                float n = fbmp(u * 6, el * 60, 17.7f, 6, 5) * 0.5f + 0.5f;
                float lane = sstep(0.52f, 0.72f, fbmp(u * 4 + 9.3f, el * 40, 23.1f, 4, 4) * 0.5f + 0.5f) * expf(-dd * dd * 2.5f);
                float speck = powf(maxf(fbmp(u * 96, el * 900, 5.5f, 96, 2) * 0.5f + 0.5f, 0), 9.0f) * 6.0f;
                float glow = band * (0.45f + 0.75f * n) * (1 - 0.75f * lane) + band * speck;
                V3 col = mix3(V(0.75f, 0.80f, 1.0f), V(1.0f, 0.92f, 0.80f), expf(-dd * dd * 3));
                c = add(c, mul(col, glow * SKYP[50] * 0.02f * vis));
            }
        }
        if (SKYP[52] > 0) {
            float eb = SKYP[59] > 0 ? SKYP[59] : 0.03f, hh = SKYP[60] > 0 ? SKYP[60] : 0.09f;
            if (el > eb - 0.01f) {
                float x = u * 3;
                float fold = fbmp(x, el * 3, 41.0f, 3, 3);
                float cur = powf(maxf(1 - fabsf(fbmp(x + 0.8f * fold, 0.37f, 47.0f, 3, 4)) * 3.2f, 0), 4.0f);   // thin bright folds
                float rays = 0.55f + 0.45f * (fbmp(x * 14, el * 2, 53.0f, 42, 2) * 0.5f + 0.5f);
                float t = (el - eb) / hh;
                float prof = sstep(-0.12f, 0.05f, t) * expf(-maxf(t, 0) * 1.6f);
                V3 lo = V(SKYP[53], SKYP[54], SKYP[55]), hi = V(SKYP[56], SKYP[57], SKYP[58]);
                V3 col = mix3(lo, hi, sstep(0.15f, 1.1f, t));
                c = add(c, mul(col, cur * rays * prof * SKYP[52] * 0.05f * vis));
            }
        }
    }
    if (with_sun && mu > SUN_COS) {
        float r = (1 - mu) / (1 - SUN_COS);
        c = add(c, mul(SUN_C, SKYP[17] * (1 - 0.6f * r * r)));
    }
    return c;
}
// irradiance from the open sky for a normal (no occlusion), tabulated by direction
#define IRW 64
#define IRH 32
static V3 IRR[IRW * IRH];
static V3 sky_irr_raw(V3 n) {
    V3 t, b; basis(n, &t, &b); V3 acc = V(0, 0, 0); int N = 256;
    for (int i = 0; i < N; i++) {
        float u, v; r2(i, 0.13f, 0.71f, &u, &v);
        float r = sqrtf(u), ph = 2 * PI * v;
        V3 dd = add(add(mul(t, r * cosf(ph)), mul(b, r * sinf(ph))), mul(n, sqrtf(maxf(0, 1 - u))));
        acc = add(acc, sky_dir(dd, 0));
    }
    return mul(acc, 1.0f / N);
}
static void irr_init(void) {
    if (ENV) {                 // a panorama: the exact cosine-weighted mean over the averaged-down panorama (with the water)
        static V3 Ld[ENV_LW * ENV_LH], Dd[ENV_LW * ENV_LH]; static float Wd[ENV_LW * ENV_LH];
        for (int j = 0; j < ENV_LH; j++) for (int i = 0; i < ENV_LW; i++) {
            float el = (0.5f - (j + 0.5f) / ENV_LH) * PI, az = ((i + 0.5f) / ENV_LW - 0.5f) * 2 * PI - ENV_ROT;
            V3 d = V(sinf(az) * cosf(el), -sinf(el), cosf(az) * cosf(el));
            Dd[j * ENV_LW + i] = d; Ld[j * ENV_LW + i] = sky_dirx(d, 0, 0, 1);
            Wd[j * ENV_LW + i] = cosf(el) * (2 * PI / ENV_LW) * (PI / ENV_LH);
        }
        #pragma omp parallel for
        for (int j = 0; j < IRH; j++) for (int i = 0; i < IRW; i++) {
            float th = (j + 0.5f) / IRH * PI, ph = (i + 0.5f) / IRW * 2 * PI;
            V3 n = V(sinf(th) * cosf(ph), cosf(th), sinf(th) * sinf(ph)), acc = V(0, 0, 0);
            for (int q = 0; q < ENV_LW * ENV_LH; q++) { float c = dot(n, Dd[q]); if (c > 0) acc = add(acc, mul(Ld[q], c * Wd[q])); }
            IRR[j * IRW + i] = mul(acc, 1.0f / PI);
        }
        return;
    }
    #pragma omp parallel for
    for (int j = 0; j < IRH; j++) for (int i = 0; i < IRW; i++) {
        float th = (j + 0.5f) / IRH * PI, ph = (i + 0.5f) / IRW * 2 * PI;
        V3 n = V(sinf(th) * cosf(ph), cosf(th), sinf(th) * sinf(ph));
        IRR[j * IRW + i] = sky_irr_raw(n);
    }
}
static V3 sky_irr(V3 n) {   // mean radiance of the unoccluded sky seen by a cosine lobe around n
    float th = acosf(clampf(n.y, -1, 1)), ph = atan2f(n.z, n.x); if (ph < 0) ph += 2 * PI;
    float fy = th / PI * IRH - 0.5f, fx = ph / (2 * PI) * IRW - 0.5f;
    int y0 = (int)floorf(fy), x0 = (int)floorf(fx); float ty = fy - y0, tx = fx - x0;
    int y1 = y0 + 1; if (y0 < 0) y0 = 0; if (y1 > IRH - 1) y1 = IRH - 1; if (y0 > IRH - 1) y0 = IRH - 1;
    int xa = ((x0 % IRW) + IRW) % IRW, xb = (xa + 1) % IRW;
    V3 a = mix3(IRR[y0 * IRW + xa], IRR[y0 * IRW + xb], tx), c = mix3(IRR[y1 * IRW + xa], IRR[y1 * IRW + xb], tx);
    return mix3(a, c, ty);
}

// ------------------------------------------------------------------------------------------------------------------
// materials
// MAT layout (MS floats): 0-2 albedo, 3 rough, 4 metal, 5 spec F0, 6 type (0 std, 1 glass, 2 emissive), 7 ior,
// 8-10 absorption (glass, per world unit), 11-13 emission, 14 texture (0 none, 1 marble, 2 stone, 3 bark-ish, 4 paper),
// 15 texture scale, 16-18 second colour, 19 bump, 20 translucency, 21 wet band height above water, 22 moss amount,
// 23-25 moss colour, 26 tex contrast, 27 cells per repeat, 28-30 masonry, 31 colour image + 1, 32 normal map + 1,
// 33 normal map strength, 34 metal/roughness image + 1, 35 emission image + 1, 36 alpha cut-off (0: 0.5),
// 37 surface detail amount, 38 surface detail size (picture pixels), 39 mirror reflectance, 40 mirror ripple
// v27: 41 optic (1 always traced per eye, -1 never), 42 thin film (nm), 43 glitter amount, 44 flake size (px at 8K),
// 45 dispersion (index spread red to blue), 46 flake roughness
// v27: 47 sheer (open share); v29: 48 phantom (seen only in depth: shows what lies behind it, repeated at its own depth)
typedef struct { V3 alb; float rough, metal, f0; int type; float ior; V3 absorb, emis; float transl, film, glit, glit_px, disp, glit_ro; } MatS;
// SURFACE DETAIL: a fine relief and shade variation fixed to the surface (a function of the canonical point alone, so
// every repeat and both eyes see the same), sized in picture pixels at every depth: two octaves of noise, the scale
// chosen from the depth and blended between powers of two so it never jumps.  On pieces wrapped into the repeat frame
// (repeat_cells) the noise runs along the copy coordinate with a whole number of cells per repeat, so it joins its copies.
static float DET_K = 1.0f;          // picture width / 7680
static float det_octave(V3 Pc, int wrapped, int j) {
    if (wrapped) {
        int per = 1 << (j < 0 ? 0 : (j > 16 ? 16 : j));
        float cc = copyc(Pc); cc -= floorf(cc + 0.5f);
        float z = maxf(Pc.z, 1.0f), sc = per / A;
        float qx = (cc + 0.5f) * per, qy = Pc.y * sc / z, qz = sc * logf(z);
        return noise3q(qx, qy, qz, per) + 0.5f * noise3q(qx * 2, qy * 2 + 3.1f, qz * 2 + 1.7f, per * 2);
    }
    float s = exp2f((float)j); V3 q = mul(Pc, 1.0f / s);
    return noise3(q) + 0.5f * noise3(add(mul(q, 2.0f), V(3.1f, 1.7f, 5.3f)));
}
// the detail height at canonical point Pc; *cell: the size of one cell in world units there (for the slope)
static float det_height(V3 Pc, int wrapped, float px, float *cell) {
    float z = maxf(Pc.z, 1.0f);
    if (wrapped) {
        float lev = log2f(maxf(sepZ(z) / px, 1.0f)); int j = (int)floorf(lev); float t = lev - j;
        *cell = A * z / exp2f(lev);
        return (1 - t) * det_octave(Pc, 1, j) + t * det_octave(Pc, 1, j + 1);
    }
    float lev = log2f(maxf(px * (D + z) / D, 1e-3f)); int j = (int)floorf(lev); float t = lev - j;
    *cell = exp2f(lev);
    return (1 - t) * det_octave(Pc, 0, j) + t * det_octave(Pc, 0, j + 1);
}

// an image texture at a hit, at the mip level that fits one picture pixel (slot: texture index + 1)
static int ANISO = 1;
static __thread V3 TEX_VV;           // the direction toward the viewer at the point being textured (set by mat_eval)
static void img_tex(float slot, const Geo *g, float graze, float *c) {
    int ti = (int)slot - 1; const Tex *T = &TEXS[ti];
    float scale = g->prim < NTRI ? TUVS[g->prim] : 1.0f / (SPH[(g->prim - NTRI) * 4 + 3] * 2 * PI);
    float dim = (float)(T->lev[0].w > T->lev[0].h ? T->lev[0].w : T->lev[0].h);
    // v27 ANISOTROPIC FOOTPRINT: at a grazing angle a pixel covers a long thin strip of the surface, stretched along
    // the line of sight only.  Filtering it as a disc of that length wiped out the detail ACROSS the line of sight -
    // on a receding floor exactly the vertical edges the two eyes match on (far ground smeared into streaks).  Now
    // the strip is walked with up to 16 taps, each only as wide as the pixel.
    if (ANISO && graze > 1.4f && g->prim < NTRI && dot(g->T, g->T) > 1e-20f) {
        V3 n = g->N, s = sub(TEX_VV, mul(n, dot(TEX_VV, n))); float sl = sqrtf(dot(s, s));
        V3 t = sub(g->T, mul(n, dot(g->T, n)));
        if (sl > 1e-4f && dot(t, t) > 1e-20f) {
            s = mul(s, 1.0f / sl); t = nrm(t); V3 b = mul(cross(n, t), g->tsgn);
            float len = foot_px(g->P) * graze * scale;                  // the strip's length, in texture units
            float du = dot(s, t) * len, dv = dot(s, b) * len;
            int K = (int)ceilf(graze * 1.0f); if (K > 16) K = 16;
            float foot = foot_px(g->P) * scale * dim * maxf(1.0f, graze / K);
            float lod = log2f(maxf(foot, 1.0f)) + 0.7f, acc[4] = {0, 0, 0, 0}, q[4];
            for (int i = 0; i < K; i++) {
                float f = (i + 0.5f) / K - 0.5f;
                tex_sample(ti, g->uv[0] + f * du, g->uv[1] + f * dv, lod, q);
                acc[0] += q[0]; acc[1] += q[1]; acc[2] += q[2]; acc[3] += q[3];
            }
            c[0] = acc[0] / K; c[1] = acc[1] / K; c[2] = acc[2] / K; c[3] = acc[3] / K;
            return;
        }
    }
    float foot = foot_px(g->P) * graze * scale * dim;
    tex_sample(ti, g->uv[0], g->uv[1], log2f(maxf(foot, 1.0f)) + 0.7f, c);      // +0.7: a little softer, no moire
}
static void mat_eval(int mi, const Geo *g, MatS *m, V3 *N_, V3 Vv) {
    const float *M = MAT + mi * MS;
    m->alb = V(M[0], M[1], M[2]); m->rough = M[3]; m->metal = M[4]; m->f0 = M[5]; m->type = (int)M[6]; m->ior = M[7];
    m->absorb = V(M[8], M[9], M[10]); m->emis = V(M[11], M[12], M[13]); m->transl = M[20];
    m->film = M[42]; m->glit = M[43]; m->glit_px = M[44] > 0 ? M[44] : 10.0f; m->disp = M[45]; m->glit_ro = M[46] > 0 ? M[46] : 0.2f;
    int tex = (int)M[14]; float sc = M[15] > 0 ? M[15] : 1;
    float graze = 1.0f / maxf(fabsf(dot(Vv, g->N)), 0.05f);   // a pixel's footprint stretches at grazing angles
    TEX_VV = Vv;
    float fw = foot_px(g->P) / sc * graze;                      // one picture pixel (or the ray's footprint), in texture units
    // texture space: x runs along the repeat (periodic, N cells per repeat) when M[27] > 0, so textures join their copies
    int N = (int)M[27];
    float cc = copyc(g->Pc); cc -= floorf(cc + 0.5f);
    V3 p = N > 0 ? V((cc + 0.5f) * N, g->Pc.y / sc, g->Pc.z / sc) : mul(g->Pc, 1.0f / sc);
    TX_PER_T = N;
    V3 c2 = V(M[16], M[17], M[18]); float con = M[26] > 0 ? M[26] : 1;
    if (tex == 1) {           // marble: soft veins through a turbulent field
        float tt = turbt(p, 5, fw);
        float vein = sinf(p.x * 2.1f + p.y * 0.8f + p.z * 1.3f + tt * 9.0f);
        float sharp = 6.0f * (1 - sstep(0.15f, 0.6f, fw * 9));
        float vm_ = powf(1 - fabsf(vein), 1 + sharp) * (sharp > 0.5f ? 1 : 0.35f);
        float cloud = fbmt(mul(p, 1.0f), 4, fw) * 0.5f + 0.5f;
        m->alb = mix3(vm(m->alb, V(0.92f + 0.12f * cloud, 0.92f + 0.10f * cloud, 0.92f + 0.08f * cloud)), c2, clampf(vm_ * con, 0, 1));
    } else if (tex == 2 || tex == 5) {    // stone: grainy, blotchy (5: laid as ashlar masonry)
        float a = fbmt(p, 5, fw), b = fbmt(mul(p, 6.0f), 3, fw * 6.0f);
        float k = 1 + con * (0.35f * a + 0.15f * b);
        m->alb = mix3(mul(m->alb, k), c2, clampf(sstep(0.15f, 0.55f, fbmt(mul(p, 1.0f), 3, fw)) * 0.5f * con, 0, 1));
        if (tex == 5 && N > 0) {
            float hb = M[28];                                      // course height (world)
            float fy = g->Pc.y / hb; int row = (int)floorf(fy); fy -= row;
            int nb = (int)M[29] > 0 ? (int)M[29] : N;              // blocks per repeat
            float xb = (cc + 0.5f) * nb + ((row & 1) ? 0.5f : 0.0f) + 0.23f * (hash32((uint32_t)row * 2654435761u) & 255) / 255.0f * 0;
            int bi = (int)floorf(xb); float fx = xb - bi;
            int bw = ((bi % nb) + nb) % nb;
            float blk_w = A * maxf(g->Pc.z, 1) / nb;              // block length in world units
            float jx = M[30] * hb / blk_w, jy = M[30];             // joint width as a fraction of the block, of the course
            float pxw = (D + maxf(g->P.z, 0)) / D;                 // one picture pixel in world units
            float ax = maxf(jx, 0.6f * pxw / blk_w), ay = maxf(jy, 0.6f * pxw / hb);
            float ex = minf(fx, 1 - fx), ey = minf(fy, 1 - fy);
            float inner = sstep(0, ax, ex) * sstep(0, ay, ey);
            uint32_t hb_ = hash32((uint32_t)bw * 0x9e3779b1u ^ (uint32_t)row * 0x85ebca77u);
            float var = 0.82f + 0.36f * (hb_ & 1023) / 1023.0f;
            m->alb = mul(m->alb, var * (0.45f + 0.55f * inner));
            m->rough = minf(1, m->rough + 0.2f * (1 - inner));
        }
    } else if (tex == 3) {    // fibrous (bark / wood)
        float a = fbmt(V(p.x * 6, p.y * 0.4f, p.z * 6), 4, fw * 6);
        m->alb = mix3(m->alb, c2, clampf(0.5f + a * con, 0, 1));
    } else if (tex == 4) {    // paper / plaster: very soft
        float a = fbmt(mul(p, 3), 3, fw * 3);
        m->alb = mul(m->alb, 1 + 0.12f * con * a);
    }
    if (M[31] > 0 && (int)M[31] - 1 < NTEX) {
        float c[4]; img_tex(M[31], g, graze, c);
        m->alb = vm(m->alb, V(c[0], c[1], c[2]));
    }
    if (M[34] > 0 && (int)M[34] - 1 < NTEX) {          // metal / roughness map (glTF layout: green roughness, blue metal)
        float c[4]; img_tex(M[34], g, graze, c);
        m->rough = clampf(m->rough * c[1], 0, 1); m->metal = clampf(m->metal * c[2], 0, 1);
    }
    if (M[35] > 0 && (int)M[35] - 1 < NTEX) {          // emission map
        float c[4]; img_tex(M[35], g, graze, c);
        m->emis = vm(m->emis, V(c[0], c[1], c[2]));
    }
    // the waterline: wet, darker, glossier stone; moss creeping up from the water
    if (WATER && M[21] > 0) {
        float hgt = WY - g->P.y;                  // height above the water (Y is down)
        float band = 1 - sstep(0, M[21], hgt);
        if (band > 0) {
            float sw = M[21] * 0.35f;
            V3 q = N > 0 ? V((cc + 0.5f) * N * sc / sw, g->Pc.y / sw, g->Pc.z / sw) : mul(g->Pc, 1.0f / sw);
            int keep = TX_PER_T; if (N > 0) TX_PER_T = (int)fmaxf(1, roundf(N * sc / sw));
            float nn = fbmt(q, 4, (D + maxf(g->P.z, 0)) / D / sw);
            TX_PER_T = keep;
            float moss = clampf(M[22] * band * (0.6f + 1.2f * nn), 0, 1);
            m->alb = mul(m->alb, 1 - 0.45f * band);
            m->rough = m->rough * (1 - 0.65f * band);
            m->alb = mix3(m->alb, V(M[23], M[24], M[25]), moss);
        }
    }
    *N_ = g->N;
    float bump = M[19] * (1 - sstep(0.06f, 0.2f, fw * 4));       // no bump finer than the pixels can show
    if (bump > 0 && tex) {    // bump: gradient of fine noise in texture space
        float h = 0.35f;
        V3 q = mul(p, 4.0f); TX_PER_T = N * 4;
        float n0 = fbmt(q, 3, fw * 4);
        float nx = fbmt(add(q, V(h, 0, 0)), 3, fw * 4) - n0, ny = fbmt(add(q, V(0, h, 0)), 3, fw * 4) - n0, nz = fbmt(add(q, V(0, 0, h)), 3, fw * 4) - n0;
        // the texture's x axis is the repeat coordinate: turn its gradient back into world units
        float sx = N > 0 ? (float)N * sc / (A * maxf(g->Pc.z, 1)) : 1.0f;
        V3 gr = V(nx * sx, ny, nz);
        gr = sub(gr, mul(*N_, dot(gr, *N_)));
        *N_ = nrm(sub(*N_, mul(gr, bump / h)));
    }
    TX_PER_T = 0;
    // surface detail
    // v27: a mirror traced for each eye must be smooth - relief on it would scramble the image it holds
    int polished = OPTICS && OPTW && M[41] >= 0 && M[3] < 0.35f && (M[4] > 0.5f || OPTICS >= 2 || M[41] > 0);
    if (M[37] > 0 && m->type == 0 && !polished) {
        float amt = M[37], px = (M[38] > 0 ? M[38] : 24.0f) * DET_K, cell;
        int wrapped = N > 0;
        float h0 = det_height(g->Pc, wrapped, px, &cell);
        if (FOOT_SEC) amt *= clampf(0.75f * cell / foot_px(g->P) - 0.5f, 0, 1);      // detail finer than the ray's footprint is averaged away
        float dl = 0.25f * cell, c2;
        float hx = det_height(add(g->Pc, V(dl, 0, 0)), wrapped, px, &c2), hy = det_height(add(g->Pc, V(0, dl, 0)), wrapped, px, &c2);
        float hz = det_height(add(g->Pc, V(0, 0, dl)), wrapped, px, &c2);
        V3 gr = mul(V(hx - h0, hy - h0, hz - h0), 1.0f / dl);         // canonical frame; the copy's normal is sheared from it
        gr = V(gr.x, gr.y, gr.z - g->copy * A * gr.x);                // a gradient (a covector) under the shear
        gr = sub(gr, mul(*N_, dot(gr, *N_)));
        *N_ = nrm(sub(*N_, mul(gr, 0.5f * amt * cell)));
        m->alb = mul(m->alb, maxf(0.0f, 1.0f + 0.35f * amt * h0));
    }
    // normal map (tangent space, OpenGL convention: green along the texture's v, which runs up the image)
    if (M[32] > 0 && (int)M[32] - 1 < NTEX && dot(g->T, g->T) > 1e-20f) {
        float c[4]; img_tex(M[32], g, graze, c);
        float sc = M[33], nx = (2 * c[0] - 1) * sc, ny = (2 * c[1] - 1) * sc, nz = maxf(2 * c[2] - 1, 0.05f);
        V3 n0 = *N_, t = sub(g->T, mul(n0, dot(g->T, n0)));
        if (dot(t, t) > 1e-20f) {
            t = nrm(t); V3 b = mul(cross(n0, t), g->tsgn);
            *N_ = nrm(add(add(mul(t, nx), mul(b, ny)), mul(n0, nz)));
        }
    }
    // v23: per-copy appearance - this object's colour and glow in this copy of the world
    if (OTINT && g->obj >= 0 && g->obj < NOBJ_P && (OVARY[g->obj] & 2)) {
        int b = g->copy + VOFF + 32; if (b < 0) b = 0; if (b > 63) b = 63;
        const float *T = OTINT + ((size_t)g->obj * 64 + b) * 6;
        m->alb = vm(m->alb, V(T[0], T[1], T[2])); m->emis = vm(m->emis, V(T[3], T[4], T[5]));
    }
    if (g->imp >= 0) {                                 // v28: an implicit surface's colour along its trap
        const ImpObj *ob = &IMPO[g->imp]; float t = powf(clampf(g->trap, 0, 1), ob->tgam);
        m->alb = vm(m->alb, V(ob->colA[0] + (ob->colB[0] - ob->colA[0]) * t, ob->colA[1] + (ob->colB[1] - ob->colA[1]) * t,
                              ob->colA[2] + (ob->colB[2] - ob->colA[2]) * t));
        m->alb = V(minf(m->alb.x, 0.95f), minf(m->alb.y, 0.95f), minf(m->alb.z, 0.95f));
    }
    int di = mat_drift(mi);
    if (di >= 0) {
        float dr[DCH]; drift_at(di, pic_u(shear(g->P, (float)VOFF)), dr);
        const float *K = DRL + (size_t)di * (DCONST + DNU * DCH);
        if (K[6] > 0.5f) {                                   // recolour: keep the texture's light and shade, set its hue
            float l = 0.2126f * m->alb.x + 0.7152f * m->alb.y + 0.0722f * m->alb.z;
            m->alb = mul(V(dr[0], dr[1], dr[2]), l);
        } else m->alb = vm(m->alb, V(dr[0], dr[1], dr[2]));
        m->alb = V(minf(m->alb.x, 0.95f), minf(m->alb.y, 0.95f), minf(m->alb.z, 0.95f));
        m->emis = mul(m->emis, dr[3]);
        if (dr[5] > 1e-3f || (K[5] != 0 && dr[5] > -2.0f)) {     // cover: snow, frost, blossom - patches that fill in as the field rises
            float sc = K[0] > 0 ? K[0] : 1.0f;
            float n = 0.5f + fbm(mul(g->Pc, 1.0f / sc), 4);
            float up = K[1] > 0 ? sstep(0.15f, 0.7f, -N_->y) * K[1] + (1 - K[1]) : 1.0f;    // Y is down: tops face -Y
            float e = K[3] > 0 ? K[3] : 0.06f;
            float cv = dr[5];
            if (K[5] != 0) cv += (K[4] - g->P.y) / K[5];             // snow lines: higher up, covered sooner
            float w = sstep(-e, e, cv * up - n);
            m->alb = mix3(m->alb, V(dr[6], dr[7], dr[8]), w);
            if (K[2] > 0) m->rough = m->rough + (K[2] - m->rough) * w;
            m->metal *= 1 - w;
        }
        if (K[7] > 0) {                                      // v24 binocular lustre: the eyes see it at different brightness
            int c = g->copy + VOFF; float f = (c & 1) ? 1 - K[7] : 1 + K[7];
            m->alb = mul(m->alb, f); m->emis = mul(m->emis, f);
        }
    }
}

static inline float D_ggx(float nh, float a2) { float d = nh * nh * (a2 - 1) + 1; return a2 / (PI * d * d + 1e-12f); }
static inline float G_sm(float nv, float nl, float a) { float k = a * 0.5f + 1e-4f; return (nv / (nv * (1 - k) + k)) * (nl / (nl * (1 - k) + k)); }
static inline V3 spec_only_f(V3 N, V3 Vv, V3 L, float ro);
static inline V3 F_sch(V3 f0, float vh) { float f = powf(1 - clampf(vh, 0, 1), 5); return add(f0, mul(sub(V(1, 1, 1), f0), f)); }
static inline V3 spec_only_f(V3 N, V3 Vv, V3 L, float ro) {      // a mirror flake's lobe (f * cos), white
    float nl = dot(N, L), nv = dot(N, Vv); if (nl <= 0 || nv <= 0) return V(0, 0, 0);
    V3 Hh = nrm(add(Vv, L)); float nh = maxf(dot(N, Hh), 0);
    float a = maxf(ro * ro, 0.004f), a2 = a * a, sp = D_ggx(nh, a2) * G_sm(nv, nl, a) / (4 * nv * nl + 1e-6f) * nl;
    return V(sp, sp, sp);
}
static V3 brdf_eval(const MatS *m, V3 N, V3 Vv, V3 L) {     // returns f * cos
    float nl = dot(N, L), nv = maxf(dot(N, Vv), 1e-3f);
    if (nl <= 0) {
        if (m->transl > 0) return mul(m->alb, m->transl * (-nl) / PI);
        return V(0, 0, 0);
    }
    V3 Hh = nrm(add(Vv, L)); float nh = maxf(dot(N, Hh), 0), vh = maxf(dot(Vv, Hh), 0);
    float a = maxf(m->rough * m->rough, 0.002f), a2 = a * a;
    V3 f0 = mix3(V(m->f0, m->f0, m->f0), m->alb, m->metal);
    V3 F = F_sch(f0, vh);
    V3 spec = mul(F, D_ggx(nh, a2) * G_sm(nv, nl, a) / (4 * nv * nl + 1e-6f));
    V3 kd = mul(sub(V(1, 1, 1), F), 1 - m->metal);
    V3 diff = mul(vm(kd, m->alb), 1.0f / PI);
    return mul(add(diff, spec), nl);
}

// v27 CAUSTICS: the sun's light after glass and mirrors, as a photon map (filled by st_caustics, read by caustic_E)
typedef struct { float p[3], e[3]; signed char n[3]; } Photon;
static Photon *PH; static int NPH, PHCAP, *PSTART; static unsigned PHN; static float PH_RCELL, PH_RPX = 2.5f;
static __thread int SH_SUN;
static V3 caustic_E(V3 P, V3 n);
// shadow transmittance toward a direction (opaque blocks, glass tints)
static V3 shadow_geo(V3 o, V3 d, float tmax) {
    Hit h;
    if (world_trace(o, d, 0, tmax, 1, &h)) return V(0, 0, 0);
    if (HAS_GLASS && world_trace(o, d, 0, tmax, 2, &h)) {
        if (SH_SUN && NPH > 0) return V(0, 0, 0);       // v27 caustics: what the sun sends through glass is in the photon map
        int mi = (h.prim < NTRI) ? TM[h.prim] : SM[h.prim - NTRI];
        const float *M = MAT + mi * MS;
        return mul(V(M[16], M[17], M[18]), 0.85f);      // glass casts a tinted, slightly dimmed shadow
    }
    return V(1, 1, 1);
}
static float vol_tau(V3 o, V3 d, float L);              // optical depth of the shaped volumes along a ray (below)
static int NVOL;
static float FOGP[32];
static V3 shadow(V3 o, V3 d, float tmax) {
    V3 r = shadow_geo(o, d, tmax);
    // sunlight on surfaces also passes through the shaped volumes (fog banks and clouds cast soft shadows)
    if (NVOL > 0 && tmax > 1e8f && FOGP[23] > 0 && (r.x + r.y + r.z) > 0) r = mul(r, expf(-vol_tau(o, d, FOGP[22])));
    return r;
}
static inline float eps_at(V3 p) { return maxf(0.5f, 2e-5f * (fabsf(p.x) + fabsf(p.y) + fabsf(p.z) + D)); }

static V3 trace_rad(V3 o, V3 d, int depth, Rng *rng, float *tout);
static V3 shade(const Geo *g, V3 Vv, int depth, Rng *rng);

// MIRRORS beyond the water: a surface of a 'mirror' material (type 3) is a horizontal mirror at the height where it is
// seen (a polished floor, a table top, a still pool).  Like the water it commutes with the shear, so what it reflects is
// shown at the depth of its mirror image.  mm: the mirror's material (-1: the water); my: its height.
typedef struct { float y, amp, wl, f0, refl; int cells; V3 tint, body; } Mir;
static Mir mirror_of(int mm, float my) {
    Mir r; const float *M = MAT + mm * MS;
    r.y = my; r.amp = M[40]; r.wl = 400.0f * DET_K; r.cells = 12; r.f0 = M[5]; r.refl = M[39] > 0 ? M[39] : 1.0f;
    r.tint = V(M[16], M[17], M[18]); r.body = V(M[0], M[1], M[2]);
    return r;
}
static V3 mirror_normal(const Mir *mr, float u, float y) {
    V3 up = mr->y > EYEP.y ? V(0, -1, 0) : V(0, 1, 0);
    if (mr->amp <= 0 || mr->y <= EYEP.y) return up;                 // ripples only on mirrors below the eye
    float dy = y - YH; if (dy < 0.25f) dy = 0.25f;
    float q = mr->y * D / dy / mr->wl;
    float rows_per_wave = mr->wl * dy * dy / (mr->y * D);
    float fadek = sstep(1.5f, 5.0f, rows_per_wave);
    if (fadek <= 0) return up;
    float a = fbmp(u * mr->cells, q * 0.5f, 0.5f, mr->cells, 3);
    float b = fbmp(u * mr->cells + 17.3f, q * 0.25f, 3.7f, mr->cells, 2);
    float band = sinf(q * 6.2831f + a * 6.0f);
    return nrm(V(0.5f * mr->amp * fadek * b, -1, mr->amp * fadek * (0.55f * band + 0.9f * a)));
}
static float mirror_F(const Mir *mr, V3 I, V3 Nw) {
    float c = fabsf(dot(I, Nw));
    return clampf((mr->f0 + (1 - mr->f0) * powf(1 - c, 5)) * mr->refl, 0, 1);
}
static V3 mirror_color(const Mir *mr, V3 I, V3 Nw, V3 Lrefl) {
    float F = mirror_F(mr, I, Nw);
    V3 under = vm(mr->body, sky_irr(V(0, -1, 0)));
    return add(mul(vm(Lrefl, mr->tint), F), mul(under, 1 - F));
}

// the real shading normals of a hit (see DEPTH COMPRESSION): Nw is the warped shading normal (after textures and bumps).
// Triangles: J^T of the warped normals.  Spheres: the normal of the real sphere the warped one stands for (same centre
// ray, same outline from the eye), on the same side, plus whatever bump turned Nw away from the plain sphere normal.
static void real_normals(const Geo *g, V3 Nw, V3 *N, V3 *Ng) {
    if (!WARP) { *N = Nw; *Ng = g->Ng; return; }
    if (g->prim < NTRI || g->imp >= 0) { *N = n2r(g->P, Nw); *Ng = n2r(g->P, g->Ng); return; }
    const float *S = SPH + (g->prim - NTRI) * 4;
    V3 Cw = shear(V(S[0], S[1], S[2]), (float)g->copy);
    float fc = wfac(Cw); V3 Cr = unwarp(Cw); float rr = S[3] / fc;
    V3 dir = nrm(sub(g->P, EYEP)), oc = sub(EYEP, Cr);
    float b = dot(oc, dir), c = dot(oc, oc) - rr * rr, disc = sqrtf(maxf(b * b - c, 0.0f));
    float t = dot(g->Ng, dir) < 0 ? -b - disc : -b + disc;              // the near side or the far side, as on the warped sphere
    V3 ns = nrm(sub(add(EYEP, mul(dir, t)), Cr));
    *Ng = ns;
    *N = nrm(add(ns, sub(n2r(g->P, Nw), n2r(g->P, g->N))));            // keep the bump's tilt
}

// the sphere lights: every copy of every light that reaches P is a candidate, and all are sampled; with a budget
// (LBUDGET > 0) and more candidates than that, the strongest are sampled for sure and the rest by importance (each
// picked with a probability in proportion to the light it could bring, and weighted by 1 / that probability, so the
// mean is exact)
static int LBUDGET = 0, GI_LBUDGET = 2, SEC_LBUDGET = 6, ADAPT_NSL = 1;
// HIGHLIGHT DISPARITY (v12): what the depth-0 shading of a point knew about its highlights, so that every sample can
// re-aim them at its own eye (see spec_fix)
static int REC_SPEC; static float REC_RO, REC_F0, REC_ME, REC_TR; static V3 REC_AL, REC_SV, REC_LP, REC_LI;
#pragma omp threadprivate(REC_SPEC, REC_RO, REC_F0, REC_ME, REC_TR, REC_AL, REC_SV, REC_LP, REC_LI)
#define MAXCAND 256
// LIGHT GRID: lights binned by the height and depth their reach covers (the shear moves copies sideways only, so a
// point can be lit only by lights whose reach covers its own height and depth; the copies are then found directly).
// Built when there are many lights; lights are kept in order, so the result is the same as looking at every light.
static int LG_NY, LG_NZ, LG_DIRTY = 1; static float LG_Y0, LG_Z0, LG_CS; static int *LG_START, *LG_IDX;
static float light_reach_w(const float *L) {            // how far the light reaches in the warped world, generously
    float r = maxf(L[7], 8 * L[3]);                       // (8 radii: emitter_backed looks that far)
    if (!WARP) return r;
    float dL = L[2] - EYEP.z;
    float fa = wfac(V(0, 0, maxf(dL - r, 1.0f) + EYEP.z)), fb = wfac(V(0, 0, dL + r + EYEP.z));
    return r * 1.5f * maxf(fa, fb);
}
static void lgrid_build(void) {
    free(LG_START); free(LG_IDX); LG_START = LG_IDX = 0; LG_DIRTY = 0;
    if (NL <= 32) return;
    float y0 = 1e30f, y1 = -1e30f, z0 = 1e30f, z1 = -1e30f; double rs = 0;
    for (int i = 0; i < NL; i++) {
        const float *L = LT + i * 8; float r = light_reach_w(L);
        y0 = minf(y0, L[1] - r); y1 = maxf(y1, L[1] + r); z0 = minf(z0, L[2] - r); z1 = maxf(z1, L[2] + r); rs += r;
    }
    float cs = maxf((float)(rs / NL), maxf(y1 - y0, z1 - z0) / 256.0f);
    LG_Y0 = y0; LG_Z0 = z0; LG_CS = cs;
    LG_NY = (int)((y1 - y0) / cs) + 1; LG_NZ = (int)((z1 - z0) / cs) + 1;
    size_t nc = (size_t)LG_NY * LG_NZ;
    LG_START = calloc(nc + 1, sizeof(int));
    for (int pass = 0; pass < 2; pass++) {
        int *fill = pass ? calloc(nc, sizeof(int)) : 0;
        for (int i = 0; i < NL; i++) {
            const float *L = LT + i * 8; float r = light_reach_w(L);
            int a0 = (int)((L[1] - r - y0) / cs), a1 = (int)((L[1] + r - y0) / cs), b0 = (int)((L[2] - r - z0) / cs), b1 = (int)((L[2] + r - z0) / cs);
            if (a0 < 0) a0 = 0; if (b0 < 0) b0 = 0; if (a1 >= LG_NY) a1 = LG_NY - 1; if (b1 >= LG_NZ) b1 = LG_NZ - 1;
            for (int a = a0; a <= a1; a++) for (int b = b0; b <= b1; b++) {
                size_t c = (size_t)a * LG_NZ + b;
                if (!pass) LG_START[c + 1]++; else LG_IDX[LG_START[c] + fill[c]++] = i;
            }
        }
        if (!pass) { for (size_t c = 0; c < nc; c++) LG_START[c + 1] += LG_START[c]; LG_IDX = malloc(sizeof(int) * ((size_t)LG_START[nc] + 1)); }
        free(fill);
    }
}
// the lights that may reach P: a slice of LG_IDX, or every light
static inline const int *lights_near(V3 P, int *n, int *all) {
    if (!LG_START) { *all = 1; *n = NL; return 0; }
    *all = 0;
    int a = (int)floorf((P.y - LG_Y0) / LG_CS), b = (int)floorf((P.z - LG_Z0) / LG_CS);
    if (a < 0 || b < 0 || a >= LG_NY || b >= LG_NZ) { *n = 0; return 0; }
    size_t c = (size_t)a * LG_NZ + b; *n = LG_START[c + 1] - LG_START[c]; return LG_IDX + LG_START[c];
}
typedef struct { int li; V3 Lc; float dist, distw, est; V3 dn; } LCand;
static int light_cands(V3 P, V3 N, V3 Ng, float transl, LCand *C) {
    int n = 0;
    V3 Pr = unwarp(P); float fP = wfac(P);
    int nl_, all_; const int *ids = lights_near(P, &nl_, &all_);
    for (int q = 0; q < nl_; q++) {
        int li = all_ ? q : ids[q];
        const float *L = LT + li * 8;
        float lz = L[2], rng_ = L[7];
        float rw = WARP ? maxf(rng_ * 1.5f * maxf(fP, wfac(V(L[0], L[1], L[2]))), light_reach_w(L)) : rng_;
        int k0 = (int)floorf((P.x - L[0] - rw) / (A * lz)), k1 = (int)ceilf((P.x - L[0] + rw) / (A * lz));
        if (k1 - k0 > 12) { int mid = (k0 + k1) / 2; k0 = mid - 6; k1 = mid + 6; }
        int lob = (LOBJ && li < NLOBJ) ? LOBJ[li] : -1;
        for (int k = k0; k <= k1; k++) {
            if (lob >= 0 && !present(lob, k + VOFF)) continue;
            V3 Lc = V(L[0] + k * A * lz, L[1], L[2]);
            V3 dl = WARP ? sub(unwarp(Lc), Pr) : sub(Lc, P); float dist = len(dl);
            if (dist > rng_ || dist < 1e-3f) continue;
            V3 dn = mul(dl, 1.0f / dist);
            if (dot(Ng, dn) < -0.2f && transl <= 0) continue;
            if (n >= MAXCAND) return n;
            LCand *c = &C[n++];
            c->li = li; c->Lc = Lc; c->dist = dist; c->dn = dn; c->distw = WARP ? len(sub(Lc, P)) : dist;
            float win = 1 - sstep(0.6f * rng_, rng_, dist);
            c->est = lum(V(L[4], L[5], L[6])) * win / maxf(dist * dist, L[3] * L[3]) * (transl > 0 ? 1.0f : maxf(dot(N, dn), 0.05f));
        }
    }
    return n;
}
static V3 light_one(const MatS *m, V3 P, V3 Po, V3 N, V3 Vv, const LCand *c, int ns_l, Rng *rng) {
    const float *L = LT + c->li * 8;
    float dist = c->dist, rng_ = L[7];
    float win = 1 - sstep(0.6f * rng_, rng_, dist);
    V3 dn = c->dn;
    V3 lt, lb; basis(dn, &lt, &lb);
    float sinr = minf(L[3] / dist, 0.999f), cosr = sqrtf(1 - sinr * sinr);
    float tmax = WARP ? c->distw - L[3] * wfac(c->Lc) * 1.01f : dist - L[3] * 1.01f;
    V3 s = V(0, 0, 0); float o1 = rnd(rng), o2 = rnd(rng); float trs = 0; int ntr = 0;
    for (int i = 0; i < ns_l; i++) {
        float u, v; r2(i, o1, o2, &u, &v);
        float ct = 1 - u * (1 - cosr), stt = sqrtf(maxf(0, 1 - ct * ct)), ph = 2 * PI * v;
        V3 Ld = nrm(add(mul(dn, ct), add(mul(lt, stt * cosf(ph)), mul(lb, stt * sinf(ph)))));
        V3 f = brdf_eval(m, N, Vv, Ld);
        if (lum(f) <= 0) continue;
        V3 tr = shadow(Po, r2w(P, Ld), tmax);
        s = add(s, vm(f, tr)); trs += lum(tr); ntr++;
    }
    REC_TR = ntr ? trs / ntr : 0;
    // radiance of a sphere light of power C: irradiance ~ C / dist^2 (C is given as intensity)
    float inten = win / (dist * dist);
    return mul(vm(V(L[4], L[5], L[6]), s), inten / ns_l);
}

// direct light from the sun and the sphere lights (with their copies).  N, Ng, Vv: real (see DEPTH COMPRESSION);
// Ngw, Vw: the warped geometric normal and view direction, for the ray offsets.
// lbudget: how many sphere-light candidates get shadow rays (<0: the scene's LBUDGET; 0: every one).  With more
// candidates than that, the strongest (each above 1/lbudget of the total) are sampled for sure and the rest by
// importance, in stratified picks (each picked with a probability in proportion to the light it could bring and
// weighted by 1 / that probability, so the mean is exact).  Bounce-light vertices use a small budget: their light is
// denoised, and shadow rays to every copy of every lamp at every bounce were most of the render time.
static V3 direct_b(const MatS *m, V3 P, V3 N, V3 Ng, V3 Ngw, V3 Vv, V3 Vw, int ns_sun, int ns_l, int lbudget, Rng *rng);
static V3 direct(const MatS *m, V3 P, V3 N, V3 Ng, V3 Ngw, V3 Vv, V3 Vw, int ns_sun, int ns_l, Rng *rng) {
    return direct_b(m, P, N, Ng, Ngw, Vv, Vw, ns_sun, ns_l, -1, rng);
}
static V3 direct_b(const MatS *m, V3 P, V3 N, V3 Ng, V3 Ngw, V3 Vv, V3 Vw, int ns_sun, int ns_l, int lbudget, Rng *rng) {
    V3 acc = V(0, 0, 0);
    float e = eps_at(P);
    float sg = dot(Ngw, Vw) >= 0 ? 1.0f : -1.0f;
    V3 Po = add(P, mul(Ngw, e * sg));
    // sun
    if (lum(SUN_C) > 0 && ns_sun > 0 && (dot(Ng, SUN_D) > -0.15f || m->transl > 0)) {
        V3 st, sb; basis(SUN_D, &st, &sb);
        float o1 = rnd(rng), o2 = rnd(rng);
        V3 s = V(0, 0, 0), svs = V(0, 0, 0); int nsv = 0;
        for (int i = 0; i < ns_sun; i++) {
            float u, v; r2(i, o1, o2, &u, &v);
            float r = SUN_TAN * sqrtf(u), ph = 2 * PI * v;
            V3 L = nrm(add(SUN_D, add(mul(st, r * cosf(ph)), mul(sb, r * sinf(ph)))));
            V3 f = brdf_eval(m, N, Vv, L);
            if (lum(f) <= 0) continue;
            V3 Ps = (dot(N, L) < 0) ? add(P, mul(Ngw, -e * sg)) : Po;
            SH_SUN = 1; V3 tr = shadow(Ps, r2w(P, L), 1e9f); SH_SUN = 0;
            s = add(s, vm(f, tr)); svs = add(svs, tr); nsv++;
        }
        float dap = dapple_at(P);
        acc = add(acc, vm(SUN_C, mul(s, dap / ns_sun)));
        if (REC_SPEC) REC_SV = nsv ? mul(svs, dap / nsv) : V(0, 0, 0);
    }
    // sphere lights and their copies
    if (NL > 0 && ns_l > 0) {
        LCand C[MAXCAND];
        int n = light_cands(P, N, Ng, m->transl, C);
        int LB = lbudget >= 0 ? lbudget : LBUDGET;
        if (n <= LB || LB <= 0) {
            // every candidate is sampled; its soft-shadow rays follow its share: the strong ones get all ns_l, the weak
            // copies far off (most of them) one, so the time goes where the light is (no light is left out: exact mean)
            float emax = 0, best = 0; for (int i = 0; i < n; i++) emax = maxf(emax, C[i].est);
            for (int i = 0; i < n; i++) {
                int k = ns_l;
                if (ns_l > 1 && n > 4 && ADAPT_NSL) { float f = C[i].est / maxf(emax * 0.15f, 1e-30f); k = f >= 1 ? ns_l : 1 + (int)(f * (ns_l - 1)); }
                V3 lo = light_one(m, P, Po, N, Vv, &C[i], k, rng);
                acc = add(acc, lo);
                if (REC_SPEC && lum(lo) > best) {
                    const float *L_ = LT + C[i].li * 8; float win_ = 1 - sstep(0.6f * L_[7], L_[7], C[i].dist);
                    best = lum(lo); REC_LP = C[i].Lc; REC_LI = mul(V(L_[4], L_[5], L_[6]), win_ / (C[i].dist * C[i].dist) * REC_TR);
                }
            }
        } else {
            float tot = 0; for (int i = 0; i < n; i++) tot += C[i].est;
            float rest = 0; int ndet = 0;
            for (int i = 0; i < n; i++) {
                if (C[i].est * LB >= tot) { acc = add(acc, light_one(m, P, Po, N, Vv, &C[i], ns_l, rng)); ndet++; }
                else rest += C[i].est;
            }
            int picks = LB - ndet; if (picks < 1) picks = 1;
            if (rest > 0) {
                float off = rnd(rng), cum = 0; int i = 0, sel = -1;
                for (int p = 0; p < picks; p++) {                       // stratified: one pick in each 1/picks of the rest
                    float u = (p + off) / picks * rest;
                    while (i < n) {
                        if (C[i].est * LB >= tot) { i++; continue; }
                        if (cum + C[i].est >= u) { sel = i; break; }
                        cum += C[i].est; i++;
                    }
                    if (i >= n) { sel = -1; for (int j = n - 1; j >= 0; j--) if (C[j].est * LB < tot && C[j].est > 0) { sel = j; break; } }
                    if (sel < 0 || C[sel].est <= 0) continue;
                    acc = add(acc, mul(light_one(m, P, Po, N, Vv, &C[sel], ns_l, rng), rest / (C[sel].est * picks)));
                }
            }
        }
    }
    return acc;
}

// light arriving along a ray (closest hit, shaded at lower quality), or the sky
static int SKIP_EMIT_T;     // per-thread flag: the ray ignores emitters (set by rough glossy reflections)
#pragma omp threadprivate(SKIP_EMIT_T)
static V3 trace_rad(V3 o, V3 d, int depth, Rng *rng, float *tout) {
    Hit h;
    int vf = VIS_FIRST && CW && SCNV; VIS_FIRST = 0;      // CW: o, d are in the visible world (a reflection the eyes follow)
    float tw = 1e30f;
    int fon = FOOT_ON && NEXT_ON; float f0 = NEXT_F0, sp = NEXT_SP; NEXT_ON = 0;
    if (WATER) {
        if (o.y > WY + 0.5f) { if (tout) *tout = 1e30f; return mul(V(WP[9], WP[10], WP[11]), lum(sky_irr(V(0, -1, 0))) * 0.5f); }
        if (d.y > 1e-6f) tw = (WY - o.y) / d.y;
    }
    if (vf ? eye_trace(o, d, 0, minf(1e9f, tw), 0, &h) : world_trace(o, d, 0, minf(1e9f, tw), 0, &h)) {
        if (tout) *tout = h.t;
        Geo g; V3 P = add(o, mul(d, h.t));
        V3 Vin = vf ? (kh_of(h.prim) > 0 ? mul(d, -1) : cw_dir_real(P, mul(d, -1))) : w2r(P, mul(d, -1));
        if (vf) P = model_point(h.prim, &h.u, &h.v, h.copy, P);    // lit as the modelled point it shows
        hit_geo(h.prim, h.u, h.v, h.copy, P, &g);
        if (SKIP_EMIT_T && (int)MAT[g.mat * MS + 6] == 2) return V(0, 0, 0);
        int keep = SKIP_EMIT_T; SKIP_EMIT_T = 0;
        float kf = FOOT_W, ks = CUR_SP; int kon = FOOT_SEC;
        Rng wl;
        if (fon) {
            FOOT_W = f0 + sp * h.t; CUR_SP = sp; FOOT_SEC = 1;
            // WORLD-LOCKED DICE: what a mirror or a lens shows is lit with few samples, so it is grainy, and two eyes
            // looking at one point of it through different pixels would roll different dice: grain that belongs to
            // one eye.  The dice are keyed to the cell of the canonical world the ray lands in (a cell the size of
            // its footprint), so both eyes see the same grain, fixed to the reflected thing like a texture.
            if (WL_DICE) {
                float cs = exp2f(ceilf(log2f(maxf(4 * foot_px(P), 1e-3f))));
                uint32_t hh = hash32((uint32_t)(int)floorf(g.Pc.x / cs) * 73856093u ^ (uint32_t)(int)floorf(g.Pc.y / cs) * 19349663u
                                     ^ (uint32_t)(int)floorf(g.Pc.z / cs) * 83492791u ^ (uint32_t)(g.prim * 2654435761u) ^ (uint32_t)depth * 0x9e3779b9u);
                wl.s = hh; rng = &wl;
            }
        }
        V3 r = shade(&g, Vin, depth, rng);
        FOOT_W = kf; CUR_SP = ks; FOOT_SEC = kon;
        SKIP_EMIT_T = keep;
        return r;
    }
    if (tout) *tout = 1e30f;
    V3 dr_ = vf ? cw_dir_real(o, d) : w2r(o, d);
    if (fon && fabsf(sp) * D > 2.5f) return sky_dirx(dr_, depth <= 2, 0, 1);      // a minified sky: its clouds' mean, not their specks
    return sky_dir(dr_, depth <= 2);       // includes the water's mirror of the sky for rays heading down
}

// ------------------------------------------------------------------------------------------------------------------
// BOUNCE LIGHT: a path tracer.  From a shaded point, rays bounce through the scene (diffuse and glossy, through glass,
// off the water); at every vertex the sun and every sphere light (with their copies) are sampled with shadow rays, and
// a ray that escapes picks up the sky.  Glowing surfaces that are only the shell of a sphere light (lantern glass, a
// flame) are left out where a bounce ray meets them, because their light already arrives through that light; any other
// glowing surface (an imported Ke emitter, say) lights the scene through the paths.  Every random number comes from the
// sample's own generator, so a point and its copies get identical light.
static int emitter_backed(V3 P) {
    int nl_, all_; const int *ids = lights_near(P, &nl_, &all_);
    for (int q = 0; q < nl_; q++) {
        int li = all_ ? q : ids[q];
        const float *L = LT + li * 8;
        float lz = L[2], k = roundf((P.x - L[0]) / (A * lz));
        V3 Lc = V(L[0] + k * A * lz, L[1], L[2]);
        if (real_len(P, Lc) < 8 * L[3]) return 1;
    }
    return 0;
}
// sample a bounce direction from a surface's reflection: the diffuse lobe (cosine) or, with spec_ok, the GGX lobe,
// picked by their expected weights.  Returns the weight f cos / pdf (0: the ray goes below the surface).
static V3 bsdf_sample(const MatS *m, V3 N, V3 Ng, V3 Vv, int spec_ok, float u1, float u2, float u3, V3 *L) {
    float nv = maxf(dot(N, Vv), 1e-3f);
    V3 F0 = mix3(V(m->f0, m->f0, m->f0), m->alb, m->metal);
    V3 Fv = F_sch(F0, nv);
    V3 kd = mul(vm(m->alb, sub(V(1, 1, 1), Fv)), 1 - m->metal);
    float wd = lum(kd), ws = spec_ok ? lum(Fv) : 0;
    if (wd + ws <= 1e-6f) return V(0, 0, 0);
    float ps = ws / (wd + ws);
    if (ps > 0 && ps < 1) ps = clampf(ps, 0.1f, 0.9f);
    V3 t, b; basis(N, &t, &b);
    if (u3 >= ps) {                                   // diffuse
        float r = sqrtf(u1), ph = 2 * PI * u2;
        *L = add(add(mul(t, r * cosf(ph)), mul(b, r * sinf(ph))), mul(N, sqrtf(maxf(0, 1 - u1))));
        if (dot(*L, Ng) <= 0) return V(0, 0, 0);
        return mul(kd, 1.0f / (1 - ps));
    }
    float a = maxf(m->rough * m->rough, 0.001f);       // glossy: a half vector from the GGX distribution
    float ct = sqrtf((1 - u1) / (1 + (a * a - 1) * u1)), st_ = sqrtf(maxf(0, 1 - ct * ct)), ph = 2 * PI * u2;
    V3 Hh = add(add(mul(t, st_ * cosf(ph)), mul(b, st_ * sinf(ph))), mul(N, ct));
    *L = refl(mul(Vv, -1), Hh);
    float nl = dot(N, *L), vh = dot(Vv, Hh), nh = dot(N, Hh);
    if (nl <= 0 || dot(*L, Ng) <= 0 || vh <= 0 || nh <= 0) return V(0, 0, 0);
    V3 F = F_sch(F0, vh);
    return mul(F, G_sm(nv, nl, a) * vh / (nv * nh) / ps);    // f cos / pdf for a half vector drawn from D cos
}
// light arriving at o from direction d (warped, as traced), carried by a path of up to maxb bounces
static V3 gi_path(V3 o, V3 d, int maxb, Rng *rng) {
    V3 Ls = V(0, 0, 0), thr = V(1, 1, 1), absorb = V(0, 0, 0);
    int inside = 0;
    for (int b = 0; b < maxb; b++) {
        float tw = 1e30f;
        if (WATER) {
            if (o.y > WY + 0.5f) break;                                   // under the water: nothing comes back
            if (d.y > 1e-6f) tw = (WY - o.y) / d.y;
        }
        Hit h;
        if (!world_trace(o, d, 0, minf(AO_RANGE, minf(1e9f, tw)), 0, &h)) {      // ao_range: farther counts as open sky
            if (tw < 1e29f && tw <= AO_RANGE) {                                             // the water: a mirror, with light from below
                V3 Pw = add(o, mul(d, tw));
                float F = clampf((WP[5] + (1 - WP[5]) * powf(1 - d.y, 5)) * WP[4], 0, 1);
                Ls = add(Ls, vm(thr, mul(V(WP[9], WP[10], WP[11]), (1 - F) * 0.6f)));
                thr = vm(thr, mul(V(WP[6], WP[7], WP[8]), F));
                o = add(Pw, V(0, -eps_at(Pw), 0)); d = V(d.x, -d.y, d.z);
                maxb += (b < 8);                                          // a mirror does not use up a bounce
                continue;
            }
            Ls = add(Ls, vm(thr, sky_dirx(w2r(o, d), 0, 0, 1)));          // the sky (the sun is sampled at each vertex)
            break;
        }
        V3 P = add(o, mul(d, h.t));
        if (inside) { float tl = WARP ? real_len(o, P) : h.t; thr = vm(thr, V(expf(-absorb.x * tl), expf(-absorb.y * tl), expf(-absorb.z * tl))); }
        Geo g; hit_geo(h.prim, h.u, h.v, h.copy, P, &g);
        V3 Vw = mul(d, -1), Vv = w2r(P, Vw);
        MatS m; V3 Nw; mat_eval(g.mat, &g, &m, &Nw, Vw);
        if (m.type == 2) { if (!emitter_backed(P)) Ls = add(Ls, vm(thr, m.emis)); break; }
        V3 N, Ng; real_normals(&g, Nw, &N, &Ng);
        V3 Ngw = g.Ng; float e = eps_at(P);
        if (m.type == 1) {                                                // glass: reflect or refract, by Fresnel
            V3 dr = mul(Vv, -1);
            int entering = dot(dr, Ng) < 0;
            V3 n = entering ? N : mul(N, -1);
            if (IOR_SPLIT && m.disp > 0) m.ior += IOR_SHIFT;
        float eta = entering ? 1.0f / m.ior : m.ior;
            float ci = -dot(dr, n), k = 1 - eta * eta * (1 - ci * ci);
            float f0 = (1 - m.ior) / (1 + m.ior); f0 *= f0;
            float F = k < 0 ? 1 : f0 + (1 - f0) * powf(1 - ci, 5);
            V3 nw = n2w(P, n);
            if (rnd(rng) < F) { d = r2w(P, refl(dr, n)); o = add(P, mul(nw, e)); }
            else {
                d = r2w(P, nrm(add(mul(dr, eta), mul(n, eta * ci - sqrtf(k))))); o = add(P, mul(nw, -e));
                inside = entering; absorb = m.absorb;
            }
            maxb += (b < 8);                                              // glass does not use up a bounce
            continue;
        }
        if (dot(Ng, Vv) < 0) { Ng = mul(Ng, -1); N = mul(N, -1); }
        if (dot(Ngw, Vw) < 0) Ngw = mul(Ngw, -1);
        if (dot(N, Vv) < 0.02f) N = nrm(add(N, mul(Vv, 0.02f - dot(N, Vv))));
        if (m.type == 3) {                                                // a mirror surface: like the water
            Mir mr = mirror_of(g.mat, P.y); float F = mirror_F(&mr, Vv, N);
            Ls = add(Ls, vm(thr, mul(vm(mr.body, sky_irr(V(0, -1, 0))), 1 - F)));
            thr = vm(thr, mul(mr.tint, F));
            o = add(P, mul(Ngw, e)); d = r2w(P, refl(mul(Vv, -1), N)); inside = 0;
            maxb += (b < 8);
            continue;
        }
        Ls = add(Ls, vm(thr, add(direct_b(&m, P, N, Ng, Ngw, Vv, Vw, 1, 1, GI_LBUDGET, rng), m.emis)));
        if (b == maxb - 1) break;
        if (b >= 1) {                                                     // Russian roulette
            float q = clampf(maxf(thr.x, maxf(thr.y, thr.z)), 0.05f, 0.95f);
            if (rnd(rng) > q) break;
            thr = mul(thr, 1.0f / q);
        }
        V3 L; V3 wgt = bsdf_sample(&m, N, Ng, Vv, 1, rnd(rng), rnd(rng), rnd(rng), &L);
        if (lum(wgt) <= 0) break;
        thr = vm(thr, wgt);
        o = add(P, mul(Ngw, e)); d = r2w(P, L); inside = 0;
    }
    float l = lum(Ls);
    if (l > GI_CLAMP) Ls = mul(Ls, GI_CLAMP / l);                     // the rare stray bright path
    return Ls;
}
// what the last depth-0 shade() saw, for the denoiser: bounce light it added, the reflectance it was divided by, normal
// v27 BINOCULAR MATERIALS.  They only make sense with optics on (each repeat seen from its own eye):
// THIN FILM (soap film, oil on water, mother-of-pearl, beetle shell): the reflected colour is the interference of the
// film's two faces, sin^2(pi * 2 n d cos(theta_t) / lambda) per wavelength.  It turns with the angle of view, so the
// two eyes see the same point in slightly different hues: the binocular colour lustre of a real pearl.
static V3 thinfilm(float cosv, float d_nm) {
    const float nf = 1.33f; float st2 = (1 - cosv * cosv) / (nf * nf), ct = sqrtf(maxf(0, 1 - st2)), opd = 2 * nf * d_nm * ct;
    float r = sinf(PI * opd / 650.0f), g = sinf(PI * opd / 532.0f), b = sinf(PI * opd / 450.0f);
    return V(r * r, g * g, b * b);
}
// GLITTER (metal flake, mica, frost, sequins, wet sand): the surface carries small mirror flakes, each tilted its own
// way (a die rolled on the flake's cell of the canonical thing, so every repeat has the same flakes).  A flake flashes
// when it throws the light at the eye; the next repeat's eye stands elsewhere, so other flakes flash for it.  Fused,
// the glints belong to one eye each: sparkle, as on the real thing (two eyes never see the same glints).
static V3 glitter(const Geo *g, const MatS *m, V3 N, V3 Vv, V3 sunvis, V3 lp, V3 li) {
    float fs = m->glit_px * DET_K * (D + maxf(g->P.z, 0)) / D;           // a flake, in engine units
    V3 q = mul(g->Pc, 1.0f / fs);
    int cx = (int)floorf(q.x), cy = (int)floorf(q.y), cz = (int)floorf(q.z);
    uint32_t h = hash32((uint32_t)cx * 73856093u ^ (uint32_t)cy * 19349663u ^ (uint32_t)cz * 83492791u ^ 0x51ed27u);
    float u0 = (h & 0xffff) / 65536.0f; if (u0 > m->glit) return V(0, 0, 0);                 // this cell holds no flake
    uint32_t h2 = hash32(h + 1), h3 = hash32(h + 2);
    float u1 = (h2 & 0xffff) / 65536.0f, u2 = (h2 >> 16) / 65536.0f;
    V3 t, b; basis(N, &t, &b);
    float tilt = 0.45f * sqrtf(u1), ph = 2 * PI * u2;                    // flakes lie within about 25 degrees of the surface
    V3 nf = nrm(add(N, add(mul(t, tanf(tilt) * cosf(ph)), mul(b, tanf(tilt) * sinf(ph)))));
    if (dot(nf, Vv) <= 0) return V(0, 0, 0);
    V3 tint = mix3(V(1, 1, 1), m->alb, 0.5f + 0.5f * m->metal);
    if (m->film > 0) tint = vm(tint, add(V(0.15f, 0.15f, 0.15f), mul(thinfilm(dot(nf, Vv), m->film * (0.7f + 0.6f * ((h3 & 0xff) / 255.0f))), 1.7f)));
    V3 out = V(0, 0, 0);
    if (lum(sunvis) > 1e-4f && lum(SUN_C) > 0) out = add(out, vm(vm(SUN_C, sunvis), spec_only_f(nf, Vv, SUN_D, m->glit_ro)));
    if (lum(li) > 1e-6f) out = add(out, vm(li, spec_only_f(nf, Vv, nrm(sub(lp, g->P)), m->glit_ro)));
    out = vm(out, tint);
    float l = lum(out), cap = 12.0f; if (l > cap) out = mul(out, cap / l);
    return out;
}
static V3 AUX_IND, AUX_ALB, AUX_N;
#pragma omp threadprivate(AUX_IND, AUX_ALB, AUX_N)


// full shading of a point (depth 0 = seen directly; deeper = seen in a reflection / through glass / as bounce light)
// Vv: the real direction toward the viewer (see DEPTH COMPRESSION)
static V3 shade(const Geo *g, V3 Vv, int depth, Rng *rng) {
    V3 P = g->P, Vw = r2w(P, Vv);
    MatS m; V3 Nw; mat_eval(g->mat, g, &m, &Nw, Vw);
    V3 N, Ng; real_normals(g, Nw, &N, &Ng);
    V3 Ngw = g->Ng;
    if (depth == 0) { AUX_IND = V(0, 0, 0); AUX_ALB = V(0, 0, 0); AUX_N = Ng; REC_RO = -1; }
    if (m.type == 2) return m.emis;
    float ksgn = dot(Ng, Vv) < 0 ? -1.0f : 1.0f;            // seen from behind, a convex face is a concave mirror
    if (dot(Ng, Vv) < 0 && m.type != 1) { Ng = mul(Ng, -1); N = mul(N, -1); }
    if (dot(Ngw, Vw) < 0 && m.type != 1) Ngw = mul(Ngw, -1);
    if (dot(N, Vv) < 0.02f && m.type != 1) N = nrm(add(N, mul(Vv, 0.02f - dot(N, Vv))));
    float e = eps_at(P);
    if (m.type == 1) {        // glass: Fresnel split, refraction, absorption inside
        V3 I = mul(Vv, -1);
        int entering = dot(I, Ng) < 0;
        V3 n = entering ? N : mul(N, -1);
        if (IOR_SPLIT && m.disp > 0) m.ior += IOR_SHIFT;
        float eta = entering ? 1.0f / m.ior : m.ior;
        float ci = -dot(I, n), k = 1 - eta * eta * (1 - ci * ci);
        float f0 = (1 - m.ior) / (1 + m.ior); f0 *= f0;
        float F = f0 + (1 - f0) * powf(1 - ci, 5);
        V3 out = V(0, 0, 0);
        if (depth > 7) return sky_irr(n);
        V3 nw = n2w(P, n);
        V3 Pr = add(P, mul(nw, e)), Pt = add(P, mul(nw, -e));
        V3 rd = refl(I, n);
        if (k < 0) F = 1;
        int sec = depth > 0 && FOOT_SEC;
        float wi = sec ? FOOT_W : (D + maxf(P.z, 0)) / D, spi = sec ? CUR_SP : 1.0f / D;
        float kap = (entering ? 1.0f : -1.0f) * g->curv, fh = wi / maxf(ci, 0.2f);       // curvature as the ray meets it
        float sp_r = spi + 2 * kap * fh, sp_t = spi * eta - kap * fh * (1 - eta);
        NEXT_ON = 1; NEXT_F0 = wi; NEXT_SP = sp_r;
        V3 rc = trace_rad(Pr, r2w(P, rd), depth + 1, rng, 0);
        V3 Fc = V(F, F, F);
        if (m.film > 0 && k >= 0) { V3 tf = thinfilm(ci, m.film); Fc = V(minf(1, 4 * F * tf.x + 0.02f), minf(1, 4 * F * tf.y + 0.02f), minf(1, 4 * F * tf.z + 0.02f)); }
        out = vm(rc, Fc);
        if (k >= 0 && m.disp > 0 && !IOR_SPLIT && depth == 0) {
            // DISPERSION: red, green and blue each take their own path through the glass (index - d/2, index, + d/2),
            // and so does each eye: the colours of a prism or a cut stone lie at their own depths.
            IOR_SPLIT = 1;
            for (int ch = 0; ch < 3; ch++) {
                IOR_SHIFT = (ch - 1) * 0.5f * m.disp;
                float ior = m.ior + IOR_SHIFT, et = entering ? 1.0f / ior : ior, kk = 1 - et * et * (1 - ci * ci);
                if (kk < 0) continue;
                V3 td = nrm(add(mul(I, et), mul(n, et * ci - sqrtf(kk)))), tdw = r2w(P, td);
                NEXT_ON = 1; NEXT_F0 = wi; NEXT_SP = sp_t;
                Rng r3 = *rng; float tt; V3 tc = trace_rad(Pt, tdw, depth + 1, &r3, &tt);
                if (entering && tt < 1e29f) tc = vm(tc, V(expf(-m.absorb.x * tt), expf(-m.absorb.y * tt), expf(-m.absorb.z * tt)));
                if (ch == 0) out.x += tc.x * (1 - Fc.x); else if (ch == 1) out.y += tc.y * (1 - Fc.y); else out.z += tc.z * (1 - Fc.z);
            }
            IOR_SHIFT = 0; IOR_SPLIT = 0;
        } else if (k >= 0) {
            V3 td = nrm(add(mul(I, eta), mul(n, eta * ci - sqrtf(k)))), tdw = r2w(P, td);
            NEXT_ON = 1; NEXT_F0 = wi; NEXT_SP = sp_t;
            float tt; V3 tc = trace_rad(Pt, tdw, depth + 1, rng, &tt);
            if (WARP && tt < 1e29f) tt = real_len(Pt, add(Pt, mul(tdw, tt)));
            if (entering && tt < 1e29f) tc = vm(tc, V(expf(-m.absorb.x * tt), expf(-m.absorb.y * tt), expf(-m.absorb.z * tt)));
            out = add(out, vm(tc, sub(V(1, 1, 1), Fc)));
        }
        // the sun's glint on the glass
        float nl = dot(n, SUN_D);
        if (nl > 0 && lum(SUN_C) > 0) {
            V3 Hh = nrm(add(Vv, SUN_D)); float a2 = 0.0004f;
            float spec = D_ggx(maxf(dot(n, Hh), 0), a2) * 0.25f * F;
            if (lum(shadow(Pr, r2w(P, SUN_D), 1e9f)) > 0) out = add(out, mul(SUN_C, minf(spec * nl, 40.0f) * dapple_at(P)));
        }
        return add(out, m.emis);
    }
    if (m.type == 3) {        // a mirror surface met by a secondary ray: a plain mirror over its body colour
        Mir mr = mirror_of(g->mat, P.y);
        V3 under = vm(mr.body, sky_irr(V(0, -1, 0)));
        if (depth > 7) return under;
        float F = mirror_F(&mr, Vv, N);
        { int sec = depth > 0 && FOOT_SEC; NEXT_ON = 1; NEXT_F0 = sec ? FOOT_W : (D + maxf(P.z, 0)) / D; NEXT_SP = (sec ? CUR_SP : 1.0f / D) + 2 * ksgn * g->curv * NEXT_F0; }
        V3 L = trace_rad(add(P, mul(Ngw, e)), r2w(P, refl(mul(Vv, -1), N)), depth + 1, rng, 0);
        return add(add(mul(vm(L, mr.tint), F), mul(under, 1 - F)), m.emis);
    }
    if (m.film > 0) {         // a thin film over the surface colours what it reflects
        V3 tf = add(V(0.12f, 0.12f, 0.12f), mul(thinfilm(maxf(dot(N, Vv), 0), m.film), 1.5f));
        if (m.metal > 0.5f) m.alb = V(minf(1, m.alb.x * tf.x), minf(1, m.alb.y * tf.y), minf(1, m.alb.z * tf.z));
        else { m.metal = 0.6f; m.alb = mix3(m.alb, V(minf(1, tf.x), minf(1, tf.y), minf(1, tf.z)), 0.6f); }
    }
    int ns_sun = depth == 0 ? NS_SUN : (depth == 1 ? 3 : 1);
    int ns_l = depth == 0 ? NS_LIGHT : 1;
    if (depth == 0) { REC_SPEC = 1; REC_RO = m.rough; REC_F0 = m.f0; REC_ME = m.metal; REC_AL = m.alb; REC_SV = V(0, 0, 0); REC_LI = V(0, 0, 0); REC_LP = V(0, 0, 0); }
    V3 col = depth == 0 ? direct(&m, P, N, Ng, Ngw, Vv, Vw, ns_sun, ns_l, rng)
                        : direct_b(&m, P, N, Ng, Ngw, Vv, Vw, ns_sun, ns_l, SEC_LBUDGET, rng);
    if (m.glit > 0 && depth == 0) col = add(col, glitter(g, &m, N, Vv, REC_SV, REC_LP, REC_LI));
    REC_SPEC = 0;
    // sky light and bounce light: path traced.  Where the glossy reflection below traces the shiny lobe itself, the
    // paths take only the diffuse lobe; on rougher surfaces they take both.
    V3 Po = add(P, mul(Ngw, e));
    V3 kd = mul(m.alb, 1 - m.metal);
    if (NPH > 0 && m.metal < 0.99f) col = add(col, vm(mul(kd, 1.0f / PI), caustic_E(P, Ng)));      // light focused by glass and mirrors
    int gloss_traced = m.rough < 0.35f && depth < 3;
    int ngi = depth == 0 ? NS_AO : (depth <= 3 ? 1 : 0);
    if (depth > 0 && FOOT_SEC && WL_DICE) ngi = 0;        // seen in a mirror or through a lens: quiet sky light, no one-sample bounce (its grain would differ per eye)
    int maxb = depth == 0 ? GI_BOUNCES : 1;
    V3 gi = V(0, 0, 0), galb = V(0, 0, 0);
    if (ngi > 0) {
        float o1 = rnd(rng), o2 = rnd(rng);
        for (int i = 0; i < ngi; i++) {
            float u, v; r2(i, o1, o2, &u, &v);
            V3 L; V3 wgt = bsdf_sample(&m, N, Ng, Vv, !gloss_traced, u, v, (i + rnd(rng)) / ngi, &L);
            if (lum(wgt) <= 0) continue;
            gi = add(gi, vm(wgt, gi_path(Po, r2w(P, L), maxb, rng)));
        }
        gi = mul(gi, 1.0f / ngi);
        float nv = maxf(dot(N, Vv), 1e-3f);
        V3 F0g = mix3(V(m.f0, m.f0, m.f0), m.alb, m.metal), Fv = F_sch(F0g, nv);
        galb = add(mul(vm(m.alb, sub(V(1, 1, 1), Fv)), 1 - m.metal), gloss_traced ? V(0, 0, 0) : Fv);
    } else {
        gi = vm(kd, mul(sky_irr(N), 0.75f));
    }
    col = add(col, gi);
    if (depth == 0) { AUX_IND = gi; AUX_ALB = galb; AUX_N = N; }
    // glossy / mirror reflection of the surroundings
    float fspec = m.f0 + (1 - m.f0) * powf(1 - maxf(dot(N, Vv), 0), 5);
    V3 F0 = mix3(V(m.f0, m.f0, m.f0), m.alb, m.metal);
    if (gloss_traced) {
        int ng = depth == 0 ? NS_GLOSS : 1;
        V3 acc = V(0, 0, 0); V3 t, b; basis(N, &t, &b);
        float a = maxf(m.rough * m.rough, 0.001f); float o1 = rnd(rng), o2 = rnd(rng);
        // v27: a mirror each eye looks into for itself.  Polished (rough <= 0.05): a true mirror, one ray.  Rougher: the
        // lobe's dice belong to the surface (a cell of the canonical world), not to the pixel, so both eyes meet the
        // same micro-surface and its grain fuses as a finish lying on the metal instead of fighting between the eyes.
        int eyed = OPTICS && OPTW && (depth > 0 ? FOOT_SEC : 1) && WL_DICE, perfect = eyed && m.rough <= 0.05f;
        if (perfect) ng = 1;
        else if (eyed) {
            float cs = exp2f(ceilf(log2f(maxf(2 * foot_px(P), 1e-3f))));
            uint32_t hh = hash32((uint32_t)(int)floorf(g->Pc.x / cs) * 73856093u ^ (uint32_t)(int)floorf(g->Pc.y / cs) * 19349663u ^ (uint32_t)(int)floorf(g->Pc.z / cs) * 83492791u ^ 0x7f4a7c15u);
            o1 = (hh & 0xffff) / 65536.0f; o2 = (hash32(hh + 1) & 0xffff) / 65536.0f;
        }
        for (int i = 0; i < ng; i++) {
            float u, v; r2(i, o1, o2, &u, &v);
            if (eyed) u = minf(u, 0.96f);                                // no far tail: it only makes fireflies
            float ct = sqrtf((1 - u) / (1 + (a * a - 1) * u)), stt = sqrtf(maxf(0, 1 - ct * ct)), ph = 2 * PI * v;
            V3 Hh = add(add(mul(t, stt * cosf(ph)), mul(b, stt * sinf(ph))), mul(N, ct));
            if (perfect) Hh = N;
            V3 rd = refl(mul(Vv, -1), Hh);
            if (dot(rd, Ng) <= 0) rd = refl(mul(Vv, -1), N);
            V3 F = F_sch(F0, maxf(dot(Vv, Hh), 0));
            int keep = SKIP_EMIT_T; SKIP_EMIT_T = m.rough > 0.15f;
            { int sec = depth > 0 && FOOT_SEC; NEXT_ON = 1; NEXT_F0 = sec ? FOOT_W : (D + maxf(P.z, 0)) / D;
              NEXT_SP = (sec ? CUR_SP : 1.0f / D) + 2 * ksgn * g->curv * NEXT_F0 / maxf(dot(N, Vv), 0.2f) + 0.5f * a; }      // a: the lobe's own width
            V3 L = trace_rad(Po, r2w(P, rd), depth + 1, rng, 0);
            SKIP_EMIT_T = keep;
            float lL = lum(L), cap = 4.0f; if (lL > cap) L = mul(L, cap / lL);      // clamp the rare stray highlight
            acc = add(acc, vm(F, L));
        }
        col = add(col, mul(acc, 1.0f / ng));
    } else if (ngi == 0) {                   // deep in a chain of reflections: the sky alone
        V3 rd = refl(mul(Vv, -1), N);
        V3 L = sky_dir(rd, 0);
        float occl = 0.5f + 0.5f * clampf(-rd.y * 3, 0, 1);
        col = add(col, mul(vm(F_sch(F0, maxf(dot(N, Vv), 0)), L), (1 - m.rough) * 0.6f * occl * (m.metal > 0.5f ? 1 : fspec * 4)));
    }
    return add(col, m.emis);
}

// ------------------------------------------------------------------------------------------------------------------
// the water: a horizontal mirror.  Its ripples are a pattern in each repeat's own frame (periodic in the copy
// coordinate), so a rippled reflection still matches in every repeat at the depth of its virtual image.
static V3 water_normal(float u, float y) {
    // u: copy coordinate of the virtual point (period 1); y: picture row.  Ripples are laid out in true depth along
    // the water (wavelength WP[2] world units) and fade out where they would be finer than a few picture rows.
    float dy = y - YH; if (dy < 0.25f) dy = 0.25f;
    float zw = WY * D / dy;                              // D + Z of the water seen at this row
    float q = zw / WP[2];
    float rows_per_wave = WP[2] * dy * dy / (WY * D);
    float fadek = sstep(1.5f, 5.0f, rows_per_wave);
    if (fadek <= 0) return V(0, -1, 0);
    float a = fbmp(u * WP[3], q * 0.5f, 0.5f, (int)WP[3], 3);
    float b = fbmp(u * WP[3] + 17.3f, q * 0.25f, 3.7f, (int)WP[3], 2);
    float band = sinf(q * 6.2831f + a * 6.0f);
    // wind patches: some stretches lie glassy calm, others are roughened (WP[12] how much, WP[13] their size)
    float amp = 1.0f;
    if (WP[12] > 0) {
        int pc = (int)WP[3] / 2 > 0 ? (int)WP[3] / 2 : 1;
        float pn = fbmp(u * pc + 7.1f, q * WP[13], 1.3f, pc, 3) * 0.5f + 0.5f;
        amp = 1 - WP[12] * sstep(0.3f, 0.62f, pn);
    }
    float rz = WP[0] * fadek * amp * (0.55f * band + 0.9f * a);
    float rx = WP[1] * fadek * amp * b;
    // micro ripples (a sixth of the wavelength): they soften and shimmer the reflections like real water
    if (WP[14] > 0) {
        float fk2 = sstep(1.5f, 5.0f, rows_per_wave / 6.0f) * (0.35f + 0.65f * amp);
        if (fk2 > 0) {
            int c6 = (int)WP[3] * 6;
            rz += WP[14] * fk2 * fbmp(u * c6 + 3.3f, q * 3.0f, 9.1f, c6, 2);
            rx += WP[14] * 0.7f * fk2 * fbmp(u * c6 + 11.7f, q * 2.0f, 2.2f, c6, 2);
        }
    }
    return nrm(V(rx, -1, rz));
}
static V3 water_color(V3 I, V3 Nw, V3 Lrefl) {
    float c = fabsf(dot(I, Nw));
    float F = WP[5] + (1 - WP[5]) * powf(1 - c, 5);
    F = clampf(F * WP[4], 0, 1);
    V3 tint = V(WP[6], WP[7], WP[8]), body = V(WP[9], WP[10], WP[11]);
    V3 under = vm(body, sky_irr(V(0, -1, 0)));
    return add(mul(vm(Lrefl, tint), F), mul(under, 1 - F));
}


// ------------------------------------------------------------------------------------------------------------------
// per-sample records
typedef struct {
    unsigned char kind;     // 0 sky, 1 surface, 2 mirror of geometry, 3 mirror of sky, 4 floating on the water
    int mm; float my;       // which mirror (-1: the water; else a mirror material) and its height
    int obj, m; float sep, x0;
    int prim, copy; float u, v;
    V3 P;                   // surface point / water point
    int rprim, rcopy; float ru, rv; V3 R;
    float al, tf;           // sheer: the share seen through it (0: opaque), and the ray length to it
    float ps;               // v29 phantom: the separation of what it shows (its light and fog), 0: not a phantom
} Samp;

static inline float wrapx(float x, float s) {   // canonical picture x for something at separation s
    float u = x - XC + 0.5f * s; u -= floorf(u / s) * s; return XC - 0.5f * s + u;
}
static inline float pwin(float c) {             // partition-of-unity weight for a copy coordinate
    return smooth01((0.5f + BLEND - fabsf(c)) / (2 * BLEND));
}

// ------------------------------------------------------------------------------------------------------------------
// THE WATER SURFACE ITSELF (v20).  A mirror shows only what it reflects, at the depth of the mirror image: in a
// stereogram the surface plane is then invisible - the eyes cannot tell where the water begins, where a reflection
// starts, or how the lake runs back.  Real water carries things on its surface (duckweed, lily pads, leaves, foam,
// pollen) and that is what the eyes lock onto.  Stereo transparency (Akerstrom & Todd 1988; Tsirlin, Allison & Wilcox
// 2008) says two depths read at once when the nearer one is sparse: so a sparse floating layer, at the surface's own
// depth, with the reflections at theirs between its pieces.  Its pieces are a fixed world size, so they shrink and
// crowd toward the horizon - a texture gradient (Gibson) that shows the plane receding - down to a few picture pixels,
// below which they keep that size.  Floating things gather along the banks and around what stands in the water
// (wind, drift and the meniscus attraction of the 'Cheerios effect', Vella & Mahadevan 2005), and a ring of foam
// clings where a trunk or post pierces the water: the line where its reflection begins.
// WP: 17 coverage, 18 piece size (engine units), 19-21 colour, 22 type (0 pads, 1 foam lace, 2 leaves, 3 flecks),
// 23 gather near shores, 24 its reach, 25 seed, 26 smallest piece (picture px), 27 contact ring width, 28 reflection
// blur (radians), 29-31 second colour, 32-34 foam ring colour, 35 sheen (roughness of the pieces), 36 patchiness
static inline uint32_t hcell(int cx, int cy, uint32_t sd) { return hash32((uint32_t)cx * 73856093u ^ (uint32_t)cy * 19349663u ^ sd); }
// nearest point of a jittered grid periodic in x (px cells): its distance (in a per-cell rotated, stretched frame when
// st > 1: leaves), the next nearest, and the cell's hash
static float wcell(float x, float y, int px, uint32_t sd, float st, uint32_t *hc, float *f2) {
    int ix = (int)floorf(x), iy = (int)floorf(y); float b1 = 9, b2 = 9; uint32_t hb = 0;
    for (int a = -1; a <= 1; a++) for (int b = -1; b <= 1; b++) {
        int cx = ix + a, cy = iy + b, wx = px > 0 ? ((cx % px) + px) % px : cx;
        uint32_t h = hcell(wx, cy, sd), h2 = hash32(h);
        float fx = cx + 0.15f + 0.7f * (h & 0xffff) / 65536.0f, fy = cy + 0.15f + 0.7f * (h2 & 0xffff) / 65536.0f;
        float dx = x - fx, dy = y - fy;
        if (st > 1) { float th = (hash32(h2) & 0xffff) / 65536.0f * PI, c = cosf(th), sn = sinf(th);
                      float rx = c * dx + sn * dy, ry = (-sn * dx + c * dy) * st; dx = rx; dy = ry; }
        float d2 = dx * dx + dy * dy;
        if (d2 < b1) { b2 = b1; b1 = d2; hb = h; } else if (d2 < b2) b2 = d2;
    }
    *hc = hb; *f2 = sqrtf(b2); return sqrtf(b1);
}
// depth coordinate along the water, in pieces: isotropic near, then held at two picture rows a piece where the water
// foreshortens to slivers (continuous, with a continuous slope)
static float wsurf_q(float zw) {
    float S = maxf(WP[18], 1e-3f), rmin = 2.0f, zc = sqrtf(S * WY * D / rmin);
    return zw < zc ? zw / S : zc / S + (WY * D / rmin) * (1 / zc - 1 / zw);
}
// the floating layer at copy coordinate u, depth zw (= D + z), with extra coverage ex: >= 0 inside a piece
static float wsurf_val(float u, float zw, float ex, uint32_t *hc) {
    float z = zw - D; if (z <= 1) { *hc = 0; return -1; }
    float S = maxf(WP[18], 1e-3f), sep = E * z / zw;
    float n = minf(A * z / S, sep / maxf(WP[26], 1.0f)); if (n < 1) n = 1;
    float L = log2f(n); if (L > 12) L = 12;
    int k = (int)floorf(L); float fr = L - k; fr = fr * fr * (3 - 2 * fr);
    int type = (int)WP[22]; uint32_t sd = hash32((uint32_t)(WP[25] * 977.0f) + 17u);
    float q = wsurf_q(zw), out = 0, wb = -1;
    for (int j = 0; j < 2; j++) {
        float w = j ? fr : 1 - fr; if (w <= 1e-4f) continue;
        int per = 1 << (k + j);
        float qx = u * per, qy = q;
        int pc = per / 4 > 0 ? per / 4 : 1;
        float cl = fbmp(u * pc + 3.1f, q * pc / (float)per, WP[25] + 5.3f, pc, 3) * 0.5f + 0.5f;
        float cov = WP[17] * (1 - WP[36] + WP[36] * (0.3f + 1.7f * sstep(0.38f, 0.72f, cl))) * (1 - 0.5f * sstep(0.8f, 0.97f, sep / E)) + ex;
        uint32_t h; float f2, d1, v;
        if (type == 1) {                                    // foam: lace along the cell borders, combed across the wind
            d1 = wcell(qx, qy * 1.8f, per, sd, 1, &h, &f2);
            float bord = f2 - d1, wd = 0.22f * minf(cov, 1.2f);
            v = (wd - bord) * 2.0f;
            float sp = fbmp(qx * 2.0f, qy * 3.0f, WP[25] + 1.7f, per * 2, 2) * 0.5f + 0.5f;    // torn, never a ruled net
            v -= 0.25f * (1 - sp);
        } else {
            float st = type == 2 ? 2.4f : 1.0f, gx = type == 3 ? 2.0f : 1.0f;
            d1 = wcell(qx * gx, qy * gx, per * (int)gx, sd, st, &h, &f2);
            float pr = ((h >> 8) & 0xffff) / 65536.0f;
            float on = cov * (type == 3 ? 4.7f : type == 2 ? 8.0f : 3.0f);              // cov ~ the share of water covered
            float r0 = type == 3 ? 0.13f : (type == 2 ? 0.30f : 0.33f), rr = r0 * (0.75f + 0.5f * ((h >> 3) & 0xff) / 255.0f) * (on > 1 ? minf(sqrtf(on), 1.45f) : 1);
            v = pr < on ? (rr - d1) / maxf(rr, 1e-3f) : -1.0f;
        }
        out += w * v;
        if (w > wb) { wb = w; *hc = h; }
    }
    return out;
}
// how close the nearest thing standing in the water is to canonical water point Q (6 short level rays just above it):
// 1 at contact, 0 beyond the reach; *dmin its distance
static float wsurf_shore(V3 Q, float *dmin) {
    float reach = maxf(WP[24], WP[27]), best = reach;
    if (reach <= 0) { *dmin = 1e30f; return 0; }
    V3 o = V(Q.x, WY - maxf(0.25f * WP[18], eps_at(Q) * 4), Q.z);
    for (int i = 0; i < 6; i++) {
        float a = i * (PI / 3) + 0.3f; V3 d = V(cosf(a), 0, sinf(a));
        Hit h; if (world_trace(o, d, 0, best, 0, &h) && h.t < best) best = h.t;
    }
    *dmin = best < reach ? best : 1e30f;
    return WP[24] > 0 ? clampf(1 - best / WP[24], 0, 1) : 0;
}
// is there a floating piece at water point Pw?  Fills the sample (kind 4) and returns 1 if so
static int wsurf_at(V3 Pw, Samp *s) {
    if (WP[17] <= 0 && WP[23] <= 0 && WP[27] <= 0) return 0;
    float u = copyc(Pw), zw = Pw.z + D; int m = (int)floorf(u + 0.5f);
    uint32_t hc = 0; int ring = 0;
    float v = WP[17] > 0 ? wsurf_val(u, zw, 0, &hc) : -1;
    if (v < 0 && (WP[23] > 0 || WP[27] > 0)) {
        int maybe = WP[27] > 0;
        if (!maybe && WP[23] > 0) { uint32_t h2; maybe = wsurf_val(u, zw, WP[23], &h2) >= 0; }
        if (maybe) {
            int vo = VOFF; VOFF = vo + m;                       // v23: the probe stands in copy 0 for copy m - see copy m's things
            float dmin, g = wsurf_shore(shear(Pw, (float)-m), &dmin);
            VOFF = vo;
            if (WP[27] > 0 && dmin < WP[27]) {                  // the foam ring where something pierces the water
                float fr = fbmp(u * 64.0f, zw / maxf(WP[27], 1e-3f), WP[25] + 2.2f, 64, 2) * 0.5f + 0.5f;
                if (dmin < WP[27] * (0.45f + 0.8f * fr)) { ring = 1; v = 1 - dmin / WP[27]; hc = hash32((uint32_t)(dmin * 997.0f)); }
            }
            if (!ring && g > 0) v = wsurf_val(u, zw, WP[23] * g * g, &hc);
        }
    }
    if (v < 0) return 0;
    if (!ring) {
        // v27: a floating piece seen from afar is a sliver a fraction of a pixel high (the water runs away at a grazing
        // angle): the few samples that land on one showed as dark specks along the horizon.  Pieces thin out as their
        // height on the picture falls under a pixel (each by its own die, so the rest stay whole)
        float z = maxf(zw - D, 1.0f), S = maxf(WP[18], 1e-3f), sp = E * z / zw;
        float n = minf(A * z / S, sp / maxf(WP[26], 1.0f)); if (n < 1) n = 1;
        float hpx = A * z / n * fabsf(WY - EYEP.y) * D / (zw * zw);
        if (hpx < 1.2f && ((hash32(hc ^ 0x9e3779b9u) >> 8) & 0xffff) * (1.0f / 65536.0f) >= sstep(0.35f, 1.2f, hpx)) return 0;
    }
    s->kind = 4; s->obj = -2; s->P = Pw; s->m = m;
    s->sep = sepZ(Pw.z); s->x0 = projx(shear(Pw, (float)-m));
    s->prim = (int)(hc & 0x7fffffff); s->copy = ring; s->u = v; s->v = 0;
    return 1;
}
static V3 shade_wsurf(const Samp *s, Rng *rng) {
    V3 Q = shear(s->P, (float)-s->m);
    float c0 = copyc(Q), zw = Q.z + D;
    uint32_t h = (uint32_t)s->prim, h2 = hash32(h ^ 0x51ed27u);
    float t = (h2 & 0xffff) / 65536.0f, b = 0.72f + 0.56f * ((h2 >> 16) & 0xff) / 255.0f;
    V3 alb = mul(mix3(V(WP[19], WP[20], WP[21]), V(WP[29], WP[30], WP[31]), t * t), b);
    // grain inside a piece (veins, crumpled foam) fixed to the surface, at a quarter of its size
    float S = maxf(WP[18], 1e-3f), q = wsurf_q(zw);
    float n = minf(A * (zw - D) / S, s->sep / maxf(WP[26], 1.0f)); int per = 1; while (per < n && per < 4096) per <<= 1;
    float gr = fbmp(c0 * per * 4.0f + 7.7f, q * 4.0f, WP[25], per * 4, 2);
    alb = mul(alb, 0.82f + 0.36f * (gr * 0.5f + 0.5f));
    float rim = sstep(0.0f, 0.18f, s->u);                  // edges sit low in the water: wet and darker
    alb = mul(alb, 0.62f + 0.38f * rim);
    if (s->copy == 1) alb = mul(V(WP[32], WP[33], WP[34]), 0.75f + 0.5f * (gr * 0.5f + 0.5f));
    if ((int)WP[22] == 1 && s->copy != 1) alb = mul(alb, 0.8f + 0.4f * rim);
    MatS m; memset(&m, 0, sizeof m);
    m.alb = V(clampf(alb.x, 0, 0.95f), clampf(alb.y, 0, 0.95f), clampf(alb.z, 0, 0.95f));
    m.rough = WP[35] > 0 ? WP[35] : 0.45f; m.metal = 0; m.f0 = 0.04f; m.type = 0; m.ior = 1.4f;
    V3 N = V(0, -1, 0);
    V3 out = V(0, 0, 0), gsum = V(0, 0, 0); float ws = 0;
    for (int k = -1; k <= 1; k++) {
        float w = (k == 0) ? pwin(c0) : pwin(c0 + k);
        if (w <= 1e-4f) continue;
        V3 Pk = shear(Q, (float)k);
        V3 Vv = nrm(sub(EYEP, Pk)), Vw = r2w(Pk, Vv);
        Rng r2_ = *rng;
        V3 col = direct(&m, Pk, N, N, N, Vv, Vw, NS_SUN, NS_LIGHT, &r2_);
        V3 Po = add(Pk, V(0, -eps_at(Pk) * 2, 0)), gi = V(0, 0, 0);
        int ngi = NS_AO > 2 ? NS_AO / 2 : 1; float o1 = rnd(&r2_), o2 = rnd(&r2_);
        for (int i = 0; i < ngi; i++) {
            float uu, vv; r2(i, o1, o2, &uu, &vv);
            V3 L; V3 wgt = bsdf_sample(&m, N, N, Vv, 0, uu, vv, (i + rnd(&r2_)) / ngi, &L);
            if (lum(wgt) <= 0) continue;
            gi = add(gi, vm(wgt, gi_path(Po, r2w(Pk, L), GI_BOUNCES, &r2_)));
        }
        gi = mul(gi, 1.0f / ngi);
        out = add(out, mul(add(col, gi), w)); gsum = add(gsum, mul(gi, w)); ws += w;
    }
    float iw = 1.0f / maxf(ws, 1e-6f);
    AUX_IND = mul(gsum, iw); AUX_ALB = m.alb; AUX_N = N; REC_RO = -1;
    return mul(out, iw);
}

static inline int samp_optic(const Samp *s);
static V3 shade_surface(const Samp *s, Rng *rng) {
    // the representative in domain 0, and its neighbours across the domain edge
    V3 Q = shear(s->P, (float)-s->m);
    float c0 = copyc(Q);
    V3 out = V(0, 0, 0), ai = V(0, 0, 0), aa = V(0, 0, 0), an = V(0, 0, 0); float ws = 0;
    int optic = samp_optic(s);
    float wbest = -1, rro = -1, rf0 = 0, rme = 0; int kb = 0; V3 ral = V(0, 0, 0), rsv = V(0, 0, 0), rlp = V(0, 0, 0), rli = V(0, 0, 0);
    for (int k = -1; k <= 1; k++) {
        float w = (k == 0) ? pwin(c0) : pwin(c0 + k);
        if (w <= 1e-4f) continue;
        V3 Pk = shear(Q, (float)k);
        Geo g; hit_geo(s->prim, s->u, s->v, s->copy - s->m + k, Pk, &g);
        // (CW: that eye's visible ray meets the modelled point as the real ray from an eye kc m E aside)
        float eo = CW ? (s->m * cw_kc(s->prim, Pk) - k) * E * OPT_GAIN : (s->m - k) * E * OPT_GAIN;
        V3 Vv = nrm(sub(optic ? add(EYEP, V(eo, 0, 0)) : EYEP, Pk));
        if (optic && WARP) Vv = w2r(Pk, Vv);           // v28: that eye's ray is a compressed-world ray; shade() wants the real one
        if (!optic && dot(g.Ng, Vv) < 0) {
            // v28: a face only the outer eyes see (the side of a box beside the centre) faces away from the central eye:
            // lit from there, its shadow and sky rays left from inside the thing and it went black.  Light it from the
            // eye that does see it (repeats that see it all see it from that side).
            float e1 = CW ? (s->m * cw_kc(s->prim, Pk) - k) * E : (s->m - k) * E;
            V3 Ve = nrm(sub(add(EYEP, V(e1, 0, 0)), Pk));
            if (WARP) Ve = w2r(Pk, Ve);
            if (dot(g.Ng, Ve) > 0) Vv = Ve;
        }
        Rng r2_ = *rng;                                // (for the central eye the two agree: the squeeze keeps its rays)
        out = add(out, mul(shade(&g, Vv, 0, &r2_), w)); ws += w;
        ai = add(ai, mul(AUX_IND, w)); aa = add(aa, mul(AUX_ALB, w)); an = add(an, mul(AUX_N, w));
        if (w > wbest) { wbest = w; kb = k; rro = REC_RO; rf0 = REC_F0; rme = REC_ME; ral = REC_AL; rsv = REC_SV; rlp = REC_LP; rli = REC_LI; }
    }
    float iw = 1.0f / maxf(ws, 1e-6f);
    AUX_IND = mul(ai, iw); AUX_ALB = mul(aa, iw); AUX_N = nrm(an);
    // the highlight record, in the canonical frame (the heaviest copy's lamp moved back by its k)
    REC_RO = rro; REC_F0 = rf0; REC_ME = rme; REC_AL = ral; REC_SV = rsv; REC_LI = rli; REC_LP = shear(rlp, (float)-kb);
    return mul(out, iw);
}
static V3 shade_mirror(const Samp *s, float y, Rng *rng) {
    V3 R0 = shear(s->R, (float)-s->m);
    float c0 = copyc(R0);
    int water = s->mm < 0; Mir mr; if (!water) mr = mirror_of(s->mm, s->my);
    float my = water ? WY : s->my, sg = my > EYEP.y ? -1.0f : 1.0f;
    V3 out = V(0, 0, 0), ai = V(0, 0, 0), aa = V(0, 0, 0), an = V(0, 0, 0); float ws = 0;
    for (int k = -1; k <= 1; k++) {
        float w = (k == 0) ? pwin(c0) : pwin(c0 + k);
        if (w <= 1e-4f) continue;
        V3 Rk = shear(R0, (float)k);
        V3 Rv = V(Rk.x, 2 * my - Rk.y, Rk.z);               // virtual image under the water (behind the mirror)
        float tau = (my - EYEP.y) / (Rv.y - EYEP.y);
        V3 Pw = add(EYEP, mul(sub(Rv, EYEP), tau));
        V3 I = nrm(sub(Pw, EYEP));
        V3 Nw = water ? water_normal(c0 + k, y) : mirror_normal(&mr, c0 + k, y);
        V3 rd = refl(I, Nw);
        if (sg < 0) { if (rd.y > -0.002f) rd.y = -0.002f; } else { if (rd.y < 0.002f) rd.y = 0.002f; }
        rd = nrm(rd);
        Rng r2_ = *rng;
        AUX_IND = AUX_ALB = AUX_N = V(0, 0, 0);
        V3 L;
        if (water && WP[28] > 0) {
            // a little roughness: every ray strays by about WP[28] radians, so the blur grows with the distance the
            // reflected light travels - sharp where a trunk meets the water, softening up the reflection (contact
            // hardening).  Rays stray more across (dx) than along the view, as on wind-ruffled water.
            int nb = 3; L = V(0, 0, 0); float o1 = rnd(&r2_), o2 = rnd(&r2_);
            V3 ai_ = V(0, 0, 0), aa_ = V(0, 0, 0), an_ = V(0, 0, 0);
            for (int b = 0; b < nb; b++) {
                float uu, vv; r2(b, o1, o2, &uu, &vv);
                float rr = WP[28] * sqrtf(-2 * logf(maxf(1 - uu, 1e-4f))) * 0.7f, ph = 6.2831853f * vv;
                V3 rj = nrm(V(rd.x + rr * cosf(ph), rd.y, rd.z + 0.5f * rr * sinf(ph)));
                if (sg < 0) { if (rj.y > -0.002f) rj.y = -0.002f; } else { if (rj.y < 0.002f) rj.y = 0.002f; }
                VIS_FIRST = CW; L = add(L, trace_rad(add(Pw, V(0, sg * eps_at(Pw), 0)), nrm(rj), 0, &r2_, 0));
                ai_ = add(ai_, AUX_IND); aa_ = add(aa_, AUX_ALB); an_ = add(an_, AUX_N);
            }
            L = mul(L, 1.0f / nb); AUX_IND = mul(ai_, 1.0f / nb); AUX_ALB = mul(aa_, 1.0f / nb); AUX_N = an_;
        } else { VIS_FIRST = CW; L = trace_rad(add(Pw, V(0, sg * eps_at(Pw), 0)), rd, 0, &r2_, 0); }
        out = add(out, mul(water ? water_color(I, Nw, L) : mirror_color(&mr, I, Nw, L), w)); ws += w;
        if (water && (WP[15] > 0 || WP[16] > 0)) {
            // light falling on the water itself: glints of the sun and the lamps on the ripples (a glossy lobe of
            // roughness WP[15]: they stretch into glitter paths and shimmering columns) and the murky body glowing
            // where it is lit (WP[16]).  The mirror above carries the sharp reflections; this the light.
            MatS mw; memset(&mw, 0, sizeof mw);
            float cF = fabsf(dot(I, Nw)), Fw = clampf((WP[5] + (1 - WP[5]) * powf(1 - cF, 5)) * WP[4], 0, 1);
            mw.alb = mul(V(WP[9], WP[10], WP[11]), WP[16] * (1 - Fw) * 3.0f);
            mw.rough = WP[15] > 0 ? WP[15] : 1.0f; mw.metal = 0; mw.f0 = WP[15] > 0 ? WP[5] * WP[4] : 0; mw.type = 0; mw.ior = 1.33f;
            V3 Vw_ = mul(I, -1);
            Rng r3_ = *rng;
            V3 Ld = direct(&mw, cw_real(Pw), Nw, V(0, -1, 0), V(0, -1, 0), Vw_, Vw_, NS_SUN, NS_LIGHT, &r3_);
            out = add(out, mul(vm(Ld, V(WP[6], WP[7], WP[8])), w));
        }
        // the water passes the reflected point's bounce light on, scaled like the rest of its light
        float F; V3 tint;
        if (water) { float cF = fabsf(dot(I, Nw)); F = clampf((WP[5] + (1 - WP[5]) * powf(1 - cF, 5)) * WP[4], 0, 1); tint = V(WP[6], WP[7], WP[8]); }
        else { F = mirror_F(&mr, I, Nw); tint = mr.tint; }
        V3 wf = mul(tint, F * w);
        ai = add(ai, vm(AUX_IND, wf)); aa = add(aa, vm(AUX_ALB, wf)); an = add(an, mul(AUX_N, w));
    }
    float iw = 1.0f / maxf(ws, 1e-6f);
    AUX_IND = mul(ai, iw); AUX_ALB = mul(aa, iw); AUX_N = nrm(an);
    return mul(out, iw);
}

// THE CLOUD DECK IN DEPTH (v19).  Real clouds are kilometres away: their binocular disparity is nil, and a stereogram
// that shows them at infinity paints them on a backdrop.  Here the deck is a real sheet in the world, high above,
// whose distance grows toward the horizon: its separation at the picture's top edge is SKYP[61] (0.9-0.97) and it
// recedes to the horizon, as a ceiling seen from below does.  A sky sample that meets cloud there takes the deck's
// depth - its copy coordinate on the sheet drives the cloud pattern, so its copies sit one separation apart and fuse
// on the deck - while clear sky behind stays at infinity, with the stars.  This spends a sliver of the depth budget the
// way cinema sculpts a sky (global depth plus local sculpting), and the haze in front of each cloud follows its depth.
static float CL_HC = -1;                              // the deck's height above the eye, engine units
static float cloud_deck_height(void) {
    if (SKYP[61] <= 0 || YH <= 1) return -1;
    float st = clampf(SKYP[61], 0.6f, 0.995f) * E, Zt = D * st / (E - st);
    V3 dt = nrm(V(0, -YH, D)); float t = (Zt + D) / dt.z;
    return t * (-dt.y);
}
// a ray from the eye toward the sky (d up) or its mirror in the water (Pw, d down): where it meets the deck, and is
// there cloud?  returns 1 with the deck point's separation and copy coordinate
static int cloud_on_deck(V3 d, int water, float tw, float *sep, float *u) {
    if (CL_HC <= 0 || SKYP[20] <= 0 || SKYP[47] <= 0) return 0;
    float e = water ? d.y : -d.y; if (e < 0.004f) return 0;
    float t = water ? tw + (CL_HC + WY - (WY - EYEP.y)) / e : CL_HC / e;      // the deck's (mirror) image along d
    if (water) t = tw + (CL_HC + (WY - EYEP.y)) / e;
    V3 P = add(EYEP, mul(d, t)); if (P.z <= 1) return 0;
    float uu = copyc(P), Zh = maxf(SKYP[48] > 0 ? SKYP[48] : 1.0f, 0.05f) / maxf(e, 0.003f);
    CL_FLAT = SKYP[63] > 0 && (int)SKYP[47] != 3;
    float den = cloud_dens(uu, Zh, (int)SKYP[47], SKYP[27], SKYP[22] > 0 ? SKYP[22] : 2.5f, SKYP[20], maxf(SKYP[23], 0.05f));
    CL_FLAT = 0;
    float tv = (SKYP[49] > 0 ? SKYP[49] : 4.0f) * den * ((int)SKYP[47] == 3 ? 0.25f : 1.0f);
    // v22 sky_dome (SKYP[62]): the clear sky between the clouds lies on the deck too, so the sky is one continuous
    // surface receding to the horizon instead of a sheet with holes onto infinity (every hole edge mixed two depths in
    // the eyes' matching window and locked onto the cloud's).  Not in water, which keeps v20's sky on the surface.
    if (1 - expf(-tv) < 0.3f && !(SKYP[62] > 0 && !water)) return 0;
    *sep = sepZ(P.z); *u = uu; return 1;
}
static V3 shade_sky1(float x0, float y, int mirror, int mm, float my) {
    V3 I = nrm(V(x0 - XC, y - YH, D));
    int proc = ENV && !ENV_BACK;                         // the panorama lights only: show the procedural sky
    float sp = SKY_SEP > 0 ? SKY_SEP : E;
    if (sp < E - 0.5f && CL_HC > 0 && mm < 0) {          // a cloud on the deck: its canonical point's copy coordinate
        float e = mirror ? I.y : -I.y;
        if (e > 1e-4f) {
            float t = mirror ? (WY - EYEP.y) / maxf(I.y, 1e-6f) + (CL_HC + (WY - EYEP.y)) / e : CL_HC / e;
            CL_UOVR = copyc(add(EYEP, mul(I, t)));
        }
    }
    if (!mirror) { V3 r = sky_dirx(I, 1, proc, 0); CL_UOVR = 1e30f; return r; }
    if (mm >= 0) {                                       // seen in a mirror surface
        Mir mr = mirror_of(mm, my); V3 Nw = mirror_normal(&mr, (x0 - XC) / E, y);
        V3 rd = refl(I, Nw);
        if (my > EYEP.y) { if (rd.y > -0.002f) rd.y = -0.002f; } else { if (rd.y < 0.002f) rd.y = 0.002f; }
        V3 r = mirror_color(&mr, I, Nw, sky_dirx(nrm(rd), 1, proc, 0)); CL_UOVR = 1e30f; return r;
    }
    // seen in the water: the incident ray through the canonical position, reflected off a rippled mirror
    float u = (x0 - XC) / sp;
    V3 Nw = water_normal(u, y);
    V3 rd = refl(I, Nw); if (rd.y > -0.002f) rd.y = -0.002f; rd = nrm(rd);
    V3 r = water_color(I, Nw, sky_dirx(rd, 1, proc, 0)); CL_UOVR = 1e30f; return r;
}
static V3 shade_sky(float x0, float y, int mirror, int mm, float my) {    // blended across the repeat edges so the sky has no seams
    float sp = SKY_SEP > 0 ? SKY_SEP : E;                                // a cloud on the deck repeats at its own separation
    float u = (x0 - XC) / sp, B = (ENV && ENV_BACK) ? ENV_BLEND : BLEND;  // a panorama's slice gets a wider cross-fade
    V3 out = V(0, 0, 0); float ws = 0;
    for (int k = -1; k <= 1; k++) {
        float w = smooth01((0.5f + B - fabsf(u + k)) / (2 * B)); if (w <= 1e-4f) continue;
        out = add(out, mul(shade_sky1(x0 + k * sp, y, mirror, mm, my), w)); ws += w;
    }
    return mul(out, 1.0f / maxf(ws, 1e-6f));
}

static float *FG;
static int FG_NK; static float FG_DS;          // the per-row fog table: nodes every FG_DS of separation
static float *FGK;                             // per step: depth covered, 1 / separation, grid slot and weight in s
static void fog_table(float y, float *slice, float *ft);
static V3 fog_apply(const float *ft, V3 col, float sep, float x);
// one row of samples at picture row y (sub-pixel): find what every sample sees, shade the central repeat, reuse it
static long ST_SHADED, ST_REUSED, ST_MISS;
// Something hidden in the central repeat (behind a nearer object there) is seen in other repeats, and the samples that
// see it are shaded directly.  The first repeat to need such a point shades it; the result is kept under the point's
// place in the central repeat, and every later repeat interpolates from what is kept, as it does from the central repeat.
#define MC_K 8
// An entry is keyed by its point on the canonical copy.  Every sample of one row of samples, in every repeat, sees a
// point of the plane through the eye and that row (the shear leaves the plane alone), so the points kept for one
// surface lie along one curve, and a later sample is interpolated between the two kept points around it on that curve.
typedef struct { V3 c, i, a, n; V3 sv, lp, li, al; float ro, f0, me; } Col;      // colour, and for the denoiser: bounce light, its reflectance, normal; highlight record
static inline Col colmix(Col a, Col b, float t) {
    Col r = {mix3(a.c, b.c, t), mix3(a.i, b.i, t), mix3(a.a, b.a, t), mix3(a.n, b.n, t), mix3(a.sv, b.sv, t), t < 0.5f ? a.lp : b.lp,
             mix3(a.li, b.li, t), mix3(a.al, b.al, t), t < 0.5f ? a.ro : b.ro, a.f0 + (b.f0 - a.f0) * t, a.me + (b.me - a.me) * t};
    if ((a.ro < 0) != (b.ro < 0)) r.ro = -1;
    return r;
}

// HIGHLIGHT DISPARITY.  A diffuse point looks the same to both eyes, a highlight does not: it is a reflection, and its
// two images sit at the depth of the reflected light, behind a convex surface - one of the strongest binocular cues to
// gloss (Blake & Bulthoff 1990; Wendt, Faul & Mausfeld 2008; Templin et al. 2012: highlights identical in both eyes look
// painted on).  Sharing light between twins made every repeat's highlights identical.  Here each sample re-aims the
// sun's and its strongest lamp's highlight at its own eye: repeat m of the canonical point is what an eye m eye-spacings
// to the side sees, so the fused pair gets the true binocular highlight.  Visibility comes from the shaded twin; the
// diffuse light is untouched.  HL_DISP scales the eye shift (1 physical; less: Templin's "microdisparity").
static float HL_DISP = 1.0f;
static void rec_put(Col *c, int surf) {
    if (!surf || REC_RO < 0) { c->ro = -1; return; }
    c->ro = REC_RO; c->f0 = REC_F0; c->me = REC_ME; c->al = REC_AL; c->sv = REC_SV; c->lp = REC_LP; c->li = REC_LI;
}
static inline V3 spec_only(V3 N, V3 Vv, V3 L, float ro, float f0, float me, V3 al) {
    float nl = dot(N, L), nv = dot(N, Vv); if (nl <= 0 || nv <= 0) return V(0, 0, 0);
    V3 Hh = nrm(add(Vv, L)); float nh = maxf(dot(N, Hh), 0), vh = maxf(dot(Vv, Hh), 0);
    float a = maxf(ro * ro, 0.012f), a2 = a * a;
    V3 F = F_sch(mix3(V(f0, f0, f0), al, me), vh);
    return mul(F, D_ggx(nh, a2) * G_sm(nv, nl, a) / (4 * nv * nl + 1e-6f) * nl);
}
static V3 spec_fix(const Samp *s, const Col *c) {
    if (HL_DISP <= 0 || WARP || s->kind != 1 || c->ro < 0 || c->ro > 0.85f) return V(0, 0, 0);
    int hasS = lum(c->sv) > 1e-4f && lum(SUN_C) > 0, hasL = lum(c->li) > 1e-6f;
    if (!hasS && !hasL) return V(0, 0, 0);
    V3 Q = shear(s->P, (float)-s->m); float c0 = copyc(Q);
    V3 N = nrm(c->n), acc = V(0, 0, 0); float ws = 0;
    for (int k = -1; k <= 1; k++) {
        float w = (k == 0) ? pwin(c0) : pwin(c0 + k);
        if (w <= 1e-4f) continue;
        V3 Qk = shear(Q, (float)k);
        float eo = CW ? (s->m * cw_kc(s->prim, Qk) - k) * E * HL_DISP : (s->m - k) * E * HL_DISP;
        V3 Vc = nrm(sub(EYEP, Qk)), Vt = nrm(sub(add(EYEP, V(eo, 0, 0)), Qk));
        if (dot(N, Vc) < 0) continue;
        V3 d = V(0, 0, 0);
        if (hasS) d = add(d, vm(vm(SUN_C, c->sv), sub(spec_only(N, Vt, SUN_D, c->ro, c->f0, c->me, c->al), spec_only(N, Vc, SUN_D, c->ro, c->f0, c->me, c->al))));
        if (hasL) {
            V3 Lk = shear(c->lp, (float)k), Ld = nrm(sub(Lk, Qk));
            d = add(d, vm(c->li, sub(spec_only(N, Vt, Ld, c->ro, c->f0, c->me, c->al), spec_only(N, Vc, Ld, c->ro, c->f0, c->me, c->al))));
        }
        acc = add(acc, mul(d, w)); ws += w;
    }
    if (ws <= 0) return V(0, 0, 0);
    acc = mul(acc, 1.0f / ws);
    // never take away more than is there
    V3 lo = mul(c->c, -0.95f);
    return V(maxf(acc.x, lo.x), maxf(acc.y, lo.y), maxf(acc.z, lo.z));
}
void st_highlights(float k) { HL_DISP = k; }
typedef struct { V3 Q, n; int obj, kind, mm; float my; Col col; } MEnt;
static V3 samp_point(const Samp *s) { return shear(s->kind == 2 ? s->R : s->P, (float)-s->m); }
static V3 samp_normal(const Samp *s) {     // the canonical face normal a sample sees (kept entries only match the same face)
    if (s->kind == 4) return V(0, -1, 0);
    int p = s->kind == 2 ? s->rprim : s->prim, cp = s->kind == 2 ? s->rcopy : s->copy;
    if (p < NTRI) { const float *T = TV + p * 9; return nrm(cross(V(T[3], T[4], T[5]), V(T[6], T[7], T[8]))); }
    if (imp_of(p) >= 0) return s->kind == 2 ? oct_dec(s->ru, s->rv) : oct_dec(s->u, s->v);
    const float *Sp = SPH + (p - NTRI) * 4;
    return nrm(sub(shear(s->kind == 2 ? s->R : s->P, (float)-cp), V(Sp[0], Sp[1], Sp[2])));
}
static int mc_find(const MEnt *MC, const unsigned char *MN, int N, int OSX, const Samp *s, Col *out) {
    int b = (int)floorf(s->x0 * OSX);
    V3 Q = samp_point(s), n = samp_normal(s);
    float f = (D + maxf(Q.z, 0)) / (D * OSX);          // one subsample across, in world units, at this depth
    const MEnt *A = 0, *B = 0; float da = 1e30f, db = 1e30f;
    for (int bb = b - 1; bb <= b + 1; bb++) {
        if (bb < 0 || bb >= N) continue;
        for (int q = 0; q < MN[bb]; q++) {
            const MEnt *e = &MC[(size_t)bb * MC_K + q];
            if (e->kind != s->kind || e->obj != s->obj || dot(e->n, n) < 0.8f || e->mm != s->mm || fabsf(e->my - s->my) >= 0.5f) continue;
            V3 dq = sub(e->Q, Q); float d2 = dot(dq, dq);
            if (d2 < da) { B = A; db = da; A = e; da = d2; } else if (d2 < db) { B = e; db = d2; }
        }
    }
    if (!A || da > 4 * f * f) return 0;
    if (da < 0.09f * f * f) { *out = A->col; return 1; }                 // practically the same point
    if (!B) return 0;
    V3 ab = sub(B->Q, A->Q); float L2 = dot(ab, ab);
    if (L2 > 6.25f * f * f || L2 < 1e-12f) return 0;                   // the two kept points must be neighbours
    float t = clampf(dot(sub(Q, A->Q), ab) / L2, 0, 1);
    V3 off = sub(Q, add(A->Q, mul(ab, t)));
    if (dot(off, off) > 0.25f * f * f) return 0;                         // and the sample must lie between them
    *out = colmix(A->col, B->col, t); return 1;
}
static void mc_put(MEnt *MC, unsigned char *MN, int N, int OSX, const Samp *s, Col col) {
    int b = (int)floorf(s->x0 * OSX); if (b < 0 || b >= N || MN[b] >= MC_K) return;
    MEnt *e = &MC[(size_t)b * MC_K + MN[b]++];
    e->Q = samp_point(s); e->n = samp_normal(s); e->obj = s->obj; e->kind = s->kind; e->mm = s->mm; e->my = s->my; e->col = col;
}
static long ST_CACHED;
static int AA_EDGE;                 // edge anti-aliasing: 0 off, 2 or 4 times the samples across edges
// what the eye sees at picture point (x, y): the sky, a surface, or what a mirror shows (at the depth of its image)
static __thread int PH_DEPTH;           // v29: tracing what lies behind a phantom
static void eye_sample_from(float x, float y, Samp *s, float tmin, int sheer) {
    V3 d = nrm(V(x - XC, y - YH, D));
    s->kind = 0; s->obj = -1; s->m = 0; s->mm = -1; s->my = WY; s->al = 0; s->tf = 0; s->ps = 0;
    float tw = 1e30f;
    if (WATER && d.y > 1e-6f) tw = (WY - EYEP.y) / d.y;
    SHEER_HIT = sheer; PH_EYE = PHANTOM && !PH_DEPTH;
    Hit h; int hit = eye_trace(EYEP, d, tmin, minf(1e9f, tw), 0, &h);    // nothing beyond the water counts
    SHEER_HIT = 0; PH_EYE = 0;
    if (hit && PHANTOM && !PH_DEPTH && h.t < tw && mat_phantom(h.prim) > 0) {
        // v29 PHANTOM.  Its point P in repeat m is the canonical point Q = T^-m P.  The pixel takes what the central
        // repeat's line of sight through Q meets BEHIND Q (a function of Q alone, so every twin of P agrees) and keeps P's
        // separation: the phantom repeats at its own depth but is drawn in the scene's own light and texture.  On the
        // central repeat it is exactly the picture without it; repeat m shows the background shifted by m times the
        // difference of the two separations, which a fine irregular texture hides (the random-dot stereogram's trick,
        // in a lit scene; a starry sky is the purest host).
        V3 P = add(EYEP, mul(d, h.t)); int m = (int)floorf(copyc(P) + 0.5f);
        V3 Q = shear(P, (float)-m); float tq = len(sub(Q, EYEP));
        PH_DEPTH = 1; eye_sample_from(projx(Q), y, s, tq * 1.00002f + 1e-3f, sheer); PH_DEPTH = 0;
        s->ps = maxf(s->sep, 1e-3f); s->sep = sepZ(P.z);      // light, fog and sky by what it shows; depth its own
        return;
    }
    if (hit && sheer && h.t < tw && mat_sheer(h.prim) > 0) {
        V3 Pc = shear(add(EYEP, mul(d, h.t)), (float)-h.copy), n;
        if (h.prim < NTRI) { const float *T = TV + h.prim * 9; n = nrm(cross(V(T[3], T[4], T[5]), V(T[6], T[7], T[8]))); }
        else if (imp_of(h.prim) >= 0) n = oct_dec(h.u, h.v);
        else { const float *Sp = (SPHV ? SPHV : SPH) + (h.prim - NTRI) * 4; n = nrm(sub(Pc, V(Sp[0], Sp[1], Sp[2]))); }
        s->al = sheer_open(h.prim, h.u, h.v, dot(shearN(n, (float)h.copy), d)); s->tf = h.t;
    }
    int hm = hit ? ((h.prim < NTRI) ? TM[h.prim] : SM[h.prim - NTRI]) : -1;
    if (hit && h.t < tw && (int)MAT[hm * MS + 6] == 3 && fabsf(d.y) > 1e-6f) {
        // a mirror surface: what it reflects, at the depth of its mirror image
        V3 Pv = add(EYEP, mul(d, h.t));
        V3 P = model_point(h.prim, &h.u, &h.v, h.copy, Pv); float sg = P.y > EYEP.y ? -1.0f : 1.0f;
        s->P = P; s->mm = hm; s->my = P.y;
        V3 rd = V(d.x, -d.y, d.z);
        Hit h2;
        // (CW: the mirror image the eyes follow is the visible world's; shade_mirror lights it as the modelled world)
        if (CW) { P = Pv; s->my = Pv.y; }
        if (CW ? eye_trace(add(P, V(0, sg * eps_at(P), 0)), rd, 0, 1e9f, 0, &h2) : world_trace(add(P, V(0, sg * eps_at(P), 0)), rd, 0, 1e9f, 0, &h2)) {
            V3 R = add(P, mul(rd, h2.t));
            s->kind = 2; s->rprim = h2.prim; s->rcopy = h2.copy; s->ru = h2.u; s->rv = h2.v; s->R = R;
            s->obj = (h2.prim < NTRI) ? TO[h2.prim] : SO[h2.prim - NTRI];
            s->m = (int)floorf(copyc(R) + 0.5f);
            s->sep = sepZ(R.z);
            s->x0 = projx(shear(R, (float)-s->m));
        } else { s->kind = 3; s->sep = E; s->x0 = wrapx(x, E); s->v = 0; }
    } else if (hit && h.t < tw) {
        V3 P = add(EYEP, mul(d, h.t));                  // what the eyes see (two worlds: the edited depth)
        s->P = model_point(h.prim, &h.u, &h.v, h.copy, P);  // what is lit (two worlds: the modelled point)
        s->kind = 1; s->prim = h.prim; s->copy = h.copy; s->u = h.u; s->v = h.v;
        s->obj = (h.prim < NTRI) ? TO[h.prim] : SO[h.prim - NTRI];
        s->m = (int)floorf(copyc(P) + 0.5f);
        s->sep = sepZ(P.z);
        s->x0 = projx(shear(P, (float)-s->m));
    } else if (tw < 1e29f) {
        V3 Pw = add(EYEP, mul(d, tw)); s->P = Pw;
        if (wsurf_at(Pw, s)) return;                     // a floating piece, at the surface's own depth
        V3 rd = V(d.x, -d.y, d.z);
        Hit h2;
        if (CW ? eye_trace(add(Pw, V(0, -eps_at(Pw), 0)), rd, 0, 1e9f, 0, &h2) : world_trace(add(Pw, V(0, -eps_at(Pw), 0)), rd, 0, 1e9f, 0, &h2)) {
            V3 R = add(Pw, mul(rd, h2.t));
            s->kind = 2; s->rprim = h2.prim; s->rcopy = h2.copy; s->ru = h2.u; s->rv = h2.v; s->R = R;
            s->obj = (h2.prim < NTRI) ? TO[h2.prim] : SO[h2.prim - NTRI];
            s->m = (int)floorf(copyc(R) + 0.5f);
            s->sep = sepZ(R.z);
            s->x0 = projx(shear(R, (float)-s->m));
        } else {
            float sp, uu; s->kind = 3; s->v = 0;
            if (cloud_on_deck(d, 1, tw, &sp, &uu)) { s->sep = sp; s->x0 = wrapx(x, sp); }
            else if (WP[37] > 0) {
                // clear sky seen in rippled water: a ripple is a tiny curved mirror, and the sky it shows sits within
                // half its radius of the surface (Blake & Buelthoff 1990), so the ripple pattern on the sky's reflection
                // is a texture ON the surface - shown at the surface's depth, the lake reads as a plane running back
                // (its light keeps the haze of the whole reflected path: s->v)
                float sw = sepZ(Pw.z); s->sep = sw; s->x0 = wrapx(x, sw); s->v = E;
            }
            else { s->sep = E; s->x0 = wrapx(x, E); }
        }
    } else {
        float sp, uu; s->kind = 0;
        if (cloud_on_deck(d, 0, 0, &sp, &uu)) { s->sep = sp; s->x0 = wrapx(x, sp); }
        else { s->sep = E; s->x0 = wrapx(x, E); }
    }
}
static void eye_sample(float x, float y, Samp *s) { eye_sample_from(x, y, s, 0, 1); }
// what lies behind a sheer sample (its own kind, depth and repeat); kind 255: nothing (the sample is not sheer)
static void behind_sample(float x, float y, const Samp *s, Samp *b) {
    if (s->al <= 0) { b->kind = 255; b->al = 0; return; }
    eye_sample_from(x, y, b, s->tf * 1.0001f + 0.05f, 0);
}
static inline float samp_sep(const Samp *s, const Samp *b) { return (s->al > 0.5f && b->kind != 255) ? b->sep : s->sep; }
// the shading normal a sample sees, on the canonical copy (smooth across a smooth mesh, split at its creases)
static V3 samp_snormal(const Samp *s) {
    if (s->kind == 4) return V(0, -1, 0);
    int k2 = s->kind == 2, p = k2 ? s->rprim : s->prim; float u = k2 ? s->ru : s->u, v = k2 ? s->rv : s->v;
    if (p < NTRI) { const float *N = TN + p * 9; float w = 1 - u - v; return nrm(V(w * N[0] + u * N[3] + v * N[6], w * N[1] + u * N[4] + v * N[7], w * N[2] + u * N[5] + v * N[8])); }
    if (imp_of(p) >= 0) return oct_dec(u, v);
    const float *Sp = SPH + (p - NTRI) * 4;
    return nrm(sub(shear(k2 ? s->R : s->P, (float)-(k2 ? s->rcopy : s->copy)), V(Sp[0], Sp[1], Sp[2])));
}
// may a sample take its light from central sample a?  The same thing, at the same depth, facing the same way (a box's
// two faces meeting at an edge are one object at one depth: without the facing, a thin lit face took its dark
// neighbour's light in every repeat but the central one)
static inline int same_surf(const Samp *a, const Samp *s) {
    return a->kind == s->kind && a->obj == s->obj && a->m == 0 && fabsf(a->sep - s->sep) < TOL && a->mm == s->mm && fabsf(a->my - s->my) < 0.5f
           && dot(samp_snormal(a), samp_snormal(s)) > 0.95f;
}
// a sample's light: from the central repeat's samples of this row (the lattice S, i / OSX), from what other repeats kept
// (MC), or shaded where it stands (and kept).  Returns 0 looked up, 1 kept, 2 shaded.
static inline int samp_lustre(const Samp *s) {          // v24: sees a lustre object or material (kept out of the soft lock)
    if (OVARY && s->obj >= 0 && s->obj < NOBJ_P && (OVARY[s->obj] & 4)) return 1;
    if (MDRIFT && (s->kind == 1 || s->kind == 2)) {
        int p = s->kind == 2 ? s->rprim : s->prim, di = mat_drift(p < NTRI ? TM[p] : SM[p - NTRI]);
        return di >= 0 && DRL[(size_t)di * (DCONST + DNU * DCH) + 7] > 0;
    }
    return 0;
}
static inline int samp_varies(const Samp *s) {
    if (OVARY && s->obj >= 0 && s->obj < NOBJ_P && (OVARY[s->obj] & 2)) return 1;
    if (NIMP && s->kind == 1 && imp_morphs(imp_of(s->prim))) return 1;     // v28: a morphing implicit differs per copy
    if (MDRIFT && (s->kind == 1 || s->kind == 2)) { int p = s->kind == 2 ? s->rprim : s->prim; return mat_drift(p < NTRI ? TM[p] : SM[p - NTRI]) >= 0; }
    return 0;
}
// v27 TRUE OPTICS.  Repeat m of a canonical point is, exactly, what an eye m eye-spacings to the side sees of it
// (T^-m takes the eye to EYE + m E and the copy to the canonical thing).  For light that does not depend on the eye
// that changes nothing, which is why twins could share it.  A mirror, a lens or a polished metal is nothing but
// eye-dependent: shaded once and shared, its reflection is pasted on the surface.  With optics on, every repeat of such
// a surface is path traced from its own eye.  The fused pair of neighbouring repeats is then a true stereo pair of the
// canonical thing: a reflection sits at the depth of its virtual image, a glass ball holds the inverted world at its
// real image, and sparkle differs between the eyes as it does on real glitter.
static inline int samp_optic(const Samp *s) {
    if (!OPTICS || !OPTW || s->kind != 1) return 0;
    int p = s->prim, mi = p < NTRI ? TM[p] : SM[p - NTRI];
    const float *M = MAT + (size_t)mi * MS; int type = (int)M[6];
    if (M[41] > 0) return 1;                                     // asked for by the material
    if (M[41] < 0) return 0;                                     // refused by the material
    if (type == 1) return 1;                                     // glass
    if (M[42] > 0 || M[43] > 0) return 1;                        // thin film, glitter: their colour and sparkle belong to the eye
    return type == 0 && M[3] < 0.35f && (M[4] > 0.5f || OPTICS >= 2);    // polished metal (2: every traced gloss)
}
static __thread const Samp *LB_S; static __thread const Col *LB_C;     // the row's behind-the-veil lattice (or none)
static int sample_light(const Samp *s, const Samp *S, const Col *C, int N, int OSX, float y, uint32_t rowseed, MEnt *MC, unsigned char *MN, Col *out) {
    if (samp_optic(s)) {
        Rng rng = {hash32(rowseed ^ (uint32_t)((int)floorf(s->x0 * OSX) * 2654435761u))};
        VOFF = (OPRES || PERCOPY || samp_varies(s)) ? s->m : 0;
        out->c = shade_surface(s, &rng);
        VOFF = 0;
        out->i = AUX_IND; out->a = AUX_ALB; out->n = AUX_N; out->ro = -1;      // its highlights are already its own eye's
        return 2;
    }
    if (PERCOPY || samp_varies(s)) {                   // v23: its look differs per copy: shade it here
        Rng rng = {hash32(rowseed ^ (uint32_t)((int)floorf(s->x0 * OSX) * 2654435761u))};
        VOFF = s->m;
        out->c = (s->kind == 1) ? shade_surface(s, &rng) : s->kind == 4 ? shade_wsurf(s, &rng) : shade_mirror(s, y, &rng);
        VOFF = 0;
        out->i = AUX_IND; out->a = AUX_ALB; out->n = AUX_N; rec_put(out, s->kind == 1);
        return 2;
    }
    float xs = s->x0 * OSX - 0.5f; int j = (int)floorf(xs); float f = xs - j;
    int ok0 = j >= 0 && j < N && same_surf(&S[j], s), ok1 = j + 1 >= 0 && j + 1 < N && same_surf(&S[j + 1], s);
    if (ok0 && ok1) { *out = colmix(C[j], C[j + 1], f); return 0; }
    if (ok0 && f < 0.5f) { *out = C[j]; return 0; }
    if (ok1 && f >= 0.5f) { *out = C[j + 1]; return 0; }
    if (LB_S) {                                        // sheer: what the central repeat sees behind its veils
        ok0 = j >= 0 && j < N && LB_S[j].kind != 255 && same_surf(&LB_S[j], s); ok1 = j + 1 < N && j + 1 >= 0 && LB_S[j + 1].kind != 255 && same_surf(&LB_S[j + 1], s);
        if (ok0 && ok1) { *out = colmix(LB_C[j], LB_C[j + 1], f); return 0; }
        if (ok0 && f < 0.5f) { *out = LB_C[j]; return 0; }
        if (ok1 && f >= 0.5f) { *out = LB_C[j + 1]; return 0; }
    }
    if (mc_find(MC, MN, N, OSX, s, out)) return 1;
    Rng rng = {hash32(rowseed ^ (uint32_t)((int)floorf(s->x0 * OSX) * 2654435761u))};
    VOFF = OPRES ? s->m : 0;
    out->c = (s->kind == 1) ? shade_surface(s, &rng) : s->kind == 4 ? shade_wsurf(s, &rng) : shade_mirror(s, y, &rng);
    VOFF = 0;
    out->i = AUX_IND; out->a = AUX_ALB; out->n = AUX_N; rec_put(out, s->kind == 1);
    mc_put(MC, MN, N, OSX, s, *out);
    return 2;
}
// v22: an edge anti-aliasing sample borrows its light from the regular samples beside it in the same row, when they
// see the same surface in the same repeat (same thing, depth, facing): the light changes little over a fraction of a
// pixel, and every repeat borrows alike.  Only where neither neighbour matches is it looked up or shaded as before.
// (v21 shaded every such sample whose twin the central repeat did not see: in foliage that was 45% of the render time.)
static inline int same_here(const Samp *a, const Samp *s) {
    return a->kind == s->kind && a->obj == s->obj && a->m == s->m && fabsf(a->sep - s->sep) < TOL && a->mm == s->mm && fabsf(a->my - s->my) < 0.5f
           && (s->kind == 4 || dot(samp_snormal(a), samp_snormal(s)) > 0.95f);
}
static int borrow_light(const Samp *s, const Samp *S, const Col *C, int N, int OSX, float xx, Col *out) {
    float xs = xx * OSX - 0.5f; int j = (int)floorf(xs); float f = xs - j;
    int ok0 = j >= 0 && j < N && same_here(&S[j], s), ok1 = j + 1 >= 0 && j + 1 < N && same_here(&S[j + 1], s);
    if (ok0 && ok1) { *out = colmix(C[j], C[j + 1], f); return 1; }
    if (ok0) { *out = C[j]; return 1; }
    if (ok1) { *out = C[j + 1]; return 1; }
    return 0;
}
static int AA_BORROW = 1;
void st_aa_borrow(int on) { AA_BORROW = on; }
static inline void fog_col(const float *FT, const Samp *s, float x, Col *c) {
    float fx = FOGP[19] > 0 ? s->x0 : x, fs = (s->kind == 3 && s->v > 0) ? s->v : s->ps > 0 ? s->ps : s->sep;
    V3 z = fog_apply(FT, V(0, 0, 0), fs, fx);
    float T = fog_apply(FT, V(1, 1, 1), fs, fx).x - z.x;           // the fog's transmittance in front of the sample
    c->c = fog_apply(FT, c->c, fs, fx); c->i = mul(c->i, T); c->a = mul(c->a, T);
}
// one row of samples at picture row y (sub-pixel): find what every sample sees, shade the central repeat, reuse it.
// EDGE ANTI-ALIASING (aa = 2 or 4): a pixel whose samples see different things (a depth or object edge) gets aa times
// as many samples across, on a finer lattice that holds the regular samples; the new samples take their light the same
// way (from the central repeat, by twin), so every repeat's edges are smoothed alike.  For such pixels ec[x] holds the
// sum of the samples' light scaled to OSX samples and es[x] the same for the separation; edge[x] marks them.
static inline Col colblend(Col a, Col b, float t) {    // sheer: the veil's light and what is seen through it
    Col r = a; r.c = mix3(a.c, b.c, t); r.i = mix3(a.i, b.i, t); r.a = mix3(a.a, b.a, t); r.n = mix3(a.n, b.n, t); return r;
}
static inline void shade_here(const Samp *s, float y, int OSX, uint32_t rowseed, Col *c) {     // pass 1 for one sample
    if (s->kind == 0 || s->kind == 3) { SKY_SEP = s->ps > 0 ? s->ps : s->sep; Col c0 = {shade_sky(s->x0, y, s->kind == 3, s->mm, s->my), {0, 0, 0}, {0, 0, 0}, {0, 0, 0}}; SKY_SEP = 0; *c = c0; return; }
    Rng rng = {hash32(rowseed ^ (uint32_t)((int)floorf(s->x0 * OSX) * 2654435761u))};
    c->c = (s->kind == 1) ? shade_surface(s, &rng) : s->kind == 4 ? shade_wsurf(s, &rng) : shade_mirror(s, y, &rng);
    c->i = AUX_IND; c->a = AUX_ALB; c->n = AUX_N; rec_put(c, s->kind == 1 && !samp_optic(s));
}
static void do_row(float y, int OSX, Samp *S, Col *C, float *SEP, uint32_t rowseed, const float *FT, MEnt *MC, unsigned char *MN,
                   int aa, unsigned char *edge, Col *ec, float *es, Samp *B, Col *CB) {
    int N = W * OSX, nsheer = 0;
    for (int i = 0; i < N; i++) {
        float x = (i + 0.5f) / OSX;
        eye_sample(x, y, &S[i]);
        behind_sample(x, y, &S[i], &B[i]); nsheer += B[i].kind != 255;
        SEP[i] = samp_sep(&S[i], &B[i]);
    }
    LB_S = nsheer ? B : 0; LB_C = nsheer ? CB : 0;
    long nsh = 0, nre = 0, nmi = 0, nca = 0;
    if (N > 0) memset(MN, 0, (size_t)N);
    // pass 1: the central repeat (and the sky, which is cheap)
    for (int i = 0; i < N; i++) {
        Samp *s = &S[i];
        if (s->kind == 0 || s->kind == 3) { SKY_SEP = s->ps > 0 ? s->ps : s->sep; Col c0 = {shade_sky(s->x0, y, s->kind == 3, s->mm, s->my), {0, 0, 0}, {0, 0, 0}, {0, 0, 0}}; SKY_SEP = 0; C[i] = c0; continue; }
        if (s->m != 0) continue;
        Rng rng = {hash32(rowseed ^ (uint32_t)((int)floorf(s->x0 * OSX) * 2654435761u))};
        C[i].c = (s->kind == 1) ? shade_surface(s, &rng) : s->kind == 4 ? shade_wsurf(s, &rng) : shade_mirror(s, y, &rng);
        C[i].i = AUX_IND; C[i].a = AUX_ALB; C[i].n = AUX_N; rec_put(&C[i], s->kind == 1 && !samp_optic(s));
        nsh++;
    }
    if (nsheer) for (int i = 0; i < N; i++) {
        Samp *b = &B[i];
        if (b->kind == 255 || !(b->kind == 0 || b->kind == 3 || b->m == 0)) continue;
        shade_here(b, y, OSX, rowseed, &CB[i]); nsh++;
    }
    // pass 2: every other repeat looks its light up in the central one
    for (int i = 0; i < N; i++) {
        Samp *s = &S[i];
        if (s->kind == 0 || s->kind == 3 || s->m == 0) continue;
        int r = sample_light(s, S, C, N, OSX, y, rowseed, MC, MN, &C[i]);
        if (r == 0) nre++; else if (r == 1) nca++; else nmi++;
    }
    if (nsheer) for (int i = 0; i < N; i++) {
        Samp *b = &B[i];
        if (b->kind == 255 || b->kind == 0 || b->kind == 3 || b->m == 0) continue;
        int r = sample_light(b, S, C, N, OSX, y, rowseed, MC, MN, &CB[i]);
        if (r == 0) nre++; else if (r == 1) nca++; else nmi++;
    }
    // highlight disparity: each sample's own highlights (kept apart until the edge samples have read the shared light)
    V3 *K = HL_DISP > 0 ? malloc(sizeof(V3) * (size_t)N) : 0;
    if (K) for (int i = 0; i < N; i++) K[i] = spec_fix(&S[i], &C[i]);
    V3 *KB = (K && nsheer) ? malloc(sizeof(V3) * (size_t)N) : 0;
    if (KB) for (int i = 0; i < N; i++) KB[i] = B[i].kind == 255 ? V(0, 0, 0) : spec_fix(&B[i], &CB[i]);
    // edges: more samples where a pixel's samples (or its neighbours' nearest ones) see different things
    if (aa > 0) {
        int M = OSX * (aa + 1);
        for (int x = 0; x < W; x++) {
            edge[x] = 0;
            int i0 = x * OSX - 1, i1 = x * OSX + OSX;
            if (i0 < 0) i0 = 0; if (i1 > N - 1) i1 = N - 1;
            for (int i = i0; i < i1 && !edge[x]; i++) {
                const Samp *a_ = &S[i], *b_ = &S[i + 1];
                if (a_->kind != b_->kind || a_->obj != b_->obj || a_->mm != b_->mm || fabsf(a_->sep - b_->sep) > 0.5f) edge[x] = 1;
                else if ((a_->kind == 1 || a_->kind == 2) && dot(samp_normal(a_), samp_normal(b_)) < 0.95f) edge[x] = 1;   // a crease
                else if (nsheer && (B[i].kind != B[i + 1].kind || (B[i].kind != 255 && (B[i].obj != B[i + 1].obj || fabsf(B[i].sep - B[i + 1].sep) > 0.5f)))) edge[x] = 1;
            }
            if (!edge[x]) continue;
            Col sum = {V(0, 0, 0), V(0, 0, 0), V(0, 0, 0), V(0, 0, 0)}; float ssum = 0;
            for (int q = 0; q < M; q++) {
                float xx = x + (q + 0.5f) / M;
                Col c; Samp se; const Samp *sp;
                if (q % (aa + 1) == aa / 2) {                    // a regular sample (its fog is added to the row below)
                    int i = x * OSX + q / (aa + 1); c = C[i]; sp = &S[i];
                    if (K) c.c = add(c.c, K[i]);
                    if (FT) fog_col(FT, sp, (i + 0.5f) / OSX, &c);
                    if (nsheer && B[i].kind != 255) {
                        Col cb = CB[i]; if (KB) cb.c = add(cb.c, KB[i]);
                        if (FT) fog_col(FT, &B[i], (i + 0.5f) / OSX, &cb);
                        c = colblend(c, cb, S[i].al);
                    }
                    sum.c = add(sum.c, c.c); sum.i = add(sum.i, c.i); sum.a = add(sum.a, c.a); sum.n = add(sum.n, c.n); ssum += samp_sep(&S[i], &B[i]);
                    continue;
                }
                else {
                    eye_sample(xx, y, &se); sp = &se;
                    if (se.kind == 0 || se.kind == 3) { SKY_SEP = se.ps > 0 ? se.ps : se.sep; Col c0 = {shade_sky(se.x0, y, se.kind == 3, se.mm, se.my), {0, 0, 0}, {0, 0, 0}, {0, 0, 0}}; SKY_SEP = 0; c = c0; }
                    else {
                        if (!(AA_BORROW && borrow_light(&se, S, C, N, OSX, xx, &c))) { int r = sample_light(&se, S, C, N, OSX, y, rowseed, MC, MN, &c); if (r == 2) nmi++; }
                        if (K) c.c = add(c.c, spec_fix(&se, &c));
                    }
                    if (FT) fog_col(FT, &se, xx, &c);
                    if (se.al > 0) {                             // sheer: and what is seen through it
                        Samp be; Col cb; behind_sample(xx, y, &se, &be);
                        if (be.kind == 0 || be.kind == 3) { SKY_SEP = be.ps > 0 ? be.ps : be.sep; Col c0 = {shade_sky(be.x0, y, be.kind == 3, be.mm, be.my), {0, 0, 0}, {0, 0, 0}, {0, 0, 0}}; SKY_SEP = 0; cb = c0; }
                        else {
                            if (!(AA_BORROW && borrow_light(&be, S, C, N, OSX, xx, &cb))) { int r = sample_light(&be, S, C, N, OSX, y, rowseed, MC, MN, &cb); if (r == 2) nmi++; }
                            if (K) cb.c = add(cb.c, spec_fix(&be, &cb));
                        }
                        if (FT) fog_col(FT, &be, xx, &cb);
                        c = colblend(c, cb, se.al);
                        sum.c = add(sum.c, c.c); sum.i = add(sum.i, c.i); sum.a = add(sum.a, c.a); sum.n = add(sum.n, c.n); ssum += samp_sep(&se, &be);
                        continue;
                    }
                }
                sum.c = add(sum.c, c.c); sum.i = add(sum.i, c.i); sum.a = add(sum.a, c.a); sum.n = add(sum.n, c.n); ssum += sp->sep;
            }
            float k = (float)OSX / M;
            ec[x].c = mul(sum.c, k); ec[x].i = mul(sum.i, k); ec[x].a = mul(sum.a, k); ec[x].n = mul(sum.n, k); es[x] = ssum * k;
        }
    }
    // fog in front of each sample, up to its own depth: along its own line of sight, or (FOGP[19]) along the line of
    // sight to its twin in the central repeat, which gives every repeat the same fog
    if (K) { for (int i = 0; i < N; i++) C[i].c = add(C[i].c, K[i]); free(K); }
    if (FT) for (int i = 0; i < N; i++) fog_col(FT, &S[i], (i + 0.5f) / OSX, &C[i]);
    if (nsheer) {
        for (int i = 0; i < N; i++) {
            if (B[i].kind == 255) continue;
            Col cb = CB[i]; if (KB) cb.c = add(cb.c, KB[i]);
            if (FT) fog_col(FT, &B[i], (i + 0.5f) / OSX, &cb);
            C[i] = colblend(C[i], cb, S[i].al);
        }
    }
    free(KB); LB_S = 0; LB_C = 0;
    #pragma omp atomic
    ST_SHADED += nsh;
    #pragma omp atomic
    ST_REUSED += nre;
    #pragma omp atomic
    ST_MISS += nmi;
    #pragma omp atomic
    ST_CACHED += nca;
}

// ------------------------------------------------------------------------------------------------------------------
// participating medium: low mist over the water plus haze, in lumps laid out per repeat
static float fog_density(V3 p) {
    // a height fog with soft lumps; the lumps live in each repeat's own frame (periodic in the copy coordinate)
    float hgt = WY - p.y;                                 // height above the water
    float haze = FOGP[14] > 0 ? FOGP[2] * expf(-maxf(hgt, 0) / FOGP[14]) : FOGP[2];
    float base = FOGP[0] * expf(-maxf(hgt, 0) / FOGP[1]) + haze;
    float c = copyc(p);
    float n = fbmp(c * FOGP[4], p.y / FOGP[3], p.z / FOGP[3], (int)FOGP[4], 4) * 0.5f + 0.5f;
    float lump = sstep(FOGP[5], FOGP[5] + 0.35f, n);
    float fade = FOGP[13] > 0 ? 1 - sstep(FOGP[12], FOGP[13], p.z) : 1;     // the air thins out into the sky
    return base * (FOGP[6] + (1 - FOGP[6]) * lump) * fade;
}
// ------------------------------------------------------------------------------------------------------------------
// VOLUMES: shaped, noisy pockets of medium - fog banks, cloud banks, mist pockets, glowing magical mist - placed in the
// canonical repeat and repeated like everything else (their density is periodic in the copy coordinate).  Per volume
// (VS floats): 0 shape (0 ellipsoid, 1 box), 1-3 centre, 4-6 half-size (engine units), 7 extinction per engine unit,
// 8 noise 0..1 (0 a smooth blob, 1 billowing), 9 band: noise cells per repeat (>0: the volume runs across the whole
// repeat, shaped in height and depth only), 10 edge softness 0..1, 11-13 scattering colour (albedo), 14-16 emission
// (radiance per unit extinction), 17 seed, 19 noise feature size (engine units).
#define MAXVOL 64
#define VS 24
static int FG_ON_ = 0;
static float VOLP[MAXVOL * VS];
void st_volumes(int n, const float *p) {
    NVOL = n < MAXVOL ? (n > 0 ? n : 0) : MAXVOL;
    if (NVOL) memcpy(VOLP, p, sizeof(float) * VS * NVOL);
}
static float vol_one(const float *Vp, V3 P) {
    V3 C = V(Vp[1], Vp[2], Vp[3]);
    float soft = maxf(Vp[10], 0.02f), sc = maxf(Vp[19], 1e-3f), amt = Vp[8];
    int box = (int)Vp[0] == 1;
    if (Vp[9] > 0) {                                     // a band across the repeat
        float dy = (P.y - C.y) / Vp[5], dz = (P.z - C.z) / Vp[6];
        float q = box ? maxf(fabsf(dy), fabsf(dz)) : sqrtf(dy * dy + dz * dz);
        if (q >= 1) return 0;
        float base = 1 - sstep(1 - soft, 1, q);
        int per = (int)Vp[9];
        float c = copyc(P);
        // lumps at the feature size, then wisps three times finer eating into the edges (soft, torn, never a ruled line)
        float n = fbmp(c * per + Vp[17], P.y / sc, P.z / sc, per, 4) * 0.5f + 0.5f;
        float m = (1 - amt) + amt * sstep(0.25f, 0.75f, n);
        float d = base * m;
        if (amt > 0) {
            float n2 = fbmp(c * per * 3 + Vp[17] + 11.3f, P.y * 3 / sc, P.z * 3 / sc, per * 3, 3) * 0.5f + 0.5f;
            d -= amt * 0.9f * (1 - base) * (1 - n2) + amt * 0.25f * (1 - n2) * (1 - n);
        }
        return Vp[7] * clampf(d * (1 + 0.5f * amt), 0, 1);
    }
    float c0 = copyc(P) - copyc(C); int k0 = (int)floorf(c0 + 0.5f);
    float dens = 0;
    for (int k = k0 - 1; k <= k0 + 1; k++) {
        V3 Q = shear(P, (float)-k);                       // P moved into the volume's own repeat
        float dx = (Q.x - C.x) / Vp[4], dy = (Q.y - C.y) / Vp[5], dz = (Q.z - C.z) / Vp[6];
        float q = box ? maxf(fabsf(dx), maxf(fabsf(dy), fabsf(dz))) : sqrtf(dx * dx + dy * dy + dz * dz);
        if (q >= 1) continue;
        float base = 1 - sstep(1 - soft, 1, q);
        float n = fbmp((Q.x - C.x) / sc + 37.0f + Vp[17], (Q.y - C.y) / sc, (Q.z - C.z) / sc, 4096, 4) * 0.5f + 0.5f;
        float m = (1 - amt) + amt * sstep(0.25f, 0.75f, n);
        float d = base * m;
        if (amt > 0) {
            float n2 = fbmp((Q.x - C.x) * 3 / sc + 91.0f + Vp[17], (Q.y - C.y) * 3 / sc, (Q.z - C.z) * 3 / sc, 4096, 3) * 0.5f + 0.5f;
            d -= amt * 0.9f * (1 - base) * (1 - n2) + amt * 0.25f * (1 - n2) * (1 - n);
        }
        dens += Vp[7] * clampf(d * (1 + 0.5f * amt), 0, 1);
    }
    return dens;
}
static float vols_at(V3 P) { float d = 0; for (int i = 0; i < NVOL; i++) d += vol_one(VOLP + i * VS, P); return d; }
static float fog_density(V3 p);
// the whole medium at P: extinction, scattering (per channel) and emission, per engine unit
static void medium_at(V3 P, float *sig, V3 *scat, V3 *emis) {
    float rb = FG_ON_ ? fog_density(P) * FOGP[9] : 0;
    float s = rb; V3 sc = V(rb * FOGP[10], rb * FOGP[10], rb * FOGP[10]), em = V(0, 0, 0);
    for (int i = 0; i < NVOL; i++) {
        const float *Vp = VOLP + i * VS;
        float d = vol_one(Vp, P); if (d <= 0) continue;
        s += d; sc = add(sc, mul(V(Vp[11], Vp[12], Vp[13]), d)); em = add(em, mul(V(Vp[14], Vp[15], Vp[16]), d));
    }
    *sig = s; *scat = sc; *emis = em;
}
static float medium_sig(V3 P) { return (FG_ON_ ? fog_density(P) * FOGP[9] : 0) + vols_at(P); }
// optical depth of the shaped volumes along a ray, marched only where the ray is inside a volume's height and depth range
static float vol_tau(V3 o, V3 d, float L) {
    float tau = 0;
    for (int i = 0; i < NVOL; i++) {
        const float *Vp = VOLP + i * VS;
        float t0 = 0, t1 = L;
        // the slab in y and in z that holds the volume (all its copies share them)
        float lo[2] = {Vp[2] - Vp[5], Vp[3] - Vp[6]}, hi[2] = {Vp[2] + Vp[5], Vp[3] + Vp[6]}, oo[2] = {o.y, o.z}, dd[2] = {d.y, d.z};
        for (int a = 0; a < 2 && t0 < t1; a++) {
            if (fabsf(dd[a]) < 1e-9f) { if (oo[a] < lo[a] || oo[a] > hi[a]) t1 = -1; continue; }
            float ta = (lo[a] - oo[a]) / dd[a], tb = (hi[a] - oo[a]) / dd[a];
            if (ta > tb) { float tt = ta; ta = tb; tb = tt; }
            t0 = maxf(t0, ta); t1 = minf(t1, tb);
        }
        if (t1 <= t0) continue;
        int n = 10; float dt = (t1 - t0) / n;
        for (int k = 0; k < n; k++) tau += vol_one(Vp, add(o, mul(d, t0 + (k + 0.5f) * dt))) * dt;
    }
    return tau;
}
// optical depth of the whole medium from P toward direction d over length L (for the medium's own shadows)
static float medium_tau(V3 P, V3 d, float L, int n) {
    float tau = 0, t0 = 0;
    for (int i = 0; i < n; i++) {
        float t1 = L * ((i + 1.0f) / n) * ((i + 1.0f) / n), tm = 0.5f * (t0 + t1);
        tau += medium_sig(add(P, mul(d, tm))) * (t1 - t0); t0 = t1;
    }
    return tau;
}

// ------------------------------------------------------------------------------------------------------------------
// fog as a canonical froxel grid.  Cell (c, y, s): the point at separation s on the eye's ray through picture row y and
// copy coordinate c, unfolded through the water mirror.  Each cell stores extinction and in-scattered light, blended
// across the repeat edge like the surfaces, so the grid is periodic in c.  Every sample then marches its own ray
// through the grid up to its own depth: fog and light shafts get continuous depth, with no shadow rays per sample.
static int FG_NC, FG_NY, FG_NS; static float FG_S0, FG_S1;
static inline float zof(float s) { return D * s / (E - s); }
static void fog_cell(float c, float y, float s, float *out) {
    float Z = zof(s);
    V3 acc = V(0, 0, 0); float ws = 0, sig = 0;
    for (int k = -1; k <= 1; k++) {
        float w = pwin(c + k); if (w <= 1e-4f) continue;
        float x = XC + (c + k) * s;
        V3 dv = V(x - XC, y - YH, D); float dl = len(dv); V3 d = mul(dv, 1.0f / dl);
        float t = (Z + D) / d.z;
        float tw = (WATER && d.y > 1e-6f) ? (WY - EYEP.y) / d.y : 1e30f;
        V3 P, vdir; float Fw = 1; V3 tint = V(1, 1, 1);
        if (t < tw) { P = add(EYEP, mul(d, t)); vdir = d; }
        else {
            V3 Pw = add(EYEP, mul(d, tw)); vdir = V(d.x, -d.y, d.z); P = add(Pw, mul(vdir, t - tw));
            float cc = fabsf(d.y); Fw = clampf((WP[5] + (1 - WP[5]) * powf(1 - cc, 5)) * WP[4], 0, 1); tint = V(WP[6], WP[7], WP[8]);
        }
        float sig_t; V3 scat, emis;
        medium_at(P, &sig_t, &scat, &emis);
        V3 Pm = P, vr = vdir;                  // CW: the cell is in the visible world; its light comes from the real one
        if (CW) { Pm = cw_real(P); vr = cw_dir_real(P, vdir); }
        if (k == 0 || ws == 0) sig = sig_t;
        V3 Ls = V(0, 0, 0);
        float tau_up = 0;
        if (sig_t > 1e-9f) {
            float g = FOGP[7], g2 = g * g;
            if (lum(SUN_C) > 0) {
                float mu = dot(vr, SUN_D);
                V3 sd = CW ? cw_dir_vis(P, SUN_D) : r2w(P, SUN_D);
                V3 tr = shadow_geo(Pm, CW ? SUN_D : sd, 1e9f);
                // the medium's own shadow toward the sun, and light scattered many times inside it (octaves of
                // weaker extinction, softer phase, smaller share: dense mist glows instead of going grey)
                float tau = (FOGP[20] > 0 && (tr.x + tr.y + tr.z) > 0) ? medium_tau(P, sd, FOGP[22], 12) : 0;
                int oct = (int)FOGP[21];
                float acc_ph = 0, ea = 1, eb = 1, ec = 1;
                for (int o = 0; o <= oct; o++) {
                    float go = g * ec, go2 = go * go;
                    float ph = (1 - go2) / (4 * PI * powf(1 + go2 - 2 * go * mu, 1.5f));
                    ph = (1 - FOGP[11]) * ph + FOGP[11] / (4 * PI);
                    acc_ph += eb * ph * expf(-ea * tau);
                    ea *= 0.45f; eb *= 0.55f; ec *= 0.5f;
                }
                Ls = mul(vm(SUN_C, tr), acc_ph * dapple_at(Pm));
            }
            if (FOGP[20] > 0) tau_up = medium_tau(P, V(0, -1, 0), FOGP[22] * 0.5f, 6);
            int nl_, all_; const int *ids = lights_near(Pm, &nl_, &all_);
            for (int qq = 0; qq < nl_; qq++) {
                int li = all_ ? qq : ids[qq];
                const float *L = LT + li * 8;
                float lz = L[2], rr = L[7];
                float rw = WARP ? rr * 1.5f * maxf(wfac(P), wfac(V(L[0], L[1], L[2]))) : rr;
                int k0 = (int)floorf((Pm.x - L[0] - rw) / (A * lz)), k1 = (int)ceilf((Pm.x - L[0] + rw) / (A * lz));
                if (k1 - k0 > 10) {                        // a lamp reaching many repeats: its 11 copies nearest to P
                    int mid = (int)floorf((Pm.x - L[0]) / (A * lz) + 0.5f); k0 = mid - 5; k1 = mid + 5;
                }
                for (int q = k0; q <= k1; q++) {
                    V3 Lc = V(L[0] + q * A * lz, L[1], L[2]); V3 dl2 = WARP ? sub(unwarp(Lc), unwarp(P)) : sub(Lc, Pm); float dist = len(dl2);
                    if (dist > rr) continue;
                    V3 dn = mul(dl2, 1.0f / dist);
                    float mu2 = dot(vr, dn);
                    float ph2 = (1 - g2) / (4 * PI * powf(1 + g2 - 2 * g * mu2, 1.5f)) * 0.6f + 0.4f / (4 * PI);
                    float win = 1 - sstep(0.6f * rr, rr, dist);
                    V3 tr = WARP ? shadow(P, nrm(sub(Lc, P)), len(sub(Lc, P)) - L[3] * wfac(Lc) * 1.01f) : shadow(Pm, dn, dist - L[3] * 1.01f);
                    Ls = add(Ls, mul(vm(V(L[4], L[5], L[6]), tr), ph2 * win / maxf(dist * dist, 4 * L[3] * L[3])));
                }
            }
            Ls = add(Ls, mul(sky_irr(V(0, -1, 0)), FOGP[8] / (4 * PI) * 4 * expf(-0.6f * tau_up)));
            if (FOGP[15] + FOGP[16] + FOGP[17] > 0) {          // a broad glow low in the sky, toward the sun's azimuth
                V3 gd = nrm(V(SUN_D.x, 0, SUN_D.z));
                float mu3 = dot(vdir, gd), g3 = FOGP[18], g32 = g3 * g3;
                float ph3 = (1 - g32) / (4 * PI * powf(1 + g32 - 2 * g3 * mu3, 1.5f));
                Ls = add(Ls, mul(V(FOGP[15], FOGP[16], FOGP[17]), ph3));
            }
            Ls = add(vm(vm(Ls, tint), mul(scat, Fw)), vm(emis, mul(tint, Fw)));
        }
        acc = add(acc, mul(Ls, w)); ws += w;
    }
    out[0] = sig; out[1] = acc.x / ws; out[2] = acc.y / ws; out[3] = acc.z / ws;
}
void st_fog_grid(int nc, int ny, int ns, float s0, float s1) {
    if (LG_DIRTY) lgrid_build();
    free(FG); FG_NC = nc; FG_NY = ny; FG_NS = ns; FG_S0 = s0; FG_S1 = s1;
    FG_NK = (int)ceilf(ns / 0.75f); FG_DS = (s1 - s0) / FG_NK;
    free(FGK); FGK = malloc(sizeof(float) * 4 * FG_NK);
    for (int k = 0; k < FG_NK; k++) {
        float sa = s0 + k * FG_DS, sb = sa + FG_DS, sm = sa + 0.5f * FG_DS;
        float fs = (sm - s0) / (s1 - s0) * ns - 0.5f; int i0 = (int)floorf(fs); float ts = fs - i0;
        if (i0 < 0) { i0 = 0; ts = 0; } if (i0 > ns - 2) { i0 = ns - 2; ts = 1; } if (ns < 2) { i0 = 0; ts = 0; }
        FGK[k * 4 + 0] = (WARP || CW) ? real_depth(D + zof(sb)) - real_depth(D + zof(sa)) : zof(sb) - zof(sa);   // real lengths
        FGK[k * 4 + 1] = 1.0f / sm; FGK[k * 4 + 2] = (float)i0; FGK[k * 4 + 3] = ts;
    }
    FG = malloc(sizeof(float) * 4 * (size_t)nc * ny * ns);
    #pragma omp parallel for schedule(dynamic, 1) collapse(2)
    for (int kz = 0; kz < ns; kz++) for (int j = 0; j < ny; j++) {
        float s = s0 + (kz + 0.5f) * (s1 - s0) / ns, y = (j + 0.5f) * H / ny;
        for (int i = 0; i < nc; i++) fog_cell((i + 0.5f) / nc - 0.5f, y, s, FG + (((size_t)kz * ny + j) * nc + i) * 4);
    }
}
void st_fog_off(void) { free(FG); FG = 0; }
// The fog in front of a sample depends on its line of sight (picture x, y) and how deep it reaches (its separation).
// For each picture row the grid is first cut to a 2D slice (separation x copy coordinate) at that row; then every
// picture column marches its own line of sight once through the slice, writing the light gathered and the
// transmittance at every node.  A sample reads its column (interpolated between the two nearest) at its own depth.
static void fog_table(float y, float *SL, float *FT) {
    float fy = y / H * FG_NY - 0.5f; int y0 = (int)floorf(fy); float ty = fy - y0; int y1 = y0 + 1;
    if (y0 < 0) { y0 = 0; ty = 0; } if (y1 > FG_NY - 1) y1 = FG_NY - 1; if (y0 > FG_NY - 1) y0 = FG_NY - 1;
    for (int k = 0; k < FG_NS; k++) {
        const float *a = FG + (((size_t)k * FG_NY + y0) * FG_NC) * 4, *b = FG + (((size_t)k * FG_NY + y1) * FG_NC) * 4;
        float *o = SL + (size_t)k * FG_NC * 4;
        for (int i = 0; i < FG_NC * 4; i++) o[i] = a[i] + (b[i] - a[i]) * ty;
    }
    float dyy = y - YH;
    for (int x = 0; x < W; x++) {
        float xc = x + 0.5f - XC;
        float raylen = sqrtf(xc * xc + dyy * dyy + D * D) / D;
        float *o = FT + (size_t)x * (FG_NK + 1) * 4;
        float T = 1, Lr = 0, Lg = 0, Lb = 0;
        o[0] = 1; o[1] = o[2] = o[3] = 0;
        int s1off = FG_NS > 1 ? FG_NC * 4 : 0;
        for (int k = 0; k < FG_NK; k++) {
            const float *K = FGK + k * 4;
            float dt = K[0] * raylen;
            float c = xc * K[1]; c -= floorf(c + 0.5f);
            float fc = (c + 0.5f) * FG_NC - 0.5f; if (fc < 0) fc += FG_NC;
            int c0 = (int)fc; float tc = fc - c0; if (c0 >= FG_NC) c0 -= FG_NC;
            int c1 = c0 + 1; if (c1 >= FG_NC) c1 = 0;
            float ts = K[3];
            const float *r0 = SL + (size_t)K[2] * FG_NC * 4, *r1 = r0 + s1off;
            const float *p00 = r0 + c0 * 4, *p01 = r0 + c1 * 4, *p10 = r1 + c0 * 4, *p11 = r1 + c1 * 4;
            float v[4];
            for (int q = 0; q < 4; q++) {
                float lo = p00[q] + (p01[q] - p00[q]) * tc, hi = p10[q] + (p11[q] - p10[q]) * tc;
                v[q] = lo + (hi - lo) * ts;
            }
            float sig = v[0], st = expf(-sig * dt), f = sig > 1e-12f ? (1 - st) / sig : dt;
            Lr += v[1] * T * f; Lg += v[2] * T * f; Lb += v[3] * T * f; T *= st;
            o[(k + 1) * 4 + 0] = T; o[(k + 1) * 4 + 1] = Lr; o[(k + 1) * 4 + 2] = Lg; o[(k + 1) * 4 + 3] = Lb;
        }
    }
}
static V3 fog_apply(const float *FT, V3 col, float sep, float x) {
    float s_end = minf(sep, FG_S1);
    if (s_end <= FG_S0) return col;
    float u = (s_end - FG_S0) / FG_DS; int k = (int)floorf(u); float f = u - k;
    if (k >= FG_NK) { k = FG_NK - 1; f = 1; }
    float fx = x - 0.5f; int x0 = (int)floorf(fx); float tx = fx - x0; int x1 = x0 + 1;
    if (x0 < 0) { x0 = 0; tx = 0; } if (x1 > W - 1) x1 = W - 1; if (x0 > W - 1) x0 = W - 1;
    float r[4];
    for (int q = 0; q < 4; q++) {
        const float *a = FT + ((size_t)x0 * (FG_NK + 1) + k) * 4, *b = FT + ((size_t)x1 * (FG_NK + 1) + k) * 4;
        float va = a[q] + (a[4 + q] - a[q]) * f, vb = b[q] + (b[4 + q] - b[q]) * f;
        r[q] = va + (vb - va) * tx;
    }
    return V(r[1] + col.x * r[0], r[2] + col.y * r[0], r[3] + col.z * r[0]);
}

// ------------------------------------------------------------------------------------------------------------------
// API
void st_camera(int w, int h, float e, float d, float xc, float yh) {
    W = w; H = h; E = e; D = d; A = E / D; XC = xc; YH = yh; EYEP = V(0, 0, -D); noise_init(1234); DET_K = w / 7680.0f;
}
int st_geometry(int ntri, const float *tri, const float *tnrm, const int *tmat, const int *tobj,
                int nsph, const float *sph, const int *smat, const int *sobj, const unsigned char *pflag, const float *tuv) {
    NTRI = ntri; NSPH = nsph; NPRIM = ntri + nsph;
    free(TV); free(TN); free(TM); free(TO); free(SPH); free(SM); free(SO); free(PF); free(TUV); free(TUVS); st_free(SCN); SCN = 0;
    st_free(SCNV); SCNV = 0; free(TVV); TVV = 0; free(SPHV); SPHV = 0;
    free(TTAN); free(TTSG); TTAN = 0; TTSG = 0;
    TUV = calloc((size_t)6 * (ntri + 1), sizeof(float)); TUVS = calloc((size_t)ntri + 1, sizeof(float));
    if (tuv) memcpy(TUV, tuv, sizeof(float) * 6 * ntri);
    for (int i = 0; i < ntri; i++) {
        // the largest stretch of the texture mapping (texture units per world unit), so mip levels never alias
        const float *t = tri + i * 9, *q = TUV + i * 6;
        V3 e1 = V(t[3] - t[0], t[4] - t[1], t[5] - t[2]), e2 = V(t[6] - t[0], t[7] - t[1], t[8] - t[2]);
        float d1u = q[2] - q[0], d1v = q[3] - q[1], d2u = q[4] - q[0], d2v = q[5] - q[1];
        float g11 = dot(e1, e1), g12 = dot(e1, e2), g22 = dot(e2, e2), det = g11 * g22 - g12 * g12;
        if (det <= 1e-20f) { TUVS[i] = 0; continue; }
        float j11 = d1u * d1u + d1v * d1v, j12 = d1u * d2u + d1v * d2v, j22 = d2u * d2u + d2v * d2v;
        // K = G^-1 J; largest eigenvalue of a 2x2
        float k11 = (g22 * j11 - g12 * j12) / det, k12 = (g22 * j12 - g12 * j22) / det;
        float k21 = (g11 * j12 - g12 * j11) / det, k22 = (g11 * j22 - g12 * j12) / det;
        float tr = k11 + k22, dd = k11 * k22 - k12 * k21, disc = sqrtf(maxf(tr * tr / 4 - dd, 0));
        TUVS[i] = sqrtf(maxf(tr / 2 + disc, 0));
    }
    TV = malloc(sizeof(float) * 9 * (ntri + 1)); TN = malloc(sizeof(float) * 9 * (ntri + 1));
    TM = malloc(sizeof(int) * (ntri + 1)); TO = malloc(sizeof(int) * (ntri + 1));
    SPH = malloc(sizeof(float) * 4 * (nsph + 1)); SM = malloc(sizeof(int) * (nsph + 1)); SO = malloc(sizeof(int) * (nsph + 1));
    PF = malloc(NPRIM + 1);
    for (int i = 0; i < ntri; i++) {
        const float *t = tri + i * 9;
        TV[i * 9 + 0] = t[0]; TV[i * 9 + 1] = t[1]; TV[i * 9 + 2] = t[2];
        for (int a = 0; a < 3; a++) { TV[i * 9 + 3 + a] = t[3 + a] - t[a]; TV[i * 9 + 6 + a] = t[6 + a] - t[a]; }
        memcpy(TN + i * 9, tnrm + i * 9, sizeof(float) * 9);
        TM[i] = tmat[i]; TO[i] = tobj[i];
    }
    memcpy(SPH, sph, sizeof(float) * 4 * nsph); memcpy(SM, smat, sizeof(int) * nsph); memcpy(SO, sobj, sizeof(int) * nsph);
    memcpy(PF, pflag, NPRIM);
    PB_MN = malloc(sizeof(float) * 3 * NPRIM); PB_MX = malloc(sizeof(float) * 3 * NPRIM); PB_C = malloc(sizeof(float) * 3 * NPRIM);
    for (int p = 0; p < NPRIM; p++) prim_bounds(p, PB_MN + p * 3, PB_MX + p * 3, PB_C + p * 3);
    float bmn[3] = {1e30f, 1e30f, 1e30f}, bmx[3] = {-1e30f, -1e30f, -1e30f};
    HAS_GLASS = 0;
    for (int p = 0; p < NPRIM; p++) {
        for (int a = 0; a < 3; a++) { bmn[a] = fminf(bmn[a], PB_MN[p * 3 + a]); bmx[a] = fmaxf(bmx[a], PB_MX[p * 3 + a]); }
        if (PF[p] & 2) HAS_GLASS = 1;
    }
    for (int a = 0; a < 3; a++) {                       // padded: a flat scene (one ground plane) still has a slab
        float pad = 1.0f + 1e-4f * (bmx[a] - bmn[a]);
        BMIN[a] = bmn[a] - pad; BMAX[a] = bmx[a] + pad;
    }
    // ...but never in front of the picture plane when nothing is: the copy coordinate x / (a z) runs away near z = 0, and
    // a slab reaching there (a world many thousand times deeper than D pads it that far) made rays skip their copies
    if (bmn[2] > 0) BMIN[2] = fmaxf(BMIN[2], 0.5f * bmn[2]);
    // v28: and never nearer than D / 8 (separation E / 9: nothing there can be fused).  A world that reaches the eye
    // (an imported city's ground runs on behind the camera) took the slab to z ~ 0, where the copy coordinate runs off to
    // infinity: a ray then spent its 40 copies next to the eye and skipped the ones it meets (wedge-shaped holes)
    BMIN[2] = fmaxf(BMIN[2], 0.125f * D);
    // how far the canonical scene reaches in copy units
    CEXT = 0.5f;
    for (int p = 0; p < NPRIM; p++) {
        if (PF[p] & 16) continue;                       // clipped to its repeat: never reaches past its edges
        if (p < NTRI) {
            const float *t = tri + p * 9;
            for (int q = 0; q < 3; q++) CEXT = maxf(CEXT, fabsf(t[q * 3] / (A * maxf(t[q * 3 + 2], 1.0f))));
            continue;
        }
        float zmin = maxf(PB_MN[p * 3 + 2], 1.0f);
        float c1 = PB_MN[p * 3] / (A * zmin), c2 = PB_MX[p * 3] / (A * zmin);
        float c3 = PB_MN[p * 3] / (A * maxf(PB_MX[p * 3 + 2], 1.0f)), c4 = PB_MX[p * 3] / (A * maxf(PB_MX[p * 3 + 2], 1.0f));
        CEXT = maxf(CEXT, maxf(maxf(fabsf(c1), fabsf(c2)), maxf(fabsf(c3), fabsf(c4))));
    }
    CEXT += 0.02f;
    free(PB_MN); free(PB_MX); free(PB_C);
    SCN = st_build(NTRI, TV, NSPH, SPH, PF, 0);
    st_set_world(SCN, A, BMIN, BMAX); st_set_copy_extent(SCN, CEXT); st_set_filter(SCN, engine_filter, 0);
    return st_nodes(SCN);
}
// v28 two worlds: the triangles the eyes see (same count and order as st_geometry's, absolute corners, 9 floats each);
// ntri = 0 goes back to one world.  Call after st_geometry (and st_implicits).
int st_visible_geometry(int ntri, const float *tri, int nsph, const float *sph) {
    st_free(SCNV); SCNV = 0; free(TVV); TVV = 0; free(SPHV); SPHV = 0;
    if (ntri <= 0) return 0;
    if (ntri != NTRI || (nsph > 0 && nsph != NSPH)) return -1;
    if (nsph > 0) { SPHV = malloc(sizeof(float) * 4 * (size_t)nsph); memcpy(SPHV, sph, sizeof(float) * 4 * (size_t)nsph); }
    TVV = malloc(sizeof(float) * 9 * ((size_t)ntri + 1));
    float bmn[3], bmx[3], cext = CEXT;
    for (int a = 0; a < 3; a++) { bmn[a] = BMIN[a]; bmx[a] = BMAX[a]; }
    for (int i = 0; i < ntri; i++) {
        const float *t = tri + (size_t)i * 9; float *o = TVV + (size_t)i * 9;
        for (int a = 0; a < 3; a++) { o[a] = t[a]; o[3 + a] = t[3 + a] - t[a]; o[6 + a] = t[6 + a] - t[a]; }
        for (int q = 0; q < 3; q++) for (int a = 0; a < 3; a++) { bmn[a] = fminf(bmn[a], t[q * 3 + a] - 1); bmx[a] = fmaxf(bmx[a], t[q * 3 + a] + 1); }
        if (!(PF[i] & 16)) for (int q = 0; q < 3; q++) cext = maxf(cext, fabsf(t[q * 3] / (A * maxf(t[q * 3 + 2], 1.0f))) + 0.02f);
    }
    if (SPHV) for (int i = 0; i < NSPH; i++) {
        const float *c = SPHV + (size_t)i * 4;
        for (int a = 0; a < 3; a++) { bmn[a] = fminf(bmn[a], c[a] - c[3] - 1); bmx[a] = fmaxf(bmx[a], c[a] + c[3] + 1); }
        cext = maxf(cext, (fabsf(c[0]) + c[3]) / (A * maxf(c[2] - c[3], 1.0f)) + 0.02f);
    }
    bmn[2] = fmaxf(bmn[2], 0.125f * D);                  // (as in st_geometry: never nearer than D / 8)
    SCNV = st_build(NTRI, TVV, NSPH, SPHV ? SPHV : SPH, PF, 0);
    st_set_world(SCNV, A, bmn, bmx); st_set_copy_extent(SCNV, cext); st_set_filter(SCNV, engine_filter, 0);
    if (NIMP) st_set_implicit(SCNV, impl_hit, 0);
    return st_nodes(SCNV);
}
void st_textures_clear(void) {
    for (int i = 0; i < NTEX; i++) { for (int l = 0; l < TEXS[i].nlev; l++) free(TEXS[i].lev[l].px); free(TEXS[i].alpha); }
    free(TEXS); TEXS = 0; NTEX = 0;
}
int st_texture_add(int w, int h, const unsigned char *rgba);
int st_texture_add2(int w, int h, const unsigned char *rgba, int linear) { int i = st_texture_add(w, h, rgba); TEXS[i].lin = linear; return i; }
// per-corner tangents for normal maps (call after st_geometry; tan: NTRI*9, sgn: NTRI), or 0 to drop them
void st_tangents(const float *tan, const float *sgn) {
    free(TTAN); free(TTSG); TTAN = 0; TTSG = 0;
    if (!tan) return;
    TTAN = malloc(sizeof(float) * 9 * ((size_t)NTRI + 1)); TTSG = malloc(sizeof(float) * ((size_t)NTRI + 1));
    memcpy(TTAN, tan, sizeof(float) * 9 * NTRI); memcpy(TTSG, sgn, sizeof(float) * NTRI);
}
int st_texture_add(int w, int h, const unsigned char *rgba) {
    for (int i = 0; i < 256; i++) { float c = i / 255.0f; SRGB2LIN[i] = c <= 0.04045f ? c / 12.92f : powf((c + 0.055f) / 1.055f, 2.4f); }
    TEXS = realloc(TEXS, sizeof(Tex) * (NTEX + 1)); Tex *T = &TEXS[NTEX];
    T->nlev = 1; T->lin = 0; T->lev[0].w = w; T->lev[0].h = h; T->lev[0].px = malloc((size_t)w * h * 4); memcpy(T->lev[0].px, rgba, (size_t)w * h * 4);
    while (T->nlev < 16 && (T->lev[T->nlev - 1].w > 1 || T->lev[T->nlev - 1].h > 1)) {
        const TexLev *a = &T->lev[T->nlev - 1]; TexLev *b = &T->lev[T->nlev];
        b->w = a->w > 1 ? a->w / 2 : 1; b->h = a->h > 1 ? a->h / 2 : 1; b->px = malloc((size_t)b->w * b->h * 4);
        for (int y = 0; y < b->h; y++) for (int x = 0; x < b->w; x++) for (int c = 0; c < 4; c++) {
            int x0 = (2 * x) % a->w, x1 = (2 * x + 1) % a->w, y0 = (2 * y) % a->h, y1 = (2 * y + 1) % a->h;
            int sum = a->px[((size_t)y0 * a->w + x0) * 4 + c] + a->px[((size_t)y0 * a->w + x1) * 4 + c] +
                      a->px[((size_t)y1 * a->w + x0) * 4 + c] + a->px[((size_t)y1 * a->w + x1) * 4 + c];
            b->px[((size_t)y * b->w + x) * 4 + c] = (unsigned char)((sum + 2) / 4);
        }
        T->nlev++;
    }
    {   // the alpha of level 1 on its own, for the cut-out test (shadow rays through foliage test it millions of times)
        const TexLev *l = &T->lev[T->nlev > 1 ? 1 : 0];
        T->aw = l->w; T->ah = l->h; T->alpha = malloc((size_t)l->w * l->h); int opq = 1;
        for (size_t i = 0; i < (size_t)l->w * l->h; i++) { T->alpha[i] = l->px[i * 4 + 3]; if (T->alpha[i] < 250) opq = 0; }
        T->aopaque = opq;
    }
    return NTEX++;
}
void st_bounds(float *out) { for (int a = 0; a < 3; a++) { out[a] = BMIN[a]; out[3 + a] = BMAX[a]; } out[6] = CEXT; }
void st_materials(int n, const float *m) {
    free(MAT); NMAT = n; MAT = malloc(sizeof(float) * MS * n); memcpy(MAT, m, sizeof(float) * MS * n);
    PHANTOM = 0; for (int i = 0; i < n; i++) if (MAT[(size_t)i * MS + 48] > 0) PHANTOM = 1;
}
void st_sun(const float *dir, float ang_radius, const float *col) {
    SUN_D = nrm(V(dir[0], dir[1], dir[2])); SUN_COS = cosf(ang_radius); SUN_TAN = tanf(ang_radius); SUN_C = V(col[0], col[1], col[2]);
}
void st_sky(const float *p) { memcpy(SKYP, p, sizeof(float) * 64); irr_init(); CL_HC = cloud_deck_height(); }

// an HDRI panorama (see HDRI SKY): w x h RGBE pixels (0: none); rot: radians to the right; disc: the sun disc's
// radiance per unit of the sun's colour (1 / (0.7 pi r^2) for a disc of angular radius r)
void st_env(int w, int h, const unsigned char *rgbe, float rot, float strength, int backdrop, float blend, float disc) {
    free(ENVPX); ENVPX = 0; ENV = 0;
    if (!rgbe || w <= 0 || h <= 0) return;
    ENVPX = malloc((size_t)w * h * 4); memcpy(ENVPX, rgbe, (size_t)w * h * 4);
    ENV = 1; ENV_W = w; ENV_H = h; ENV_ROT = rot; ENV_STR = strength; ENV_BACK = backdrop; ENV_BLEND = clampf(blend, 0.02f, 0.5f); ENV_DISC = disc;
    // averaged down, weighting each pixel by its solid angle
    static double acc[ENV_LW * ENV_LH * 3], wsum[ENV_LW * ENV_LH];
    memset(acc, 0, sizeof(acc)); memset(wsum, 0, sizeof(wsum));
    for (int y = 0; y < h; y++) {
        float wy = cosf(((y + 0.5f) / h - 0.5f) * PI); int ly = y * ENV_LH / h;
        for (int x = 0; x < w; x++) {
            V3 c = rgbe_px(ENVPX + ((size_t)y * w + x) * 4); int q = ly * ENV_LW + x * ENV_LW / w;
            acc[q * 3] += c.x * wy; acc[q * 3 + 1] += c.y * wy; acc[q * 3 + 2] += c.z * wy; wsum[q] += wy;
        }
    }
    for (int q = 0; q < ENV_LW * ENV_LH; q++) for (int c = 0; c < 3; c++) ENV_LR[q * 3 + c] = wsum[q] > 0 ? (float)(acc[q * 3 + c] / wsum[q]) : 0;
}
void st_lights(int n, const float *l) { free(LT); NL = n; LT = malloc(sizeof(float) * 8 * (n + 1)); memcpy(LT, l, sizeof(float) * 8 * n); LG_DIRTY = 1; }
void st_water(int on, float y, const float *p) { WATER = on; WY = y; memcpy(WP, p, sizeof(float) * 48); }
void st_quality(int ns_sun, int ns_ao, int ns_light, int ns_gloss, float blend, float ao_range, float tol) {
    NS_SUN = ns_sun; NS_AO = ns_ao; NS_LIGHT = ns_light; NS_GLOSS = ns_gloss; BLEND = blend; AO_RANGE = ao_range; TOL = tol;
}
void st_gi(int bounces, float clamp) { GI_BOUNCES = bounces; GI_CLAMP = clamp; }
// depth compression (see DEPTH COMPRESSION): gamma = 1 turns it off; dn: the engine depth D + Z that keeps its place
void st_warp(float gamma, float dn) { WARP = fabsf(gamma - 1.0f) > 1e-6f; WG = WARP ? gamma : 1.0f; WDN = dn > 0 ? dn : D; LG_DIRTY = 1; CW = 0; }
// v28: the same compression, in two worlds (the modelled world real, the visible one compressed: st_visible_geometry)
void st_warp_cw(float gamma, float dn) { st_warp(gamma, dn); if (WARP) { WARP = 0; CW = 1; } }
// v28: per-primitive similarity factors for shape-preserving compression (0: the smooth warp); n = 0 clears them
void st_cw_shapes(int n, const float *kh) {
    free(KH); KH = 0; NKH = 0;
    if (n > 0 && kh) { KH = malloc(sizeof(float) * (size_t)n); memcpy(KH, kh, sizeof(float) * (size_t)n); NKH = n; }
}
void st_light_budget(int n) { LBUDGET = n; }
void st_light_budget2(int gi, int sec, int adapt) { GI_LBUDGET = gi; SEC_LBUDGET = sec; ADAPT_NSL = adapt; }
void st_set_presence(int nobj, const uint64_t *masks, const unsigned char *vary) {
    free(OPRES); free(OVARY); OPRES = 0; OVARY = 0; NOBJ_P = 0;
    if (nobj <= 0) return;
    OPRES = malloc(sizeof(uint64_t) * nobj); memcpy(OPRES, masks, sizeof(uint64_t) * nobj);
    OVARY = malloc((size_t)nobj); memcpy(OVARY, vary, (size_t)nobj); NOBJ_P = nobj;
}
void st_set_tint(int nobj, const float *tint) {     // nobj x 64 x 6 (call after st_set_presence)
    free(OTINT); OTINT = 0;
    if (nobj <= 0 || !tint) return;
    OTINT = malloc(sizeof(float) * (size_t)nobj * 64 * 6); memcpy(OTINT, tint, sizeof(float) * (size_t)nobj * 64 * 6);
}
void st_set_light_objects(int nl, const int *objs) {
    free(LOBJ); LOBJ = 0; NLOBJ = 0;
    if (nl <= 0) return;
    LOBJ = malloc(sizeof(int) * nl); memcpy(LOBJ, objs, sizeof(int) * nl); NLOBJ = nl; LG_DIRTY = 1;
}
static float *VARBUF;                                  // per pixel: the share of its samples that see a varying object
void st_set_varbuf(float *buf) { VARBUF = buf; }
static float *SEP2BUF;                                  // v27 sheer: per pixel, the separation of its OTHER layer (= sep where one)
void st_set_sep2buf(float *buf) { SEP2BUF = buf; }
void st_set_percopy(int on) { PERCOPY = on; }
void st_set_optics(int on, float gain) { OPTICS = on; OPT_GAIN = gain; }
void st_optics_warp(int on) { OPT_WARP = on; }

// ------------------------------------------------------------------------------------------------------------------
// v27 CAUSTICS.  A caustic-only photon map (Jensen 1996), built for stills: no roulette anywhere, so the only noise is
// the emission pattern, and that is stratified.
//  - emission: every triangle of a caster (glass, polished metal) in copies -K..K of the world gets jittered sun rays
//    in proportion to the area it shows the sun, each carrying SUN_C * that area / n; a ray counts only if nothing
//    stands between its point and the sun (so each bit of sunlight is counted once, at the first thing it meets)
//  - flight: Fresnel splits deterministically (both branches flown while they carry more than 2%), Beer absorption
//    inside, one refraction index per photon for dispersive glass (a continuous rainbow)
//  - stored where it first meets anything that is neither glass nor mirror, within the three middle domains (the
//    light of the picture is the light of the central repeat; its neighbours are needed for the blend across the seam)
//  - read: Epanechnikov disc, radius a few picture pixels at the receiver (wider when seen through optics: the ray
//    footprint again), flat-disc and normal tests against leaks
static inline int caster_kind(const float *M) {
    int type = (int)M[6];
    if (type == 1) return 1;
    if (type == 0 && M[4] > 0.5f && M[3] <= 0.1f) return 2;
    return 0;
}
static inline void ph_cell(const float *p, int *c) { float k = 0.5f / PH_RCELL; c[0] = (int)floorf(p[0] * k); c[1] = (int)floorf(p[1] * k); c[2] = (int)floorf(p[2] * k); }
static inline unsigned ph_hash(int x, int y, int z) { return ((unsigned)x * 73856093u ^ (unsigned)y * 19349663u ^ (unsigned)z * 83492791u) & (PHN - 1); }
static void ph_store(V3 P, V3 phi, V3 n) {
    #pragma omp critical(photon)
    {
        if (NPH >= PHCAP) { PHCAP = PHCAP ? PHCAP * 2 : 1 << 18; PH = (Photon *)realloc(PH, (size_t)PHCAP * sizeof(Photon)); }
        Photon *q = &PH[NPH++];
        q->p[0] = P.x; q->p[1] = P.y; q->p[2] = P.z; q->e[0] = phi.x; q->e[1] = phi.y; q->e[2] = phi.z;
        q->n[0] = (signed char)(n.x * 127); q->n[1] = (signed char)(n.y * 127); q->n[2] = (signed char)(n.z * 127);
    }
}
static void ph_interact(const Geo *g, V3 d, V3 phi, float cut, float td, int dsp, int depth);
static void ph_fly(V3 o, V3 d, V3 phi, float cut, float td, int dsp, int depth, const float *absorb) {
    if (depth > 12 || lum(phi) < cut) return;
    Hit h; if (!world_trace(o, d, 0, 1e9f, 0, &h)) return;
    V3 P = add(o, mul(d, h.t));
    if (WATER && P.y > WY) return;
    if (absorb) phi = vm(phi, V(expf(-absorb[0] * h.t), expf(-absorb[1] * h.t), expf(-absorb[2] * h.t)));
    Geo g; hit_geo(h.prim, h.u, h.v, h.copy, P, &g);
    ph_interact(&g, d, phi, cut, td, dsp, depth);
}
static void ph_interact(const Geo *g, V3 d, V3 phi, float cut, float td, int dsp, int depth) {
    const float *M = MAT + (size_t)g->mat * MS; int ck = caster_kind(M);
    V3 P = g->P, N = g->N, Ng = g->Ng; float e = eps_at(P);
    if (ck == 1) {
        int entering = dot(d, Ng) < 0; V3 n = entering ? N : mul(N, -1);
        if (dot(d, n) > -1e-4f) n = entering ? Ng : mul(Ng, -1);
        float ior = M[7] + 0.5f * M[45] * td, eta = entering ? 1.0f / ior : ior;
        float ci = -dot(d, n), k = 1 - eta * eta * (1 - ci * ci);
        float f0 = (1 - ior) / (1 + ior); f0 *= f0;
        float F = k < 0 ? 1.0f : f0 + (1 - f0) * powf(1 - ci, 5);
        if (M[45] > 0) dsp = 1;
        ph_fly(add(P, mul(n, e)), refl(d, n), mul(phi, F), cut, td, dsp, depth + 1, entering ? 0 : M + 8);
        if (k >= 0) ph_fly(add(P, mul(n, -e)), nrm(add(mul(d, eta), mul(n, eta * ci - sqrtf(k)))), mul(phi, 1 - F), cut, td, dsp, depth + 1, entering ? M + 8 : 0);
        return;
    }
    if (ck == 2) {
        V3 n = dot(d, Ng) < 0 ? N : mul(N, -1);
        if (dot(d, n) > -1e-4f) n = dot(d, Ng) < 0 ? Ng : mul(Ng, -1);
        ph_fly(add(P, mul(n, e)), refl(d, n), vm(phi, V(M[0], M[1], M[2])), cut, td, dsp, depth + 1, 0);
        return;
    }
    if (depth == 0 || (int)M[6] != 0) return;                       // emitters and floor mirrors keep nothing
    if (fabsf(copyc(P)) > 1.6f) return;
    if (dsp) phi = vm(phi, V(4 * maxf(0, -td), 2 * (1 - fabsf(td)), 4 * maxf(0, td)));      // red .. green .. blue, each averaging 1
    ph_store(P, phi, dot(d, Ng) < 0 ? Ng : mul(Ng, -1));
}
static void ph_emit(int prim, int k, V3 a, V3 e1, V3 e2, float hk, V3 st_, V3 sb_) {
    V3 ng = cross(e1, e2); float a2 = len(ng); if (a2 < 1e-12f) return;
    ng = mul(ng, 1.0f / a2);
    float Ap = 0.5f * a2 * fabsf(dot(ng, SUN_D)); if (Ap <= 0) return;
    V3 cen = add(a, mul(add(e1, e2), 1.0f / 3));
    float h = hk * (D + maxf(cen.z, 0)) / D;
    int n = (int)ceilf(Ap / (h * h)); if (n > 20000) n = 20000;
    Rng rng = {hash32((uint32_t)prim * 2654435761u ^ (uint32_t)(k + 64) * 0x9e3779b1u)};
    float o1 = rnd(&rng), o2 = rnd(&rng), o3 = rnd(&rng);
    V3 flux = mul(SUN_C, Ap / n); float cut = 0.02f * lum(flux);
    for (int i = 0; i < n; i++) {
        float u, v; r2(i, o1, o2, &u, &v); if (u + v > 1) { u = 1 - u; v = 1 - v; }
        V3 P = add(a, add(mul(e1, u), mul(e2, v)));
        float q = SUN_TAN * sqrtf(rnd(&rng)), ph = 2 * PI * rnd(&rng);
        V3 L = nrm(add(SUN_D, add(mul(st_, q * cosf(ph)), mul(sb_, q * sinf(ph)))));
        float e = eps_at(P), sg = dot(ng, L) > 0 ? 1.0f : -1.0f;
        Hit hh; if (world_trace(add(P, mul(ng, e * sg)), L, 0, 1e9f, 0, &hh)) continue;       // something nearer the sun: not the first thing met
        float td = 2 * (i * 0.7548777f + o3 - floorf(i * 0.7548777f + o3)) - 1;
        Geo g; hit_geo(prim, u, v, k, P, &g);
        ph_interact(&g, mul(L, -1), flux, cut, td, 0, 0);
    }
}
void st_caustics(int on, float rpx, float kdisc, int copies) {
    NPH = 0; free(PSTART); PSTART = 0;
    if (!on || WARP || lum(SUN_C) <= 0) return;
    PH_RPX = rpx > 0 ? rpx : 2.5f;
    float hk = PH_RPX * sqrtf(PI / (kdisc > 0 ? kdisc : 150.0f));     // ray spacing, in picture pixels at the caster
    V3 st_, sb_; basis(SUN_D, &st_, &sb_);
    #pragma omp parallel for schedule(dynamic, 64)
    for (int p = 0; p < NTRI; p++) {
        if (!caster_kind(MAT + (size_t)TM[p] * MS)) continue;
        const float *T = TV + (size_t)p * 9;
        for (int k = -copies; k <= copies; k++)
            ph_emit(p, k, shear(V(T[0], T[1], T[2]), (float)k), V(T[3] + k * A * T[5], T[4], T[5]), V(T[6] + k * A * T[8], T[7], T[8]), hk, st_, sb_);
    }
    if (NPH == 0) return;
    double fs = 0; for (int i = 0; i < NPH; i++) fs += (D + fmaxf(PH[i].p[2], 0)) / D;
    PH_RCELL = PH_RPX * (float)(fs / NPH) * 1.5f;
    PHN = 1; while (PHN < (unsigned)NPH) PHN <<= 1;
    PSTART = (int *)calloc((size_t)PHN + 1, sizeof(int));
    unsigned *hb = (unsigned *)malloc((size_t)NPH * sizeof(unsigned));
    for (int i = 0; i < NPH; i++) { int c[3]; ph_cell(PH[i].p, c); hb[i] = ph_hash(c[0], c[1], c[2]); PSTART[hb[i] + 1]++; }
    for (unsigned b = 0; b < PHN; b++) PSTART[b + 1] += PSTART[b];
    Photon *srt = (Photon *)malloc((size_t)NPH * sizeof(Photon)); int *fill = (int *)calloc(PHN, sizeof(int));
    for (int i = 0; i < NPH; i++) srt[PSTART[hb[i]] + fill[hb[i]]++] = PH[i];
    free(PH); PH = srt; PHCAP = NPH; free(fill); free(hb);
    fprintf(stderr, "caustics: %d photons kept, gather radius %.1f units\n", NPH, PH_RCELL);
    if (getenv("CAUSTIC_DEBUG")) {
        float lo[3] = {1e30f, 1e30f, 1e30f}, hi[3] = {-1e30f, -1e30f, -1e30f}; double es = 0, ny = 0;
        for (int i = 0; i < NPH; i++) { for (int j = 0; j < 3; j++) { lo[j] = fminf(lo[j], PH[i].p[j]); hi[j] = fmaxf(hi[j], PH[i].p[j]); } es += PH[i].e[1]; ny += PH[i].n[1]; }
        fprintf(stderr, "  box x %.0f..%.0f  y %.0f..%.0f  z %.0f..%.0f   mean flux %.3g  mean ny %.1f  SUN_C %.2f %.2f %.2f  SUN_D %.2f %.2f %.2f  WY %.0f D %.0f A %.3f\n",
                lo[0], hi[0], lo[1], hi[1], lo[2], hi[2], es / NPH, ny / NPH, SUN_C.x, SUN_C.y, SUN_C.z, SUN_D.x, SUN_D.y, SUN_D.z, WY, D, A);
        int hist[8] = {0}; for (int i = 0; i < NPH; i++) { int b = (int)((PH[i].p[1] - lo[1]) / (hi[1] - lo[1] + 1e-6f) * 8); hist[b < 0 ? 0 : b > 7 ? 7 : b]++; }
        fprintf(stderr, "  y histogram: %d %d %d %d %d %d %d %d\n", hist[0], hist[1], hist[2], hist[3], hist[4], hist[5], hist[6], hist[7]);
    }
}
void st_caustic_probe(const float *p, const float *n, float *out);
static V3 caustic_E(V3 P, V3 n) {
    float c = copyc(P); if (fabsf(c) > 1.5f) P = shear(P, -roundf(c));
    float r = clampf(PH_RPX * foot_px(P), 0.5f * PH_RCELL, PH_RCELL), r2_ = r * r;
    float lo[3] = {P.x - r, P.y - r, P.z - r}, hi[3] = {P.x + r, P.y + r, P.z + r}; int c0[3], c1[3];
    ph_cell(lo, c0); ph_cell(hi, c1);
    V3 E_ = V(0, 0, 0);
    for (int z = c0[2]; z <= c1[2]; z++) for (int y = c0[1]; y <= c1[1]; y++) for (int x = c0[0]; x <= c1[0]; x++) {
        unsigned b = ph_hash(x, y, z);
        for (int i = PSTART[b]; i < PSTART[b + 1]; i++) {
            const Photon *q = &PH[i]; int cc[3]; ph_cell(q->p, cc);
            if (cc[0] != x || cc[1] != y || cc[2] != z) continue;
            V3 dv = V(q->p[0] - P.x, q->p[1] - P.y, q->p[2] - P.z); float d2 = dot(dv, dv);
            if (d2 >= r2_ || fabsf(dot(dv, n)) > 0.3f * r) continue;
            if (q->n[0] * n.x + q->n[1] * n.y + q->n[2] * n.z < 0.6f * 127) continue;
            E_ = add(E_, mul(V(q->e[0], q->e[1], q->e[2]), 1 - d2 / r2_));
        }
    }
    return mul(E_, 2.0f / (PI * r2_));
}
void st_set_footprints(int on) { FOOT_ON = on & 1; WL_DICE = !(on & 2); ANISO = !(on & 4); }      // 4: the old disc filter at grazing angles      // 0 off, 1 on, 3 on without world-locked dice
void st_set_drift(int nmat, const int *mdrift, int ndrift, const float *lut) {
    free(MDRIFT); free(DRL); MDRIFT = 0; DRL = 0; NMD = NDR = 0;
    if (nmat <= 0 || ndrift <= 0) return;
    MDRIFT = malloc(sizeof(int) * nmat); memcpy(MDRIFT, mdrift, sizeof(int) * nmat); NMD = nmat;
    DRL = malloc(sizeof(float) * (size_t)ndrift * (DCONST + DNU * DCH)); memcpy(DRL, lut, sizeof(float) * (size_t)ndrift * (DCONST + DNU * DCH)); NDR = ndrift;
}
void st_aa(int edge) { AA_EDGE = edge == 2 || edge == 4 ? edge : 0; }
// one ray through the sheared world (for tests): out = t, u, v, prim, copy; returns 1 on a hit.  mode: 0 closest,
// 1 any shadow caster, 2 glass; copy_only >= -1000: trace that one copy alone (canonical scene mapped by T^-copy)
int st_trace_ray(const float *o, const float *d, float tmax, int mode, int copy_only, float *out) {
    st_hit h; int f;
    if (copy_only > -1000) {
        float oo[3] = {o[0] - copy_only * A * o[2], o[1], o[2]}, dd[3] = {d[0] - copy_only * A * d[2], d[1], d[2]};
        f = st_trace(SCN, oo, dd, 0, tmax, mode, &h); h.copy = copy_only;
    } else f = st_world(SCN, o, d, 0, tmax, mode, &h);
    if (f) { out[0] = h.t; out[1] = h.u; out[2] = h.v; out[3] = (float)h.prim; out[4] = (float)h.copy; }
    return f;
}
// a quick look at a world before it is placed (fit_view): trace a grid of eye rays (pw x ph, over the picture w x h with
// viewing distance d, centre column xc and horizon row yh) against triangles in camera coordinates (x right, y down, z ahead, eye at 0)
// and write the depth (z) of the nearest hit, or -1 where a ray meets nothing
void st_probe(int ntri, const float *tri, int pw, int ph, float w, float h, float d, float xc, float yh, float *out) {
    float *tv = malloc(sizeof(float) * 9 * ((size_t)ntri + 1)); unsigned char *fl = malloc((size_t)ntri + 1);
    for (int i = 0; i < ntri; i++) {
        const float *t = tri + (size_t)i * 9; float *o = tv + (size_t)i * 9;
        for (int a = 0; a < 3; a++) { o[a] = t[a]; o[3 + a] = t[3 + a] - t[a]; o[6 + a] = t[6 + a] - t[a]; }
        fl[i] = ST_F_SHADOW;
    }
    st_scene *sc = st_build(ntri, tv, 0, 0, fl, 0);
    #pragma omp parallel for schedule(dynamic, 4)
    for (int j = 0; j < ph; j++) for (int i = 0; i < pw; i++) {
        float x = (i + 0.5f) * w / pw, y = (j + 0.5f) * h / ph;
        V3 dd = nrm(V(x - xc, y - yh, d));
        float o3[3] = {0, 0, 0}, d3[3] = {dd.x, dd.y, dd.z}; st_hit hh;
        out[(size_t)j * pw + i] = st_trace(sc, o3, d3, 1e-6f, 1e30f, ST_CLOSEST, &hh) ? hh.t * dd.z : -1.0f;
    }
    st_free(sc); free(tv); free(fl);
}
void st_fog_params(const float *p) { memcpy(FOGP, p, sizeof(float) * 32); FG_ON_ = 1; }
// render picture rows [y0, y1): rgb (H*W*3, linear radiance) and separation (H*W) are written for those rows
// aux (may be 0): per pixel the bounce light (3), its reflectance (3) and the normal (3), for st_denoise
void st_render_aux(int y0, int y1, int OSX, int OSY, float *rgb, float *sep, float *aux, long *stats) {
    ST_SHADED = ST_REUSED = ST_MISS = ST_CACHED = 0;
    if (LG_DIRTY) lgrid_build();
    #pragma omp parallel
    {
        Samp *S = malloc(sizeof(Samp) * W * OSX); Col *C = malloc(sizeof(Col) * W * OSX); float *SEP = malloc(sizeof(float) * W * OSX);
        Samp *SB = malloc(sizeof(Samp) * W * OSX); Col *CBk = malloc(sizeof(Col) * W * OSX);
        V3 *acc = malloc(sizeof(V3) * W); float *sacc = malloc(sizeof(float) * W); V3 *xacc = malloc(sizeof(V3) * 3 * W);
        float *SL = FG ? malloc(sizeof(float) * 4 * (size_t)FG_NS * FG_NC) : 0;
        MEnt *MC = malloc(sizeof(MEnt) * (size_t)W * OSX * MC_K); unsigned char *MN = malloc((size_t)W * OSX);
        float *FT = FG ? malloc(sizeof(float) * 4 * (size_t)W * (FG_NK + 1)) : 0;
        unsigned char *edge = calloc((size_t)W, 1); Col *ec = malloc(sizeof(Col) * W); float *es = malloc(sizeof(float) * W);
        float *vacc = calloc((size_t)W, sizeof(float)), *s2acc = calloc((size_t)W, sizeof(float));
        #pragma omp for schedule(dynamic, 1)
        for (int y = y0; y < y1; y++) {
            for (int x = 0; x < W; x++) vacc[x] = s2acc[x] = 0;
            for (int x = 0; x < W; x++) { acc[x] = V(0, 0, 0); sacc[x] = 0; xacc[3 * x] = xacc[3 * x + 1] = xacc[3 * x + 2] = V(0, 0, 0); }
            if (FG) fog_table(y + 0.5f, SL, FT);
            for (int j = 0; j < OSY; j++) {
                float ys = y + (j + 0.5f) / OSY;
                do_row(ys, OSX, S, C, SEP, hash32((uint32_t)(y * 64 + j) * 2246822519u + 7u), FT, MC, MN, AA_EDGE, edge, ec, es, SB, CBk);
                for (int i = 0; i < W * OSX; i++) {
                    int x = i / OSX;
                    if (SEP2BUF) s2acc[x] += SB[i].kind != 255 ? (S[i].al > 0.5f ? S[i].sep : SB[i].sep) : S[i].sep;
                    if (VARBUF && (samp_optic(&S[i]) || SB[i].kind != 255)) vacc[x] += 1000.0f;       // v27: optics (and sheer: two depths) keep each repeat's own view, as lustre does
                    else if (VARBUF && ((OVARY && (S[i].kind == 1 || S[i].kind == 2) && S[i].obj >= 0 && S[i].obj < NOBJ_P && OVARY[S[i].obj]) || samp_varies(&S[i])))
                        vacc[x] += samp_lustre(&S[i]) ? 1000.0f : 1.0f;   // v24: lustre marks 1000
                    if (AA_EDGE > 0 && edge[x]) {                 // an edge pixel: its finer samples, once
                        if (i % OSX) continue;
                        acc[x] = add(acc[x], ec[x].c); sacc[x] += es[x];
                        if (aux) { xacc[3 * x] = add(xacc[3 * x], ec[x].i); xacc[3 * x + 1] = add(xacc[3 * x + 1], ec[x].a); xacc[3 * x + 2] = add(xacc[3 * x + 2], ec[x].n); }
                        continue;
                    }
                    acc[x] = add(acc[x], C[i].c); sacc[x] += SEP[i];
                    if (aux) { xacc[3 * x] = add(xacc[3 * x], C[i].i); xacc[3 * x + 1] = add(xacc[3 * x + 1], C[i].a); xacc[3 * x + 2] = add(xacc[3 * x + 2], C[i].n); }
                }
            }
            float k = 1.0f / (OSX * OSY);
            for (int x = 0; x < W; x++) {
                rgb[((size_t)y * W + x) * 3 + 0] = acc[x].x * k; rgb[((size_t)y * W + x) * 3 + 1] = acc[x].y * k; rgb[((size_t)y * W + x) * 3 + 2] = acc[x].z * k;
                sep[(size_t)y * W + x] = sacc[x] * k;
                if (VARBUF) VARBUF[(size_t)y * W + x] = vacc[x] * k;
                if (SEP2BUF) SEP2BUF[(size_t)y * W + x] = s2acc[x] * k;
                if (aux) {
                    float *o = aux + ((size_t)y * W + x) * 9; V3 nn = nrm(xacc[3 * x + 2]);
                    o[0] = xacc[3 * x].x * k; o[1] = xacc[3 * x].y * k; o[2] = xacc[3 * x].z * k;
                    o[3] = xacc[3 * x + 1].x * k; o[4] = xacc[3 * x + 1].y * k; o[5] = xacc[3 * x + 1].z * k;
                    o[6] = nn.x; o[7] = nn.y; o[8] = nn.z;
                }
            }
        }
        free(vacc); free(s2acc); free(SB); free(CBk); free(S); free(C); free(SEP); free(acc); free(sacc); free(xacc); free(SL); free(FT); free(MC); free(MN); free(edge); free(ec); free(es);
    }
    if (stats) { stats[0] = ST_SHADED; stats[1] = ST_REUSED; stats[2] = ST_MISS; stats[3] = ST_CACHED; }
}
void st_render(int y0, int y1, int OSX, int OSY, float *rgb, float *sep, long *stats) { st_render_aux(y0, y1, OSX, OSY, rgb, sep, 0, stats); }

// ------------------------------------------------------------------------------------------------------------------
// ------------------------------------------------------------------------------------------------------------------
// DENOISER for the path-traced bounce light (an edge-aware a-trous wavelet filter, after Dammertz et al. 2010 and
// SVGF).  Only the bounce light is filtered, divided by the reflectance it was multiplied by, so textures stay sharp;
// then it is multiplied back and put in place of the noisy bounce light.  Neighbours count only if they lie on the same
// surface: the same facing (normal) and the same depth, where depth is the separation compared against the plane
// through the pixel (so a slanted wall or the water still counts as one surface).  A neighbour's light counts less the
// more it differs from the pixel's own, measured against the local noise.  The separation is identical in every repeat
// and so is the bounce light, so a repeat and its copies are filtered alike and still fuse.
// rgb (H*W*3) is changed in place; aux (H*W*9) as st_render_aux wrote it.  Rows [y0, y1) are filtered.
static void denoise_L(int W_, int H_, int y0, int y1, const float *sep, const float *aux, int iters,
                      float sig_l, float sig_n, float sig_s, float **L_out, unsigned char **ok_out) {
    int Wd = W_, Hd = y1 - y0; size_t n = (size_t)Wd * Hd;
    float *L = malloc(sizeof(float) * 3 * n), *L2 = malloc(sizeof(float) * 3 * n), *var = malloc(sizeof(float) * n), *var2 = malloc(sizeof(float) * n);
    float *gx = malloc(sizeof(float) * n), *gy = malloc(sizeof(float) * n); unsigned char *ok = malloc(n);
    const float *S = sep + (size_t)y0 * Wd, *X = aux + (size_t)y0 * Wd * 9;
    // demodulate: the light arriving, before the surface's reflectance
    #pragma omp parallel for
    for (int y = 0; y < Hd; y++) for (int x = 0; x < Wd; x++) {
        size_t i = (size_t)y * Wd + x; const float *a = X + i * 9;
        int good = a[3] + a[4] + a[5] > 3e-3f;
        ok[i] = good;
        for (int c = 0; c < 3; c++) L[i * 3 + c] = good ? a[c] / maxf(a[3 + c], 1e-3f) : 0;
        int xl = x > 0 ? x - 1 : x, xr = x < Wd - 1 ? x + 1 : x, yu = y > 0 ? y - 1 : y, yd = y < Hd - 1 ? y + 1 : y;
        // the separation's slope, taken on the side that continues the surface (the smaller step)
        float dl = S[i] - S[(size_t)y * Wd + xl], dr = S[(size_t)y * Wd + xr] - S[i];
        float du = S[i] - S[(size_t)yu * Wd + x], dd = S[(size_t)yd * Wd + x] - S[i];
        gx[i] = fabsf(dl) < fabsf(dr) ? dl : dr; gy[i] = fabsf(du) < fabsf(dd) ? du : dd;
    }
    // the noise: the luminance variance over a small window on the same surface
    #pragma omp parallel for
    for (int y = 0; y < Hd; y++) for (int x = 0; x < Wd; x++) {
        size_t i = (size_t)y * Wd + x; if (!ok[i]) { var[i] = 0; continue; }
        float s1 = 0, s2 = 0, w = 0, lp = lum(V(L[i * 3], L[i * 3 + 1], L[i * 3 + 2]));
        for (int dy = -3; dy <= 3; dy++) for (int dx = -3; dx <= 3; dx++) {
            int xx = x + dx, yy = y + dy; if (xx < 0 || yy < 0 || xx >= Wd || yy >= Hd) continue;
            size_t j = (size_t)yy * Wd + xx; if (!ok[j]) continue;
            if (fabsf(S[j] - S[i] - gx[i] * dx - gy[i] * dy) > 1.0f) continue;
            float l = lum(V(L[j * 3], L[j * 3 + 1], L[j * 3 + 2])); s1 += l; s2 += l * l; w += 1;
        }
        var[i] = w > 1 ? maxf(s2 / w - (s1 / w) * (s1 / w), 0) : lp * lp;
    }
    static const float hk[5] = {1.0f / 16, 1.0f / 4, 3.0f / 8, 1.0f / 4, 1.0f / 16};
    for (int it = 0; it < iters; it++) {
        int step = 1 << it;
        #pragma omp parallel for schedule(dynamic, 8)
        for (int y = 0; y < Hd; y++) for (int x = 0; x < Wd; x++) {
            size_t i = (size_t)y * Wd + x;
            if (!ok[i]) { L2[i * 3] = L[i * 3]; L2[i * 3 + 1] = L[i * 3 + 1]; L2[i * 3 + 2] = L[i * 3 + 2]; var2[i] = var[i]; continue; }
            const float *a = X + i * 9; V3 np_ = V(a[6], a[7], a[8]);
            float lp = lum(V(L[i * 3], L[i * 3 + 1], L[i * 3 + 2]));
            float sl = sig_l * sqrtf(var[i]) + 1e-4f;
            float wsum = 0, r = 0, g = 0, b = 0, vs = 0;
            for (int ky = -2; ky <= 2; ky++) for (int kx = -2; kx <= 2; kx++) {
                int xx = x + kx * step, yy = y + ky * step;
                if (xx < 0 || yy < 0 || xx >= Wd || yy >= Hd) continue;
                size_t j = (size_t)yy * Wd + xx; if (!ok[j]) continue;
                const float *q = X + j * 9;
                float wn = powf(maxf(0, np_.x * q[6] + np_.y * q[7] + np_.z * q[8]), sig_n);
                float ds = fabsf(S[j] - S[i] - gx[i] * kx * step - gy[i] * ky * step);
                float wsep = expf(-ds / (sig_s * (1 + 0.1f * step)));
                float lq = lum(V(L[j * 3], L[j * 3 + 1], L[j * 3 + 2]));
                float wl = expf(-fabsf(lq - lp) / sl);
                float w = hk[kx + 2] * hk[ky + 2] * wn * wsep * wl;
                wsum += w; r += w * L[j * 3]; g += w * L[j * 3 + 1]; b += w * L[j * 3 + 2]; vs += w * w * var[j];
            }
            float iw = 1.0f / maxf(wsum, 1e-12f);
            L2[i * 3] = r * iw; L2[i * 3 + 1] = g * iw; L2[i * 3 + 2] = b * iw; var2[i] = vs * iw * iw;
        }
        float *t = L; L = L2; L2 = t; t = var; var = var2; var2 = t;
    }
    free(L2); free(var); free(var2); free(gx); free(gy);
    *L_out = L; *ok_out = ok;
    (void)H_;
}
static void remodulate(int W_, int y0, int y1, float *rgb, const float *aux, const float *L, const unsigned char *ok) {
    size_t n = (size_t)W_ * (y1 - y0); const float *X = aux + (size_t)y0 * W_ * 9;
    #pragma omp parallel for
    for (size_t i = 0; i < n; i++) {
        if (!ok[i]) continue;
        const float *a = X + i * 9; float *o = rgb + ((size_t)y0 * W_) * 3 + i * 3;
        for (int c = 0; c < 3; c++) o[c] = maxf(0, o[c] - a[c] + a[3 + c] * L[i * 3 + c]);
    }
}
void st_denoise(int W_, int H_, int y0, int y1, float *rgb, const float *sep, const float *aux, int iters,
                float sig_l, float sig_n, float sig_s) {
    float *L; unsigned char *ok;
    denoise_L(W_, H_, y0, y1, sep, aux, iters, sig_l, sig_n, sig_s, &L, &ok);
    remodulate(W_, y0, y1, rgb, aux, L, ok);
    free(L); free(ok);
}
// TWIN-SPACE DENOISING.  Every pixel's bounce light is taken from its twin in the central repeat (the same surface
// point, found by wrapping the pixel into the central repeat at its own separation), so every repeat carries exactly the
// same cleaned light: identical by construction, not just alike.  Pixels whose twin the central repeat doesn't show
// (half-occlusions: hidden there behind something nearer) keep their own filtered light.  src (may be 0): another
// estimate of the demodulated light for columns [bx0, bx1) (a heavier denoiser run on the central repeat alone) that the
// twins are taken from instead; a pixel left with its own light is then scaled by how much src differs from the plain
// filter on the nearest pixel of its surface along the row that does have a twin, so the two meet without a step.
void st_denoise_twin(int W_, int H_, int y0, int y1, float *rgb, const float *sep, const float *aux, int iters,
                     float sig_l, float sig_n, float sig_s, float xc, float tol, const float *src, int bx0, int bx1) {
    float *L; unsigned char *ok;
    denoise_L(W_, H_, y0, y1, sep, aux, iters, sig_l, sig_n, sig_s, &L, &ok);
    int Wd = W_, Hd = y1 - y0; size_t n = (size_t)Wd * Hd;
    const float *S = sep + (size_t)y0 * Wd, *X = aux + (size_t)y0 * Wd * 9;
    float *Lt = malloc(sizeof(float) * 3 * n); unsigned char *tw = calloc(n, 1);
    #define SRC(j) ((src && (int)((j) % Wd) >= bx0 && (int)((j) % Wd) < bx1) ? src + ((size_t)((j) / Wd) * (bx1 - bx0) + (j) % Wd - bx0) * 3 : L + (size_t)(j) * 3)
    #pragma omp parallel for schedule(dynamic, 4)
    for (int y = 0; y < Hd; y++) for (int x = 0; x < Wd; x++) {
        size_t i = (size_t)y * Wd + x;
        for (int c = 0; c < 3; c++) Lt[i * 3 + c] = L[i * 3 + c];
        if (!ok[i]) continue;
        float s = S[i]; if (s <= 1) continue;
        float px = x + 0.5f, u = px - xc + 0.5f * s; u -= floorf(u / s) * s;
        float xt = xc - 0.5f * s + u - 0.5f;                 // the twin, in pixel coordinates (centres at integers)
        if (fabsf(xt - x) < 1e-3f) { if (src) { const float *q = SRC(i); for (int c = 0; c < 3; c++) Lt[i * 3 + c] = q[c]; tw[i] = 1; } else tw[i] = 1; continue; }
        int j0 = (int)floorf(xt); float f = xt - j0;
        const float *ni = X + i * 9 + 6;
        int v0 = 0, v1 = 0;
        for (int q = 0; q < 2; q++) {
            int jx = j0 + q; if (jx < 0 || jx >= Wd) continue;
            size_t j = (size_t)y * Wd + jx; const float *nj = X + j * 9 + 6;
            int good = ok[j] && fabsf(S[j] - s) < tol && ni[0] * nj[0] + ni[1] * nj[1] + ni[2] * nj[2] > 0.9f;
            if (q == 0) v0 = good; else v1 = good;
        }
        size_t j0i = (size_t)y * Wd + j0, j1i = j0i + 1;
        if (v0 && v1) { const float *a = SRC(j0i), *b = SRC(j1i); for (int c = 0; c < 3; c++) Lt[i * 3 + c] = a[c] + (b[c] - a[c]) * f; tw[i] = 1; }
        else if (v0 && f < 0.5f) { const float *a = SRC(j0i); for (int c = 0; c < 3; c++) Lt[i * 3 + c] = a[c]; tw[i] = 1; }
        else if (v1 && f >= 0.5f) { const float *b = SRC(j1i); for (int c = 0; c < 3; c++) Lt[i * 3 + c] = b[c]; tw[i] = 1; }
    }
    if (src) {                                           // the pixels left with their own light: match the level of src
        #pragma omp parallel for schedule(dynamic, 4)
        for (int y = 0; y < Hd; y++) for (int x = 0; x < Wd; x++) {
            size_t i = (size_t)y * Wd + x; if (!ok[i] || tw[i]) continue;
            const float *ni = X + i * 9 + 6;
            for (int d = 1; d <= 64; d++) {
                int found = -1;
                for (int sgn = -1; sgn <= 1 && found < 0; sgn += 2) {
                    int xx = x + sgn * d; if (xx < 0 || xx >= Wd) continue;
                    size_t j = (size_t)y * Wd + xx; const float *nj = X + j * 9 + 6;
                    if (tw[j] && fabsf(S[j] - S[i]) < tol + 0.02f * d && ni[0] * nj[0] + ni[1] * nj[1] + ni[2] * nj[2] > 0.9f) found = (int)j;
                }
                if (found >= 0) {
                    for (int c = 0; c < 3; c++) {
                        float r = Lt[found * 3 + c] / maxf(L[found * 3 + c], 1e-6f);
                        Lt[i * 3 + c] = L[i * 3 + c] * clampf(r, 0.5f, 2.0f);
                    }
                    break;
                }
            }
        }
    }
    #undef SRC
    remodulate(W_, y0, y1, rgb, aux, Lt, ok);
    free(L); free(ok); free(Lt); free(tw);
}

// ------------------------------------------------------------------------------------------------------------------
// GEO NOISE for the Python side (geo.perlin2 / perlin3): the same hash, gradients and fade as geo.py, so textures and
// terrain come out as before, about 30 times faster than numpy on big arrays.
static inline uint32_t geo_h32(int64_t i, int64_t j, int64_t k, long long seed) {
    uint32_t h = ((uint32_t)i * 0x8DA6B343u) ^ ((uint32_t)j * 0xD8163841u) ^ ((uint32_t)k * 0xCB1AB31Fu) ^ (uint32_t)(((uint64_t)seed * 0x9E3779B9ull + 0x632BE5ABull) & 0xFFFFFFFFull);
    h ^= h >> 16; h *= 0x7FEB352Du; h ^= h >> 15; h *= 0x846CA68Bu; h ^= h >> 16; return h;
}
static inline double geo_fade(double t) { return t * t * t * (t * (t * 6 - 15) + 10); }
static inline int64_t geo_mod(int64_t a, int64_t p) { int64_t r = a % p; return r < 0 ? r + p : r; }
static const double GEO_G3[16][3] = {{1, 1, 0}, {-1, 1, 0}, {1, -1, 0}, {-1, -1, 0}, {1, 0, 1}, {-1, 0, 1}, {1, 0, -1}, {-1, 0, -1},
                                     {0, 1, 1}, {0, -1, 1}, {0, 1, -1}, {0, -1, -1}, {1, 1, 0}, {-1, 1, 0}, {0, -1, 1}, {0, -1, -1}};
void st_perlin2(long n, const double *X, const double *Y, long long seed, int px, int py, double *out) {
    double G2[16][2]; for (int i = 0; i < 16; i++) { G2[i][0] = cos(i * 3.14159265358979323846 / 8); G2[i][1] = sin(i * 3.14159265358979323846 / 8); }
    #pragma omp parallel for schedule(static)
    for (long q = 0; q < n; q++) {
        double x = X[q], y = Y[q], x0 = floor(x), y0 = floor(y), fx = x - x0, fy = y - y0, ux = geo_fade(fx), uy = geo_fade(fy);
        int64_t ix0 = (int64_t)x0, iy0 = (int64_t)y0; double s = 0;
        for (int dx = 0; dx < 2; dx++) {
            int64_t ix = px > 0 ? geo_mod(ix0 + dx, px) : ix0 + dx; double wx = dx ? ux : 1 - ux;
            for (int dy = 0; dy < 2; dy++) {
                int64_t iy = py > 0 ? geo_mod(iy0 + dy, py) : iy0 + dy; double wy = dy ? uy : 1 - uy;
                const double *g = G2[geo_h32(ix, iy, 7, seed) & 15];
                s += wx * wy * ((fx - dx) * g[0] + (fy - dy) * g[1]);
            }
        }
        out[q] = s * 1.4;
    }
}
void st_perlin3(long n, const double *X, const double *Y, const double *Z, long long seed, int px, int py, int pz, double *out) {
    #pragma omp parallel for schedule(static)
    for (long q = 0; q < n; q++) {
        double x = X[q], y = Y[q], z = Z[q], x0 = floor(x), y0 = floor(y), z0 = floor(z);
        double fx = x - x0, fy = y - y0, fz = z - z0, ux = geo_fade(fx), uy = geo_fade(fy), uz = geo_fade(fz);
        int64_t ix0 = (int64_t)x0, iy0 = (int64_t)y0, iz0 = (int64_t)z0; double s = 0;
        for (int dx = 0; dx < 2; dx++) {
            int64_t ix = px > 0 ? geo_mod(ix0 + dx, px) : ix0 + dx; double wx = dx ? ux : 1 - ux;
            for (int dy = 0; dy < 2; dy++) {
                int64_t iy = py > 0 ? geo_mod(iy0 + dy, py) : iy0 + dy; double wy = dy ? uy : 1 - uy;
                for (int dz = 0; dz < 2; dz++) {
                    int64_t iz = pz > 0 ? geo_mod(iz0 + dz, pz) : iz0 + dz; double wz = dz ? uz : 1 - uz;
                    const double *g = GEO_G3[geo_h32(ix, iy, iz, seed) & 15];
                    s += wx * wy * wz * ((fx - dx) * g[0] + (fy - dy) * g[1] + (fz - dz) * g[2]);
                }
            }
        }
        out[q] = s;
    }
}
void st_caustic_probe(const float *p, const float *n, float *out) {
    if (NPH <= 0) { out[0] = out[1] = out[2] = -1; return; }
    V3 e = caustic_E(V(p[0], p[1], p[2]), V(n[0], n[1], n[2])); out[0] = e.x; out[1] = e.y; out[2] = e.z;
}
void st_caustic_dump(float *out, int nmax, int *n) { int k = NPH < nmax ? NPH : nmax; for (int i = 0; i < k; i++) { out[i * 3] = PH[i].p[0]; out[i * 3 + 1] = PH[i].p[1]; out[i * 3 + 2] = PH[i].p[2]; } *n = k; }