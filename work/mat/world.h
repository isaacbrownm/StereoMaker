// world.h - dapple, depth compression, textures, the hit filter, tracing, hit geometry.
// Part of stracer.c (a unity build): included in order, never on its own.

// ------------------------------------------------------------------------------------------------------------------
// GLOBAL STATE (the long explanations are with the code that uses it, below)

static V3 EYEP;                     // the cyclopean eye (0, 0, -D), set by st_camera

// depth compression (see DEPTH COMPRESSION)
static int WARP;                    // the traced world is warped along the eye rays
static float WG = 1.0f;             // the warp's gamma
static float WDN = 1.0f;            // the engine depth that keeps its place (dn = D + Z_near)
static int OPT_WARP;                // per-eye optics under depth compression too (each eye traces the compressed world)
#define OPTW (!WARP || OPT_WARP)    // per-eye optics are allowed
static int CW;                      // compression in two worlds (see COMPRESSION IN TWO WORLDS)
static int VIS_FIRST;               // per thread: the next trace_rad starts in the visible world (CW)
#pragma omp threadprivate(VIS_FIRST)
static float *KH;                   // per primitive: the scale about the eye of a shape-preserving thing (0: none)
static int NKH;

// the primitives' bounds, for the BVH build (st_geometry)
static float *PB_MN, *PB_MX, *PB_C;

// sheer and phantom surfaces (see SHEER, PHANTOM)
static __thread int SHEER_HIT;      // 1 while the eye's own ray is traced: a sheer surface is met as a surface
static int PHANTOM;                 // some material is a phantom
static __thread int PH_EYE;         // 1 while the eye's own first ray is traced: a phantom is met as a surface

// PER-COPY WORLDS.  An object flagged ST_F_VARY exists only in the copies its presence mask holds (bit n + 32 for copy
// n, copies -32..31; copies beyond that take the nearest end).  So no two repeats need be alike: things come and go
// across the picture, a few between neighbouring repeats (which the eyes compare), many across the whole picture.
static int NOBJ_P;                  // objects with a presence mask
static uint64_t *OPRES;             // per object: its presence mask
static unsigned char *OVARY;        // per object: how it varies per copy (bit 2: tint and glow in OTINT, bit 4: lustre)
static float *OTINT;                // per object x 64 copies: albedo tint (3) and glow gain (3)
static int *LOBJ;                   // per light: the object it belongs to (-1: none), so it comes and goes with it
static int NLOBJ;
static int PERCOPY;                 // 1: every copy is shaded in its own world (no light borrowed from the twin)

// PER-EYE OPTICS: glass and mirrors traced from each repeat's own eye
static int OPTICS;                  // 1: glass and polished metal (2: all traced gloss)
static float OPT_GAIN = 1.0f;       // the eye shift per repeat, in eye spacings (1: physical)
static __thread float IOR_SHIFT;    // dispersion: the index shift of the colour band being traced
static __thread int IOR_SPLIT;      // dispersion: 1 while the colour bands are traced apart

// RAY FOOTPRINTS.  A pixel seen in a curved mirror or through a lens covers far more of the world than a pixel seen
// directly (a chrome ball holds the whole street).  Shaded at one point, that minified texture is noise, and with
// optics on the noise differs in every repeat: the two eyes get different static.  So each reflected or refracted ray
// carries its footprint: its width where it starts and how fast it widens.  Paraxial optics: a mirror of curvature
// kappa turns a bundle of width w by 2 kappa w, a refracting face takes its spread s to eta s - kappa w (1 - eta)
// (Igehy's ray differentials reduced to one signed number).  Textures met by the ray are filtered to that footprint.
static __thread float FOOT_W;       // the footprint's width (signed: a bundle that has crossed its focus is negative)
static __thread float CUR_SP;       // and its spread
static __thread int FOOT_SEC;       // 1 while a secondary ray with a footprint is shaded
static __thread float NEXT_F0;      // the footprint the next traced ray starts with: width,
static __thread float NEXT_SP;      // spread,
static __thread int NEXT_ON;        // and whether it is set
static int FOOT_ON = 1;             // footprints are on
static int WL_DICE = 1;             // what mirrors and lenses show is lit with dice fixed to the world (light.h)

// DRIFT FIELDS.  A material's look as a smooth function of where the shaded point shows across the picture (u = its
// picture column / W, from the copy it really is in), so the world can change across the picture - colour, glow, snow
// or blossom cover, leaves thinning out - while neighbouring repeats (which the eyes compare) stay nearly alike.
// Per drift: DCONST constants (DK_ below), then DNU samples over u in [-0.5, 1.5] of DCH channels (DR_ below).
enum { DNU = 160, DCH = 9, DCONST = 8 };
enum {
    DR_TINT = 0,                    // 0-2 albedo tint
    DR_GLOW = 3,                    // glow gain
    DR_KEEP = 4,                    // share of the faces kept (dissolve)
    DR_COVER = 5,                   // share covered
    DR_COVER_COL = 6,               // 6-8 cover colour
};
enum {
    DK_SCALE = 0,                   // cover noise scale (engine units)
    DK_TOPS = 1,                    // cover on tops only (0..1)
    DK_ROUGH = 2,                   // cover roughness
    DK_EDGE = 3,                    // cover edge softness
    DK_ALT_Y = 4,                   // altitude: the height (engine Y, down) where it adds nothing
    DK_ALT_RISE = 5,                // and the rise that adds 1
    DK_RECOLOUR = 6,                // 1: the tint is a colour per unit of the surface's own luminance
    DK_LUSTRE = 7,                  // brighter by that share in even copies, darker in odd
};
static int NMD;                     // materials with a drift entry
static int *MDRIFT;                 // per material: its drift (-1: none)
static int NDR;                     // drifts
static float *DRL;                  // per drift: DCONST + DNU * DCH floats

// ------------------------------------------------------------------------------------------------------------------
// SMALL HELPERS

static inline int clampi(int x, int lo, int hi) { return x < lo ? lo : (x > hi ? hi : x); }
static inline int wrapi(int x, int n) { return ((x % n) + n) % n; }         // x mod n, never negative
// 1: f is infinite or NaN (read from its bits)
static inline int nonfinite(float f) {
    union { float f; uint32_t u; } q = {f};
    return (q.u & 0x7f800000u) == 0x7f800000u;
}
static inline float or_default(float x, float d) { return x > 0 ? x : d; }    // a slot's value, or d when not set
static inline float hash_unit(uint32_t h) { return (h >> 8) * (1.0f / 16777216.0f); }     // a hash as a float in [0, 1)

// a hash of the cell of size cs that holds p: noise and dither fixed to the world
static inline uint32_t cell_hash(V3 p, float cs, uint32_t salt) {
    uint32_t x = (uint32_t)(int)floorf(p.x / cs) * 73856093u;
    uint32_t y = (uint32_t)(int)floorf(p.y / cs) * 19349663u;
    uint32_t z = (uint32_t)(int)floorf(p.z / cs) * 83492791u;
    return hash32(x ^ y ^ z ^ salt);
}

static inline V3 shearN(V3 n, float k) { return nrm(V(n.x, n.y, n.z - k * A * n.x)); }    // a normal under the shear
static inline float projx(V3 p) { return XC + p.x * D / (D + p.z); }                       // a point's picture column
static inline float pic_u(V3 Pw) { return projx(Pw) / (float)W; }      // where a world point shows across the picture
static inline float px_world(V3 P) { return (D + maxf(P.z, 0)) / D; }  // one picture pixel, in world units, at P

// the width, in world units, a texture at P is filtered over: one picture pixel, or a secondary ray's footprint
static inline float foot_px(V3 P) {
    float f = px_world(P);
    return FOOT_SEC ? maxf(fabsf(FOOT_W), 0.25f * f) : f;
}

// ------------------------------------------------------------------------------------------------------------------
// DAPPLE: the sun's light carries a coarse pattern of shade fixed to the world - the shadows of clouds, or of trees
// out of the picture - one patch per repeat at EVERY depth.  Why: the reflex that pulls relaxing eyes into an
// autostereogram reads only coarse structure (peak 0.22 cycles/degree, nothing above 1: Sheliga, FitzGibbon & Miles
// 2006), and a repeat of 3-7 degrees puts its fundamental exactly there; a scene whose every surface carries one
// patch of light per repeat gives that reflex something to pull on at every depth (tools/lock_sim.py measures it).
// The pattern lives in the repeat's own coordinates: u = copy coordinate (period 1), slanted with height along the
// sun's direction as a cast shadow is, and ln z / A in depth (a cell is as deep as the repeat is wide there, at any
// distance).  DAPPLE: the DAP_ slots in scene.h.
void st_dapple(const float *p) { memcpy(DAPPLE, p, sizeof(DAPPLE)); }

static float dapple_at(V3 P) {
    if (DAPPLE[DAP_DEPTH] <= 0) return 1.0f;
    float z = maxf(P.z, 1.0f);
    int n = DAPPLE[DAP_CELLS] < 1 ? 1 : (int)(DAPPLE[DAP_CELLS] + 0.5f);
    float u = (P.x - DAPPLE[DAP_SLANT] * P.y) / (A * z);
    float w = logf(z) / A * DAPPLE[DAP_ZSCALE];
    float sd = DAPPLE[DAP_SEED] * 17.13f;

    // streets of light running into the picture, one per repeat, wandering and breaking up as cloud shadows do (not a
    // checker of patches: its rows cancel each other for the reflex; nor a regular meander: it reads as a pattern)
    float mnd = 0.55f * noise3p(0.5f, 0.31f * w, sd, 0) + 0.25f * noise3p(0.5f, 0.83f * w, sd + 31.7f, 0);  // wanders
    float wob = 0.22f * noise3p(2 * n * u, 0.9f * w, sd + 77.1f, 2 * n);                            // ragged edges
    float q = cosf(2 * PI * (n * u - mnd - wob));
    float gap = noise3p(2 * n * u, 0.42f * w, sd + 130.3f, 2 * n);                                  // breaks up
    float f = 0.5f + 0.5f * q * (0.55f + 0.45f * sstep(-0.25f, 0.15f, gap)) + 0.18f * gap;

    float th = 0.5f + 0.5f * cosf(PI * clampf(DAPPLE[DAP_LIT], 0.02f, 0.98f));    // about where a share DAP_LIT is lit
    float lit = sstep(th - DAPPLE[DAP_SOFT], th + DAPPLE[DAP_SOFT], f);
    return 1.0f - DAPPLE[DAP_DEPTH] * (1.0f - lit);
}

// ------------------------------------------------------------------------------------------------------------------
// DEPTH COMPRESSION.  A world brought in with set_view(depth=gamma) is warped along every line of sight from the eye:
// a point at engine depth d (= D + Z) moves along its own eye ray to depth d' = dn (d / dn)^gamma, so the flat picture
// is exactly the same and only the depths (the separations) change.  Everything is traced in the warped world (the
// world the stereogram shows), but light is computed with the real world's normals and directions: the warp's Jacobian
//        J = f (I + (gamma - 1) q e_z^T),    q = (P - eye) / (P - eye).z  (the eye ray through P, scaled to z = 1)
// so a real direction v becomes J v in the warped world, a warped normal n is the real normal J^T n, and both depend
// only on the eye ray and gamma.  Dot products are kept exactly (n_real . v_real ~ n_warped . v_warped).
// With gamma = 1 (no compression) every conversion below is the identity and the engine is unchanged.

// the eye ray through P, scaled to z = 1
static inline V3 wq(V3 P) {
    float dz = maxf(P.z - EYEP.z, 1e-3f);
    return V((P.x - EYEP.x) / dz, (P.y - EYEP.y) / dz, 1.0f);
}

// a real direction at P -> the warped one
static inline V3 r2w(V3 P, V3 v) {
    if (!WARP) return v;
    V3 q = wq(P);
    return nrm(add(v, mul(q, (WG - 1) * v.z)));
}

// a warped direction at P -> the real one
static inline V3 w2r(V3 P, V3 w) {
    if (!WARP) return w;
    V3 q = wq(P);
    return nrm(sub(w, mul(q, (WG - 1) / WG * w.z)));
}

// a warped normal at P -> the real one
static inline V3 n2r(V3 P, V3 n) {
    if (!WARP) return n;
    V3 q = wq(P);
    return nrm(V(n.x, n.y, n.z + (WG - 1) * dot(q, n)));
}

// a real normal at P -> the warped one
static inline V3 n2w(V3 P, V3 n) {
    if (!WARP) return n;
    V3 q = wq(P);
    return nrm(V(n.x, n.y, n.z - (WG - 1) / WG * dot(q, n)));
}

// engine depth (D + Z) from the eye: warped -> real, and real -> warped
static inline float real_depth(float dw) { return WDN * powf(maxf(dw, 1e-3f) / WDN, 1.0f / WG); }
static inline float vis_depth(float dr) { return WDN * powf(maxf(dr, 1e-3f) / WDN, WG); }

// how much farther from the eye the warped point P is than its real point
static inline float wfac(V3 P) {
    if (!WARP) return 1.0f;
    float dw = maxf(P.z - EYEP.z, 1e-3f);
    return dw / real_depth(dw);
}

// the real point of warped point P
static inline V3 unwarp(V3 P) {
    if (!WARP) return P;
    return add(EYEP, mul(sub(P, EYEP), 1.0f / wfac(P)));
}

// the real distance between two warped points
static inline float real_len(V3 a, V3 b) {
    if (!WARP) return len(sub(b, a));
    return len(sub(unwarp(b), unwarp(a)));
}

// COMPRESSION IN TWO WORLDS (CW).  The modelled world (SCN) stays real - true perspective depth - so light, shadows,
// reflections and refraction are all computed exactly; the eyes trace a compressed copy of it (SCNV: the warp above
// applied to the canonical scene, which the shear then repeats).  WARP stays 0, so every conversion above is the
// identity on the modelled world.  Only what depends on the eyes needs the warp:
//  * an eye m eye-spacings aside sees canonical point P along a visible ray which, at P, is the real ray from an eye
//    kc m E aside, kc = gamma rho_real / rho_visible (the warp's Jacobian; rho = depth from the eye);
//  * reflections the stereo layout follows (water, mirror planes) are found in the visible world, then lit as the
//    modelled point they hit (VIS_FIRST); the fog's light uses the real point of each visible fog cell.
// SHAPE-PRESERVING COMPRESSION: a compact thing may instead be scaled about the eye as a whole (KH[prim] = k, the
// visible thing is eye + k (real - eye)): the central picture is the same, the thing keeps its true proportions (the
// smooth warp flattens every thing by gamma: the cardboard look), only the gaps between things are compressed.  A
// similarity keeps directions, so its eye offset is m E / k and no direction needs converting.

static inline float kh_of(int prim) { return (KH && prim >= 0 && prim < NKH) ? KH[prim] : 0.0f; }

// kc: the eye offset that sees modelled point Pr of primitive prim as the visible world shows it
static inline float cw_kc(int prim, V3 Pr) {
    if (!CW) return 1.0f;
    float kh = kh_of(prim);
    if (kh > 0) return 1.0f / kh;
    float dr = maxf(Pr.z - EYEP.z, 1e-3f);
    return WG * dr / vis_depth(dr);
}

// the real point of visible point Pv
static inline V3 cw_real(V3 Pv) {
    if (!CW) return Pv;
    float dv = maxf(Pv.z - EYEP.z, 1e-3f);
    return add(EYEP, mul(sub(Pv, EYEP), real_depth(dv) / dv));
}

// a visible-world direction at visible point Pv (on any copy) -> the real direction at its modelled point
static inline V3 cw_dir_real(V3 Pv, V3 w) {
    if (!CW) return w;
    float c = floorf(copyc(Pv) + 0.5f);         // the canonical copy (the shear is linear)
    V3 Pc = shear(Pv, -c);
    V3 wc = shear(w, -c);
    V3 q = wq(Pc);
    wc = sub(wc, mul(q, (WG - 1) / WG * wc.z));
    return nrm(shear(wc, c));
}

// and back: a real direction -> the visible one at Pv
static inline V3 cw_dir_vis(V3 Pv, V3 v) {
    if (!CW) return v;
    float c = floorf(copyc(Pv) + 0.5f);
    V3 Pc = shear(Pv, -c);
    V3 vc = shear(v, -c);
    V3 q = wq(Pc);
    vc = add(vc, mul(q, (WG - 1) * vc.z));
    return nrm(shear(vc, c));
}

// ------------------------------------------------------------------------------------------------------------------
// BVH BUILD: a primitive's bounds and centroid (binned SAH, st_geometry)

static void prim_bounds(int p, float *mn, float *mx, float *c) {
    if (p < NTRI) {
        const float *t = TV + p * 9;
        float v[3][3] = {{t[0], t[1], t[2]},
                         {t[0] + t[3], t[1] + t[4], t[2] + t[5]},
                         {t[0] + t[6], t[1] + t[7], t[2] + t[8]}};
        for (int a = 0; a < 3; a++) {
            mn[a] = fminf(v[0][a], fminf(v[1][a], v[2][a]));
            mx[a] = fmaxf(v[0][a], fmaxf(v[1][a], v[2][a]));
            c[a] = (v[0][a] + v[1][a] + v[2][a]) / 3;
        }
        return;
    }
    const float *s = SPH + (p - NTRI) * 4;
    for (int a = 0; a < 3; a++) {
        mn[a] = s[a] - s[3];
        mx[a] = s[a] + s[3];
        c[a] = s[a];
    }
}

// ------------------------------------------------------------------------------------------------------------------
// IMAGE TEXTURES

// the four texels around (u, v) on a w x h image that wraps, and the weights between them (OBJ: v runs upward)
typedef struct { int xa, xb, ya, yb; float tx, ty; } Texels;
static inline Texels texels_at(float u, float v, int w, int h) {
    float fx = (u - floorf(u)) * w - 0.5f;
    float fy = (1 - (v - floorf(v))) * h - 0.5f;
    int x0 = (int)floorf(fx);
    int y0 = (int)floorf(fy);
    Texels q;
    q.tx = fx - x0;
    q.ty = fy - y0;
    q.xa = wrapi(x0, w);
    q.xb = wrapi(q.xa + 1, w);
    q.ya = wrapi(y0, h);
    q.yb = wrapi(q.ya + 1, h);
    return q;
}

static inline float bilerp(float a, float b, float e, float f, float tx, float ty) {
    return (a * (1 - tx) + b * tx) * (1 - ty) + (e * (1 - tx) + f * tx) * ty;
}

// texture ti at (u, v), from mip level lod (out: RGBA, linear)
static void tex_sample(int ti, float u, float v, float lod, float *out) {
    const Tex *T = &TEXS[ti];
    const TexLev *l = &T->lev[clampi((int)lod, 0, T->nlev - 1)];
    Texels q = texels_at(u, v, l->w, l->h);
    const unsigned char *p00 = l->px + ((size_t)q.ya * l->w + q.xa) * 4;
    const unsigned char *p10 = l->px + ((size_t)q.ya * l->w + q.xb) * 4;
    const unsigned char *p01 = l->px + ((size_t)q.yb * l->w + q.xa) * 4;
    const unsigned char *p11 = l->px + ((size_t)q.yb * l->w + q.xb) * 4;
    for (int c = 0; c < 4; c++) {
        if (c < 3 && !T->lin) {
            out[c] = bilerp(SRGB2LIN[p00[c]], SRGB2LIN[p10[c]], SRGB2LIN[p01[c]], SRGB2LIN[p11[c]], q.tx, q.ty);
        } else {
            out[c] = bilerp(p00[c] / 255.0f, p10[c] / 255.0f, p01[c] / 255.0f, p11[c] / 255.0f, q.tx, q.ty);
        }
    }
}

// a triangle's texture coordinates at barycentric (u, v)
static inline void tri_uv(int p, float u, float v, float *uv) {
    const float *q = TUV + p * 6;
    float w = 1 - u - v;
    uv[0] = w * q[0] + u * q[2] + v * q[4];
    uv[1] = w * q[1] + u * q[3] + v * q[5];
}

// the colour texture of primitive p when its alpha is not all opaque (0: none)
static inline const Tex *alpha_tex(int p) {
    if (p >= NTRI) return 0;
    int ti = (int)MAT[TM[p] * MS + MAT_IMG_COL] - 1;
    if (ti < 0 || ti >= NTEX) return 0;
    const Tex *T = &TEXS[ti];
    return T->aopaque ? 0 : T;
}

// bilinear alpha (0..255) of T at texture point uv: from the alpha-only copy of level 1, as tex_sample's level 1 would
// give it, at a quarter of the cost (shadow rays through foliage test it millions of times)
static inline float alpha_at(const Tex *T, const float *uv) {
    Texels q = texels_at(uv[0], uv[1], T->aw, T->ah);
    const unsigned char *Al = T->alpha;
    return bilerp(Al[(size_t)q.ya * T->aw + q.xa], Al[(size_t)q.ya * T->aw + q.xb],
                  Al[(size_t)q.yb * T->aw + q.xa], Al[(size_t)q.yb * T->aw + q.xb], q.tx, q.ty);
}

// 1: this point of the triangle is cut out (alpha below the material's cut-off)
static int alpha_cut(int p, float u, float v) {
    const Tex *T = alpha_tex(p);
    if (!T) return 0;
    float uv[2];
    tri_uv(p, u, v, uv);
    float cut = MAT[TM[p] * MS + MAT_ALPHA_CUT];
    return alpha_at(T, uv) < 255.0f * or_default(cut, 0.5f);
}

// ------------------------------------------------------------------------------------------------------------------
// SHEER: a surface with holes finer than a pixel - net curtain, tulle, gauze, insect screen, a veil of rain or dust on
// glass.  Light passes straight through its open share; the eye's ray meets it as a surface AND goes on to what lies
// behind, and the pixel is the two blended by that share.  Each layer keeps its own repeat, so one pixel carries two
// depths: a single depth map cannot hold this, a periodic world gets it for free (stereo transparency, Akerstrom &
// Todd 1988; Tsirlin, Allison & Wilcox 2008: two depths read at once when the nearer layer is sparse).  Seen at a
// slant the threads close the holes (open share ^ (1 / cos)), so folds of a sheer curtain read as denser bands - the
// cue painters use for net curtains.  Shadow and bounce rays pass its holes by a world-locked dither (stochastic
// transparency, Enderton et al. 2010): the shadow of a net is a fine pattern fixed in the world.
// PHANTOM: a surface only the eye rays meet (no shadow, reflection, bounce or light ray does), shaded as what lies
// behind it on the central repeat's line of sight - so it is not in the flat picture, only in its repeat (see
// eye_sample_from).

static inline float prim_slot(int p, int slot) { return MAT ? MAT[(size_t)prim_mat(p) * MS + slot] : 0; }
static inline float mat_sheer(int p) { return prim_slot(p, MAT_SHEER); }
static inline float mat_phantom(int p) { return prim_slot(p, MAT_PHANTOM); }

// 0..1: the thread a lace texture draws, from its alpha (0: no alpha)
static float tex_cover(int p, float u, float v) {
    const Tex *T = alpha_tex(p);
    if (!T) return 0;
    float uv[2];
    tri_uv(p, u, v, uv);
    return alpha_at(T, uv) / 255.0f;
}

// the share of light that passes a sheer surface at this point (0: none, or not sheer); cosv: cosine of the ray to it
static float sheer_open(int p, float u, float v, float cosv) {
    float sh = mat_sheer(p);
    if (sh <= 0) return 0;
    float open = sh * (1 - tex_cover(p, u, v));         // the open share, less the thread a lace texture draws
    if (nonfinite(open) || open <= 1e-6f) return 0;     // (fast-math powf(0, y) is not 0)
    float c = fabsf(cosv);
    if (nonfinite(c) || c > 1) c = 1;                   // (a sliver triangle has no normal)
    if (c < 0.05f) c = 0.05f;
    return open >= 1 ? 1 : powf(open, 1.0f / c);
}

// ------------------------------------------------------------------------------------------------------------------
// PRESENCE AND DRIFT (see PER-COPY WORLDS, DRIFT FIELDS)

static inline int copy_slot(int n) { return clampi(n + 32, 0, 63); }       // copy n's bit in the presence masks
static inline int present(int obj, int n) {
    if (!OPRES || obj < 0 || obj >= NOBJ_P) return 1;
    return (int)((OPRES[obj] >> copy_slot(n)) & 1u);
}

static inline int mat_drift(int mi) { return (MDRIFT && mi >= 0 && mi < NMD) ? MDRIFT[mi] : -1; }
static inline const float *drift_consts(int di) { return DRL + (size_t)di * (DCONST + DNU * DCH); }

// drift di's channels at picture position u (o: DCH floats)
static inline void drift_at(int di, float u, float *o) {
    const float *L = drift_consts(di) + DCONST;
    float f = (u + 0.5f) * 0.5f * (DNU - 1);
    if (f < 0) f = 0;
    if (f > DNU - 1.001f) f = DNU - 1.001f;
    int i = (int)f;
    float t = f - i;
    for (int c = 0; c < DCH; c++) o[c] = L[i * DCH + c] * (1 - t) + L[(i + 1) * DCH + c] * t;
}

// ------------------------------------------------------------------------------------------------------------------
// THE HIT FILTER (sheartrace calls it for flagged primitives; a hit counts only if it returns 0).  o, d: the ray mapped
// into the canonical copy, so the points below are canonical points.

static inline V3 ray_point(const float o[3], const float d[3], float t) {
    return V(o[0] + d[0] * t, o[1] + d[1] * t, o[2] + d[2] * t);
}

// a hash of a ray's direction
static inline uint32_t dir_hash(const float d[3]) {
    uint32_t x = (uint32_t)(int)floorf(d[0] * 4096.0f) * 2654435761u;
    uint32_t y = (uint32_t)(int)floorf(d[1] * 4096.0f) * 40503u;
    uint32_t z = (uint32_t)(int)floorf(d[2] * 4096.0f);
    return hash32(x ^ y ^ z);
}

// an object that varies per copy: absent from this copy, or dissolved here by its drift (each card of two triangles
// has its own threshold)
static int filter_vary(int p, float t, const float o[3], const float d[3]) {
    int cp = st_current_copy() + VOFF;
    if (!present(prim_obj(p), cp)) return 1;
    int di = mat_drift(prim_mat(p));
    if (di < 0) return 0;
    float dr[DCH];
    drift_at(di, pic_u(shear(ray_point(o, d, t), (float)cp)), dr);
    return dr[DR_KEEP] < 0.999f && hash_unit(hash32((uint32_t)(p >> 1) * 747796405u + 2891336453u)) >= dr[DR_KEEP];
}

// a clipped primitive counts only inside the central slice (copy coordinate in [-1/2, 1/2))
static int filter_clip(float t, const float o[3], const float d[3]) {
    V3 q = ray_point(o, d, t);
    float c = q.x / (A * maxf(q.z, 1e-3f));
    return c < -0.5f || c >= 0.5f;
}

// a sheer surface: the eye's ray meets it as a surface unless it is all holes; other rays pass by a world-locked
// dither.  The ray's direction joins the hash: the several rays of a soft shadow see different holes, so a net's
// shadow is its open share, softened, instead of a frozen grit (each is still fixed in the world).
static int filter_sheer(int p, float t, float u, float v, const float o[3], const float d[3]) {
    if (SHEER_HIT) return sheer_open(p, u, v, 1) >= 0.999f;
    V3 q = ray_point(o, d, t);
    float cs = 0.5f * (D + maxf(q.z, 0)) / D;           // half a picture pixel
    uint32_t h = cell_hash(q, cs, (uint32_t)p * 2654435761u ^ dir_hash(d));
    return hash_unit(h) < sheer_open(p, u, v, 1);
}

// alpha-tested primitives: phantoms (met by the eye's first ray only), sheer surfaces, cut-outs
static int filter_alpha(int p, float t, float u, float v, const float o[3], const float d[3]) {
    if (PHANTOM && mat_phantom(p) > 0) return !PH_EYE;
    if (mat_sheer(p) > 0) return filter_sheer(p, t, u, v, o, d);
    return alpha_cut(p, u, v);
}

static int engine_filter(void *user, int p, float t, float u, float v, const float o[3], const float d[3]) {
    (void)user;
    unsigned char f = PF[p];
    if ((f & ST_F_VARY) && filter_vary(p, t, o, d)) return 1;
    if ((f & ST_F_CLIP) && filter_clip(t, o, d)) return 1;
    if (f & ST_F_ALPHA) return filter_alpha(p, t, u, v, o, d);
    return 0;
}

// ------------------------------------------------------------------------------------------------------------------
// TRACING in the sheared world: every copy of the canonical scene the ray crosses (sheartrace.h).  The eyes trace the
// visible world (SCNV, when there is one); light, shadow and bounce rays trace the modelled world (SCN).

typedef st_hit Hit;

static inline int trace(const st_scene *s, V3 o, V3 d, float tmin, float tmax, int mode, Hit *h) {
    float oo[3] = {o.x, o.y, o.z};
    float dd[3] = {d.x, d.y, d.z};
    return st_world(s, oo, dd, tmin, tmax, mode, h);
}

static inline const st_scene *eye_scene(void) { return SCNV ? SCNV : SCN; }

static inline int world_trace(V3 o, V3 d, float tmin, float tmax, int mode, Hit *h) {
    return trace(SCN, o, d, tmin, tmax, mode, h);
}

static inline int eye_trace(V3 o, V3 d, float tmin, float tmax, int mode, Hit *h) {
    return trace(eye_scene(), o, d, tmin, tmax, mode, h);
}

// 1: something opaque in the modelled world blocks the ray before tmax
static inline int occluded(V3 o, V3 d, float tmax) {
    Hit h;
    return trace(SCN, o, d, 0, tmax, ST_SHADOW, &h);
}

// ------------------------------------------------------------------------------------------------------------------
// THE MODELLED POINT of a visible hit (two worlds): the same primitive at the same (u, v), on the same copy

// a vertex attribute (three corners of three floats) at barycentric (w, u, v)
static inline V3 bary3(const float *c, float w, float u, float v) {
    return V(w * c[0] + u * c[3] + v * c[6], w * c[1] + u * c[4] + v * c[7], w * c[2] + u * c[5] + v * c[8]);
}

// a point of triangle T (v0, e1, e2) at (u, v)
static inline V3 tri_point(const float *T, float u, float v) {
    return V(T[0] + u * T[3] + v * T[6], T[1] + u * T[4] + v * T[7], T[2] + u * T[5] + v * T[8]);
}

// a sphere: the same point of it, by its own centre and radius
static V3 model_point_sphere(int si, int copy, V3 Pvis) {
    if (!SPHV || si >= NSPH) return Pvis;
    const float *Sm = SPH + (size_t)si * 4;
    const float *Sv = SPHV + (size_t)si * 4;
    V3 Pc = shear(Pvis, (float)-copy);
    float k = Sm[3] / maxf(Sv[3], 1e-9f);
    return shear(V(Sm[0] + (Pc.x - Sv[0]) * k, Sm[1] + (Pc.y - Sv[1]) * k, Sm[2] + (Pc.z - Sv[2]) * k), (float)copy);
}

// Compression in two worlds moves every point only along its central eye ray (the warp, the things scaled about the
// eye, the contact patches), so the modelled point is where that ray meets the modelled triangle T.  (The visible
// triangle's barycentrics alone are an affine guess, off by a fraction of the triangle's width: on a long ground strip
// that puts shadows and textures metres away.)  Double precision: triangles can be hundreds of thousands of units
// long.  Returns 1 with the canonical point *P and its (u, v) when the ray meets T's plane near the triangle.
static int eye_ray_on_triangle(const float *T, V3 Pc, float *pu, float *pv, V3 *P) {
    double ox = EYEP.x, oy = EYEP.y, oz = EYEP.z;
    double dx = Pc.x - ox, dy = Pc.y - oy, dz = Pc.z - oz;
    double ax = T[3], ay = T[4], az = T[5];
    double bx = T[6], by = T[7], bz = T[8];
    double nx = ay * bz - az * by, ny = az * bx - ax * bz, nz = ax * by - ay * bx;
    double dn = nx * dx + ny * dy + nz * dz;
    double nn = sqrt(nx * nx + ny * ny + nz * nz);
    double dd = sqrt(dx * dx + dy * dy + dz * dz);
    if (!(fabs(dn) > 1e-9 * nn * dd)) return 0;        // the ray runs along the plane

    double t = (nx * (T[0] - ox) + ny * (T[1] - oy) + nz * (T[2] - oz)) / dn;
    double px = ox + dx * t - T[0], py = oy + dy * t - T[1], pz = oz + dz * t - T[2];
    double d00 = ax * ax + ay * ay + az * az;
    double d01 = ax * bx + ay * by + az * bz;
    double d11 = bx * bx + by * by + bz * bz;
    double d20 = px * ax + py * ay + pz * az;
    double d21 = px * bx + py * by + pz * bz;
    double den = d00 * d11 - d01 * d01;
    if (!(t > 0 && den > 0)) return 0;

    double u2 = (d11 * d20 - d01 * d21) / den;
    double v2 = (d00 * d21 - d01 * d20) / den;
    if (!(u2 > -0.25 && v2 > -0.25 && u2 + v2 < 1.25)) return 0;
    *pu = (float)u2;
    *pv = (float)v2;
    *P = V((float)(ox + dx * t), (float)(oy + dy * t), (float)(oz + dz * t));
    return 1;
}

// the modelled point of visible hit Pvis (primitive prim at (*pu, *pv), on copy copy); updates *pu, *pv to match it
static inline V3 model_point(int prim, float *pu, float *pv, int copy, V3 Pvis) {
    if (!SCNV) return Pvis;
    if (prim >= NTRI) return model_point_sphere(prim - NTRI, copy, Pvis);
    const float *T = TV + (size_t)prim * 9;
    V3 P;
    if (CW && eye_ray_on_triangle(T, shear(Pvis, (float)-copy), pu, pv, &P)) return shear(P, (float)copy);
    return shear(tri_point(T, *pu, *pv), (float)copy);
}

// ------------------------------------------------------------------------------------------------------------------
// GEOMETRY AT A HIT: worked out on the canonical primitive, then sheared onto the hit's copy

typedef struct {
    V3 P, Ng, N;                    // on the hit's copy: position, geometric normal, shading normal
    V3 Pc;                          // the canonical primitive's own point: textures live here
    V3 T;                           // tangent along the texture's u, on the hit's copy (0: none)
    int mat, obj, prim, copy;
    float uv[2];                    // texture coordinates
    float tsgn;                     // +-1: whether the texture's v runs along cross(N, T) or against it
    float curv;                     // signed curvature: positive where the normals fan out (convex)
    float trap;                     // an implicit surface's colour coordinate (0..1)
    int imp;                        // the implicit surface (-1: none)
} Geo;

// curvature from how the vertex normals turn along the edges (0 on a flat face)
static float tri_curvature(const float *T, const float *N) {
    V3 e1 = V(T[3], T[4], T[5]);
    V3 e2 = V(T[6], T[7], T[8]);
    float l1 = len(e1);
    float l2 = len(e2);
    float d1 = dot(sub(V(N[3], N[4], N[5]), V(N[0], N[1], N[2])), e1) / maxf(l1 * l1, 1e-12f);
    float d2 = dot(sub(V(N[6], N[7], N[8]), V(N[0], N[1], N[2])), e2) / maxf(l2 * l2, 1e-12f);
    return fabsf(d1) > fabsf(d2) ? d1 : d2;
}

// the canonical normals of triangle prim at (u, v): geometric (on the shading normal's side) and shading
static void triangle_geo(int prim, float u, float v, Geo *g, V3 *Ngc, V3 *Nc) {
    const float *T = TV + prim * 9;
    const float *N = TN + prim * 9;
    *Ngc = nrm(cross(V(T[3], T[4], T[5]), V(T[6], T[7], T[8])));
    *Nc = nrm(bary3(N, 1 - u - v, u, v));
    if (dot(*Ngc, *Nc) < 0) *Ngc = mul(*Ngc, -1);
    g->mat = TM[prim];
    g->obj = TO[prim];
    g->curv = tri_curvature(T, N);
    tri_uv(prim, u, v, g->uv);
}

// triangle prim's tangent at (u, v), on the hit's copy (a direction: sheared like the points)
static inline V3 tri_tangent(int prim, float u, float v, int copy) {
    V3 tc = bary3(TTAN + prim * 9, 1 - u - v, u, v);
    return V(tc.x + copy * A * tc.z, tc.y, tc.z);
}

// an implicit surface (k): its normal travels in the hit's (u, v), its colour coordinate is the orbit trap
static void implicit_geo(int k, int prim, float u, float v, int copy, V3 Pc, Geo *g, V3 *Ngc, V3 *Nc) {
    *Nc = *Ngc = oct_dec(u, v);
    g->curv = 0;
    g->mat = SM[prim - NTRI];
    g->obj = SO[prim - NTRI];
    g->trap = imp_trap(k, Pc, copy + VOFF);
    g->imp = k;
    g->uv[0] = g->trap;
    g->uv[1] = 0.5f;
}

static void sphere_geo(int prim, V3 Pc, Geo *g, V3 *Ngc, V3 *Nc) {
    const float *S = SPH + (prim - NTRI) * 4;
    V3 n = nrm(sub(Pc, V(S[0], S[1], S[2])));
    *Nc = *Ngc = n;
    g->curv = 1.0f / maxf(S[3], 1e-6f);
    g->mat = SM[prim - NTRI];
    g->obj = SO[prim - NTRI];
    g->uv[0] = 0.5f + atan2f(n.z, n.x) / (2 * PI);
    g->uv[1] = 0.5f - asinf(clampf(n.y, -1, 1)) / PI;
}

// (P, Pc and the tangent are stored last, in this order: stored otherwise, the compiler vectorizes the tangent
// differently and the last bit of its rounding changes)
static void hit_geo(int prim, float u, float v, int copy, V3 Pworld, Geo *g) {
    int k = imp_of(prim);
    V3 Pc = shear(Pworld, (float)-copy);
    V3 Ngc, Nc;
    V3 tangent = V(0, 0, 0);
    float tsgn = 1.0f;
    g->imp = -1;
    g->trap = 0.5f;
    if (prim < NTRI) {
        triangle_geo(prim, u, v, g, &Ngc, &Nc);
        if (TTAN) {
            tangent = tri_tangent(prim, u, v, copy);
            tsgn = TTSG[prim];
        }
    } else if (k >= 0) {
        implicit_geo(k, prim, u, v, copy, Pc, g, &Ngc, &Nc);
    } else {
        sphere_geo(prim, Pc, g, &Ngc, &Nc);
    }
    g->P = Pworld;
    g->Pc = Pc;
    g->prim = prim;
    g->copy = copy;
    g->T = tangent;
    g->tsgn = tsgn;
    g->Ng = shearN(Ngc, (float)copy);
    g->N = shearN(Nc, (float)copy);
}
