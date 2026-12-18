// world.h - dapple, depth compression, textures, the hit filter, tracing, hit geometry.  Part of stracer.c (a unity build): included in order, never on its own.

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

