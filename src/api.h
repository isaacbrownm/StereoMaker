// api.h - the exported API (called from Python through ctypes).  Part of stracer.c (a unity build): included in order, never on its own.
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
        if (PF[p] & ST_F_GLASS) HAS_GLASS = 1;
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
        if (PF[p] & ST_F_CLIP) continue;                       // clipped to its repeat: never reaches past its edges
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
        if (!(PF[i] & ST_F_CLIP)) for (int q = 0; q < 3; q++) cext = maxf(cext, fabsf(t[q * 3] / (A * maxf(t[q * 3 + 2], 1.0f))) + 0.02f);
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
    PHANTOM = 0; for (int i = 0; i < n; i++) if (MAT[(size_t)i * MS + MAT_PHANTOM] > 0) PHANTOM = 1;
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
                    if (SEP2BUF) s2acc[x] += SB[i].kind != SK_NONE ? (S[i].al > 0.5f ? S[i].sep : SB[i].sep) : S[i].sep;
                    if (VARBUF && (samp_optic(&S[i]) || SB[i].kind != SK_NONE)) vacc[x] += 1000.0f;       // v27: optics (and sheer: two depths) keep each repeat's own view, as lustre does
                    else if (VARBUF && ((OVARY && (S[i].kind == SK_SURF || S[i].kind == SK_MIRROR) && S[i].obj >= 0 && S[i].obj < NOBJ_P && OVARY[S[i].obj]) || samp_varies(&S[i])))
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

