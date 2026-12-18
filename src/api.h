// api.h - the exported API (called from Python through ctypes).  Entry points that belong to one part live there:
// st_implicits* (implicit.h), st_dapple (world.h), st_cloud_aspect (sky.h), st_volumes, st_fog_* (media.h),
// st_highlights, st_aa_borrow (render.h), st_caustic* (caustics.h), st_denoise* (denoise.h), st_perlin* (noise.h).

// per-pixel buffers the caller owns, written by st_render_aux next to rgb and sep (0: not wanted)
static float *VARBUF;      // how much its samples see what differs per copy (samp_var_weight)
static float *SEP2BUF;     // the separation of its other layer, where a sheer shows two (else its own)
static float *DEPTHBUF;    // 3 per pixel: mean ln(modelled depth D + z) of its surface samples, their share, the object

// ------------------------------------------------------------------------------------------------------------------
// CAMERA AND SCENE

static void world_place(void);

void st_camera(int w, int h, float e, float d, float xc, float yh) {
    W = w;
    H = h;
    E = e;
    D = d;
    A = E / D;
    XC = xc;
    YH = yh;
    EYEP = V(0, 0, -D);
    RD_STALE = 1;
    LG_DIRTY = 1;
    noise_init(1234);
    DET_K = w / 7680.0f;
    if (SCN) world_place();             // a scene already given: its shear, slab and reach follow the new camera
}

// a triangle given by its three corners (9 floats), stored as v0, e1, e2
static inline void tri_edges(const float *t, float *o) {
    for (int a = 0; a < 3; a++) {
        o[a] = t[a];
        o[3 + a] = t[3 + a] - t[a];
        o[6 + a] = t[6 + a] - t[a];
    }
}

// how far a point reaches in copy units (|copy coordinate|, kept finite near the picture plane)
static inline float copy_reach(const float *v) { return fabsf(v[0] / (A * maxf(v[2], 1.0f))); }

// The world slab is never nearer than D / 8 (separation E / 9: nothing there can be fused).  A world that reaches the
// eye (an imported city's ground runs on behind the camera) would take the slab to z ~ 0, where the copy coordinate
// runs off to infinity: a ray then spends its copies next to the eye and skips the ones it meets (wedge-shaped holes).
static inline float slab_near(float zmin) { return fmaxf(zmin, 0.125f * D); }

// a built scene placed in the sheared world: its slab, how far it reaches in copies, the engine's hit filter
static void world_setup(st_scene *s, const float *bmn, const float *bmx, float cext) {
    st_set_world(s, A, bmn, bmx);
    st_set_copy_extent(s, cext);
    st_set_filter(s, engine_filter, 0);
}

static void visible_free(void) {
    st_free(SCNV);
    SCNV = 0;
    free(TVV);
    TVV = 0;
    free(SPHV);
    SPHV = 0;
    free(RHA);
    free(RHB);
    RHA = RHB = 0;
    NRH = 0;
    RH_SPH = 0;
}

static void tangents_free(void) {
    free(TTAN);
    free(TTSG);
    TTAN = 0;
    TTSG = 0;
}

static void geometry_free(void) {
    free(TV);
    free(TN);
    free(TM);
    free(TO);
    free(SPH);
    free(SM);
    free(SO);
    free(PF);
    free(TUV);
    free(TUVS);
    st_free(SCN);
    SCN = 0;
    visible_free();
    tangents_free();
}

// a primitive's bounds (for the BVH build and the world slab)
static void prim_bounds(int p, float *mn, float *mx) {
    if (p < NTRI) {
        const float *t = TV + p * 9;
        float v[3][3] = {{t[0], t[1], t[2]},
                         {t[0] + t[3], t[1] + t[4], t[2] + t[5]},
                         {t[0] + t[6], t[1] + t[7], t[2] + t[8]}};
        for (int a = 0; a < 3; a++) {
            mn[a] = fminf(v[0][a], fminf(v[1][a], v[2][a]));
            mx[a] = fmaxf(v[0][a], fmaxf(v[1][a], v[2][a]));
        }
        return;
    }
    const float *s = SPH + (p - NTRI) * 4;
    for (int a = 0; a < 3; a++) {
        mn[a] = s[a] - s[3];
        mx[a] = s[a] + s[3];
    }
}

// The largest stretch of a triangle's texture mapping (texture units per world unit), so mip levels never alias.
// t: the corners, q: their texture coordinates.
static float tex_stretch(const float *t, const float *q) {
    V3 e1 = V(t[3] - t[0], t[4] - t[1], t[5] - t[2]), e2 = V(t[6] - t[0], t[7] - t[1], t[8] - t[2]);
    float d1u = q[2] - q[0], d1v = q[3] - q[1], d2u = q[4] - q[0], d2v = q[5] - q[1];
    float g11 = dot(e1, e1), g12 = dot(e1, e2), g22 = dot(e2, e2), det = g11 * g22 - g12 * g12;
    if (det <= 1e-20f) return 0;
    float j11 = d1u * d1u + d1v * d1v, j12 = d1u * d2u + d1v * d2v, j22 = d2u * d2u + d2v * d2v;
    // K = G^-1 J; largest eigenvalue of a 2x2
    float k11 = (g22 * j11 - g12 * j12) / det, k12 = (g22 * j12 - g12 * j22) / det;
    float k21 = (g11 * j12 - g12 * j11) / det, k22 = (g11 * j22 - g12 * j12) / det;
    float tr = k11 + k22, dd = k11 * k22 - k12 * k21, disc = sqrtf(maxf(tr * tr / 4 - dd, 0));
    return sqrtf(maxf(tr / 2 + disc, 0));
}

static void copy_primitives(const float *tri, const float *tnrm, const int *tmat, const int *tobj,
                            const float *sph, const int *smat, const int *sobj, const unsigned char *pflag) {
    TV = malloc(sizeof(float) * 9 * (NTRI + 1));
    TN = malloc(sizeof(float) * 9 * (NTRI + 1));
    TM = malloc(sizeof(int) * (NTRI + 1));
    TO = malloc(sizeof(int) * (NTRI + 1));
    SPH = malloc(sizeof(float) * 4 * (NSPH + 1));
    SM = malloc(sizeof(int) * (NSPH + 1));
    SO = malloc(sizeof(int) * (NSPH + 1));
    PF = malloc(NPRIM + 1);
    for (int i = 0; i < NTRI; i++) {
        tri_edges(tri + i * 9, TV + i * 9);
        memcpy(TN + i * 9, tnrm + i * 9, sizeof(float) * 9);
        TM[i] = tmat[i];
        TO[i] = tobj[i];
    }
    memcpy(SPH, sph, sizeof(float) * 4 * NSPH);
    memcpy(SM, smat, sizeof(int) * NSPH);
    memcpy(SO, sobj, sizeof(int) * NSPH);
    memcpy(PF, pflag, NPRIM);
    MAT_CHECKED = 0;
}

// BMIN, BMAX: the slab around every primitive's box (pmn, pmx), padded so a flat scene (one ground plane) still has one
static void world_slab(const float *pmn, const float *pmx) {
    float bmn[3] = {1e30f, 1e30f, 1e30f}, bmx[3] = {-1e30f, -1e30f, -1e30f};
    for (int p = 0; p < NPRIM; p++) for (int a = 0; a < 3; a++) {
        bmn[a] = fminf(bmn[a], pmn[p * 3 + a]);
        bmx[a] = fmaxf(bmx[a], pmx[p * 3 + a]);
    }
    for (int a = 0; a < 3; a++) {
        float pad = 1.0f + 1e-4f * (bmx[a] - bmn[a]);
        BMIN[a] = bmn[a] - pad;
        BMAX[a] = bmx[a] + pad;
    }
    // ...but never in front of the picture plane when nothing is: the copy coordinate x / (a z) runs away near z = 0,
    // and a slab reaching there (a world many thousand times deeper than D pads it that far) makes rays skip copies
    if (bmn[2] > 0) BMIN[2] = fmaxf(BMIN[2], 0.5f * bmn[2]);
    BMIN[2] = slab_near(BMIN[2]);
}

// how far the canonical scene reaches in copy units (CEXT): triangles by their corners, spheres by their box
static float copy_extent(const float *tri, const float *pmn, const float *pmx) {
    float cext = 0.5f;
    for (int p = 0; p < NPRIM; p++) {
        if (PF[p] & ST_F_CLIP) continue;                       // clipped to its repeat: never reaches past its edges
        if (p < NTRI) {
            for (int q = 0; q < 3; q++) cext = maxf(cext, copy_reach(tri + p * 9 + q * 3));
            continue;
        }
        float zmin = maxf(pmn[p * 3 + 2], 1.0f), zmax = maxf(pmx[p * 3 + 2], 1.0f);
        float c1 = pmn[p * 3] / (A * zmin), c2 = pmx[p * 3] / (A * zmin);
        float c3 = pmn[p * 3] / (A * zmax), c4 = pmx[p * 3] / (A * zmax);
        cext = maxf(cext, maxf(maxf(fabsf(c1), fabsf(c2)), maxf(fabsf(c3), fabsf(c4))));
    }
    return cext + 0.02f;
}

// the canonical scene placed again in the sheared world, for a camera that changed after it was given
static void world_place(void) {
    float *pmn = malloc(sizeof(float) * 3 * (NPRIM + 1)), *pmx = malloc(sizeof(float) * 3 * (NPRIM + 1));
    float *tri = malloc(sizeof(float) * 9 * (NTRI + 1));
    for (int p = 0; p < NPRIM; p++) prim_bounds(p, pmn + p * 3, pmx + p * 3);
    for (int i = 0; i < NTRI; i++) for (int a = 0; a < 3; a++) {          // the corners again, from v0 and the edges
        const float *t = TV + i * 9;
        tri[i * 9 + a] = t[a];
        tri[i * 9 + 3 + a] = t[a] + t[3 + a];
        tri[i * 9 + 6 + a] = t[a] + t[6 + a];
    }
    world_slab(pmn, pmx);
    CEXT = copy_extent(tri, pmn, pmx);
    world_setup(SCN, BMIN, BMAX, CEXT);
    free(pmn);
    free(pmx);
    free(tri);
}

// The canonical scene: ntri triangles (9 floats: corners; tnrm: 9 floats of vertex normals; tuv (may be 0): 6 floats
// of texture coordinates), nsph spheres (centre, radius), per primitive a material, an object id and ST_F_ flags.
// Returns the number of BVH nodes.
int st_geometry(int ntri, const float *tri, const float *tnrm, const int *tmat, const int *tobj, int nsph,
                const float *sph, const int *smat, const int *sobj, const unsigned char *pflag, const float *tuv) {
    NTRI = ntri;
    NSPH = nsph;
    NPRIM = ntri + nsph;
    geometry_free();
    TUV = calloc((size_t)6 * (ntri + 1), sizeof(float));
    TUVS = calloc((size_t)ntri + 1, sizeof(float));
    if (tuv) memcpy(TUV, tuv, sizeof(float) * 6 * ntri);
    for (int i = 0; i < ntri; i++) TUVS[i] = tex_stretch(tri + i * 9, TUV + i * 6);
    copy_primitives(tri, tnrm, tmat, tobj, sph, smat, sobj, pflag);
    HAS_GLASS = 0;
    for (int p = 0; p < NPRIM; p++) if (PF[p] & ST_F_GLASS) HAS_GLASS = 1;

    float *pmn = malloc(sizeof(float) * 3 * NPRIM), *pmx = malloc(sizeof(float) * 3 * NPRIM);
    for (int p = 0; p < NPRIM; p++) prim_bounds(p, pmn + p * 3, pmx + p * 3);
    world_slab(pmn, pmx);
    CEXT = copy_extent(tri, pmn, pmx);
    free(pmn);
    free(pmx);

    SCN = st_build(NTRI, TV, NSPH, SPH, PF);
    world_setup(SCN, BMIN, BMAX, CEXT);
    implicit_attach();
    RD_STALE = 1;
    return st_nodes(SCN);
}

static int visible_build(const float *tri, const unsigned char *flags);

// TWO WORLDS: the triangles the eyes see (same count and order as st_geometry's, absolute corners, 9 floats each), and
// optionally the spheres (same count); ntri = 0 goes back to one world.  Call after st_geometry (and st_implicits).
// The slab and copy extent cover both worlds.  Returns the number of BVH nodes, or -1 on a count mismatch.
int st_visible_geometry(int ntri, const float *tri, int nsph, const float *sph) {
    RD_USER = 1;
    visible_free();
    if (ntri <= 0) return 0;
    if (ntri != NTRI || (nsph > 0 && nsph != NSPH)) return -1;
    if (nsph > 0) {
        SPHV = malloc(sizeof(float) * 4 * (size_t)nsph);
        memcpy(SPHV, sph, sizeof(float) * 4 * (size_t)nsph);
    }
    return visible_build(tri, PF);
}

// the visible world from its absolute triangle corners (TVV is made here) and SPHV (if set); flags: per primitive
static int visible_build(const float *tri, const unsigned char *flags) {
    int ntri = NTRI;
    TVV = malloc(sizeof(float) * 9 * ((size_t)ntri + 1));
    float bmn[3], bmx[3], cext = CEXT;
    for (int a = 0; a < 3; a++) {
        bmn[a] = BMIN[a];
        bmx[a] = BMAX[a];
    }
    for (int i = 0; i < ntri; i++) {
        const float *t = tri + (size_t)i * 9;
        tri_edges(t, TVV + (size_t)i * 9);
        for (int q = 0; q < 3; q++) for (int a = 0; a < 3; a++) {
            bmn[a] = fminf(bmn[a], t[q * 3 + a] - 1);
            bmx[a] = fmaxf(bmx[a], t[q * 3 + a] + 1);
        }
        if (PF[i] & ST_F_CLIP) continue;
        for (int q = 0; q < 3; q++) cext = maxf(cext, copy_reach(t + q * 3) + 0.02f);
    }
    if (SPHV) for (int i = 0; i < NSPH; i++) {
        const float *c = SPHV + (size_t)i * 4;
        for (int a = 0; a < 3; a++) {
            bmn[a] = fminf(bmn[a], c[a] - c[3] - 1);
            bmx[a] = fmaxf(bmx[a], c[a] + c[3] + 1);
        }
        cext = maxf(cext, (fabsf(c[0]) + c[3]) / (A * maxf(c[2] - c[3], 1.0f)) + 0.02f);
    }
    bmn[2] = slab_near(bmn[2]);
    VIS_YTOP = bmn[1];
    SCNV = st_build(NTRI, TVV, NSPH, SPHV ? SPHV : SPH, flags);
    world_setup(SCNV, bmn, bmx, cext);
    implicit_attach();
    return st_nodes(SCNV);
}

// out: BMIN (3), BMAX (3), CEXT
void st_bounds(float *out) {
    for (int a = 0; a < 3; a++) {
        out[a] = BMIN[a];
        out[3 + a] = BMAX[a];
    }
    out[6] = CEXT;
}

// ------------------------------------------------------------------------------------------------------------------
// MATERIALS AND TEXTURES

// n materials of MS floats (the MAT_ slots in scene.h)
void st_materials(int n, const float *m) {
    free(MAT);
    MAT_CHECKED = 0;
    NMAT = n;
    MAT = malloc(sizeof(float) * MS * n);
    memcpy(MAT, m, sizeof(float) * MS * n);
    PHANTOM = 0;
    for (int i = 0; i < n; i++) if (MAT[(size_t)i * MS + MAT_PHANTOM] > 0) PHANTOM = 1;
}

void st_textures_clear(void) {
    for (int i = 0; i < NTEX; i++) {
        for (int l = 0; l < TEXS[i].nlev; l++) free(TEXS[i].lev[l].px);
        free(TEXS[i].alpha);
    }
    free(TEXS);
    TEXS = 0;
    NTEX = 0;
}

// SRGB2LIN: the sRGB decoding of a colour texture's bytes (filled with the first texture)
static void srgb_table_init(void) {
    if (SRGB2LIN[255] > 0) return;
    for (int i = 0; i < 256; i++) {
        float c = i / 255.0f;
        SRGB2LIN[i] = c <= 0.04045f ? c / 12.92f : powf((c + 0.055f) / 1.055f, 2.4f);
    }
}

// mip level b: level a halved (wrapping at its edges, as the texture repeats), each byte the rounded mean of four
static void tex_halve(const TexLev *a, TexLev *b) {
    b->w = a->w > 1 ? a->w / 2 : 1;
    b->h = a->h > 1 ? a->h / 2 : 1;
    b->px = malloc((size_t)b->w * b->h * 4);
    for (int y = 0; y < b->h; y++) for (int x = 0; x < b->w; x++) for (int c = 0; c < 4; c++) {
        int x0 = (2 * x) % a->w, x1 = (2 * x + 1) % a->w, y0 = (2 * y) % a->h, y1 = (2 * y + 1) % a->h;
        int sum = a->px[((size_t)y0 * a->w + x0) * 4 + c] + a->px[((size_t)y0 * a->w + x1) * 4 + c] +
                  a->px[((size_t)y1 * a->w + x0) * 4 + c] + a->px[((size_t)y1 * a->w + x1) * 4 + c];
        b->px[((size_t)y * b->w + x) * 4 + c] = (unsigned char)((sum + 2) / 4);
    }
}

// the alpha of level 1 on its own, for the cut-out test (shadow rays through foliage test it millions of times)
static void tex_alpha(Tex *T) {
    const TexLev *l = &T->lev[T->nlev > 1 ? 1 : 0];
    T->aw = l->w;
    T->ah = l->h;
    T->alpha = malloc((size_t)l->w * l->h);
    int opq = 1;
    for (size_t i = 0; i < (size_t)l->w * l->h; i++) {
        T->alpha[i] = l->px[i * 4 + 3];
        if (T->alpha[i] < 250) opq = 0;
    }
    T->aopaque = opq;
}

// a w x h RGBA8 image (sRGB colour) with its mip chain; returns its id
int st_texture_add(int w, int h, const unsigned char *rgba) {
    srgb_table_init();
    TEXS = realloc(TEXS, sizeof(Tex) * (NTEX + 1));
    Tex *T = &TEXS[NTEX];
    T->nlev = 1;
    T->lin = 0;
    T->lev[0].w = w;
    T->lev[0].h = h;
    T->lev[0].px = malloc((size_t)w * h * 4);
    memcpy(T->lev[0].px, rgba, (size_t)w * h * 4);
    while (T->nlev < 16 && (T->lev[T->nlev - 1].w > 1 || T->lev[T->nlev - 1].h > 1)) {
        tex_halve(&T->lev[T->nlev - 1], &T->lev[T->nlev]);
        T->nlev++;
    }
    tex_alpha(T);
    return NTEX++;
}

// as st_texture_add; linear: the bytes are linear data (normal maps, metal / roughness), not sRGB colour
int st_texture_add2(int w, int h, const unsigned char *rgba, int linear) {
    int i = st_texture_add(w, h, rgba);
    TEXS[i].lin = linear;
    return i;
}

// per-corner tangents for normal maps (call after st_geometry; tan: NTRI*9, sgn: NTRI), or 0 to drop them
void st_tangents(const float *tan, const float *sgn) {
    tangents_free();
    if (!tan) return;
    TTAN = malloc(sizeof(float) * 9 * ((size_t)NTRI + 1));
    TTSG = malloc(sizeof(float) * ((size_t)NTRI + 1));
    memcpy(TTAN, tan, sizeof(float) * 9 * NTRI);
    memcpy(TTSG, sgn, sizeof(float) * NTRI);
}

// ray footprints for texture filtering.  on: bit 0 footprints on, bit 1 no world-locked dice, bit 2 the isotropic disc
// filter at grazing angles (instead of the anisotropic one)
void st_set_footprints(int on) {
    FOOT_ON = on & 1;
    WL_DICE = !(on & 2);
    ANISO = !(on & 4);
}

// drift fields: per material (nmat) its drift (-1: none); ndrift drifts of DCONST + DNU * DCH floats each (scene.h)
void st_set_drift(int nmat, const int *mdrift, int ndrift, const float *lut) {
    free(MDRIFT);
    free(DRL);
    MDRIFT = 0;
    DRL = 0;
    NMD = NDR = 0;
    if (nmat <= 0 || ndrift <= 0) return;
    MDRIFT = malloc(sizeof(int) * nmat);
    memcpy(MDRIFT, mdrift, sizeof(int) * nmat);
    NMD = nmat;
    size_t nlut = (size_t)ndrift * (DCONST + DNU * DCH);
    DRL = malloc(sizeof(float) * nlut);
    memcpy(DRL, lut, sizeof(float) * nlut);
    NDR = ndrift;
}

// ------------------------------------------------------------------------------------------------------------------
// SKY AND LIGHTS

void st_sun(const float *dir, float ang_radius, const float *col) {
    SUN_D = nrm(V(dir[0], dir[1], dir[2]));
    SUN_COS = cosf(ang_radius);
    SUN_TAN = tanf(ang_radius);
    SUN_C = V(col[0], col[1], col[2]);
    IRR_STALE = 1;
}

// the procedural sky: 64 floats (the SKY_ slots in scene.h)
void st_sky(const float *p) {
    memcpy(SKYP, p, sizeof(float) * 64);
    IRR_STALE = 1;
}

// ENV_LR: the panorama averaged down to ENV_LW x ENV_LH, weighting each pixel by its solid angle
static void env_low_res(int w, int h) {
    static double acc[ENV_LW * ENV_LH * 3], wsum[ENV_LW * ENV_LH];        // static: too large for the stack
    memset(acc, 0, sizeof(acc));
    memset(wsum, 0, sizeof(wsum));
    for (int y = 0; y < h; y++) {
        float wy = cosf(((y + 0.5f) / h - 0.5f) * PI);
        int ly = y * ENV_LH / h;
        for (int x = 0; x < w; x++) {
            V3 c = rgbe_px(ENVPX + ((size_t)y * w + x) * 4);
            int q = ly * ENV_LW + x * ENV_LW / w;
            acc[q * 3] += c.x * wy;
            acc[q * 3 + 1] += c.y * wy;
            acc[q * 3 + 2] += c.z * wy;
            wsum[q] += wy;
        }
    }
    for (int q = 0; q < ENV_LW * ENV_LH; q++) {
        // a panorama smaller than the map leaves cells with no pixel of their own: they take the one at their middle
        int x = (int)(((q % ENV_LW) + 0.5f) * w / ENV_LW), y = (int)(((q / ENV_LW) + 0.5f) * h / ENV_LH);
        V3 c = rgbe_px(ENVPX + ((size_t)y * w + x) * 4);
        for (int k = 0; k < 3; k++) ENV_LR[q * 3 + k] = wsum[q] > 0 ? (float)(acc[q * 3 + k] / wsum[q]) : (&c.x)[k];
    }
}

// an HDRI panorama (see HDRI SKY): w x h RGBE pixels (0: none); rot: radians to the right; disc: the sun disc's
// radiance per unit of the sun's colour (1 / (0.7 pi r^2) for a disc of angular radius r)
void st_env(int w, int h, const unsigned char *rgbe, float rot, float strength, int backdrop, float blend, float disc) {
    free(ENVPX);
    ENVPX = 0;
    ENV = 0;
    IRR_STALE = 1;
    if (!rgbe || w <= 0 || h <= 0) return;
    ENVPX = malloc((size_t)w * h * 4);
    memcpy(ENVPX, rgbe, (size_t)w * h * 4);
    ENV = 1;
    ENV_W = w;
    ENV_H = h;
    ENV_ROT = rot;
    ENV_STR = strength;
    ENV_BACK = backdrop;
    ENV_BLEND = clampf(blend, 0.02f, 0.5f);
    ENV_DISC = disc;
    env_low_res(w, h);
}

// n sphere lights of LIGHT_FLOATS: x, y, z, radius, r, g, b, range
void st_lights(int n, const float *l) {
    free(LT);
    NL = n;
    LT = malloc(sizeof(float) * LIGHT_FLOATS * (n + 1));
    memcpy(LT, l, sizeof(float) * LIGHT_FLOATS * n);
    LG_DIRTY = 1;
}

// the water plane at height y (on: there is one); p: 48 floats (the WAT_ slots in scene.h)
void st_water(int on, float y, const float *p) {
    WATER = on;
    WY = y;
    IRR_STALE = 1;
    memcpy(WP, p, sizeof(float) * 48);
    RD_STALE = 1;
}

// how many lights each shading point samples (0: all); gi, sec: the same for bounce and secondary rays
void st_light_budget(int n) { LBUDGET = n; }
void st_light_budget2(int gi, int sec, int adapt) { GI_LBUDGET = gi; SEC_LBUDGET = sec; ADAPT_NSL = adapt; }

// ------------------------------------------------------------------------------------------------------------------
// QUALITY

// samples per shading point (sun, ambient occlusion, lights, gloss), the seam blend, the AO range, the reuse tolerance
void st_quality(int ns_sun, int ns_ao, int ns_light, int ns_gloss, float blend, float ao_range, float tol) {
    NS_SUN = ns_sun;
    NS_AO = ns_ao;
    NS_LIGHT = ns_light;
    NS_GLOSS = ns_gloss;
    BLEND = blend;
    AO_RANGE = ao_range;
    TOL = tol;
}

void st_gi(int bounces, float clamp) { GI_BOUNCES = bounces; GI_CLAMP = clamp; }

// edge anti-aliasing: 2 or 4 times the samples across edges (anything else: off)
void st_aa(int edge) { AA_EDGE = edge == 2 || edge == 4 ? edge : 0; }

// ------------------------------------------------------------------------------------------------------------------
// DEPTH COMPRESSION (see DEPTH COMPRESSION in world.h)

// gamma = 1 turns it off; dn: the engine depth D + Z that keeps its place
void st_warp(float gamma, float dn) {
    WARP = fabsf(gamma - 1.0f) > 1e-6f;
    WG = WARP ? gamma : 1.0f;
    WDN = dn > 0 ? dn : D;
    LG_DIRTY = 1;
    CW = 0;
    RD_STALE = 1;
}

// the same compression in two worlds: the modelled world real, the visible one compressed (st_visible_geometry)
void st_warp_cw(float gamma, float dn) {
    st_warp(gamma, dn);
    if (!WARP) return;
    WARP = 0;
    CW = 1;
}

// per-primitive similarity factors for shape-preserving compression (0: the smooth warp); n = 0 clears them
void st_cw_shapes(int n, const float *kh) {
    free(KH);
    KH = 0;
    NKH = 0;
    if (n <= 0 || !kh) return;
    RD_USER = 1;
    KH = malloc(sizeof(float) * (size_t)n);
    memcpy(KH, kh, sizeof(float) * (size_t)n);
    NKH = n;
}

// per-eye optics under depth compression too (each eye traces the compressed world)
void st_optics_warp(int on) { OPT_WARP = on; }

// ------------------------------------------------------------------------------------------------------------------
// PER-COPY OBJECTS (see PER-COPY WORLDS in scene.h)

// per object: its presence mask over the copies, and whether it varies per copy
void st_set_presence(int nobj, const uint64_t *masks, const unsigned char *vary) {
    free(OPRES);
    free(OVARY);
    OPRES = 0;
    OVARY = 0;
    NOBJ_P = 0;
    if (nobj <= 0) return;
    OPRES = malloc(sizeof(uint64_t) * nobj);
    memcpy(OPRES, masks, sizeof(uint64_t) * nobj);
    OVARY = malloc((size_t)nobj);
    memcpy(OVARY, vary, (size_t)nobj);
    NOBJ_P = nobj;
}

// per object x 64 copies: albedo tint (3) and glow gain (3) (call after st_set_presence)
void st_set_tint(int nobj, const float *tint) {
    free(OTINT);
    OTINT = 0;
    NOBJ_T = 0;
    if (nobj <= 0 || !tint) return;
    OTINT = malloc(sizeof(float) * (size_t)nobj * 64 * 6);
    memcpy(OTINT, tint, sizeof(float) * (size_t)nobj * 64 * 6);
    NOBJ_T = nobj;
}

// per light: the object it belongs to (-1: none), so it comes and goes with it
void st_set_light_objects(int nl, const int *objs) {
    free(LOBJ);
    LOBJ = 0;
    NLOBJ = 0;
    if (nl <= 0) return;
    LOBJ = malloc(sizeof(int) * nl);
    memcpy(LOBJ, objs, sizeof(int) * nl);
    NLOBJ = nl;
    LG_DIRTY = 1;
}

// 1: every copy is shaded in its own world (no light borrowed from the twin)
void st_set_percopy(int on) { PERCOPY = on; }

// true optics: glass and polished metal traced from each repeat's own eye (2: all traced gloss); gain: the eye shift
// per repeat, in eye spacings
void st_set_optics(int on, float gain) { OPTICS = on; OPT_GAIN = gain; }

// ------------------------------------------------------------------------------------------------------------------
// RENDERING

void st_set_varbuf(float *buf) { VARBUF = buf; }
void st_set_sep2buf(float *buf) { SEP2BUF = buf; }
// per pixel (3 floats): the mean log of the modelled depth (D + z) of the surfaces its samples see, the share of its
// samples that see a surface, and their object (-1: none or several).  For measuring roundness (test/roundmeter.py).
void st_set_depthbuf(float *buf) { DEPTHBUF = buf; }

// A sample's VARBUF weight: 1000 where every repeat must keep its own view (optics, a sheer's two depths, lustre),
// 1 where it sees something that differs per copy, else 0.
static float samp_var_weight(const Samp *s, const Samp *sb) {
    if (samp_optic(s) || sb->kind != SK_NONE) return 1000.0f;
    int surf = s->kind == SK_SURF || s->kind == SK_MIRROR;
    int vary_obj = OVARY && surf && s->obj >= 0 && s->obj < NOBJ_P && OVARY[s->obj];
    if (vary_obj || samp_varies(s)) return samp_lustre(s) ? 1000.0f : 1.0f;
    return 0;
}

// A sample's SEP2BUF separation: where a sheer sample also sees what lies behind it (sb), the separation of the layer
// it shows less of (the one samp_sep does not pick); else its own.
static inline float samp_sep2(const Samp *s, const Samp *sb) {
    return sb->kind != SK_NONE ? (s->al > 0.5f ? s->sep : sb->sep) : s->sep;
}

// One thread's buffers: a sample row for do_row (W * OSX samples: see Row), the fog of a picture row (0: no fog; see
// fog_table), and per-pixel sums of colour, of the aux channels (3 per pixel), separation, VARBUF and SEP2BUF.
typedef struct {
    Samp *S, *SB;
    Col *C, *CB;
    float *SEP;
    MEnt *MC;
    unsigned char *MN, *edge;
    Col *ec;
    float *es;
    float *SL, *FT;
    V3 *acc, *xacc;
    float *sacc, *vacc, *s2acc;
    float *dacc, *dn;
    int *dobj;
} RenderBufs;

static void render_bufs_alloc(RenderBufs *b, int OSX) {
    b->S = malloc(sizeof(Samp) * W * OSX);
    b->C = malloc(sizeof(Col) * W * OSX);
    b->SEP = malloc(sizeof(float) * W * OSX);
    b->SB = malloc(sizeof(Samp) * W * OSX);
    b->CB = malloc(sizeof(Col) * W * OSX);
    b->MC = malloc(sizeof(MEnt) * (size_t)W * OSX * MC_K);
    b->MN = malloc((size_t)W * OSX);
    b->edge = calloc((size_t)W, 1);
    b->ec = malloc(sizeof(Col) * W);
    b->es = malloc(sizeof(float) * W);
    b->SL = FG ? malloc(sizeof(float) * 4 * (size_t)FG_NS * FG_NC) : 0;
    b->FT = FG ? malloc(sizeof(float) * 4 * (size_t)W * (FG_NK + 1)) : 0;
    b->acc = malloc(sizeof(V3) * W);
    b->xacc = malloc(sizeof(V3) * 3 * W);
    b->sacc = malloc(sizeof(float) * W);
    b->vacc = calloc((size_t)W, sizeof(float));
    b->s2acc = calloc((size_t)W, sizeof(float));
    b->dacc = calloc((size_t)W, sizeof(float));
    b->dn = calloc((size_t)W, sizeof(float));
    b->dobj = calloc((size_t)W, sizeof(int));
}

static void render_bufs_free(RenderBufs *b) {
    free(b->S);
    free(b->C);
    free(b->SEP);
    free(b->SB);
    free(b->CB);
    free(b->MC);
    free(b->MN);
    free(b->edge);
    free(b->ec);
    free(b->es);
    free(b->SL);
    free(b->FT);
    free(b->acc);
    free(b->xacc);
    free(b->sacc);
    free(b->vacc);
    free(b->s2acc);
    free(b->dacc);
    free(b->dn);
    free(b->dobj);
}

static void pix_sums_clear(RenderBufs *b) {
    for (int x = 0; x < W; x++) {
        b->acc[x] = V(0, 0, 0);
        b->xacc[3 * x] = b->xacc[3 * x + 1] = b->xacc[3 * x + 2] = V(0, 0, 0);
        b->sacc[x] = b->vacc[x] = b->s2acc[x] = 0;
        b->dacc[x] = b->dn[x] = 0;
        b->dobj[x] = -3;
    }
}

static inline void pix_sum_add(RenderBufs *b, int x, const Col *c, float sep, int with_aux) {
    b->acc[x] = add(b->acc[x], c->c);
    b->sacc[x] += sep;
    if (!with_aux) return;
    b->xacc[3 * x] = add(b->xacc[3 * x], c->i);
    b->xacc[3 * x + 1] = add(b->xacc[3 * x + 1], c->a);
    b->xacc[3 * x + 2] = add(b->xacc[3 * x + 2], c->n);
}

// sample i of the row into its pixel's sums; an edge pixel takes its finer samples instead, once
static void pix_sum_sample(RenderBufs *b, int i, int OSX, int with_aux) {
    int x = i / OSX;
    if (SEP2BUF) b->s2acc[x] += samp_sep2(&b->S[i], &b->SB[i]);
    if (VARBUF) b->vacc[x] += samp_var_weight(&b->S[i], &b->SB[i]);
    if (DEPTHBUF && b->S[i].kind == SK_SURF) {
        b->dacc[x] += logf(maxf(b->S[i].hit.P.z + D, 1e-3f));
        b->dn[x] += 1;
        b->dobj[x] = b->dobj[x] == -3 || b->dobj[x] == b->S[i].obj ? b->S[i].obj : -1;
    }
    if (AA_EDGE > 0 && b->edge[x]) {
        if (i % OSX == 0) pix_sum_add(b, x, &b->ec[x], b->es[x], with_aux);
        return;
    }
    pix_sum_add(b, x, &b->C[i], b->SEP[i], with_aux);
}

// picture row y from its sums (k: 1 / samples per pixel)
static void pix_sums_write(const RenderBufs *b, int y, float k, float *rgb, float *sep, float *aux) {
    for (int x = 0; x < W; x++) {
        size_t p = (size_t)y * W + x;
        rgb[p * 3 + 0] = b->acc[x].x * k;
        rgb[p * 3 + 1] = b->acc[x].y * k;
        rgb[p * 3 + 2] = b->acc[x].z * k;
        sep[p] = b->sacc[x] * k;
        if (VARBUF) VARBUF[p] = b->vacc[x] * k;
        if (SEP2BUF) SEP2BUF[p] = b->s2acc[x] * k;
        if (DEPTHBUF) {
            DEPTHBUF[p * 3] = b->dn[x] > 0 ? b->dacc[x] / b->dn[x] : 0;
            DEPTHBUF[p * 3 + 1] = b->dn[x] * k;
            DEPTHBUF[p * 3 + 2] = b->dobj[x] < 0 ? -1.0f : (float)b->dobj[x];
        }
        if (!aux) continue;
        const V3 *xa = b->xacc + 3 * x;
        float *o = aux + p * 9;
        V3 nn = nrm(xa[2]);
        o[0] = xa[0].x * k;
        o[1] = xa[0].y * k;
        o[2] = xa[0].z * k;
        o[3] = xa[1].x * k;
        o[4] = xa[1].y * k;
        o[5] = xa[1].z * k;
        o[6] = nn.x;
        o[7] = nn.y;
        o[8] = nn.z;
    }
}

// picture row y: OSY sample rows of OSX samples per pixel, summed per pixel
static void render_pixel_row(RenderBufs *b, int y, int OSX, int OSY, float *rgb, float *sep, float *aux) {
    pix_sums_clear(b);
    if (FG) fog_table(y + 0.5f, b->SL, b->FT);
    for (int j = 0; j < OSY; j++) {
        float ys = y + (j + 0.5f) / OSY;
        uint32_t seed = hash32((uint32_t)(y * 64 + j) * 2246822519u + 7u);
        do_row(ys, OSX, b->S, b->C, b->SEP, seed, b->FT, b->MC, b->MN, AA_EDGE, b->edge, b->ec, b->es, b->SB, b->CB);
        for (int i = 0; i < W * OSX; i++) pix_sum_sample(b, i, OSX, aux != 0);
    }
    pix_sums_write(b, y, 1.0f / (OSX * OSY), rgb, sep, aux);
}

// render picture rows [y0, y1): rgb (H*W*3, linear radiance) and separation (H*W) are written for those rows
// aux (may be 0): per pixel the bounce light (3), its reflectance (3) and the normal (3), for st_denoise
// stats (may be 0): samples shaded, reused, missed, taken from what other repeats kept
static void round_auto(void);
void st_render_aux(int y0, int y1, int OSX, int OSY, float *rgb, float *sep, float *aux, long *stats) {
    ST_SHADED = ST_REUSED = ST_MISS = ST_CACHED = 0;
    mats_check();
    irr_fresh();
    CL_HC = cloud_deck_height();                       // (it depends on the camera as well as the sky)
    round_auto();
    if (LG_DIRTY) lgrid_build();
    #pragma omp parallel
    {
        RenderBufs b;
        render_bufs_alloc(&b, OSX);
        #pragma omp for schedule(dynamic, 1)
        for (int y = y0; y < y1; y++) render_pixel_row(&b, y, OSX, OSY, rgb, sep, aux);
        render_bufs_free(&b);
    }
    if (!stats) return;
    stats[0] = ST_SHADED;
    stats[1] = ST_REUSED;
    stats[2] = ST_MISS;
    stats[3] = ST_CACHED;
}

void st_render(int y0, int y1, int OSX, int OSY, float *rgb, float *sep, long *stats) {
    st_render_aux(y0, y1, OSX, OSY, rgb, sep, 0, stats);
}

// ------------------------------------------------------------------------------------------------------------------
// TOOLS

// One ray through the sheared world: out = t, u, v, prim, copy; returns 1 on a hit.  mode: 0 closest, 1 any shadow
// caster, 2 glass; copy_only >= -1000: trace that one copy alone (the canonical scene mapped by T^-copy).
int st_trace_ray(const float *o, const float *d, float tmax, int mode, int copy_only, float *out) {
    st_hit h;
    int f = copy_only > -1000 ? st_trace_copy(SCN, copy_only, o, d, 0, tmax, mode, &h)
                              : st_world(SCN, o, d, 0, tmax, mode, &h);
    if (!f) return 0;
    out[0] = h.t;
    out[1] = h.u;
    out[2] = h.v;
    out[3] = (float)h.prim;
    out[4] = (float)h.copy;
    return f;
}

// A quick look at a world before it is placed (fit_view): trace a grid of eye rays (pw x ph, over the picture w x h
// with viewing distance d, centre column xc and horizon row yh) against triangles in camera coordinates (x right,
// y down, z ahead, eye at 0) and write the depth (z) of the nearest hit, or -1 where a ray meets nothing.
void st_probe(int ntri, const float *tri, int pw, int ph, float w, float h, float d, float xc, float yh, float *out) {
    float *tv = malloc(sizeof(float) * 9 * ((size_t)ntri + 1));
    unsigned char *fl = malloc((size_t)ntri + 1);
    for (int i = 0; i < ntri; i++) {
        tri_edges(tri + (size_t)i * 9, tv + (size_t)i * 9);
        fl[i] = ST_F_SHADOW;
    }
    st_scene *sc = st_build(ntri, tv, 0, 0, fl);
    #pragma omp parallel for schedule(dynamic, 4)
    for (int j = 0; j < ph; j++) for (int i = 0; i < pw; i++) {
        float x = (i + 0.5f) * w / pw, y = (j + 0.5f) * h / ph;
        V3 dd = nrm(V(x - xc, y - yh, d));
        float o3[3] = {0, 0, 0}, d3[3] = {dd.x, dd.y, dd.z};
        st_hit hh;
        out[(size_t)j * pw + i] = st_trace(sc, o3, d3, 1e-6f, 1e30f, ST_CLOSEST, &hh) ? hh.t * dd.z : -1.0f;
    }
    st_free(sc);
    free(tv);
    free(fl);
}
