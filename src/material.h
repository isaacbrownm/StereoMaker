// material.h - materials, shadows, mirrors.
// Part of stracer.c (a unity build): included in order, never on its own.

// ------------------------------------------------------------------------------------------------------------------
// GLOBAL STATE

static float DET_K = 1.0f;          // picture width / 7680: sizes given in pixels of an 8K picture scale with it
static int ANISO = 1;               // image textures are filtered along the line of sight at grazing angles

// CAUSTICS: the sun's light after glass and mirrors, as a photon map (filled by st_caustics, read by caustic_E)
typedef struct { float p[3], e[3]; signed char n[3]; } Photon;      // position, power, normal (x 127)
static Photon *PH;                  // the photons, sorted by hash cell
static int NPH, PHCAP;              // photons stored, room for
static int *PSTART;                 // per hash cell: its first photon (PHN + 1 entries: the last ends the list)
static unsigned PHN;                // hash cells (a power of two)
static float PH_RCELL;              // the largest gather radius (world units)
static float PH_RPX = 2.5f;         // the gather radius (picture pixels)
static __thread int SH_SUN;         // 1 while a shadow ray toward the sun is traced (its glass light is in the map)

// ------------------------------------------------------------------------------------------------------------------
// THE MATERIAL AT A HIT (MAT layout: the MAT_ slots in scene.h)

typedef struct {
    V3 alb;                         // albedo
    float rough, metal, f0;
    int type;                       // MT_ (scene.h)
    float ior;
    V3 absorb;                      // absorption inside glass, per world unit
    V3 emis;                        // emission
    float transl;                   // translucency
    float film;                     // thin film thickness (nm)
    float glit, glit_px;            // glitter amount, flake size (px at 8K)
    float disp;                     // dispersion
    float glit_ro;                  // flake roughness
} MatS;

// MAT_TEX: the procedural textures
enum { PT_NONE = 0, PT_MARBLE = 1, PT_STONE = 2, PT_FIBROUS = 3, PT_PAPER = 4, PT_MASONRY = 5 };

static inline V3 clamp95(V3 c) { return V(minf(c.x, 0.95f), minf(c.y, 0.95f), minf(c.z, 0.95f)); }  // albedo cap
static inline V3 mat_F0(const MatS *m) { return mix3(V(m->f0, m->f0, m->f0), m->alb, m->metal); }  // specular F0

// what is left of light after a path of length t through a medium of absorption absorb (Beer-Lambert)
static inline V3 beer(V3 absorb, float t) { return V(expf(-absorb.x * t), expf(-absorb.y * t), expf(-absorb.z * t)); }

// 1: image slot holds an image
static inline int img_on(const float *M, int slot) { return M[slot] > 0 && (int)M[slot] - 1 < NTEX; }

// ------------------------------------------------------------------------------------------------------------------
// SURFACE DETAIL: a fine relief and shade variation fixed to the surface (a function of the canonical point alone, so
// every repeat and both eyes see the same), sized in picture pixels at every depth: two octaves of noise, the scale
// chosen from the depth and blended between powers of two so it never jumps.  On pieces wrapped into the repeat frame
// (repeat_cells) the noise runs along the copy coordinate with a whole number of cells per repeat, so it joins its
// copies.

// octave j of the detail noise at canonical point Pc
static float det_octave(V3 Pc, int wrapped, int j) {
    if (wrapped) {
        int per = 1 << clampi(j, 0, 16);
        float cc = copyc(Pc);
        cc -= floorf(cc + 0.5f);
        float z = maxf(Pc.z, 1.0f);
        float sc = per / A;
        float qx = (cc + 0.5f) * per;
        float qy = Pc.y * sc / z;
        float qz = sc * logf(z);
        return noise3q(qx, qy, qz, per) + 0.5f * noise3q(qx * 2, qy * 2 + 3.1f, qz * 2 + 1.7f, per * 2);
    }
    float s = exp2f((float)j);
    V3 q = mul(Pc, 1.0f / s);
    return noise3(q) + 0.5f * noise3(add(mul(q, 2.0f), V(3.1f, 1.7f, 5.3f)));
}

// the detail height at canonical point Pc; *cell: the size of one cell in world units there (for the slope)
static float det_height(V3 Pc, int wrapped, float px, float *cell) {
    float z = maxf(Pc.z, 1.0f);
    if (wrapped) {
        float lev = log2f(maxf(sepZ(z) / px, 1.0f));
        int j = (int)floorf(lev);
        float t = lev - j;
        *cell = A * z / exp2f(lev);
        return (1 - t) * det_octave(Pc, 1, j) + t * det_octave(Pc, 1, j + 1);
    }
    float lev = log2f(maxf(px * (D + z) / D, 1e-3f));
    int j = (int)floorf(lev);
    float t = lev - j;
    *cell = exp2f(lev);
    return (1 - t) * det_octave(Pc, 0, j) + t * det_octave(Pc, 0, j + 1);
}

// ------------------------------------------------------------------------------------------------------------------
// IMAGE TEXTURES at a hit, at the mip level that fits one picture pixel (or the ray's footprint)

// ANISOTROPIC FOOTPRINT: at a grazing angle a pixel covers a long thin strip of the surface, stretched along the line
// of sight only.  Filtered as a disc of that length, it would lose the detail ACROSS the line of sight - on a
// receding floor exactly the vertical edges the two eyes match on (far ground smeared into streaks).  So the strip is
// walked with up to 16 taps, each only as wide as the pixel.  Returns 0 where the strip has no direction.
static int img_tex_strip(int ti, const Geo *g, V3 Vv, float graze, float scale, float dim, float *c) {
    V3 n = g->N;
    V3 s = sub(Vv, mul(n, dot(Vv, n)));                 // the line of sight, along the surface
    float sl = sqrtf(dot(s, s));
    V3 t = sub(g->T, mul(n, dot(g->T, n)));
    if (!(sl > 1e-4f && dot(t, t) > 1e-20f)) return 0;
    s = mul(s, 1.0f / sl);
    t = nrm(t);
    V3 b = mul(cross(n, t), g->tsgn);
    float strip = foot_px(g->P) * graze * scale;        // the strip's length, in texture units
    float du = dot(s, t) * strip;
    float dv = dot(s, b) * strip;
    int K = (int)ceilf(graze);
    if (K > 16) K = 16;
    float foot = foot_px(g->P) * scale * dim * maxf(1.0f, graze / K);
    float lod = log2f(maxf(foot, 1.0f)) + 0.7f;
    float acc[4] = {0, 0, 0, 0};
    float q[4];
    for (int i = 0; i < K; i++) {
        float f = (i + 0.5f) / K - 0.5f;
        tex_sample(ti, g->uv[0] + f * du, g->uv[1] + f * dv, lod, q);
        for (int k = 0; k < 4; k++) acc[k] += q[k];
    }
    for (int k = 0; k < 4; k++) c[k] = acc[k] / K;
    return 1;
}

// the image in slot (texture index + 1) at hit g seen along Vv (toward the viewer); graze: 1 / cos of the view angle
static void img_tex(float slot, const Geo *g, V3 Vv, float graze, float *c) {
    int ti = (int)slot - 1;
    const Tex *T = &TEXS[ti];
    float scale = g->prim < NTRI ? TUVS[g->prim] : 1.0f / (SPH[(g->prim - NTRI) * 4 + 3] * 2 * PI);    // per world unit
    float dim = (float)(T->lev[0].w > T->lev[0].h ? T->lev[0].w : T->lev[0].h);
    int strip = ANISO && graze > 1.4f && g->prim < NTRI && dot(g->T, g->T) > 1e-20f;
    if (strip && img_tex_strip(ti, g, Vv, graze, scale, dim, c)) return;
    float foot = foot_px(g->P) * graze * scale * dim;
    tex_sample(ti, g->uv[0], g->uv[1], log2f(maxf(foot, 1.0f)) + 0.7f, c);      // +0.7: a little softer, no moire
}

// ------------------------------------------------------------------------------------------------------------------
// MATERIAL EVALUATION: the material's slots, then its textures and the surface's own changes, in this order

// texture space at a hit: x runs along the repeat (periodic, cells per repeat) when MAT_TEX_CELLS > 0, so textures
// join their copies
typedef struct {
    V3 p;                           // the point in texture space
    float fw;                       // one picture pixel (or the ray's footprint), in texture units
    float graze;                    // 1 / cos of the view angle: a pixel's footprint stretches at grazing angles
    float cc;                       // the copy coordinate within its repeat, in [-1/2, 1/2)
    float sc;                       // texture scale (world units)
    int cells;                      // texture cells per repeat (0: not joined to its copies)
} TexAt;

static void mat_params(const float *M, MatS *m) {
    m->alb = slot3(M, MAT_ALB);
    m->rough = M[MAT_ROUGH];
    m->metal = M[MAT_METAL];
    m->f0 = M[MAT_F0];
    m->type = (int)M[MAT_TYPE];
    m->ior = M[MAT_IOR];
    m->absorb = slot3(M, MAT_ABSORB);
    m->emis = slot3(M, MAT_EMIS);
    m->transl = M[MAT_TRANSL];
    m->film = M[MAT_FILM];
    m->glit = M[MAT_GLITTER];
    m->glit_px = or_default(M[MAT_FLAKE_PX], 10.0f);
    m->disp = M[MAT_DISP];
    m->glit_ro = or_default(M[MAT_FLAKE_ROUGH], 0.2f);
}

static TexAt tex_at(const float *M, const Geo *g, V3 Vv) {
    TexAt t;
    t.sc = or_default(M[MAT_TEX_SCALE], 1);
    t.graze = 1.0f / maxf(fabsf(dot(Vv, g->N)), 0.05f);
    t.fw = foot_px(g->P) / t.sc * t.graze;
    t.cells = (int)M[MAT_TEX_CELLS];
    t.cc = copyc(g->Pc);
    t.cc -= floorf(t.cc + 0.5f);
    t.p = t.cells > 0 ? V((t.cc + 0.5f) * t.cells, g->Pc.y / t.sc, g->Pc.z / t.sc) : mul(g->Pc, 1.0f / t.sc);
    return t;
}

// soft veins through a turbulent field
static void tex_marble(const TexAt *t, V3 c2, float con, MatS *m) {
    V3 p = t->p;
    float tt = turbt(p, 5, t->fw);
    float vein = sinf(p.x * 2.1f + p.y * 0.8f + p.z * 1.3f + tt * 9.0f);
    float sharp = 6.0f * (1 - sstep(0.15f, 0.6f, t->fw * 9));
    float vm_ = powf(1 - fabsf(vein), 1 + sharp) * (sharp > 0.5f ? 1 : 0.35f);
    float cloud = fbmt(p, 4, t->fw) * 0.5f + 0.5f;
    // (one expression: computed in another order, the compiler fuses other multiply-adds and the rounding changes)
    m->alb = mix3(vm(m->alb, V(0.92f + 0.12f * cloud, 0.92f + 0.10f * cloud, 0.92f + 0.08f * cloud)), c2,
                  clampf(vm_ * con, 0, 1));
}

// grainy, blotchy stone
static void tex_stone(const TexAt *t, V3 c2, float con, MatS *m) {
    float a = fbmt(t->p, 5, t->fw);
    float b = fbmt(mul(t->p, 6.0f), 3, t->fw * 6.0f);
    float k = 1 + con * (0.35f * a + 0.15f * b);
    m->alb = mix3(mul(m->alb, k), c2, clampf(sstep(0.15f, 0.55f, fbmt(t->p, 3, t->fw)) * 0.5f * con, 0, 1));
}

// stone laid as ashlar masonry: courses of blocks, a whole number per repeat, each a little lighter or darker,
// and joints never thinner than a picture pixel
static void tex_masonry(const float *M, const Geo *g, const TexAt *t, MatS *m) {
    float course = M[MAT_COURSE];                       // course height (world)
    float fy = g->Pc.y / course;
    int row = (int)floorf(fy);
    fy -= row;
    int nb = (int)M[MAT_BLOCKS] > 0 ? (int)M[MAT_BLOCKS] : t->cells;     // blocks per repeat
    float xb = (t->cc + 0.5f) * nb + ((row & 1) ? 0.5f : 0.0f);         // every other course half a block along
    int bi = (int)floorf(xb);
    float fx = xb - bi;
    int block = wrapi(bi, nb);
    float blk_w = A * maxf(g->Pc.z, 1) / nb;            // block length in world units
    float jx = M[MAT_JOINT] * course / blk_w;           // joint width as a share of the block,
    float jy = M[MAT_JOINT];                            // and of the course
    float pxw = px_world(g->P);
    float ax = maxf(jx, 0.6f * pxw / blk_w);
    float ay = maxf(jy, 0.6f * pxw / course);
    float ex = minf(fx, 1 - fx);
    float ey = minf(fy, 1 - fy);
    float inner = sstep(0, ax, ex) * sstep(0, ay, ey);
    uint32_t h = hash32((uint32_t)block * 0x9e3779b1u ^ (uint32_t)row * 0x85ebca77u);
    float var = 0.82f + 0.36f * (h & 1023) / 1023.0f;
    m->alb = mul(m->alb, var * (0.45f + 0.55f * inner));
    m->rough = minf(1, m->rough + 0.2f * (1 - inner));
}

// fibrous: bark, wood
static void tex_fibrous(const TexAt *t, V3 c2, float con, MatS *m) {
    float a = fbmt(V(t->p.x * 6, t->p.y * 0.4f, t->p.z * 6), 4, t->fw * 6);
    m->alb = mix3(m->alb, c2, clampf(0.5f + a * con, 0, 1));
}

// paper, plaster: very soft
static void tex_paper(const TexAt *t, float con, MatS *m) {
    float a = fbmt(mul(t->p, 3), 3, t->fw * 3);
    m->alb = mul(m->alb, 1 + 0.12f * con * a);
}

static void procedural_texture(const float *M, const Geo *g, const TexAt *t, MatS *m) {
    int tex = (int)M[MAT_TEX];
    V3 c2 = slot3(M, MAT_COL2);
    float con = or_default(M[MAT_TEX_CONTRAST], 1);
    if (tex == PT_MARBLE) {
        tex_marble(t, c2, con, m);
    } else if (tex == PT_STONE || tex == PT_MASONRY) {
        tex_stone(t, c2, con, m);
        if (tex == PT_MASONRY && t->cells > 0) tex_masonry(M, g, t, m);
    } else if (tex == PT_FIBROUS) {
        tex_fibrous(t, c2, con, m);
    } else if (tex == PT_PAPER) {
        tex_paper(t, con, m);
    }
}

// colour, metal / roughness (glTF layout: green roughness, blue metal) and emission images
static void image_maps(const float *M, const Geo *g, V3 Vv, float graze, MatS *m) {
    float c[4];
    if (img_on(M, MAT_IMG_COL)) {
        img_tex(M[MAT_IMG_COL], g, Vv, graze, c);
        m->alb = vm(m->alb, V(c[0], c[1], c[2]));
    }
    if (img_on(M, MAT_IMG_MR)) {
        img_tex(M[MAT_IMG_MR], g, Vv, graze, c);
        m->rough = clampf(m->rough * c[1], 0, 1);
        m->metal = clampf(m->metal * c[2], 0, 1);
    }
    if (img_on(M, MAT_IMG_EMIS)) {
        img_tex(M[MAT_IMG_EMIS], g, Vv, graze, c);
        m->emis = vm(m->emis, V(c[0], c[1], c[2]));
    }
}

// the waterline: wet, darker, glossier stone, and moss creeping up from the water
static void waterline(const float *M, const Geo *g, const TexAt *t, MatS *m) {
    float hgt = WY - g->P.y;                            // height above the water (Y is down)
    float band = 1 - sstep(0, M[MAT_WET], hgt);
    if (band > 0) {
        float sw = M[MAT_WET] * 0.35f;                  // the moss pattern's scale
        V3 q = t->cells > 0 ? V((t->cc + 0.5f) * t->cells * t->sc / sw, g->Pc.y / sw, g->Pc.z / sw)
                            : mul(g->Pc, 1.0f / sw);
        int keep = TX_PER_T;
        if (t->cells > 0) TX_PER_T = (int)fmaxf(1, roundf(t->cells * t->sc / sw));
        float nn = fbmt(q, 4, px_world(g->P) / sw);
        TX_PER_T = keep;
        float moss = clampf(M[MAT_MOSS] * band * (0.6f + 1.2f * nn), 0, 1);
        m->alb = mul(m->alb, 1 - 0.45f * band);
        m->rough = m->rough * (1 - 0.65f * band);
        m->alb = mix3(m->alb, slot3(M, MAT_MOSS_COL), moss);
    }
}

// bump: the gradient of fine noise in texture space tilts the normal *N
static void texture_bump(const Geo *g, const TexAt *t, float bump, V3 *N) {
    float h = 0.35f;
    V3 q = mul(t->p, 4.0f);
    TX_PER_T = t->cells * 4;
    float n0 = fbmt(q, 3, t->fw * 4);
    float nx = fbmt(add(q, V(h, 0, 0)), 3, t->fw * 4) - n0;
    float ny = fbmt(add(q, V(0, h, 0)), 3, t->fw * 4) - n0;
    float nz = fbmt(add(q, V(0, 0, h)), 3, t->fw * 4) - n0;
    // the texture's x axis is the repeat coordinate: turn its gradient back into world units
    float sx = t->cells > 0 ? (float)t->cells * t->sc / (A * maxf(g->Pc.z, 1)) : 1.0f;
    V3 gr = V(nx * sx, ny, nz);
    gr = sub(gr, mul(*N, dot(gr, *N)));
    *N = nrm(sub(*N, mul(gr, bump / h)));
}

// a material traced for each eye must stay smooth: relief on a mirror would scramble the image it holds
static int polished_per_eye(const float *M) {
    return OPTICS && OPTW && M[MAT_OPTIC] >= 0 && M[MAT_ROUGH] < 0.35f
        && (M[MAT_METAL] > 0.5f || OPTICS >= 2 || M[MAT_OPTIC] > 0);
}

// surface detail (see SURFACE DETAIL): tilts the normal *N and shades the albedo
static void surface_detail(const float *M, const Geo *g, int wrapped, MatS *m, V3 *N) {
    float amt = M[MAT_DETAIL];
    float px = or_default(M[MAT_DETAIL_PX], 24.0f) * DET_K;
    float cell;
    float h0 = det_height(g->Pc, wrapped, px, &cell);
    if (FOOT_SEC) amt *= clampf(0.75f * cell / foot_px(g->P) - 0.5f, 0, 1);   // finer than the footprint: averaged away
    float dl = 0.25f * cell;
    float cell2;
    float hx = det_height(add(g->Pc, V(dl, 0, 0)), wrapped, px, &cell2);
    float hy = det_height(add(g->Pc, V(0, dl, 0)), wrapped, px, &cell2);
    float hz = det_height(add(g->Pc, V(0, 0, dl)), wrapped, px, &cell2);
    V3 gr = mul(V(hx - h0, hy - h0, hz - h0), 1.0f / dl);      // canonical frame; the copy's normal is sheared from it
    gr = V(gr.x, gr.y, gr.z - g->copy * A * gr.x);              // a gradient (a covector) under the shear
    gr = sub(gr, mul(*N, dot(gr, *N)));
    *N = nrm(sub(*N, mul(gr, 0.5f * amt * cell)));
    m->alb = mul(m->alb, maxf(0.0f, 1.0f + 0.35f * amt * h0));
}

// normal map (tangent space, OpenGL convention: green along the texture's v, which runs up the image)
static void normal_map(const float *M, const Geo *g, V3 Vv, float graze, V3 *N) {
    float c[4];
    img_tex(M[MAT_IMG_NORMAL], g, Vv, graze, c);
    float str = M[MAT_NORMAL_STR];
    float nx = (2 * c[0] - 1) * str;
    float ny = (2 * c[1] - 1) * str;
    float nz = maxf(2 * c[2] - 1, 0.05f);
    V3 n0 = *N;
    V3 t = sub(g->T, mul(n0, dot(g->T, n0)));
    if (dot(t, t) > 1e-20f) {
        t = nrm(t);
        V3 b = mul(cross(n0, t), g->tsgn);
        *N = nrm(add(add(mul(t, nx), mul(b, ny)), mul(n0, nz)));
    }
}

// per-copy appearance: this object's colour and glow in this copy of the world (see PER-COPY WORLDS)
static void copy_tint(const Geo *g, MatS *m) {
    if (!OTINT || g->obj < 0 || g->obj >= NOBJ_P || !(OVARY[g->obj] & 2)) return;
    // BUG(next step): OTINT is sized by st_set_tint's own nobj, but this lookup is bounded only by NOBJ_P
    const float *T = OTINT + ((size_t)g->obj * 64 + copy_slot(g->copy + VOFF)) * 6;
    m->alb = vm(m->alb, V(T[0], T[1], T[2]));
    m->emis = vm(m->emis, V(T[3], T[4], T[5]));
}

// an implicit surface's colour along its orbit trap
static void implicit_colour(const Geo *g, MatS *m) {
    const ImpObj *ob = &IMPO[g->imp];
    float t = powf(clampf(g->trap, 0, 1), ob->tgam);
    m->alb = vm(m->alb, mix3(slot3(ob->colA, 0), slot3(ob->colB, 0), t));
    m->alb = clamp95(m->alb);
}

// drift cover: snow, frost, blossom - patches that fill in as the field rises (N: the shading normal)
static void drift_cover(const float *K, const float *dr, const Geo *g, const V3 *N, MatS *m) {
    float sc = or_default(K[DK_SCALE], 1.0f);
    float n = 0.5f + fbm(mul(g->Pc, 1.0f / sc), 4);
    // Y is down: tops face -Y
    float up = K[DK_TOPS] > 0 ? sstep(0.15f, 0.7f, -N->y) * K[DK_TOPS] + (1 - K[DK_TOPS]) : 1.0f;
    float e = or_default(K[DK_EDGE], 0.06f);
    float cv = dr[DR_COVER];
    if (K[DK_ALT_RISE] != 0) cv += (K[DK_ALT_Y] - g->P.y) / K[DK_ALT_RISE];     // snow lines: higher up, covered sooner
    float w = sstep(-e, e, cv * up - n);
    m->alb = mix3(m->alb, slot3(dr, DR_COVER_COL), w);
    if (K[DK_ROUGH] > 0) m->rough = m->rough + (K[DK_ROUGH] - m->rough) * w;
    m->metal *= 1 - w;
}

// the material's drift field (see DRIFT FIELDS) at this hit
static void drift_look(int di, const Geo *g, const V3 *N, MatS *m) {
    float dr[DCH];
    drift_at(di, pic_u(shear(g->P, (float)VOFF)), dr);
    const float *K = drift_consts(di);
    if (K[DK_RECOLOUR] > 0.5f) m->alb = mul(slot3(dr, DR_TINT), lum(m->alb));   // keep the light and shade, set the hue
    else m->alb = vm(m->alb, slot3(dr, DR_TINT));
    m->alb = clamp95(m->alb);
    m->emis = mul(m->emis, dr[DR_GLOW]);
    if (dr[DR_COVER] > 1e-3f || (K[DK_ALT_RISE] != 0 && dr[DR_COVER] > -2.0f)) drift_cover(K, dr, g, N, m);
    if (K[DK_LUSTRE] > 0) {                             // binocular lustre: the eyes see it at different brightness
        int c = g->copy + VOFF;
        float f = (c & 1) ? 1 - K[DK_LUSTRE] : 1 + K[DK_LUSTRE];
        m->alb = mul(m->alb, f);
        m->emis = mul(m->emis, f);
    }
}

// material mi at hit g seen along Vv (toward the viewer): *m, and the shading normal *N_
static void mat_eval(int mi, const Geo *g, MatS *m, V3 *N_, V3 Vv) {
    const float *M = MAT + mi * MS;
    mat_params(M, m);
    TexAt t = tex_at(M, g, Vv);

    TX_PER_T = t.cells;
    procedural_texture(M, g, &t, m);
    image_maps(M, g, Vv, t.graze, m);
    if (WATER && M[MAT_WET] > 0) waterline(M, g, &t, m);

    *N_ = g->N;
    float bump = M[MAT_BUMP] * (1 - sstep(0.06f, 0.2f, t.fw * 4));       // no bump finer than the pixels can show
    if (bump > 0 && (int)M[MAT_TEX] != PT_NONE) texture_bump(g, &t, bump, N_);
    TX_PER_T = 0;

    if (M[MAT_DETAIL] > 0 && m->type == MT_STD && !polished_per_eye(M)) surface_detail(M, g, t.cells > 0, m, N_);
    if (img_on(M, MAT_IMG_NORMAL) && dot(g->T, g->T) > 1e-20f) normal_map(M, g, Vv, t.graze, N_);

    copy_tint(g, m);
    if (g->imp >= 0) implicit_colour(g, m);
    int di = mat_drift(mi);
    if (di >= 0) drift_look(di, g, N_, m);
}

// ------------------------------------------------------------------------------------------------------------------
// BRDF: GGX microfacets, Smith shadowing, Schlick Fresnel

static inline float D_ggx(float nh, float a2) {
    float d = nh * nh * (a2 - 1) + 1;
    return a2 / (PI * d * d + 1e-12f);
}

static inline float G_sm(float nv, float nl, float a) {
    float k = a * 0.5f + 1e-4f;
    return (nv / (nv * (1 - k) + k)) * (nl / (nl * (1 - k) + k));
}

static inline V3 F_sch(V3 f0, float vh) {
    float f = powf(1 - clampf(vh, 0, 1), 5);
    return add(f0, mul(sub(V(1, 1, 1), f0), f));
}

// a mirror flake's lobe (f * cos), white
static inline V3 spec_only_f(V3 N, V3 Vv, V3 L, float ro) {
    float nl = dot(N, L);
    float nv = dot(N, Vv);
    if (nl <= 0 || nv <= 0) return V(0, 0, 0);
    V3 Hh = nrm(add(Vv, L));
    float nh = maxf(dot(N, Hh), 0);
    float a = maxf(ro * ro, 0.004f);
    float a2 = a * a;
    float sp = D_ggx(nh, a2) * G_sm(nv, nl, a) / (4 * nv * nl + 1e-6f) * nl;
    return V(sp, sp, sp);
}

// f * cos
static V3 brdf_eval(const MatS *m, V3 N, V3 Vv, V3 L) {
    float nl = dot(N, L);
    float nv = maxf(dot(N, Vv), 1e-3f);
    if (nl <= 0) {
        if (m->transl > 0) return mul(m->alb, m->transl * (-nl) / PI);
        return V(0, 0, 0);
    }
    V3 Hh = nrm(add(Vv, L));
    float nh = maxf(dot(N, Hh), 0);
    float vh = maxf(dot(Vv, Hh), 0);
    float a = maxf(m->rough * m->rough, 0.002f);
    float a2 = a * a;
    V3 F = F_sch(mat_F0(m), vh);
    V3 spec = mul(F, D_ggx(nh, a2) * G_sm(nv, nl, a) / (4 * nv * nl + 1e-6f));
    V3 kd = mul(sub(V(1, 1, 1), F), 1 - m->metal);
    V3 diff = mul(vm(kd, m->alb), 1.0f / PI);
    return mul(add(diff, spec), nl);
}

// ------------------------------------------------------------------------------------------------------------------
// SHADOWS: transmittance toward a direction

static V3 caustic_E(V3 P, V3 n);                        // the caustic light at P (caustics.h)
static float vol_tau(V3 o, V3 d, float L);              // optical depth of the shaped volumes along a ray (media.h)

// opaque things block; glass casts a tinted, slightly dimmed shadow
static V3 shadow_geo(V3 o, V3 d, float tmax) {
    if (occluded(o, d, tmax)) return V(0, 0, 0);
    Hit h;
    if (!HAS_GLASS || !world_trace(o, d, 0, tmax, ST_GLASS, &h)) return V(1, 1, 1);
    if (SH_SUN && NPH > 0) return V(0, 0, 0);           // what the sun sends through glass is in the photon map
    const float *M = MAT + prim_mat(h.prim) * MS;
    return mul(slot3(M, MAT_COL2), 0.85f);
}

// sunlight on surfaces also passes through the shaped volumes (fog banks and clouds cast soft shadows)
static V3 shadow(V3 o, V3 d, float tmax) {
    V3 r = shadow_geo(o, d, tmax);
    int sun = tmax > 1e8f;
    if (NVOL > 0 && sun && FOGP[FOG_VOL_SHADOW] > 0 && (r.x + r.y + r.z) > 0) {
        r = mul(r, expf(-vol_tau(o, d, FOGP[FOG_SHADOW_LEN])));
    }
    return r;
}

// how far a ray starts off a surface at p: grows with the coordinates, so float precision never self-shadows
static inline float eps_at(V3 p) { return maxf(0.5f, 2e-5f * (fabsf(p.x) + fabsf(p.y) + fabsf(p.z) + D)); }

static V3 trace_rad(V3 o, V3 d, int depth, Rng *rng, float *tout);     // bounce.h
static V3 shade(const Geo *g, V3 Vv, int depth, Rng *rng);              // bounce.h

// ------------------------------------------------------------------------------------------------------------------
// MIRRORS beyond the water: a surface of a 'mirror' material (MT_MIRROR) is a horizontal mirror at the height where
// it is seen (a polished floor, a table top, a still pool).  Like the water it commutes with the shear, so what it
// reflects is shown at the depth of its mirror image.

typedef struct {
    float y;                        // its height
    float amp, wl;                  // ripple amplitude and wavelength (world units)
    float f0, refl;                 // Fresnel F0, reflectance (scales Fresnel)
    int cells;                      // ripple cells per repeat
    V3 tint, body;                  // tint of the reflection, colour beneath it
} Mir;

// the mirror of material mm at height my
static Mir mirror_of(int mm, float my) {
    const float *M = MAT + mm * MS;
    Mir r;
    r.y = my;
    r.amp = M[MAT_MIRROR_RIPPLE];
    r.wl = 400.0f * DET_K;
    r.cells = 12;
    r.f0 = M[MAT_F0];
    r.refl = or_default(M[MAT_MIRROR_REFL], 1.0f);
    r.tint = slot3(M, MAT_COL2);
    r.body = slot3(M, MAT_ALB);
    return r;
}

// the mirror's normal where it shows at picture row y (u: across the repeat); ripples only on mirrors below the eye,
// faded out where they would be finer than the picture rows can show
static V3 mirror_normal(const Mir *mr, float u, float y) {
    V3 up = mr->y > EYEP.y ? V(0, -1, 0) : V(0, 1, 0);
    if (mr->amp <= 0 || mr->y <= EYEP.y) return up;
    float dy = y - YH;
    if (dy < 0.25f) dy = 0.25f;
    float q = mr->y * D / dy / mr->wl;
    float rows_per_wave = mr->wl * dy * dy / (mr->y * D);
    float fadek = sstep(1.5f, 5.0f, rows_per_wave);
    if (fadek <= 0) return up;
    float a = fbmp(u * mr->cells, q * 0.5f, 0.5f, mr->cells, 3);
    float b = fbmp(u * mr->cells + 17.3f, q * 0.25f, 3.7f, mr->cells, 2);
    float band = sinf(q * 6.2831f + a * 6.0f);
    return nrm(V(0.5f * mr->amp * fadek * b, -1, mr->amp * fadek * (0.55f * band + 0.9f * a)));
}

// the share of light the mirror reflects toward I (Schlick, scaled by its reflectance)
static float mirror_F(const Mir *mr, V3 I, V3 Nw) {
    float c = fabsf(dot(I, Nw));
    return clampf((mr->f0 + (1 - mr->f0) * powf(1 - c, 5)) * mr->refl, 0, 1);
}

// the mirror's colour: the tinted reflection Lrefl, and the sky-lit body beneath for the rest
static V3 mirror_color(const Mir *mr, V3 I, V3 Nw, V3 Lrefl) {
    float F = mirror_F(mr, I, Nw);
    V3 under = vm(mr->body, sky_irr(V(0, -1, 0)));
    return add(mul(vm(Lrefl, mr->tint), F), mul(under, 1 - F));
}

// ------------------------------------------------------------------------------------------------------------------
// the real shading normals of a hit (see DEPTH COMPRESSION): Nw is the warped shading normal (after textures and
// bumps).  Triangles: J^T of the warped normals.  Spheres: the normal of the real sphere the warped one stands for
// (same centre ray, same outline from the eye), on the same side, plus whatever bump turned Nw away from the plain
// sphere normal.
static void real_normals(const Geo *g, V3 Nw, V3 *N, V3 *Ng) {
    if (!WARP) {
        *N = Nw;
        *Ng = g->Ng;
        return;
    }
    if (g->prim < NTRI || g->imp >= 0) {
        *N = n2r(g->P, Nw);
        *Ng = n2r(g->P, g->Ng);
        return;
    }
    const float *S = SPH + (g->prim - NTRI) * 4;
    V3 Cw = shear(V(S[0], S[1], S[2]), (float)g->copy);
    float fc = wfac(Cw);
    V3 Cr = unwarp(Cw);
    float rr = S[3] / fc;
    V3 dir = nrm(sub(g->P, EYEP));
    V3 oc = sub(EYEP, Cr);
    float b = dot(oc, dir);
    float c = dot(oc, oc) - rr * rr;
    float disc = sqrtf(maxf(b * b - c, 0.0f));
    float t = dot(g->Ng, dir) < 0 ? -b - disc : -b + disc;      // the near or the far side, as on the warped sphere
    V3 ns = nrm(sub(add(EYEP, mul(dir, t)), Cr));
    *Ng = ns;
    *N = nrm(add(ns, sub(n2r(g->P, Nw), n2r(g->P, g->N))));    // keep the bump's tilt
}
