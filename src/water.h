// water.h - the water mirror, the sample record, the floating layer, and the light of a sample's canonical point.

// ------------------------------------------------------------------------------------------------------------------
// THE WATER MIRROR.  A horizontal mirror whose ripples are a pattern in each repeat's own frame (periodic in the copy
// coordinate), so a rippled reflection still matches in every repeat at the depth of its virtual image.

// the ripple normal at copy coordinate u (of the virtual point, period 1) and picture row y.  Ripples are laid out in
// true depth along the water (wavelength WAT_WAVELEN world units) and fade out where they would be finer than a few
// picture rows.
static V3 water_normal(float u, float y) {
    float dy = y - YH;
    if (dy < 0.25f) dy = 0.25f;
    float zw = WY * D / dy;                              // D + Z of the water seen at this row
    float q = zw / WP[WAT_WAVELEN];
    float rows_per_wave = WP[WAT_WAVELEN] * dy * dy / (WY * D);
    float fadek = sstep(1.5f, 5.0f, rows_per_wave);
    if (fadek <= 0) return V(0, -1, 0);
    int cells = (int)WP[WAT_CELLS];
    float a = fbmp(u * WP[WAT_CELLS], q * 0.5f, 0.5f, cells, 3);
    float b = fbmp(u * WP[WAT_CELLS] + 17.3f, q * 0.25f, 3.7f, cells, 2);
    float band = sinf(q * 6.2831f + a * 6.0f);
    // wind patches: some stretches lie glassy calm, others are roughened (WAT_WIND how much, WAT_WIND_FREQ how fine)
    float amp = 1.0f;
    if (WP[WAT_WIND] > 0) {
        int pc = cells / 2 > 0 ? cells / 2 : 1;
        float pn = fbmp(u * pc + 7.1f, q * WP[WAT_WIND_FREQ], 1.3f, pc, 3) * 0.5f + 0.5f;
        amp = 1 - WP[WAT_WIND] * sstep(0.3f, 0.62f, pn);
    }
    float rz = WP[WAT_RIPPLE_Z] * fadek * amp * (0.55f * band + 0.9f * a);
    float rx = WP[WAT_RIPPLE_X] * fadek * amp * b;
    // micro ripples (a sixth of the wavelength): they soften and shimmer the reflections like real water
    if (WP[WAT_MICRO] > 0) {
        float fk2 = sstep(1.5f, 5.0f, rows_per_wave / 6.0f) * (0.35f + 0.65f * amp);
        if (fk2 > 0) {
            int c6 = cells * 6;
            rz += WP[WAT_MICRO] * fk2 * fbmp(u * c6 + 3.3f, q * 3.0f, 9.1f, c6, 2);
            rx += WP[WAT_MICRO] * 0.7f * fk2 * fbmp(u * c6 + 11.7f, q * 2.0f, 2.2f, c6, 2);
        }
    }
    return nrm(V(rx, -1, rz));
}

// a reflected ray must leave its mirror: off one below the eye (sg < 0) it rises (y up is negative), off one above it
// falls, if only just
static inline V3 clamp_refl(V3 rd, float sg) {
    if (sg < 0 && rd.y > -0.002f) rd.y = -0.002f;
    if (sg > 0 && rd.y < 0.002f) rd.y = 0.002f;
    return rd;
}

// ------------------------------------------------------------------------------------------------------------------
// THE SAMPLE RECORD: what one eye sample sees (eye_sample_from, render.h)

// a point met on a primitive: which, on which copy, where on it (barycentric, or an implicit's encoded normal), and
// the point itself
typedef struct { int prim, copy; float u, v; V3 P; } PrimPt;

typedef struct {
    unsigned char kind;     // SK_ (scene.h): sky, surface, mirror of geometry, mirror of sky, floating on the water
    int obj;                // the object seen (-1: the sky, -2: the floating layer)
    int m;                  // the repeat it is seen in
    float sep;              // its separation: its depth in the stereogram
    float x0;               // the picture x of its twin in the central repeat
    int mir;                // the mirror it is seen in (-1: the water; else a mirror material)
    float mir_y;            // that mirror's height
    PrimPt hit;             // SK_SURF: the surface point (as modelled); SK_FLOAT: hit.P, the water point
    PrimPt refl;            // SK_MIRROR: what the mirror shows
    uint32_t piece;         // SK_FLOAT: the piece's hash (its colour and grain)
    int ring;               // SK_FLOAT: 1 in the foam ring where something pierces the water
    float cover;            // SK_FLOAT: how far inside the piece (0 at its rim)
    float haze_sep;         // SK_MIRROR_SKY: the separation whose haze its light keeps (0: its own)
    float al;               // sheer: the share seen through it (0: opaque)
    float sheer_t;          // sheer: the eye ray's length to it
    float phantom_sep;      // phantom: the separation of what it shows (its light and fog); 0: not a phantom
} Samp;

static inline int is_sky(const Samp *s) { return s->kind == SK_SKY || s->kind == SK_MIRROR_SKY; }
// what a sample's light comes from: the thing a mirror shows, else the thing itself
static inline const PrimPt *samp_seen(const Samp *s) { return s->kind == SK_MIRROR ? &s->refl : &s->hit; }
static inline int repeat_of(V3 P) { return (int)floorf(copyc(P) + 0.5f); }    // the repeat a world point is in

static inline float wrapx(float x, float s) {   // canonical picture x for something at separation s
    float u = x - XC + 0.5f * s;
    u -= floorf(u / s) * s;
    return XC - 0.5f * s + u;
}
// a sample that sees world point X: its repeat, depth and the picture x of its twin in the central repeat
static inline void place_at(Samp *s, V3 X) {
    s->m = repeat_of(X);
    s->sep = sepZ(X.z);
    s->x0 = projx(shear(X, (float)-s->m));
}
// a sample that sees something flat at separation sep (the sky, a cloud deck, a sky on the water)
static inline void place_flat(Samp *s, float x, float sep) {
    s->sep = sep;
    s->x0 = wrapx(x, sep);
}

// partition-of-unity weight for copy coordinate c, blended over b on either side of the repeat edge
static inline float pwin_b(float c, float b) { return smooth01((0.5f + b - fabsf(c)) / (2 * b)); }
static inline float pwin(float c) { return pwin_b(c, BLEND); }

// TRUE OPTICS.  Repeat m of a canonical point is, exactly, what an eye m eye-spacings to the side sees of it (T^-m
// takes the eye to EYE + m E and the copy to the canonical thing).  For light that does not depend on the eye that
// changes nothing, which is why twins can share it.  A mirror, a lens or a polished metal is nothing but eye-dependent:
// shaded once and shared, its reflection is pasted on the surface.  With optics on, every repeat of such a surface is
// path traced from its own eye.  The fused pair of neighbouring repeats is then a true stereo pair of the canonical
// thing: a reflection sits at the depth of its virtual image, a glass ball holds the inverted world at its real image,
// and sparkle differs between the eyes as it does on real glitter.
static inline int samp_optic(const Samp *s) {
    if (!OPTICS || !OPTW || s->kind != SK_SURF) return 0;
    const float *M = MAT + (size_t)prim_mat(s->hit.prim) * MS;
    int type = (int)M[MAT_TYPE];
    if (M[MAT_OPTIC] > 0) return 1;                                     // asked for by the material
    if (M[MAT_OPTIC] < 0) return 0;                                     // refused by the material
    if (type == MT_GLASS) return 1;
    if (M[MAT_FILM] > 0 || M[MAT_GLITTER] > 0) return 1;                // film, glitter: colour and sparkle per eye
    // polished metal (OPTICS 2: every traced gloss)
    return type == MT_STD && M[MAT_ROUGH] < 0.35f && (M[MAT_METAL] > 0.5f || OPTICS >= 2);
}

// how far to the side stands the eye whose view of copy k of a sample's canonical point is the sample's own view:
// repeat m is what an eye m eye-spacings aside sees (CW: the real ray from an eye kc m spacings aside)
static inline float eye_shift(const Samp *s, V3 Pk, int k) {
    return CW ? (s->m * cw_kc(s->hit.prim, Pk) - k) * E : (s->m - k) * E;
}

// the highlight record shade() leaves in REC_ (bounce.h), so a sample's highlights can be re-aimed (spec_fix,
// render.h): roughness (< 0: no highlight), F0, metalness, albedo; the sun's visibility; the strongest lamp's position
// and light
typedef struct { float ro, f0, me; V3 al, sv, lp, li; } HlRec;
static inline HlRec rec_get(void) {
    HlRec r = {REC_RO, REC_F0, REC_ME, REC_AL, REC_SV, REC_LP, REC_LI};
    return r;
}
static inline void rec_set(HlRec r) {
    REC_RO = r.ro;
    REC_F0 = r.f0;
    REC_ME = r.me;
    REC_AL = r.al;
    REC_SV = r.sv;
    REC_LP = r.lp;
    REC_LI = r.li;
}

// a plain dielectric material, for the floating pieces and the water's glints
static inline MatS plain_mat(V3 alb, float rough, float f0, float ior) {
    MatS m;
    memset(&m, 0, sizeof m);
    m.alb = alb;
    m.rough = rough;
    m.metal = 0;
    m.f0 = f0;
    m.type = MT_STD;
    m.ior = ior;
    return m;
}

// ------------------------------------------------------------------------------------------------------------------
// THE FLOATING LAYER.  A mirror shows only what it reflects, at the depth of the mirror image: in a stereogram the
// surface plane is then invisible - the eyes cannot tell where the water begins, where a reflection starts, or how the
// lake runs back.  Real water carries things on its surface (duckweed, lily pads, leaves, foam, pollen) and that is
// what the eyes lock onto.  Stereo transparency (Akerstrom & Todd 1988; Tsirlin, Allison & Wilcox 2008) says two
// depths read at once when the nearer one is sparse: so a sparse floating layer, at the surface's own depth, with the
// reflections at theirs between its pieces.  Its pieces are a fixed world size, so they shrink and crowd toward the
// horizon - a texture gradient (Gibson) that shows the plane receding - down to a few picture pixels, below which they
// keep that size.  Floating things gather along the banks and around what stands in the water (wind, drift and the
// meniscus attraction of the 'Cheerios effect', Vella & Mahadevan 2005), and a ring of foam clings where a trunk or
// post pierces the water: the line where its reflection begins.  (WP slots WAT_COVER .. WAT_PATCHY in scene.h)

// nearest point of a jittered grid periodic in x (px cells): its distance (in a per-cell rotated, stretched frame when
// st > 1: leaves), the next nearest (*f2), and the cell's hash (*hc)
static float wcell(float x, float y, int px, uint32_t sd, float st, uint32_t *hc, float *f2) {
    int ix = (int)floorf(x), iy = (int)floorf(y);
    float b1 = 9, b2 = 9;
    uint32_t hb = 0;
    for (int a = -1; a <= 1; a++) {
        for (int b = -1; b <= 1; b++) {
            int cx = ix + a, cy = iy + b, wx = px > 0 ? wrapi(cx, px) : cx;
            uint32_t h = hash32(cell_key(wx, cy, 0) ^ sd), h2 = hash32(h);
            float fx = cx + 0.15f + 0.7f * (h & 0xffff) / 65536.0f, fy = cy + 0.15f + 0.7f * (h2 & 0xffff) / 65536.0f;
            float dx = x - fx, dy = y - fy;
            if (st > 1) {
                float th = (hash32(h2) & 0xffff) / 65536.0f * PI, c = cosf(th), sn = sinf(th);
                float rx = c * dx + sn * dy, ry = (-sn * dx + c * dy) * st;
                dx = rx;
                dy = ry;
            }
            float d2 = dx * dx + dy * dy;
            if (d2 < b1) {
                b2 = b1;
                b1 = d2;
                hb = h;
            } else if (d2 < b2) {
                b2 = d2;
            }
        }
    }
    *hc = hb;
    *f2 = sqrtf(b2);
    return sqrtf(b1);
}
// The depth coordinate along the water, in pieces.  A piece is round (dq = dzw / its size), but never under two picture
// rows (dq <= c / zw^2), or the water, seen at a grazing angle, would show it as a sliver.  Its size is WAT_PIECE, but
// nearer than z1 that is wider than a repeat, so wsurf_pieces narrows the piece to the repeat, A z, and it shrinks as
// much in depth: round there too, not a ribbon.  Continuous, with a continuous slope.
static float wsurf_q(float zw) {
    float S = maxf(WP[WAT_PIECE], 1e-3f), rmin = 2.0f, c = WY * D / rmin, zc = sqrtf(S * WY * D / rmin), z1 = D + S / A;
    float zf = maxf(zw, z1);                                // from z1 on, size S: round, then held at two rows
    float q = zf < zc ? zf / S : zc / S + c * (1 / zc - 1 / zf);
    if (zw >= z1) return q;
    float span = c * (1 / zw - 1 / z1);                     // zw..z1 held at two rows throughout ...
    float d = c * A * (c * A - 4 * D);                      // ... but round (size A z) where that is taller: between
    if (d > 0) {                                            // the roots of zw^2 = c A (zw - D)
        float a = maxf(zw, (c * A - sqrtf(d)) / 2), b = minf(z1, (c * A + sqrtf(d)) / 2);
        if (a < b) span -= c * (1 / a - 1 / b) - logf((b - D) / (a - D)) / A;
    }
    return q - span;
}
// how many pieces span one repeat at depth z (separation sep): a fixed world size, but none under WAT_PIECE_MIN
// picture pixels, and at least one
static inline float wsurf_pieces(float z, float sep) {
    float S = maxf(WP[WAT_PIECE], 1e-3f);
    float n = minf(A * z / S, sep / maxf(WP[WAT_PIECE_MIN], 1.0f));
    if (n < 1) n = 1;
    return n;
}
// one octave of the layer: at lattice point (qx, qy) with per cells per repeat and coverage cov; >= 0 inside a piece
static float wsurf_octave(float qx, float qy, int per, float cov, uint32_t sd, uint32_t *h) {
    int type = (int)WP[WAT_PIECE_TYPE];
    float f2;
    if (type == PIECE_FOAM) {                               // lace along the cell borders, combed across the wind
        float d1 = wcell(qx, qy * 1.8f, per, sd, 1, h, &f2);
        float bord = f2 - d1, wd = 0.22f * minf(cov, 1.2f);
        float torn = fbmp(qx * 2.0f, qy * 3.0f, WP[WAT_SEED] + 1.7f, per * 2, 2) * 0.5f + 0.5f;   // never a ruled net
        return (wd - bord) * 2.0f - 0.25f * (1 - torn);
    }
    float st = type == PIECE_LEAVES ? 2.4f : 1.0f, gx = type == PIECE_FLECKS ? 2.0f : 1.0f;
    float d1 = wcell(qx * gx, qy * gx, per * (int)gx, sd, st, h, &f2);
    float pr = ((*h >> 8) & 0xffff) / 65536.0f;
    float on = cov * (type == PIECE_FLECKS ? 4.7f : type == PIECE_LEAVES ? 8.0f : 3.0f);   // cov ~ the share covered
    float r0 = type == PIECE_FLECKS ? 0.13f : (type == PIECE_LEAVES ? 0.30f : 0.33f);
    float rr = r0 * (0.75f + 0.5f * ((*h >> 3) & 0xff) / 255.0f) * (on > 1 ? minf(sqrtf(on), 1.45f) : 1);
    return pr < on ? (rr - d1) / maxf(rr, 1e-3f) : -1.0f;
}
// the floating layer at copy coordinate u, depth zw (= D + z), with extra coverage ex: >= 0 inside a piece.  Two
// octaves of piece size, blended as the pieces shrink toward the horizon; *hc the heavier one's cell hash.
static float wsurf_val(float u, float zw, float ex, uint32_t *hc) {
    float z = zw - D;
    if (z <= 1) {
        *hc = 0;
        return -1;
    }
    float sep = E * z / zw;
    int k;
    float fr = pow2_level(wsurf_pieces(z, sep), 12, &k);
    uint32_t sd = hash32((uint32_t)(WP[WAT_SEED] * 977.0f) + 17u);
    float q = wsurf_q(zw), out = 0, wb = -1;
    float far = 1 - 0.5f * sstep(0.8f, 0.97f, sep / E);
    for (int j = 0; j < 2; j++) {
        float w = j ? fr : 1 - fr;
        if (w <= 1e-4f) continue;
        int per = 1 << (k + j);
        int pc = per / 4 > 0 ? per / 4 : 1;
        float cl = fbmp(u * pc + 3.1f, q * pc / (float)per, WP[WAT_SEED] + 5.3f, pc, 3) * 0.5f + 0.5f;
        float patch = 1 - WP[WAT_PATCHY] + WP[WAT_PATCHY] * (0.3f + 1.7f * sstep(0.38f, 0.72f, cl));
        float cov = WP[WAT_COVER] * patch * far + ex;
        uint32_t h;
        out += w * wsurf_octave(u * per, q, per, cov, sd, &h);
        if (w > wb) {
            wb = w;
            *hc = h;
        }
    }
    return out;
}
// how close the nearest thing standing in the water is to canonical water point Q (6 short level rays just above it):
// 1 at contact, 0 beyond the reach; *dmin its distance
static float wsurf_shore(V3 Q, float *dmin) {
    float reach = maxf(WP[WAT_GATHER_REACH], WP[WAT_RING]), best = reach;
    if (reach <= 0) {
        *dmin = 1e30f;
        return 0;
    }
    V3 o = V(Q.x, WY - maxf(0.25f * WP[WAT_PIECE], eps_at(Q) * 4), Q.z);
    for (int i = 0; i < 6; i++) {
        float a = i * (PI / 3) + 0.3f;
        Hit h;
        if (trace(SCN, o, V(cosf(a), 0, sinf(a)), 0, best, ST_CLOSEST, &h) && h.t < best) best = h.t;
    }
    *dmin = best < reach ? best : 1e30f;
    return WP[WAT_GATHER_REACH] > 0 ? clampf(1 - best / WP[WAT_GATHER_REACH], 0, 1) : 0;
}
// near a shore: the foam ring where something pierces the water, or pieces gathered there.  Returns the layer's new
// value at water point Pw of repeat m (v where neither applies).
static float wsurf_near_shore(V3 Pw, float u, float zw, int m, float v, uint32_t *hc, int *ring) {
    int maybe = WP[WAT_RING] > 0;
    if (!maybe && WP[WAT_GATHER] > 0) {
        uint32_t h2;
        maybe = wsurf_val(u, zw, WP[WAT_GATHER], &h2) >= 0;
    }
    if (!maybe) return v;
    int vo = VOFF;
    VOFF = vo + m;                                          // the probe stands in copy 0 for copy m: copy m's things
    float dmin, g = wsurf_shore(shear(Pw, (float)-m), &dmin);
    VOFF = vo;
    if (WP[WAT_RING] > 0 && dmin < WP[WAT_RING]) {
        float fr = fbmp(u * 64.0f, zw / maxf(WP[WAT_RING], 1e-3f), WP[WAT_SEED] + 2.2f, 64, 2) * 0.5f + 0.5f;
        if (dmin < WP[WAT_RING] * (0.45f + 0.8f * fr)) {
            *ring = 1;
            *hc = hash32((uint32_t)(dmin * 997.0f));
            return 1 - dmin / WP[WAT_RING];
        }
    }
    if (g > 0) return wsurf_val(u, zw, WP[WAT_GATHER] * g * g, hc);
    return v;
}
// A piece seen from afar is a sliver a fraction of a pixel high (the water runs away at a grazing angle): the few
// samples that land on one show as dark specks along the horizon.  So pieces thin out as their height on the picture
// falls under a pixel, each by its own die (its hash hc), so the rest stay whole.
static int wsurf_too_thin(float zw, uint32_t hc) {
    float z = maxf(zw - D, 1.0f);
    float n = wsurf_pieces(z, E * z / zw);
    float hpx = A * z / n * fabsf(WY - EYEP.y) * D / (zw * zw);
    return hpx < 1.2f && ((hash32(hc ^ 0x9e3779b9u) >> 8) & 0xffff) * (1.0f / 65536.0f) >= sstep(0.35f, 1.2f, hpx);
}
// is there a floating piece at water point Pw?  Fills the sample (SK_FLOAT) and returns 1 if so
static int wsurf_at(V3 Pw, Samp *s) {
    if (WP[WAT_COVER] <= 0 && WP[WAT_GATHER] <= 0 && WP[WAT_RING] <= 0) return 0;
    float u = copyc(Pw), zw = Pw.z + D;
    int m = repeat_of(Pw), ring = 0;
    uint32_t hc = 0;
    float v = WP[WAT_COVER] > 0 ? wsurf_val(u, zw, 0, &hc) : -1;
    if (v < 0 && (WP[WAT_GATHER] > 0 || WP[WAT_RING] > 0)) v = wsurf_near_shore(Pw, u, zw, m, v, &hc, &ring);
    if (v < 0) return 0;
    if (!ring && wsurf_too_thin(zw, hc)) return 0;
    s->kind = SK_FLOAT;
    s->obj = -2;
    s->hit.P = Pw;
    place_at(s, Pw);
    s->piece = hc & 0x7fffffffu;
    s->ring = ring;
    s->cover = v;
    return 1;
}

// a floating piece's colour: its own shade of the two piece colours, a grain fixed to the surface at a quarter of its
// size (veins, crumpled foam), and its edges sitting low in the water, wet and darker
static V3 wsurf_albedo(const Samp *s, float c0, float zw) {
    uint32_t h2 = hash32(s->piece ^ 0x51ed27u);
    float t = (h2 & 0xffff) / 65536.0f, b = 0.72f + 0.56f * ((h2 >> 16) & 0xff) / 255.0f;
    V3 alb = mul(mix3(slot3(WP, WAT_PIECE_COL), slot3(WP, WAT_PIECE_COL2), t * t), b);
    float n = wsurf_pieces(zw - D, s->sep);
    int per = 1;
    while (per < n && per < 4096) per <<= 1;
    float gr = fbmp(c0 * per * 4.0f + 7.7f, wsurf_q(zw) * 4.0f, WP[WAT_SEED], per * 4, 2);
    alb = mul(alb, 0.82f + 0.36f * (gr * 0.5f + 0.5f));
    float rim = sstep(0.0f, 0.18f, s->cover);
    alb = mul(alb, 0.62f + 0.38f * rim);
    if (s->ring) alb = mul(slot3(WP, WAT_RING_COL), 0.75f + 0.5f * (gr * 0.5f + 0.5f));
    else if ((int)WP[WAT_PIECE_TYPE] == PIECE_FOAM) alb = mul(alb, 0.8f + 0.4f * rim);
    return V(clampf(alb.x, 0, 0.95f), clampf(alb.y, 0, 0.95f), clampf(alb.z, 0, 0.95f));
}
// the bounce light on a floating piece at Pk (normal N, seen along Vv): a few paths sampled from its BSDF
static V3 wsurf_bounce(const MatS *m, V3 Pk, V3 N, V3 Vv, Rng *rng) {
    V3 Po = add(Pk, V(0, -eps_at(Pk) * 2, 0)), gi = V(0, 0, 0);
    int ngi = NS_AO > 2 ? NS_AO / 2 : 1;
    float o1 = rnd(rng), o2 = rnd(rng);
    for (int i = 0; i < ngi; i++) {
        float uu, vv;
        r2(i, o1, o2, &uu, &vv);
        V3 L;
        V3 wgt = bsdf_sample(m, N, N, Vv, 0, uu, vv, (i + rnd(rng)) / ngi, &L);
        if (lum(wgt) <= 0) continue;
        gi = add(gi, vm(wgt, gi_path(Po, r2w(Pk, L), GI_BOUNCES, rng)));
    }
    return mul(gi, 1.0f / ngi);
}
// the light of a floating piece, blended over the copies of its canonical point across the repeat edges
static V3 shade_wsurf(const Samp *s, Rng *rng) {
    V3 Q = shear(s->hit.P, (float)-s->m);
    float c0 = copyc(Q);
    MatS m = plain_mat(wsurf_albedo(s, c0, Q.z + D), WP[WAT_SHEEN] > 0 ? WP[WAT_SHEEN] : 0.45f, 0.04f, 1.4f);
    V3 N = V(0, -1, 0);
    V3 out = V(0, 0, 0), gsum = V(0, 0, 0);
    float ws = 0;
    for (int k = -1; k <= 1; k++) {
        float w = pwin(c0 + k);
        if (w <= 1e-4f) continue;
        V3 Pk = shear(Q, (float)k);
        V3 Vv = nrm(sub(EYEP, Pk)), Vw = r2w(Pk, Vv);
        Rng r = *rng;
        V3 col = direct(&m, Pk, N, N, N, Vv, Vw, NS_SUN, NS_LIGHT, &r);
        V3 gi = wsurf_bounce(&m, Pk, N, Vv, &r);
        out = add(out, mul(add(col, gi), w));
        gsum = add(gsum, mul(gi, w));
        ws += w;
    }
    float iw = 1.0f / maxf(ws, 1e-6f);
    AUX_IND = mul(gsum, iw);
    AUX_ALB = m.alb;
    AUX_N = N;
    REC_RO = -1;
    return mul(out, iw);
}

// ------------------------------------------------------------------------------------------------------------------
// THE LIGHT OF A SAMPLE'S CANONICAL POINT.  Each is shaded at its representative in the central repeat (copy 0) and
// blended with its neighbours across the repeat edge (pwin), so every repeat gets the same seamless light.

// the direction copy k of a surface sample's canonical point is lit from: toward the eye that sees it
static V3 surface_view(const Samp *s, const Geo *g, V3 Pk, int k, int optic) {
    float shift = eye_shift(s, Pk, k);
    if (optic) {                                        // traced from the sample's own eye
        V3 Vv = nrm(sub(add(EYEP, V(shift * OPT_GAIN, 0, 0)), Pk));
        return WARP ? w2r(Pk, Vv) : Vv;                 // that eye's ray is a compressed-world ray: make it real
    }
    V3 Vv = nrm(sub(EYEP, Pk));                         // the central eye (the squeeze keeps its rays)
    if (dot(g->Ng, Vv) < 0) {
        // a face only the outer eyes see (the side of a box beside the centre) faces away from the central eye: lit
        // from there, its shadow and sky rays leave from inside the thing and it goes black.  Light it from the eye
        // that does see it (repeats that see it all see it from that side).
        V3 Ve = nrm(sub(add(EYEP, V(shift, 0, 0)), Pk));
        if (WARP) Ve = w2r(Pk, Ve);
        if (dot(g->Ng, Ve) > 0) return Ve;
    }
    return Vv;
}
static V3 shade_surface(const Samp *s, Rng *rng) {
    V3 Q = shear(s->hit.P, (float)-s->m);
    float c0 = copyc(Q);
    // two worlds: the sample's repeat is its visible point's, but the modelled point it lights lies at another depth
    // and so in another place in the repeat - whole repeats over where compression is strong.  Its blend runs over the
    // copies around its own repeat (r over), else no window covers it and it goes black.
    int r = CW ? (int)floorf(c0 + 0.5f) : 0;
    if (r) {
        Q = shear(Q, (float)-r);
        c0 = copyc(Q);
    }
    int optic = samp_optic(s);
    V3 out = V(0, 0, 0), ai = V(0, 0, 0), aa = V(0, 0, 0), an = V(0, 0, 0);
    float ws = 0, wbest = -1;
    int kbest = 0;
    HlRec best = {.ro = -1};
    for (int k = -1; k <= 1; k++) {
        float w = pwin(c0 + k);
        if (w <= 1e-4f) continue;
        V3 Pk = shear(Q, (float)k);
        Geo g;
        hit_geo(s->hit.prim, s->hit.u, s->hit.v, s->hit.copy - s->m - r + k, Pk, &g);
        V3 Vv = surface_view(s, &g, Pk, k + r, optic);
        Rng r = *rng;
        out = add(out, mul(shade(&g, Vv, 0, &r), w));
        ws += w;
        ai = add(ai, mul(AUX_IND, w));
        aa = add(aa, mul(AUX_ALB, w));
        an = add(an, mul(AUX_N, w));
        if (w > wbest) {
            wbest = w;
            kbest = k;
            best = rec_get();
        }
    }
    float iw = 1.0f / maxf(ws, 1e-6f);
    AUX_IND = mul(ai, iw);
    AUX_ALB = mul(aa, iw);
    AUX_N = nrm(an);
    best.lp = shear(best.lp, (float)(r - kbest));       // the highlight record in the canonical frame
    rec_set(best);
    return mul(out, iw);
}

// trace a reflected ray rd from mirror point Pw (sg: the side it leaves by).  CW: it starts in the visible world, which
// the stereo layout follows, and is lit as the modelled world.
static V3 trace_refl(V3 Pw, float sg, V3 rd, Rng *rng) {
    V3 o = add(Pw, V(0, sg * eps_at(Pw), 0));
    VIS_FIRST = CW;
    return trace_rad(o, rd, 0, rng, 0);
}
// A little roughness: every ray strays by about WAT_BLUR radians, so the blur grows with the distance the reflected
// light travels - sharp where a trunk meets the water, softening up the reflection (contact hardening).  Rays stray
// more across (dx) than along the view, as on wind-ruffled water.
static V3 water_blurred(V3 Pw, float sg, V3 rd, Rng *rng) {
    int nb = 3;
    V3 L = V(0, 0, 0), ai = V(0, 0, 0), aa = V(0, 0, 0), an = V(0, 0, 0);
    float o1 = rnd(rng), o2 = rnd(rng);
    for (int b = 0; b < nb; b++) {
        float uu, vv;
        r2(b, o1, o2, &uu, &vv);
        float rr = WP[WAT_BLUR] * sqrtf(-2 * logf(maxf(1 - uu, 1e-4f))) * 0.7f, ph = 6.2831853f * vv;
        V3 rj = nrm(V(rd.x + rr * cosf(ph), rd.y, rd.z + 0.5f * rr * sinf(ph)));
        L = add(L, trace_refl(Pw, sg, nrm(clamp_refl(rj, sg)), rng));
        ai = add(ai, AUX_IND);
        aa = add(aa, AUX_ALB);
        an = add(an, AUX_N);
    }
    AUX_IND = mul(ai, 1.0f / nb);
    AUX_ALB = mul(aa, 1.0f / nb);
    AUX_N = an;
    return mul(L, 1.0f / nb);
}
// Light falling on the water itself at Pw: glints of the sun and the lamps on the ripples (a glossy lobe of roughness
// WAT_GLINT_ROUGH: they stretch into glitter paths and shimmering columns) and the murky body glowing where it is lit
// (WAT_GLOW).  The mirror carries the sharp reflections; this the light.
static V3 water_glints(V3 I, V3 Nw, V3 Pw, const Rng *rng) {
    float Fw = water_fresnel(fabsf(dot(I, Nw)));
    int glints = WP[WAT_GLINT_ROUGH] > 0;
    V3 body = mul(slot3(WP, WAT_BODY), WP[WAT_GLOW] * (1 - Fw) * 3.0f);
    MatS mw = plain_mat(body, glints ? WP[WAT_GLINT_ROUGH] : 1.0f, glints ? WP[WAT_F0] * WP[WAT_REFL] : 0, 1.33f);
    V3 Vw = mul(I, -1), up = V(0, -1, 0);
    Rng r = *rng;
    V3 Ld = direct(&mw, cw_real(Pw), Nw, up, up, Vw, Vw, NS_SUN, NS_LIGHT, &r);
    return vm(Ld, slot3(WP, WAT_TINT));
}
// what the water or a mirror shows: the reflection of the sample's canonical point, seen at its virtual image
static V3 shade_mirror(const Samp *s, float y, Rng *rng) {
    V3 R0 = shear(s->refl.P, (float)-s->m);
    float c0 = copyc(R0);
    int water = s->mir < 0;
    Mir mr = water ? water_mirror() : mirror_of(s->mir, s->mir_y);
    float my = mr.y, sg = my > EYEP.y ? -1.0f : 1.0f;
    REFL_REAL = water && cw_round_water();
    int glints = water && (WP[WAT_GLINT_ROUGH] > 0 || WP[WAT_GLOW] > 0);
    V3 out = V(0, 0, 0), ai = V(0, 0, 0), aa = V(0, 0, 0), an = V(0, 0, 0);
    float ws = 0;
    for (int k = -1; k <= 1; k++) {
        float w = pwin(c0 + k);
        if (w <= 1e-4f) continue;
        V3 Rk = shear(R0, (float)k);
        V3 Rv = V(Rk.x, 2 * my - Rk.y, Rk.z);           // the virtual image behind the mirror
        float tau = (my - EYEP.y) / (Rv.y - EYEP.y);
        V3 Pw = add(EYEP, mul(sub(Rv, EYEP), tau));     // where the eye's ray to it meets the mirror
        V3 I = nrm(sub(Pw, EYEP));
        V3 Nw = water ? water_normal(c0 + k, y) : mirror_normal(&mr, c0 + k, y);
        V3 rd = nrm(clamp_refl(refl(I, Nw), sg));
        Rng r = *rng;
        AUX_IND = AUX_ALB = AUX_N = V(0, 0, 0);
        V3 L = water && WP[WAT_BLUR] > 0 ? water_blurred(Pw, sg, rd, &r) : trace_refl(Pw, sg, rd, &r);
        out = add(out, mul(mirror_color(&mr, I, Nw, L), w));
        ws += w;
        if (glints) out = add(out, mul(water_glints(I, Nw, REFL_REAL ? water_vis_point(Pw) : Pw, rng), w));
        // the mirror passes the reflected point's bounce light on, scaled like the rest of its light
        V3 wf = mul(mr.tint, mirror_F(&mr, I, Nw) * w);
        ai = add(ai, vm(AUX_IND, wf));
        aa = add(aa, vm(AUX_ALB, wf));
        an = add(an, mul(AUX_N, w));
    }
    float iw = 1.0f / maxf(ws, 1e-6f);
    AUX_IND = mul(ai, iw);
    AUX_ALB = mul(aa, iw);
    AUX_N = nrm(an);
    REFL_REAL = 0;
    return mul(out, iw);
}
