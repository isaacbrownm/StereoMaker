// material.h - materials, shadows, mirrors.  Part of stracer.c (a unity build): included in order, never on its own.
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

