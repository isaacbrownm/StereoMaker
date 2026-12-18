// water.h - the water: its mirror, the sample records, the floating layer.  Part of stracer.c (a unity build): included in order, never on its own.
// the water: a horizontal mirror.  Its ripples are a pattern in each repeat's own frame (periodic in the copy
// coordinate), so a rippled reflection still matches in every repeat at the depth of its virtual image.
static V3 water_normal(float u, float y) {
    // u: copy coordinate of the virtual point (period 1); y: picture row.  Ripples are laid out in true depth along
    // the water (wavelength WAT_WAVELEN world units) and fade out where they would be finer than a few picture rows.
    float dy = y - YH; if (dy < 0.25f) dy = 0.25f;
    float zw = WY * D / dy;                              // D + Z of the water seen at this row
    float q = zw / WP[WAT_WAVELEN];
    float rows_per_wave = WP[WAT_WAVELEN] * dy * dy / (WY * D);
    float fadek = sstep(1.5f, 5.0f, rows_per_wave);
    if (fadek <= 0) return V(0, -1, 0);
    float a = fbmp(u * WP[WAT_CELLS], q * 0.5f, 0.5f, (int)WP[WAT_CELLS], 3);
    float b = fbmp(u * WP[WAT_CELLS] + 17.3f, q * 0.25f, 3.7f, (int)WP[WAT_CELLS], 2);
    float band = sinf(q * 6.2831f + a * 6.0f);
    // wind patches: some stretches lie glassy calm, others are roughened (WAT_WIND how much, WAT_WIND_FREQ how fine)
    float amp = 1.0f;
    if (WP[WAT_WIND] > 0) {
        int pc = (int)WP[WAT_CELLS] / 2 > 0 ? (int)WP[WAT_CELLS] / 2 : 1;
        float pn = fbmp(u * pc + 7.1f, q * WP[WAT_WIND_FREQ], 1.3f, pc, 3) * 0.5f + 0.5f;
        amp = 1 - WP[WAT_WIND] * sstep(0.3f, 0.62f, pn);
    }
    float rz = WP[WAT_RIPPLE_Z] * fadek * amp * (0.55f * band + 0.9f * a);
    float rx = WP[WAT_RIPPLE_X] * fadek * amp * b;
    // micro ripples (a sixth of the wavelength): they soften and shimmer the reflections like real water
    if (WP[WAT_MICRO] > 0) {
        float fk2 = sstep(1.5f, 5.0f, rows_per_wave / 6.0f) * (0.35f + 0.65f * amp);
        if (fk2 > 0) {
            int c6 = (int)WP[WAT_CELLS] * 6;
            rz += WP[WAT_MICRO] * fk2 * fbmp(u * c6 + 3.3f, q * 3.0f, 9.1f, c6, 2);
            rx += WP[WAT_MICRO] * 0.7f * fk2 * fbmp(u * c6 + 11.7f, q * 2.0f, 2.2f, c6, 2);
        }
    }
    return nrm(V(rx, -1, rz));
}
static V3 water_color(V3 I, V3 Nw, V3 Lrefl) {
    float c = fabsf(dot(I, Nw));
    float F = WP[WAT_F0] + (1 - WP[WAT_F0]) * powf(1 - c, 5);
    F = clampf(F * WP[WAT_REFL], 0, 1);
    V3 tint = slot3(WP, WAT_TINT), body = slot3(WP, WAT_BODY);
    V3 under = vm(body, sky_irr(V(0, -1, 0)));
    return add(mul(vm(Lrefl, tint), F), mul(under, 1 - F));
}


// ------------------------------------------------------------------------------------------------------------------
// per-sample records
typedef struct {
    unsigned char kind;     // SK_ (scene.h): sky, surface, mirror of geometry, mirror of sky, floating on the water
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
// (WP slots WAT_COVER .. WAT_PATCHY in scene.h)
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
    float S = maxf(WP[WAT_PIECE], 1e-3f), rmin = 2.0f, zc = sqrtf(S * WY * D / rmin);
    return zw < zc ? zw / S : zc / S + (WY * D / rmin) * (1 / zc - 1 / zw);
}
// the floating layer at copy coordinate u, depth zw (= D + z), with extra coverage ex: >= 0 inside a piece
static float wsurf_val(float u, float zw, float ex, uint32_t *hc) {
    float z = zw - D; if (z <= 1) { *hc = 0; return -1; }
    float S = maxf(WP[WAT_PIECE], 1e-3f), sep = E * z / zw;
    float n = minf(A * z / S, sep / maxf(WP[WAT_PIECE_MIN], 1.0f)); if (n < 1) n = 1;
    float L = log2f(n); if (L > 12) L = 12;
    int k = (int)floorf(L); float fr = L - k; fr = fr * fr * (3 - 2 * fr);
    int type = (int)WP[WAT_PIECE_TYPE]; uint32_t sd = hash32((uint32_t)(WP[WAT_SEED] * 977.0f) + 17u);
    float q = wsurf_q(zw), out = 0, wb = -1;
    for (int j = 0; j < 2; j++) {
        float w = j ? fr : 1 - fr; if (w <= 1e-4f) continue;
        int per = 1 << (k + j);
        float qx = u * per, qy = q;
        int pc = per / 4 > 0 ? per / 4 : 1;
        float cl = fbmp(u * pc + 3.1f, q * pc / (float)per, WP[WAT_SEED] + 5.3f, pc, 3) * 0.5f + 0.5f;
        float cov = WP[WAT_COVER] * (1 - WP[WAT_PATCHY] + WP[WAT_PATCHY] * (0.3f + 1.7f * sstep(0.38f, 0.72f, cl))) * (1 - 0.5f * sstep(0.8f, 0.97f, sep / E)) + ex;
        uint32_t h; float f2, d1, v;
        if (type == 1) {                                    // foam: lace along the cell borders, combed across the wind
            d1 = wcell(qx, qy * 1.8f, per, sd, 1, &h, &f2);
            float bord = f2 - d1, wd = 0.22f * minf(cov, 1.2f);
            v = (wd - bord) * 2.0f;
            float sp = fbmp(qx * 2.0f, qy * 3.0f, WP[WAT_SEED] + 1.7f, per * 2, 2) * 0.5f + 0.5f;    // torn, never a ruled net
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
    float reach = maxf(WP[WAT_GATHER_REACH], WP[WAT_RING]), best = reach;
    if (reach <= 0) { *dmin = 1e30f; return 0; }
    V3 o = V(Q.x, WY - maxf(0.25f * WP[WAT_PIECE], eps_at(Q) * 4), Q.z);
    for (int i = 0; i < 6; i++) {
        float a = i * (PI / 3) + 0.3f; V3 d = V(cosf(a), 0, sinf(a));
        Hit h; if (world_trace(o, d, 0, best, ST_CLOSEST, &h) && h.t < best) best = h.t;
    }
    *dmin = best < reach ? best : 1e30f;
    return WP[WAT_GATHER_REACH] > 0 ? clampf(1 - best / WP[WAT_GATHER_REACH], 0, 1) : 0;
}
// is there a floating piece at water point Pw?  Fills the sample (SK_FLOAT) and returns 1 if so
static int wsurf_at(V3 Pw, Samp *s) {
    if (WP[WAT_COVER] <= 0 && WP[WAT_GATHER] <= 0 && WP[WAT_RING] <= 0) return 0;
    float u = copyc(Pw), zw = Pw.z + D; int m = (int)floorf(u + 0.5f);
    uint32_t hc = 0; int ring = 0;
    float v = WP[WAT_COVER] > 0 ? wsurf_val(u, zw, 0, &hc) : -1;
    if (v < 0 && (WP[WAT_GATHER] > 0 || WP[WAT_RING] > 0)) {
        int maybe = WP[WAT_RING] > 0;
        if (!maybe && WP[WAT_GATHER] > 0) { uint32_t h2; maybe = wsurf_val(u, zw, WP[WAT_GATHER], &h2) >= 0; }
        if (maybe) {
            int vo = VOFF; VOFF = vo + m;                       // v23: the probe stands in copy 0 for copy m - see copy m's things
            float dmin, g = wsurf_shore(shear(Pw, (float)-m), &dmin);
            VOFF = vo;
            if (WP[WAT_RING] > 0 && dmin < WP[WAT_RING]) {                  // the foam ring where something pierces the water
                float fr = fbmp(u * 64.0f, zw / maxf(WP[WAT_RING], 1e-3f), WP[WAT_SEED] + 2.2f, 64, 2) * 0.5f + 0.5f;
                if (dmin < WP[WAT_RING] * (0.45f + 0.8f * fr)) { ring = 1; v = 1 - dmin / WP[WAT_RING]; hc = hash32((uint32_t)(dmin * 997.0f)); }
            }
            if (!ring && g > 0) v = wsurf_val(u, zw, WP[WAT_GATHER] * g * g, &hc);
        }
    }
    if (v < 0) return 0;
    if (!ring) {
        // v27: a floating piece seen from afar is a sliver a fraction of a pixel high (the water runs away at a grazing
        // angle): the few samples that land on one showed as dark specks along the horizon.  Pieces thin out as their
        // height on the picture falls under a pixel (each by its own die, so the rest stay whole)
        float z = maxf(zw - D, 1.0f), S = maxf(WP[WAT_PIECE], 1e-3f), sp = E * z / zw;
        float n = minf(A * z / S, sp / maxf(WP[WAT_PIECE_MIN], 1.0f)); if (n < 1) n = 1;
        float hpx = A * z / n * fabsf(WY - EYEP.y) * D / (zw * zw);
        if (hpx < 1.2f && ((hash32(hc ^ 0x9e3779b9u) >> 8) & 0xffff) * (1.0f / 65536.0f) >= sstep(0.35f, 1.2f, hpx)) return 0;
    }
    s->kind = SK_FLOAT; s->obj = -2; s->P = Pw; s->m = m;
    s->sep = sepZ(Pw.z); s->x0 = projx(shear(Pw, (float)-m));
    s->prim = (int)(hc & 0x7fffffff); s->copy = ring; s->u = v; s->v = 0;
    return 1;
}
static V3 shade_wsurf(const Samp *s, Rng *rng) {
    V3 Q = shear(s->P, (float)-s->m);
    float c0 = copyc(Q), zw = Q.z + D;
    uint32_t h = (uint32_t)s->prim, h2 = hash32(h ^ 0x51ed27u);
    float t = (h2 & 0xffff) / 65536.0f, b = 0.72f + 0.56f * ((h2 >> 16) & 0xff) / 255.0f;
    V3 alb = mul(mix3(slot3(WP, WAT_PIECE_COL), slot3(WP, WAT_PIECE_COL2), t * t), b);
    // grain inside a piece (veins, crumpled foam) fixed to the surface, at a quarter of its size
    float S = maxf(WP[WAT_PIECE], 1e-3f), q = wsurf_q(zw);
    float n = minf(A * (zw - D) / S, s->sep / maxf(WP[WAT_PIECE_MIN], 1.0f)); int per = 1; while (per < n && per < 4096) per <<= 1;
    float gr = fbmp(c0 * per * 4.0f + 7.7f, q * 4.0f, WP[WAT_SEED], per * 4, 2);
    alb = mul(alb, 0.82f + 0.36f * (gr * 0.5f + 0.5f));
    float rim = sstep(0.0f, 0.18f, s->u);                  // edges sit low in the water: wet and darker
    alb = mul(alb, 0.62f + 0.38f * rim);
    if (s->copy == 1) alb = mul(slot3(WP, WAT_RING_COL), 0.75f + 0.5f * (gr * 0.5f + 0.5f));
    if ((int)WP[WAT_PIECE_TYPE] == 1 && s->copy != 1) alb = mul(alb, 0.8f + 0.4f * rim);
    MatS m; memset(&m, 0, sizeof m);
    m.alb = V(clampf(alb.x, 0, 0.95f), clampf(alb.y, 0, 0.95f), clampf(alb.z, 0, 0.95f));
    m.rough = WP[WAT_SHEEN] > 0 ? WP[WAT_SHEEN] : 0.45f; m.metal = 0; m.f0 = 0.04f; m.type = MT_STD; m.ior = 1.4f;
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
        if (water && WP[WAT_BLUR] > 0) {
            // a little roughness: every ray strays by about WAT_BLUR radians, so the blur grows with the distance the
            // reflected light travels - sharp where a trunk meets the water, softening up the reflection (contact
            // hardening).  Rays stray more across (dx) than along the view, as on wind-ruffled water.
            int nb = 3; L = V(0, 0, 0); float o1 = rnd(&r2_), o2 = rnd(&r2_);
            V3 ai_ = V(0, 0, 0), aa_ = V(0, 0, 0), an_ = V(0, 0, 0);
            for (int b = 0; b < nb; b++) {
                float uu, vv; r2(b, o1, o2, &uu, &vv);
                float rr = WP[WAT_BLUR] * sqrtf(-2 * logf(maxf(1 - uu, 1e-4f))) * 0.7f, ph = 6.2831853f * vv;
                V3 rj = nrm(V(rd.x + rr * cosf(ph), rd.y, rd.z + 0.5f * rr * sinf(ph)));
                if (sg < 0) { if (rj.y > -0.002f) rj.y = -0.002f; } else { if (rj.y < 0.002f) rj.y = 0.002f; }
                VIS_FIRST = CW; L = add(L, trace_rad(add(Pw, V(0, sg * eps_at(Pw), 0)), nrm(rj), 0, &r2_, 0));
                ai_ = add(ai_, AUX_IND); aa_ = add(aa_, AUX_ALB); an_ = add(an_, AUX_N);
            }
            L = mul(L, 1.0f / nb); AUX_IND = mul(ai_, 1.0f / nb); AUX_ALB = mul(aa_, 1.0f / nb); AUX_N = an_;
        } else { VIS_FIRST = CW; L = trace_rad(add(Pw, V(0, sg * eps_at(Pw), 0)), rd, 0, &r2_, 0); }
        out = add(out, mul(water ? water_color(I, Nw, L) : mirror_color(&mr, I, Nw, L), w)); ws += w;
        if (water && (WP[WAT_GLINT_ROUGH] > 0 || WP[WAT_GLOW] > 0)) {
            // light falling on the water itself: glints of the sun and the lamps on the ripples (a glossy lobe of
            // roughness WAT_GLINT_ROUGH: they stretch into glitter paths and shimmering columns) and the murky body glowing
            // where it is lit (WAT_GLOW).  The mirror above carries the sharp reflections; this the light.
            MatS mw; memset(&mw, 0, sizeof mw);
            float cF = fabsf(dot(I, Nw)), Fw = clampf((WP[WAT_F0] + (1 - WP[WAT_F0]) * powf(1 - cF, 5)) * WP[WAT_REFL], 0, 1);
            mw.alb = mul(slot3(WP, WAT_BODY), WP[WAT_GLOW] * (1 - Fw) * 3.0f);
            mw.rough = WP[WAT_GLINT_ROUGH] > 0 ? WP[WAT_GLINT_ROUGH] : 1.0f; mw.metal = 0; mw.f0 = WP[WAT_GLINT_ROUGH] > 0 ? WP[WAT_F0] * WP[WAT_REFL] : 0; mw.type = MT_STD; mw.ior = 1.33f;
            V3 Vw_ = mul(I, -1);
            Rng r3_ = *rng;
            V3 Ld = direct(&mw, cw_real(Pw), Nw, V(0, -1, 0), V(0, -1, 0), Vw_, Vw_, NS_SUN, NS_LIGHT, &r3_);
            out = add(out, mul(vm(Ld, slot3(WP, WAT_TINT)), w));
        }
        // the water passes the reflected point's bounce light on, scaled like the rest of its light
        float F; V3 tint;
        if (water) { float cF = fabsf(dot(I, Nw)); F = clampf((WP[WAT_F0] + (1 - WP[WAT_F0]) * powf(1 - cF, 5)) * WP[WAT_REFL], 0, 1); tint = slot3(WP, WAT_TINT); }
        else { F = mirror_F(&mr, I, Nw); tint = mr.tint; }
        V3 wf = mul(tint, F * w);
        ai = add(ai, vm(AUX_IND, wf)); aa = add(aa, vm(AUX_ALB, wf)); an = add(an, mul(AUX_N, w));
    }
    float iw = 1.0f / maxf(ws, 1e-6f);
    AUX_IND = mul(ai, iw); AUX_ALB = mul(aa, iw); AUX_N = nrm(an);
    return mul(out, iw);
}

