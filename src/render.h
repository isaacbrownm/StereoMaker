// render.h - from eye samples to pixels: cloud deck, highlights, the sample cache, edge AA, rows.  Part of stracer.c (a unity build): included in order, never on its own.
// THE CLOUD DECK IN DEPTH (v19).  Real clouds are kilometres away: their binocular disparity is nil, and a stereogram
// that shows them at infinity paints them on a backdrop.  Here the deck is a real sheet in the world, high above,
// whose distance grows toward the horizon: its separation at the picture's top edge is SKY_DECK_SEP (0.9-0.97) and it
// recedes to the horizon, as a ceiling seen from below does.  A sky sample that meets cloud there takes the deck's
// depth - its copy coordinate on the sheet drives the cloud pattern, so its copies sit one separation apart and fuse
// on the deck - while clear sky behind stays at infinity, with the stars.  This spends a sliver of the depth budget the
// way cinema sculpts a sky (global depth plus local sculpting), and the haze in front of each cloud follows its depth.
static float CL_HC = -1;                              // the deck's height above the eye, engine units
static float cloud_deck_height(void) {
    if (SKYP[SKY_DECK_SEP] <= 0 || YH <= 1) return -1;
    float st = clampf(SKYP[SKY_DECK_SEP], 0.6f, 0.995f) * E, Zt = D * st / (E - st);
    V3 dt = nrm(V(0, -YH, D)); float t = (Zt + D) / dt.z;
    return t * (-dt.y);
}
// a ray from the eye toward the sky (d up) or its mirror in the water (Pw, d down): where it meets the deck, and is
// there cloud?  returns 1 with the deck point's separation and copy coordinate
static int cloud_on_deck(V3 d, int water, float tw, float *sep, float *u) {
    if (CL_HC <= 0 || SKYP[SKY_CLOUD_COVER] <= 0 || SKYP[SKY_CLOUD_TYPE] <= 0) return 0;
    float e = water ? d.y : -d.y; if (e < 0.004f) return 0;
    float t = water ? tw + (CL_HC + WY - (WY - EYEP.y)) / e : CL_HC / e;      // the deck's (mirror) image along d
    if (water) t = tw + (CL_HC + (WY - EYEP.y)) / e;
    V3 P = add(EYEP, mul(d, t)); if (P.z <= 1) return 0;
    float uu = copyc(P), Zh = maxf(SKYP[SKY_DECK_H] > 0 ? SKYP[SKY_DECK_H] : 1.0f, 0.05f) / maxf(e, 0.003f);
    CL_FLAT = SKYP[SKY_TOWER_H] > 0 && (int)SKYP[SKY_CLOUD_TYPE] != 3;
    float den = cloud_dens(uu, Zh, (int)SKYP[SKY_CLOUD_TYPE], SKYP[SKY_CLOUD_SEED], SKYP[SKY_CLOUD_R] > 0 ? SKYP[SKY_CLOUD_R] : 2.5f, SKYP[SKY_CLOUD_COVER], maxf(SKYP[SKY_CLOUD_SOFT], 0.05f));
    CL_FLAT = 0;
    float tv = (SKYP[SKY_CLOUD_SIGMA] > 0 ? SKYP[SKY_CLOUD_SIGMA] : 4.0f) * den * ((int)SKYP[SKY_CLOUD_TYPE] == 3 ? 0.25f : 1.0f);
    // v22 sky_dome (SKY_DOME): the clear sky between the clouds lies on the deck too, so the sky is one continuous
    // surface receding to the horizon instead of a sheet with holes onto infinity (every hole edge mixed two depths in
    // the eyes' matching window and locked onto the cloud's).  Not in water, which keeps v20's sky on the surface.
    if (1 - expf(-tv) < 0.3f && !(SKYP[SKY_DOME] > 0 && !water)) return 0;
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
    if (HL_DISP <= 0 || WARP || s->kind != SK_SURF || c->ro < 0 || c->ro > 0.85f) return V(0, 0, 0);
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
static V3 samp_point(const Samp *s) { return shear(s->kind == SK_MIRROR ? s->R : s->P, (float)-s->m); }
static V3 samp_normal(const Samp *s) {     // the canonical face normal a sample sees (kept entries only match the same face)
    if (s->kind == SK_FLOAT) return V(0, -1, 0);
    int p = s->kind == SK_MIRROR ? s->rprim : s->prim, cp = s->kind == SK_MIRROR ? s->rcopy : s->copy;
    if (p < NTRI) { const float *T = TV + p * 9; return nrm(cross(V(T[3], T[4], T[5]), V(T[6], T[7], T[8]))); }
    if (imp_of(p) >= 0) return s->kind == SK_MIRROR ? oct_dec(s->ru, s->rv) : oct_dec(s->u, s->v);
    const float *Sp = SPH + (p - NTRI) * 4;
    return nrm(sub(shear(s->kind == SK_MIRROR ? s->R : s->P, (float)-cp), V(Sp[0], Sp[1], Sp[2])));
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
    s->kind = SK_SKY; s->obj = -1; s->m = 0; s->mm = -1; s->my = WY; s->al = 0; s->tf = 0; s->ps = 0;
    float tw = 1e30f;
    if (WATER && d.y > 1e-6f) tw = (WY - EYEP.y) / d.y;
    SHEER_HIT = sheer; PH_EYE = PHANTOM && !PH_DEPTH;
    Hit h; int hit = eye_trace(EYEP, d, tmin, minf(1e9f, tw), ST_CLOSEST, &h);    // nothing beyond the water counts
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
    int hm = hit ? prim_mat(h.prim) : -1;
    if (hit && h.t < tw && (int)MAT[hm * MS + MAT_TYPE] == MT_MIRROR && fabsf(d.y) > 1e-6f) {
        // a mirror surface: what it reflects, at the depth of its mirror image
        V3 Pv = add(EYEP, mul(d, h.t));
        V3 P = model_point(h.prim, &h.u, &h.v, h.copy, Pv); float sg = P.y > EYEP.y ? -1.0f : 1.0f;
        s->P = P; s->mm = hm; s->my = P.y;
        V3 rd = V(d.x, -d.y, d.z);
        Hit h2;
        // (CW: the mirror image the eyes follow is the visible world's; shade_mirror lights it as the modelled world)
        if (CW) { P = Pv; s->my = Pv.y; }
        if (CW ? eye_trace(add(P, V(0, sg * eps_at(P), 0)), rd, 0, 1e9f, ST_CLOSEST, &h2) : world_trace(add(P, V(0, sg * eps_at(P), 0)), rd, 0, 1e9f, ST_CLOSEST, &h2)) {
            V3 R = add(P, mul(rd, h2.t));
            s->kind = SK_MIRROR; s->rprim = h2.prim; s->rcopy = h2.copy; s->ru = h2.u; s->rv = h2.v; s->R = R;
            s->obj = prim_obj(h2.prim);
            s->m = (int)floorf(copyc(R) + 0.5f);
            s->sep = sepZ(R.z);
            s->x0 = projx(shear(R, (float)-s->m));
        } else { s->kind = SK_MIRROR_SKY; s->sep = E; s->x0 = wrapx(x, E); s->v = 0; }
    } else if (hit && h.t < tw) {
        V3 P = add(EYEP, mul(d, h.t));                  // what the eyes see (two worlds: the edited depth)
        s->P = model_point(h.prim, &h.u, &h.v, h.copy, P);  // what is lit (two worlds: the modelled point)
        s->kind = SK_SURF; s->prim = h.prim; s->copy = h.copy; s->u = h.u; s->v = h.v;
        s->obj = prim_obj(h.prim);
        s->m = (int)floorf(copyc(P) + 0.5f);
        s->sep = sepZ(P.z);
        s->x0 = projx(shear(P, (float)-s->m));
    } else if (tw < 1e29f) {
        V3 Pw = add(EYEP, mul(d, tw)); s->P = Pw;
        if (wsurf_at(Pw, s)) return;                     // a floating piece, at the surface's own depth
        V3 rd = V(d.x, -d.y, d.z);
        Hit h2;
        if (CW ? eye_trace(add(Pw, V(0, -eps_at(Pw), 0)), rd, 0, 1e9f, ST_CLOSEST, &h2) : world_trace(add(Pw, V(0, -eps_at(Pw), 0)), rd, 0, 1e9f, ST_CLOSEST, &h2)) {
            V3 R = add(Pw, mul(rd, h2.t));
            s->kind = SK_MIRROR; s->rprim = h2.prim; s->rcopy = h2.copy; s->ru = h2.u; s->rv = h2.v; s->R = R;
            s->obj = prim_obj(h2.prim);
            s->m = (int)floorf(copyc(R) + 0.5f);
            s->sep = sepZ(R.z);
            s->x0 = projx(shear(R, (float)-s->m));
        } else {
            float sp, uu; s->kind = SK_MIRROR_SKY; s->v = 0;
            if (cloud_on_deck(d, 1, tw, &sp, &uu)) { s->sep = sp; s->x0 = wrapx(x, sp); }
            else if (WP[WAT_SKY_SURF] > 0) {
                // clear sky seen in rippled water: a ripple is a tiny curved mirror, and the sky it shows sits within
                // half its radius of the surface (Blake & Buelthoff 1990), so the ripple pattern on the sky's reflection
                // is a texture ON the surface - shown at the surface's depth, the lake reads as a plane running back
                // (its light keeps the haze of the whole reflected path: s->v)
                float sw = sepZ(Pw.z); s->sep = sw; s->x0 = wrapx(x, sw); s->v = E;
            }
            else { s->sep = E; s->x0 = wrapx(x, E); }
        }
    } else {
        float sp, uu; s->kind = SK_SKY;
        if (cloud_on_deck(d, 0, 0, &sp, &uu)) { s->sep = sp; s->x0 = wrapx(x, sp); }
        else { s->sep = E; s->x0 = wrapx(x, E); }
    }
}
static void eye_sample(float x, float y, Samp *s) { eye_sample_from(x, y, s, 0, 1); }
// what lies behind a sheer sample (its own kind, depth and repeat); SK_NONE: nothing (the sample is not sheer)
static void behind_sample(float x, float y, const Samp *s, Samp *b) {
    if (s->al <= 0) { b->kind = SK_NONE; b->al = 0; return; }
    eye_sample_from(x, y, b, s->tf * 1.0001f + 0.05f, 0);
}
static inline float samp_sep(const Samp *s, const Samp *b) { return (s->al > 0.5f && b->kind != SK_NONE) ? b->sep : s->sep; }
// the shading normal a sample sees, on the canonical copy (smooth across a smooth mesh, split at its creases)
static V3 samp_snormal(const Samp *s) {
    if (s->kind == SK_FLOAT) return V(0, -1, 0);
    int k2 = s->kind == SK_MIRROR, p = k2 ? s->rprim : s->prim; float u = k2 ? s->ru : s->u, v = k2 ? s->rv : s->v;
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
    if (MDRIFT && (s->kind == SK_SURF || s->kind == SK_MIRROR)) {
        int p = s->kind == SK_MIRROR ? s->rprim : s->prim, di = mat_drift(prim_mat(p));
        return di >= 0 && DRL[(size_t)di * (DCONST + DNU * DCH) + 7] > 0;
    }
    return 0;
}
static inline int samp_varies(const Samp *s) {
    if (OVARY && s->obj >= 0 && s->obj < NOBJ_P && (OVARY[s->obj] & 2)) return 1;
    if (NIMP && s->kind == SK_SURF && imp_morphs(imp_of(s->prim))) return 1;     // v28: a morphing implicit differs per copy
    if (MDRIFT && (s->kind == SK_SURF || s->kind == SK_MIRROR)) { int p = s->kind == SK_MIRROR ? s->rprim : s->prim; return mat_drift(prim_mat(p)) >= 0; }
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
    if (!OPTICS || !OPTW || s->kind != SK_SURF) return 0;
    int p = s->prim, mi = prim_mat(p);
    const float *M = MAT + (size_t)mi * MS; int type = (int)M[MAT_TYPE];
    if (M[MAT_OPTIC] > 0) return 1;                                     // asked for by the material
    if (M[MAT_OPTIC] < 0) return 0;                                     // refused by the material
    if (type == MT_GLASS) return 1;                                     // glass
    if (M[MAT_FILM] > 0 || M[MAT_GLITTER] > 0) return 1;                // thin film, glitter: their colour and sparkle belong to the eye
    return type == MT_STD && M[MAT_ROUGH] < 0.35f && (M[MAT_METAL] > 0.5f || OPTICS >= 2);     // polished metal (2: every traced gloss)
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
        out->c = (s->kind == SK_SURF) ? shade_surface(s, &rng) : s->kind == SK_FLOAT ? shade_wsurf(s, &rng) : shade_mirror(s, y, &rng);
        VOFF = 0;
        out->i = AUX_IND; out->a = AUX_ALB; out->n = AUX_N; rec_put(out, s->kind == SK_SURF);
        return 2;
    }
    float xs = s->x0 * OSX - 0.5f; int j = (int)floorf(xs); float f = xs - j;
    int ok0 = j >= 0 && j < N && same_surf(&S[j], s), ok1 = j + 1 >= 0 && j + 1 < N && same_surf(&S[j + 1], s);
    if (ok0 && ok1) { *out = colmix(C[j], C[j + 1], f); return 0; }
    if (ok0 && f < 0.5f) { *out = C[j]; return 0; }
    if (ok1 && f >= 0.5f) { *out = C[j + 1]; return 0; }
    if (LB_S) {                                        // sheer: what the central repeat sees behind its veils
        ok0 = j >= 0 && j < N && LB_S[j].kind != SK_NONE && same_surf(&LB_S[j], s); ok1 = j + 1 < N && j + 1 >= 0 && LB_S[j + 1].kind != SK_NONE && same_surf(&LB_S[j + 1], s);
        if (ok0 && ok1) { *out = colmix(LB_C[j], LB_C[j + 1], f); return 0; }
        if (ok0 && f < 0.5f) { *out = LB_C[j]; return 0; }
        if (ok1 && f >= 0.5f) { *out = LB_C[j + 1]; return 0; }
    }
    if (mc_find(MC, MN, N, OSX, s, out)) return 1;
    Rng rng = {hash32(rowseed ^ (uint32_t)((int)floorf(s->x0 * OSX) * 2654435761u))};
    VOFF = OPRES ? s->m : 0;
    out->c = (s->kind == SK_SURF) ? shade_surface(s, &rng) : s->kind == SK_FLOAT ? shade_wsurf(s, &rng) : shade_mirror(s, y, &rng);
    VOFF = 0;
    out->i = AUX_IND; out->a = AUX_ALB; out->n = AUX_N; rec_put(out, s->kind == SK_SURF);
    mc_put(MC, MN, N, OSX, s, *out);
    return 2;
}
// v22: an edge anti-aliasing sample borrows its light from the regular samples beside it in the same row, when they
// see the same surface in the same repeat (same thing, depth, facing): the light changes little over a fraction of a
// pixel, and every repeat borrows alike.  Only where neither neighbour matches is it looked up or shaded as before.
// (v21 shaded every such sample whose twin the central repeat did not see: in foliage that was 45% of the render time.)
static inline int same_here(const Samp *a, const Samp *s) {
    return a->kind == s->kind && a->obj == s->obj && a->m == s->m && fabsf(a->sep - s->sep) < TOL && a->mm == s->mm && fabsf(a->my - s->my) < 0.5f
           && (s->kind == SK_FLOAT || dot(samp_snormal(a), samp_snormal(s)) > 0.95f);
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
    float fx = FOGP[FOG_TWIN] > 0 ? s->x0 : x, fs = (s->kind == SK_MIRROR_SKY && s->v > 0) ? s->v : s->ps > 0 ? s->ps : s->sep;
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
    if (s->kind == SK_SKY || s->kind == SK_MIRROR_SKY) { SKY_SEP = s->ps > 0 ? s->ps : s->sep; Col c0 = {shade_sky(s->x0, y, s->kind == SK_MIRROR_SKY, s->mm, s->my), {0, 0, 0}, {0, 0, 0}, {0, 0, 0}}; SKY_SEP = 0; *c = c0; return; }
    Rng rng = {hash32(rowseed ^ (uint32_t)((int)floorf(s->x0 * OSX) * 2654435761u))};
    c->c = (s->kind == SK_SURF) ? shade_surface(s, &rng) : s->kind == SK_FLOAT ? shade_wsurf(s, &rng) : shade_mirror(s, y, &rng);
    c->i = AUX_IND; c->a = AUX_ALB; c->n = AUX_N; rec_put(c, s->kind == SK_SURF && !samp_optic(s));
}
static void do_row(float y, int OSX, Samp *S, Col *C, float *SEP, uint32_t rowseed, const float *FT, MEnt *MC, unsigned char *MN,
                   int aa, unsigned char *edge, Col *ec, float *es, Samp *B, Col *CB) {
    int N = W * OSX, nsheer = 0;
    for (int i = 0; i < N; i++) {
        float x = (i + 0.5f) / OSX;
        eye_sample(x, y, &S[i]);
        behind_sample(x, y, &S[i], &B[i]); nsheer += B[i].kind != SK_NONE;
        SEP[i] = samp_sep(&S[i], &B[i]);
    }
    LB_S = nsheer ? B : 0; LB_C = nsheer ? CB : 0;
    long nsh = 0, nre = 0, nmi = 0, nca = 0;
    if (N > 0) memset(MN, 0, (size_t)N);
    // pass 1: the central repeat (and the sky, which is cheap)
    for (int i = 0; i < N; i++) {
        Samp *s = &S[i];
        if (s->kind == SK_SKY || s->kind == SK_MIRROR_SKY) { SKY_SEP = s->ps > 0 ? s->ps : s->sep; Col c0 = {shade_sky(s->x0, y, s->kind == SK_MIRROR_SKY, s->mm, s->my), {0, 0, 0}, {0, 0, 0}, {0, 0, 0}}; SKY_SEP = 0; C[i] = c0; continue; }
        if (s->m != 0) continue;
        Rng rng = {hash32(rowseed ^ (uint32_t)((int)floorf(s->x0 * OSX) * 2654435761u))};
        C[i].c = (s->kind == SK_SURF) ? shade_surface(s, &rng) : s->kind == SK_FLOAT ? shade_wsurf(s, &rng) : shade_mirror(s, y, &rng);
        C[i].i = AUX_IND; C[i].a = AUX_ALB; C[i].n = AUX_N; rec_put(&C[i], s->kind == SK_SURF && !samp_optic(s));
        nsh++;
    }
    if (nsheer) for (int i = 0; i < N; i++) {
        Samp *b = &B[i];
        if (b->kind == SK_NONE || !(b->kind == SK_SKY || b->kind == SK_MIRROR_SKY || b->m == 0)) continue;
        shade_here(b, y, OSX, rowseed, &CB[i]); nsh++;
    }
    // pass 2: every other repeat looks its light up in the central one
    for (int i = 0; i < N; i++) {
        Samp *s = &S[i];
        if (s->kind == SK_SKY || s->kind == SK_MIRROR_SKY || s->m == 0) continue;
        int r = sample_light(s, S, C, N, OSX, y, rowseed, MC, MN, &C[i]);
        if (r == 0) nre++; else if (r == 1) nca++; else nmi++;
    }
    if (nsheer) for (int i = 0; i < N; i++) {
        Samp *b = &B[i];
        if (b->kind == SK_NONE || b->kind == SK_SKY || b->kind == SK_MIRROR_SKY || b->m == 0) continue;
        int r = sample_light(b, S, C, N, OSX, y, rowseed, MC, MN, &CB[i]);
        if (r == 0) nre++; else if (r == 1) nca++; else nmi++;
    }
    // highlight disparity: each sample's own highlights (kept apart until the edge samples have read the shared light)
    V3 *K = HL_DISP > 0 ? malloc(sizeof(V3) * (size_t)N) : 0;
    if (K) for (int i = 0; i < N; i++) K[i] = spec_fix(&S[i], &C[i]);
    V3 *KB = (K && nsheer) ? malloc(sizeof(V3) * (size_t)N) : 0;
    if (KB) for (int i = 0; i < N; i++) KB[i] = B[i].kind == SK_NONE ? V(0, 0, 0) : spec_fix(&B[i], &CB[i]);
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
                else if ((a_->kind == SK_SURF || a_->kind == SK_MIRROR) && dot(samp_normal(a_), samp_normal(b_)) < 0.95f) edge[x] = 1;   // a crease
                else if (nsheer && (B[i].kind != B[i + 1].kind || (B[i].kind != SK_NONE && (B[i].obj != B[i + 1].obj || fabsf(B[i].sep - B[i + 1].sep) > 0.5f)))) edge[x] = 1;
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
                    if (nsheer && B[i].kind != SK_NONE) {
                        Col cb = CB[i]; if (KB) cb.c = add(cb.c, KB[i]);
                        if (FT) fog_col(FT, &B[i], (i + 0.5f) / OSX, &cb);
                        c = colblend(c, cb, S[i].al);
                    }
                    sum.c = add(sum.c, c.c); sum.i = add(sum.i, c.i); sum.a = add(sum.a, c.a); sum.n = add(sum.n, c.n); ssum += samp_sep(&S[i], &B[i]);
                    continue;
                }
                else {
                    eye_sample(xx, y, &se); sp = &se;
                    if (se.kind == SK_SKY || se.kind == SK_MIRROR_SKY) { SKY_SEP = se.ps > 0 ? se.ps : se.sep; Col c0 = {shade_sky(se.x0, y, se.kind == SK_MIRROR_SKY, se.mm, se.my), {0, 0, 0}, {0, 0, 0}, {0, 0, 0}}; SKY_SEP = 0; c = c0; }
                    else {
                        if (!(AA_BORROW && borrow_light(&se, S, C, N, OSX, xx, &c))) { int r = sample_light(&se, S, C, N, OSX, y, rowseed, MC, MN, &c); if (r == 2) nmi++; }
                        if (K) c.c = add(c.c, spec_fix(&se, &c));
                    }
                    if (FT) fog_col(FT, &se, xx, &c);
                    if (se.al > 0) {                             // sheer: and what is seen through it
                        Samp be; Col cb; behind_sample(xx, y, &se, &be);
                        if (be.kind == SK_SKY || be.kind == SK_MIRROR_SKY) { SKY_SEP = be.ps > 0 ? be.ps : be.sep; Col c0 = {shade_sky(be.x0, y, be.kind == SK_MIRROR_SKY, be.mm, be.my), {0, 0, 0}, {0, 0, 0}, {0, 0, 0}}; SKY_SEP = 0; cb = c0; }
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
    // fog in front of each sample, up to its own depth: along its own line of sight, or (FOG_TWIN) along the line of
    // sight to its twin in the central repeat, which gives every repeat the same fog
    if (K) { for (int i = 0; i < N; i++) C[i].c = add(C[i].c, K[i]); free(K); }
    if (FT) for (int i = 0; i < N; i++) fog_col(FT, &S[i], (i + 0.5f) / OSX, &C[i]);
    if (nsheer) {
        for (int i = 0; i < N; i++) {
            if (B[i].kind == SK_NONE) continue;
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
