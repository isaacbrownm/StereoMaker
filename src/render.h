// render.h - from eye samples to pixels: what each sample sees, its light (shaded, looked up, or kept), highlights,
// edge anti-aliasing, fog, one row at a time.

static float CL_HC = -1;            // the cloud deck's height above the eye, engine units (-1: no deck)
static float HL_DISP = 1.0f;        // highlight disparity: the eye shift that re-aims each sample's highlights (0: off)
static int AA_EDGE;                 // edge anti-aliasing: 0 off, 2 or 4 times the samples across edges
static int AA_BORROW = 1;           // edge samples may borrow light from the regular samples beside them
static long ST_SHADED, ST_REUSED, ST_MISS, ST_CACHED;      // render statistics (st_render_aux)
static __thread int PH_DEPTH;       // 1 while tracing what lies behind a phantom

// ------------------------------------------------------------------------------------------------------------------
// THE CLOUD DECK IN DEPTH.  Real clouds are kilometres away: their binocular disparity is nil, and a stereogram that
// shows them at infinity paints them on a backdrop.  Here the deck is a real sheet in the world, high above, whose
// distance grows toward the horizon: its separation at the picture's top edge is SKY_DECK_SEP (0.9-0.97) and it
// recedes to the horizon, as a ceiling seen from below does.  A sky sample that meets cloud there takes the deck's
// depth - its copy coordinate on the sheet drives the cloud pattern, so its copies sit one separation apart and fuse
// on the deck - while clear sky behind stays at infinity, with the stars.  This spends a sliver of the depth budget the
// way cinema sculpts a sky (global depth plus local sculpting), and the haze in front of each cloud follows its depth.

static float cloud_deck_height(void) {
    if (SKYP[SKY_DECK_SEP] <= 0 || YH <= 1) return -1;
    float st = clampf(SKYP[SKY_DECK_SEP], 0.6f, 0.995f) * E;
    float Zt = D * st / (E - st);
    V3 dt = nrm(V(0, -YH, D));
    float t = (Zt + D) / dt.z;
    return t * (-dt.y);
}
// how far along a ray that rises e per unit length the deck lies; or, for a ray first reflected off the water at
// length tw, the deck's mirror image under the water
static inline float deck_dist(float e, int water, float tw) {
    return water ? tw + (CL_HC + (WY - EYEP.y)) / e : CL_HC / e;
}
// a ray from the eye toward the sky (d up) or its mirror in the water (met at tw, d down): does it meet cloud on the
// deck?  Returns 1 with the deck point's separation
static int cloud_on_deck(V3 d, int water, float tw, float *sep) {
    if (CL_HC <= 0 || SKYP[SKY_CLOUD_COVER] <= 0 || SKYP[SKY_CLOUD_TYPE] <= 0) return 0;
    float e = water ? d.y : -d.y;
    if (e < 0.004f) return 0;
    V3 P = add(EYEP, mul(d, deck_dist(e, water, tw)));
    if (P.z <= 1) return 0;
    CloudDeck k = cloud_deck();
    float Zh = deck_height() / maxf(e, 0.003f);
    CL_FLAT = SKYP[SKY_TOWER_H] > 0 && k.type != 3;
    float den = cloud_dens(copyc(P), Zh, k.type, k.seed, k.R, k.cov, k.soft);
    CL_FLAT = 0;
    float tv = k.sigma * den * (k.type == 3 ? 0.25f : 1.0f);
    // SKY_DOME: the clear sky between the clouds lies on the deck too, so the sky is one continuous surface receding to
    // the horizon instead of a sheet with holes onto infinity (every hole edge mixed two depths in the eyes' matching
    // window and locked onto the cloud's).  Not in water, which keeps its sky on the surface.
    if (1 - expf(-tv) < 0.3f && !(SKYP[SKY_DOME] > 0 && !water)) return 0;
    *sep = sepZ(P.z);
    return 1;
}

// ------------------------------------------------------------------------------------------------------------------
// THE SKY, straight or in a mirror

// the sky along I at picture point (x0, y), seen straight, in a mirror surface (mm >= 0, height my) or in the water
// (sp: the separation it repeats at)
static V3 sky_along(V3 I, float x0, float y, int mirror, int mm, float my, float sp) {
    int proc = ENV && !ENV_BACK;                         // the panorama lights only: show the procedural sky
    if (!mirror) return sky_dirx(I, 1, proc, 0);
    if (mm >= 0) {
        Mir mr = mirror_of(mm, my);
        V3 Nw = mirror_normal(&mr, (x0 - XC) / E, y);
        V3 rd = nrm(clamp_refl(refl(I, Nw), my > EYEP.y ? -1.0f : 1.0f));
        return mirror_color(&mr, I, Nw, sky_dirx(rd, 1, proc, 0));
    }
    // the water: the incident ray through the canonical position, reflected off a rippled mirror
    Mir wm = water_mirror();
    V3 Nw = water_normal((x0 - XC) / sp, y);
    V3 rd = nrm(clamp_refl(refl(I, Nw), -1.0f));
    return mirror_color(&wm, I, Nw, sky_dirx(rd, 1, proc, 0));
}
// the sky at picture point (x0, y) of one repeat; a cloud on the deck takes its own canonical point's copy coordinate
static V3 shade_sky1(float x0, float y, int mirror, int mm, float my) {
    V3 I = nrm(V(x0 - XC, y - YH, D));
    float sp = SKY_SEP > 0 ? SKY_SEP : E;
    if (sp < E - 0.5f && CL_HC > 0 && mm < 0) {
        float e = mirror ? I.y : -I.y;
        if (e > 1e-4f) {
            float tw = mirror ? (WY - EYEP.y) / maxf(I.y, 1e-6f) : 0;
            CL_UOVR = copyc(add(EYEP, mul(I, deck_dist(e, mirror, tw))));
        }
    }
    V3 r = sky_along(I, x0, y, mirror, mm, my, sp);
    CL_UOVR = 1e30f;
    return r;
}
// the sky blended across the repeat edges so it has no seams.  A cloud on the deck repeats at its own separation, and
// a panorama's slice gets a wider cross-fade.
static V3 shade_sky(float x0, float y, int mirror, int mm, float my) {
    float sp = SKY_SEP > 0 ? SKY_SEP : E;
    float u = (x0 - XC) / sp, B = (ENV && ENV_BACK) ? ENV_BLEND : BLEND;
    V3 out = V(0, 0, 0);
    float ws = 0;
    for (int k = -1; k <= 1; k++) {
        float w = pwin_b(u + k, B);
        if (w <= 1e-4f) continue;
        out = add(out, mul(shade_sky1(x0 + k * sp, y, mirror, mm, my), w));
        ws += w;
    }
    return mul(out, 1.0f / maxf(ws, 1e-6f));
}

// ------------------------------------------------------------------------------------------------------------------
// A SAMPLE'S LIGHT: its colour, and for the denoiser its bounce light, that light's reflectance and the normal; and the
// highlight record its highlights are re-aimed from

typedef struct { V3 c, i, a, n; HlRec hl; } Col;

static inline HlRec hlmix(HlRec a, HlRec b, float t) {
    HlRec r = {t < 0.5f ? a.ro : b.ro, a.f0 + (b.f0 - a.f0) * t, a.me + (b.me - a.me) * t, mix3(a.al, b.al, t),
               mix3(a.sv, b.sv, t), t < 0.5f ? a.lp : b.lp, mix3(a.li, b.li, t)};
    if ((a.ro < 0) != (b.ro < 0)) r.ro = -1;            // no highlight unless both have one
    return r;
}
static inline Col colmix(Col a, Col b, float t) {
    Col r = {mix3(a.c, b.c, t), mix3(a.i, b.i, t), mix3(a.a, b.a, t), mix3(a.n, b.n, t), hlmix(a.hl, b.hl, t)};
    return r;
}
static inline Col colblend(Col a, Col b, float t) {    // sheer: the veil's light and what is seen through it
    Col r = a;
    r.c = mix3(a.c, b.c, t);
    r.i = mix3(a.i, b.i, t);
    r.a = mix3(a.a, b.a, t);
    r.n = mix3(a.n, b.n, t);
    return r;
}
static inline void col_add(Col *sum, Col c) {
    sum->c = add(sum->c, c.c);
    sum->i = add(sum->i, c.i);
    sum->a = add(sum->a, c.a);
    sum->n = add(sum->n, c.n);
}
// keep the highlight record of a surface that has one
static void rec_put(Col *c, int surf) {
    if (!surf || REC_RO < 0) {
        c->hl.ro = -1;
        return;
    }
    c->hl = rec_get();
}

// ------------------------------------------------------------------------------------------------------------------
// HIGHLIGHT DISPARITY.  A diffuse point looks the same to both eyes, a highlight does not: it is a reflection, and its
// two images sit at the depth of the reflected light, behind a convex surface - one of the strongest binocular cues to
// gloss (Blake & Bulthoff 1990; Wendt, Faul & Mausfeld 2008; Templin et al. 2012: highlights identical in both eyes
// look painted on).  Sharing light between twins makes every repeat's highlights identical.  So each sample re-aims
// the sun's and its strongest lamp's highlight at its own eye: repeat m of the canonical point is what an eye m
// eye-spacings to the side sees, so the fused pair gets the true binocular highlight.  Visibility comes from the shaded
// twin; the diffuse light is untouched.  HL_DISP scales the eye shift (1 physical; less: Templin's "microdisparity").

static inline V3 spec_only(V3 N, V3 Vv, V3 L, const HlRec *h) {
    float nl = dot(N, L), nv = dot(N, Vv);
    if (nl <= 0 || nv <= 0) return V(0, 0, 0);
    V3 Hh = nrm(add(Vv, L));
    float nh = maxf(dot(N, Hh), 0), vh = maxf(dot(Vv, Hh), 0);
    float a = maxf(h->ro * h->ro, 0.012f), a2 = a * a;
    V3 F = F_sch(mix3(V(h->f0, h->f0, h->f0), h->al, h->me), vh);
    return mul(F, D_ggx(nh, a2) * G_sm(nv, nl, a) / (4 * nv * nl + 1e-6f) * nl);
}
// the highlight from light direction L seen from the sample's own eye (Vt), less that seen from the central one (Vc)
static inline V3 spec_shift(V3 N, V3 Vt, V3 Vc, V3 L, const HlRec *h) {
    return sub(spec_only(N, Vt, L, h), spec_only(N, Vc, L, h));
}
// the change a sample's own eye makes to its highlights (added to its shared light c)
static V3 spec_fix(const Samp *s, const Col *c) {
    const HlRec *hl = &c->hl;
    if (HL_DISP <= 0 || WARP || s->kind != SK_SURF || hl->ro < 0 || hl->ro > 0.85f) return V(0, 0, 0);
    int has_sun = lum(hl->sv) > 1e-4f && lum(SUN_C) > 0, has_lamp = lum(hl->li) > 1e-6f;
    if (!has_sun && !has_lamp) return V(0, 0, 0);
    V3 Q = shear(s->hit.P, (float)-s->m);
    float c0 = copyc(Q);
    V3 N = nrm(c->n), acc = V(0, 0, 0);
    float ws = 0;
    for (int k = -1; k <= 1; k++) {
        float w = pwin(c0 + k);
        if (w <= 1e-4f) continue;
        V3 Qk = shear(Q, (float)k);
        float eo = eye_shift(s, Qk, k) * HL_DISP;
        V3 Vc = nrm(sub(EYEP, Qk)), Vt = nrm(sub(add(EYEP, V(eo, 0, 0)), Qk));
        if (dot(N, Vc) < 0) continue;
        V3 d = V(0, 0, 0);
        if (has_sun) d = add(d, vm(vm(SUN_C, hl->sv), spec_shift(N, Vt, Vc, SUN_D, hl)));
        if (has_lamp) {
            V3 Lk = shear(hl->lp, (float)k);
            d = add(d, vm(hl->li, spec_shift(N, Vt, Vc, nrm(sub(Lk, Qk)), hl)));
        }
        acc = add(acc, mul(d, w));
        ws += w;
    }
    if (ws <= 0) return V(0, 0, 0);
    acc = mul(acc, 1.0f / ws);
    V3 lo = mul(c->c, -0.95f);                          // never take away more than is there
    return V(maxf(acc.x, lo.x), maxf(acc.y, lo.y), maxf(acc.z, lo.z));
}
void st_highlights(float k) { HL_DISP = k; }

// ------------------------------------------------------------------------------------------------------------------
// NORMALS: which way the thing a sample sees faces, on the canonical copy

// the face normal of primitive p at (u, v), canonical point Pc (tv, sph: the world the point was found in)
static V3 face_normal(int p, float u, float v, V3 Pc, const float *tv, const float *sph) {
    if (p < NTRI) {
        const float *T = tv + p * 9;
        return nrm(cross(V(T[3], T[4], T[5]), V(T[6], T[7], T[8])));
    }
    if (imp_of(p) >= 0) return oct_dec(u, v);
    const float *Sp = sph + (p - NTRI) * 4;
    return nrm(sub(Pc, V(Sp[0], Sp[1], Sp[2])));
}
static V3 samp_point(const Samp *s) { return shear(samp_seen(s)->P, (float)-s->m); }
// the face normal a sample sees (kept light is only shared within one face)
static V3 samp_normal(const Samp *s) {
    if (s->kind == SK_FLOAT) return V(0, -1, 0);
    const PrimPt *h = samp_seen(s);
    return face_normal(h->prim, h->u, h->v, shear(h->P, (float)-h->copy), TV, SPH);
}
// the shading normal a sample sees (smooth across a smooth mesh, split at its creases)
static V3 samp_snormal(const Samp *s) {
    if (s->kind == SK_FLOAT) return V(0, -1, 0);
    const PrimPt *h = samp_seen(s);
    if (h->prim < NTRI) {
        const float *N = TN + h->prim * 9;
        float u = h->u, v = h->v, w = 1 - u - v;
        return nrm(V(w * N[0] + u * N[3] + v * N[6], w * N[1] + u * N[4] + v * N[7], w * N[2] + u * N[5] + v * N[8]));
    }
    return face_normal(h->prim, h->u, h->v, shear(h->P, (float)-h->copy), TV, SPH);
}

// ------------------------------------------------------------------------------------------------------------------
// WHAT THE EYE SEES at picture point (x, y): the sky, a surface, a floating piece, or what the water or a mirror shows
// (at the depth of its image)

// a sheer surface met by the eye's ray (in the visible world): the share seen through it, and how far it is
static void see_sheer(Samp *s, V3 d, const Hit *h) {
    V3 Pc = shear(add(EYEP, mul(d, h->t)), (float)-h->copy);
    V3 n = face_normal(h->prim, h->u, h->v, Pc, TVV ? TVV : TV, SPHV ? SPHV : SPH);
    s->al = sheer_open(h->prim, h->u, h->v, dot(shearN(n, (float)h->copy), d));
    s->sheer_t = h->t;
}
static inline PrimPt prim_pt(const Hit *h, V3 P) {
    PrimPt r = {h->prim, h->copy, h->u, h->v, P};
    return r;
}
// WATER IN A VISIBLE WORLD THAT st_round BUILT.  There the visible world is the real one seen through maps (each
// thing's homology, the global map for the rest) that move every point along its own eye ray, so the water can stay
// what it is: the real plane y = WY in the modelled world.  The eyes see it where the global map puts it (like the
// ground); what it hides is what lies deeper than it in the real world; and a reflection is found in the real world and
// shown at its mirror image's depth under the map of the thing it reflects, so a rounded thing's reflection is rounded
// alike.  (With a visible world the caller made, the water is a plane of the visible world, as before.)  cw_round_water
// (world.h) tells which.

// TWO WORLDS: a canonical point Pc of primitive prim carried along its eye ray to the other world (vis: modelled ->
// visible, else back), as the visible world built from the modelled one moves it (a sphere not under a homology: by
// its own centre and radius).  One function for both ways, out of line: another call site of eye_ray_on_triangle
// changes how the compiler inlines it everywhere, and every render's last bits with it.
static __attribute__((noinline)) V3 cw_carry(int prim, V3 Pc, int vis) {
    if (rh_of(prim)) return vis ? rh_fwd(prim, Pc) : rh_inv(prim, Pc);
    if (prim >= NTRI) {
        int si = prim - NTRI;
        if (!SPHV || si >= NSPH) return Pc;
        const float *So = (vis ? SPH : SPHV) + (size_t)si * 4, *Sn = (vis ? SPHV : SPH) + (size_t)si * 4;
        float k = Sn[3] / maxf(So[3], 1e-9f);
        return V(Sn[0] + (Pc.x - So[0]) * k, Sn[1] + (Pc.y - So[1]) * k, Sn[2] + (Pc.z - So[2]) * k);
    }
    const float *T = vis ? TVV : TV;
    float u, v;
    V3 Q;
    return T && eye_ray_on_triangle(T + (size_t)prim * 9, Pc, &u, &v, &Q) ? Q : Pc;
}
// is the visible hit h on the eye's ray d deeper in the real world than the water there (real depth zw)?
static int cw_under_water(const Hit *h, V3 d, float zw) {
    return cw_carry(h->prim, shear(add(EYEP, mul(d, h->t)), (float)-h->copy), 0).z > zw;
}
// the eye's ray d from length tmin on, in the visible world, up to the water at ray length tw.  Water that is real
// (cw_round_water) hides what lies deeper than it in the real world (a thing under its homology may stand nearer or
// deeper in the visible world than the water's global-map place), so such hits are passed over.  (Out of line: in
// eye_sample_from the loop changes how the compiler inlines and fuses that function, and every render's last bits.)
static __attribute__((noinline)) int eye_trace(V3 d, float tmin, float tw, Hit *h) {
    if (!cw_round_water() || tw > 1e29f)
        return trace(eye_scene(), EYEP, d, tmin, minf(1e9f, tw), ST_CLOSEST, h) && h->t < tw;
    float zw = EYEP.z + tw * d.z, t0 = tmin;
    for (int it = 0; it < 5; it++) {
        if (!trace(eye_scene(), EYEP, d, t0, 1e9f, ST_CLOSEST, h)) return 0;
        if (!cw_under_water(h, d, zw)) return 1;
        t0 = h->t * 1.00002f + 1e-3f;
    }
    return 0;
}
// what the real water at Pw shows along the reflected ray rd (refl_curve); 0 if it shows the sky.  The sample stands
// at the mirror image of the visible point met: on the eye's ray, at that point's depth.  refl.P is that place mirrored
// back (shade_mirror mirrors it again and meets the eye's ray to it with the water).
static int see_reflection_real(Samp *s, V3 Pw, V3 rd) {
    V3 o = add(Pw, V(0, -eps_at(Pw), 0)), u = rd, e = sub(Pw, EYEP);
    Hit h;
    if (!refl_curve(&o, &u, &h)) return 0;
    V3 X = add(o, mul(u, h.t));
    V3 Xs = add(EYEP, mul(e, (X.z - EYEP.z) / e.z));
    s->kind = SK_MIRROR;
    s->refl = prim_pt(&h, V(Xs.x, 2 * WY - Xs.y, Xs.z));
    s->obj = prim_obj(h.prim);
    place_at(s, Xs);
    return 1;
}
// what a mirror at point P shows along the reflected ray rd (sg: the side the ray leaves by); 0 if it shows the sky.
// (CW: traced in the visible world, which the stereo layout follows)
static int see_reflection(Samp *s, V3 P, float sg, V3 rd) {
    V3 o = add(P, V(0, sg * eps_at(P), 0));
    Hit h;
    if (!trace(CW ? eye_scene() : SCN, o, rd, 0, 1e9f, ST_CLOSEST, &h)) return 0;
    V3 R = add(P, mul(rd, h.t));
    s->kind = SK_MIRROR;
    s->refl = prim_pt(&h, R);
    s->obj = prim_obj(h.prim);
    place_at(s, R);
    return 1;
}
// a mirror surface: what it reflects, at the depth of its mirror image
static void see_mirror(Samp *s, float x, V3 d, Hit *h) {
    V3 Pv = add(EYEP, mul(d, h->t));
    V3 P = model_point(h->prim, &h->u, &h->v, h->copy, Pv);
    float sg = P.y > EYEP.y ? -1.0f : 1.0f;
    s->mir = prim_mat(h->prim);
    s->mir_y = P.y;
    if (CW) {                       // the mirror image the eyes follow is the visible world's (shade_mirror lights it)
        P = Pv;
        s->mir_y = Pv.y;
    }
    if (see_reflection(s, P, sg, V(d.x, -d.y, d.z))) return;
    s->kind = SK_MIRROR_SKY;
    place_flat(s, x, E);
}
// TWO WORLDS: A THING THAT OVERLAPS ITS OWN COPIES (a mountain range wider than its repeat).  Copies interpenetrate,
// and an edit that changes a thing's depth changes which copy is in front: the visible world can show a copy whose
// modelled point lies inside the next one, lit black.  The modelled point lies on the real ray from the eye that copy
// is seen from (the central eye sheared by the copy); if the thing's own other copy is in front on that ray, that is
// what the modelled world shows there, and it is what is lit.  So too where a thing under its homology (st_round)
// sinks its base a little behind the ground in the visible world: the ground seen there lies under the thing in the
// modelled world, in its shadow, and what is lit is the thing in front of it.
// does hit g, in front of h on that ray, take its place?  A rounded thing takes it only where its visible image stands
// about as deep as h's (UNBURY_NEAR): the ground just under it.  A tall thing far in front of what is seen there (a
// tower before a mountain) blocks that ray only because each copy's eye sees the real world a little aside; in the
// visible world it stands elsewhere, and lighting it there paints the thing on the mountain.  (Out of line: in
// see_surface it changes how the compiler fuses that function's arithmetic, and every render's last bits.)
#define UNBURY_NEAR 0.9f
static __attribute__((noinline)) int cw_unbury_takes(const Hit *h, const Hit *g, V3 Ec, V3 dn, float L) {
    if (prim_obj(g->prim) == prim_obj(h->prim)) return !(g->prim == h->prim && g->copy == h->copy);
    if (!rh_of(g->prim) || rh_of(h->prim)) return 0;
    float zg = cw_carry(g->prim, shear(add(Ec, mul(dn, g->t)), (float)-g->copy), 1).z - EYEP.z;
    float zh = cw_carry(h->prim, shear(add(Ec, mul(dn, L)), (float)-h->copy), 1).z - EYEP.z;
    return zg > UNBURY_NEAR * zh;
}
// d: the visible ray the eyes see h along
static V3 cw_unbury(Hit *h, V3 Pm, V3 d) {
    V3 Ec = shear(EYEP, (float)h->copy);
    V3 dv = sub(Pm, Ec);
    float L = len(dv);
    if (!(L > 0)) return Pm;
    V3 dn = mul(dv, 1.0f / L);
    Hit g, k;
    if (!trace(SCN, Ec, dn, 0, L * (1 - 1e-4f), ST_CLOSEST, &g)) return Pm;
    if (!cw_unbury_takes(h, &g, Ec, dn, L)) return Pm;
    // A rounded thing takes the place of what is seen only where it is sunk there: in the visible world too it lies
    // just behind that point.  Beside it, the ground that a copy's eye cannot see past it in the modelled world (the
    // homology gives it more relief than it has) is ground all the same, and lit as such.
    if (rh_of(g.prim) && prim_obj(g.prim) != prim_obj(h->prim) &&
        (!trace(eye_scene(), EYEP, d, h->t * 1.00002f + 1e-3f, h->t + 4 * (L - g.t) + 1e-2f, ST_CLOSEST, &k) ||
         prim_obj(k.prim) != prim_obj(g.prim)))
        return Pm;
    *h = g;
    return add(Ec, mul(dn, g.t));
}
static void see_surface(Samp *s, V3 d, Hit *h) {
    V3 P = add(EYEP, mul(d, h->t));                         // what the eyes see (two worlds: the edited depth)
    V3 Pm = model_point(h->prim, &h->u, &h->v, h->copy, P); // what is lit (two worlds: the modelled point)
    int ob = prim_obj(h->prim);                             // what the eyes see (cw_unbury may light another)
    if (CW && SCNV) Pm = cw_unbury(h, Pm, d);
    s->kind = SK_SURF;
    s->hit = prim_pt(h, Pm);
    s->obj = ob;
    place_at(s, P);
    // A thing under its own homology (st_round) stands nearer or deeper than the global map puts it, but the fog in
    // front of it is that of its real distance: looked up where the global map puts its modelled point, as it would
    // be without the homology (what the fog hid stays hidden; only the relief changes).
    if (CW && rh_of(h->prim)) {
        float dm = maxf(Pm.z - EYEP.z, 1e-3f);
        s->haze_sep = sepZ((WG != 1.0f ? vis_depth(dm) : dm) - D);
    }
}
// the water, met at ray length tw: a floating piece, a reflection, or the sky in it
static void see_water(Samp *s, float x, V3 d, float tw) {
    V3 Pw = add(EYEP, mul(d, tw));
    int rw = cw_round_water();
    V3 Xw = rw ? water_vis_point(Pw) : Pw;                  // where the eyes see it
    if (wsurf_at(Xw, s)) return;                            // a floating piece, at the surface's own depth
    if (rw ? see_reflection_real(s, Pw, V(d.x, -d.y, d.z)) : see_reflection(s, Pw, -1.0f, V(d.x, -d.y, d.z))) return;
    s->kind = SK_MIRROR_SKY;
    float sep;
    if (cloud_on_deck(d, 1, tw, &sep)) {
        place_flat(s, x, sep);
    } else if (WP[WAT_SKY_SURF] > 0) {
        // clear sky seen in rippled water: a ripple is a tiny curved mirror, and the sky it shows sits within half its
        // radius of the surface (Blake & Buelthoff 1990), so the ripple pattern on the sky's reflection is a texture ON
        // the surface - shown at the surface's depth, the lake reads as a plane running back.  Its light keeps the
        // haze of the whole reflected path.
        place_flat(s, x, sepZ(Xw.z));
        s->haze_sep = E;
    } else {
        place_flat(s, x, E);
    }
}
static void see_sky(Samp *s, float x, V3 d) {
    float sep;
    s->kind = SK_SKY;
    place_flat(s, x, cloud_on_deck(d, 0, 0, &sep) ? sep : E);
}
// what the eye's ray through (x, y) sees from length tmin on; sheer: a sheer surface is met as a surface (and noted)
static void eye_sample_from(float x, float y, Samp *s, float tmin, int sheer) {
    V3 d = nrm(V(x - XC, y - YH, D));
    s->kind = SK_SKY;
    s->obj = -1;
    s->m = 0;
    s->mir = -1;
    s->mir_y = WY;
    s->haze_sep = 0;
    s->al = 0;
    s->sheer_t = 0;
    s->phantom_sep = 0;
    float tw = WATER && d.y > 1e-6f ? (WY - EYEP.y) / d.y : 1e30f;     // the water: nothing beyond it counts
    SHEER_HIT = sheer;
    PH_EYE = PHANTOM && !PH_DEPTH;
    Hit h;
    int hit = eye_trace(d, tmin, tw, &h);
    SHEER_HIT = 0;
    PH_EYE = 0;
    if (hit && PHANTOM && !PH_DEPTH && mat_phantom(h.prim) > 0) {
        // PHANTOM.  Its point P in repeat m is the canonical point Q = T^-m P.  The pixel takes what the central
        // repeat's line of sight through Q meets BEHIND Q (a function of Q alone, so every twin of P agrees) and keeps
        // P's separation: the phantom repeats at its own depth but is drawn in the scene's own light and texture.  On
        // the central repeat it is exactly the picture without it; repeat m shows the background shifted by m times
        // the difference of the two separations, which a fine irregular texture hides (the random-dot stereogram's
        // trick, in a lit scene; a starry sky is the purest host).
        V3 P = add(EYEP, mul(d, h.t));
        V3 Q = shear(P, (float)-repeat_of(P));
        float tq = len(sub(Q, EYEP));
        PH_DEPTH = 1;
        eye_sample_from(projx(Q), y, s, tq * 1.00002f + 1e-3f, sheer);
        PH_DEPTH = 0;
        s->phantom_sep = maxf(s->sep, 1e-3f);           // its light, fog and sky by what it shows
        s->sep = sepZ(P.z);                             // its depth its own
        return;
    }
    if (hit && sheer && mat_sheer(h.prim) > 0) see_sheer(s, d, &h);
    if (hit && (int)MAT[prim_mat(h.prim) * MS + MAT_TYPE] == MT_MIRROR && fabsf(d.y) > 1e-6f) see_mirror(s, x, d, &h);
    else if (hit) see_surface(s, d, &h);
    else if (tw < 1e29f) see_water(s, x, d, tw);
    else see_sky(s, x, d);
}
static void eye_sample(float x, float y, Samp *s) { eye_sample_from(x, y, s, 0, 1); }
// what lies behind a sheer sample (its own kind, depth and repeat); SK_NONE: nothing (the sample is not sheer)
static void behind_sample(float x, float y, const Samp *s, Samp *b) {
    if (s->al <= 0) {
        b->kind = SK_NONE;
        b->al = 0;
        return;
    }
    eye_sample_from(x, y, b, s->sheer_t * 1.0001f + 0.05f, 0);
}
// the separation a sheer sample shows: the veil's own, or where it is mostly open what is behind it
static inline float samp_sep(const Samp *s, const Samp *b) {
    return (s->al > 0.5f && b->kind != SK_NONE) ? b->sep : s->sep;
}

// ------------------------------------------------------------------------------------------------------------------
// WHO MAY SHARE LIGHT

// may a sample in repeat m take its light from sample a?  The same thing, at the same depth, facing the same way (a
// box's two faces meeting at an edge are one object at one depth: without the facing, a thin lit face took its dark
// neighbour's light in every repeat but the central one)
static inline int same_seen(const Samp *a, const Samp *s, int m) {
    return a->kind == s->kind && a->obj == s->obj && a->m == m && fabsf(a->sep - s->sep) < TOL && a->mir == s->mir
           && fabsf(a->mir_y - s->mir_y) < 0.5f && dot(samp_snormal(a), samp_snormal(s)) > 0.95f;
}
static inline int same_surf(const Samp *a, const Samp *s) { return same_seen(a, s, 0); }      // a in the central repeat
static inline int same_here(const Samp *a, const Samp *s) { return same_seen(a, s, s->m); }    // a in s's repeat

// sees a lustre object or material (kept out of the soft lock)
static inline int samp_lustre(const Samp *s) {
    if (OVARY && s->obj >= 0 && s->obj < NOBJ_P && (OVARY[s->obj] & OV_LUSTRE)) return 1;
    if (MDRIFT && (s->kind == SK_SURF || s->kind == SK_MIRROR)) {
        int di = mat_drift(prim_mat(samp_seen(s)->prim));
        return di >= 0 && drift_consts(di)[DK_LUSTRE] > 0;
    }
    return 0;
}
// its look differs per copy, so no other copy's light will do
static inline int samp_varies(const Samp *s) {
    if (OVARY && s->obj >= 0 && s->obj < NOBJ_P && (OVARY[s->obj] & OV_TINT)) return 1;
    if (NIMP && s->kind == SK_SURF && imp_morphs(imp_of(s->hit.prim))) return 1;      // a morphing implicit
    if (MDRIFT && (s->kind == SK_SURF || s->kind == SK_MIRROR)) return mat_drift(prim_mat(samp_seen(s)->prim)) >= 0;
    return 0;
}

// ------------------------------------------------------------------------------------------------------------------
// LIGHT KEPT FROM OTHER REPEATS.  Something hidden in the central repeat (behind a nearer object there) is seen in
// other repeats, and the samples that see it are shaded directly.  The first repeat to need such a point shades it; the
// result is kept under the point's place in the central repeat, and every later repeat interpolates from what is kept,
// as it does from the central repeat.  An entry is keyed by its point on the canonical copy.  Every sample of one row
// of samples, in every repeat, sees a point of the plane through the eye and that row (the shear leaves the plane
// alone), so the points kept for one surface lie along one curve, and a later sample is interpolated between the two
// kept points around it on that curve.

enum { MC_K = 8 };                  // entries kept per lattice cell
typedef struct { V3 Q, n; int obj, kind, mir; float mir_y; Col col; } MEnt;

static inline int samp_cell(const Samp *s, int OSX) { return (int)floorf(s->x0 * OSX); }   // its twin's lattice cell

static int mc_find(const MEnt *MC, const unsigned char *MN, int N, int OSX, const Samp *s, Col *out) {
    int b = samp_cell(s, OSX);
    V3 Q = samp_point(s), n = samp_normal(s);
    float f = (D + maxf(Q.z, 0)) / (D * OSX);          // one subsample across, in world units, at this depth
    const MEnt *A = 0, *B = 0;                          // the nearest two kept points
    float da = 1e30f, db = 1e30f;
    for (int bb = b - 1; bb <= b + 1; bb++) {
        if (bb < 0 || bb >= N) continue;
        for (int q = 0; q < MN[bb]; q++) {
            const MEnt *e = &MC[(size_t)bb * MC_K + q];
            if (e->kind != s->kind || e->obj != s->obj || dot(e->n, n) < 0.8f) continue;
            if (e->mir != s->mir || fabsf(e->mir_y - s->mir_y) >= 0.5f) continue;
            V3 dq = sub(e->Q, Q);
            float d2 = dot(dq, dq);
            if (d2 < da) {
                B = A;
                db = da;
                A = e;
                da = d2;
            } else if (d2 < db) {
                B = e;
                db = d2;
            }
        }
    }
    if (!A || da > 4 * f * f) return 0;
    if (da < 0.09f * f * f) {                           // practically the same point
        *out = A->col;
        return 1;
    }
    if (!B) return 0;
    V3 ab = sub(B->Q, A->Q);
    float L2 = dot(ab, ab);
    if (L2 > 6.25f * f * f || L2 < 1e-12f) return 0;   // the two kept points must be neighbours
    float t = clampf(dot(sub(Q, A->Q), ab) / L2, 0, 1);
    V3 off = sub(Q, add(A->Q, mul(ab, t)));
    if (dot(off, off) > 0.25f * f * f) return 0;       // and the sample must lie between them
    *out = colmix(A->col, B->col, t);
    return 1;
}
static void mc_put(MEnt *MC, unsigned char *MN, int N, int OSX, const Samp *s, Col col) {
    int b = samp_cell(s, OSX);
    if (b < 0 || b >= N || MN[b] >= MC_K) return;
    MEnt *e = &MC[(size_t)b * MC_K + MN[b]++];
    e->Q = samp_point(s);
    e->n = samp_normal(s);
    e->obj = s->obj;
    e->kind = s->kind;
    e->mir = s->mir;
    e->mir_y = s->mir_y;
    e->col = col;
}

// ------------------------------------------------------------------------------------------------------------------
// ONE ROW OF SAMPLES at picture row y (sub-pixel): find what every sample sees, shade the central repeat, and let every
// other repeat look its light up there (from its twin), so all repeats get the same light.
//
// EDGE ANTI-ALIASING (aa = 2 or 4): a pixel whose samples see different things (a depth or object edge) gets aa times
// as many samples across, on a finer lattice that holds the regular samples; the new samples take their light the same
// way (from the central repeat, by twin), so every repeat's edges are smoothed alike.  For such pixels ec[x] holds the
// sum of the samples' light scaled to OSX samples and es[x] the same for the separation; edge[x] marks them.

typedef struct {
    float y;                        // the picture row (sub-pixel)
    int OSX, N, aa;                 // samples per pixel across, samples in the row, edge anti-aliasing
    uint32_t rowseed;
    const float *FT;                // the row's fog table (0: no fog)
    Samp *S; Col *C;                // the row's samples and their light
    float *SEP;                     // and their separation
    Samp *B; Col *CB;               // what each sees through a sheer surface (kind SK_NONE: not sheer), and its light
    int nsheer;                     // how many are sheer
    MEnt *MC; unsigned char *MN;    // light kept from other repeats
    unsigned char *edge; Col *ec; float *es;      // edge pixels: marks, light and separation
    V3 *K, *KB;                     // each sample's own highlights (spec_fix), and its behind sample's
    long nshaded, nlight[3];        // statistics: central samples shaded; sample_light results
} Row;

enum { LIT_LOOKED_UP = 0, LIT_KEPT = 1, LIT_SHADED = 2 };       // how sample_light found a sample's light

static inline Rng samp_rng(const Row *r, const Samp *s) {      // the same random numbers for every twin
    Rng rng = {hash32(r->rowseed ^ (uint32_t)(samp_cell(s, r->OSX) * 2654435761u))};
    return rng;
}
static V3 shade_at(const Samp *s, float y, Rng *rng) {
    if (s->kind == SK_SURF) return shade_surface(s, rng);
    if (s->kind == SK_FLOAT) return shade_wsurf(s, rng);
    return shade_mirror(s, y, rng);
}
// the light of a sample that sees the sky (straight or in a mirror), at the separation of what it shows
static Col sky_col(const Samp *s, float y) {
    SKY_SEP = s->phantom_sep > 0 ? s->phantom_sep : s->sep;
    Col c = {.c = shade_sky(s->x0, y, s->kind == SK_MIRROR_SKY, s->mir, s->mir_y)};
    SKY_SEP = 0;
    return c;
}
// shade a sample where it stands, from its twin in the central repeat: as its own copy where its look differs per copy
// (or OPRES gives copies their own things).  An optic sample's highlights are already its own eye's.
static void shade_own(const Row *r, const Samp *s, Col *c) {
    Rng rng = samp_rng(r, s);
    VOFF = (OPRES || PERCOPY || samp_varies(s)) ? s->m : 0;
    c->c = shade_at(s, r->y, &rng);
    VOFF = 0;
    c->i = AUX_IND;
    c->a = AUX_ALB;
    c->n = AUX_N;
    rec_put(c, s->kind == SK_SURF && !samp_optic(s));
}
// where a picture x falls on the row's lattice: between samples *j and *j + 1, at the returned fraction
static inline float lattice_at(const Row *r, float x, int *j) {
    float xs = x * r->OSX - 0.5f;
    *j = (int)floorf(xs);
    return xs - *j;
}
// light from the central repeat's samples L (light LC) at j and j + 1 around a sample (f: its place between them) that
// see the same thing: interpolated between both, or taken from the one that does if the sample is nearer to it
static int central_light(const Row *r, const Samp *L, const Col *LC, int j, float f, const Samp *s, Col *out) {
    int ok0 = j >= 0 && j < r->N && same_surf(&L[j], s);
    int ok1 = j + 1 >= 0 && j + 1 < r->N && same_surf(&L[j + 1], s);
    if (ok0 && ok1) *out = colmix(LC[j], LC[j + 1], f);
    else if (ok0 && f < 0.5f) *out = LC[j];
    else if (ok1 && f >= 0.5f) *out = LC[j + 1];
    else return 0;
    return 1;
}
// a sample's light: from the central repeat's samples of this row (or what they see behind their veils), from what
// other repeats kept, or shaded where it stands (and kept)
static int sample_light(Row *r, const Samp *s, Col *out) {
    if (samp_optic(s) || PERCOPY || samp_varies(s)) {     // its look differs per eye or per copy: shade it here
        shade_own(r, s, out);
        return LIT_SHADED;
    }
    int j;
    float f = lattice_at(r, s->x0, &j);
    if (central_light(r, r->S, r->C, j, f, s, out)) return LIT_LOOKED_UP;
    if (r->nsheer && central_light(r, r->B, r->CB, j, f, s, out)) return LIT_LOOKED_UP;
    if (mc_find(r->MC, r->MN, r->N, r->OSX, s, out)) return LIT_KEPT;
    shade_own(r, s, out);
    mc_put(r->MC, r->MN, r->N, r->OSX, s, *out);
    return LIT_SHADED;
}
// An edge anti-aliasing sample at picture x borrows its light from the regular samples beside it in the same row, when
// they see the same surface in the same repeat (same thing, depth, facing): the light changes little over a fraction
// of a pixel, and every repeat borrows alike.  Only where neither neighbour matches is it looked up or shaded.
static int borrow_light(const Row *r, const Samp *s, float x, Col *out) {
    int j;
    float f = lattice_at(r, x, &j);
    int ok0 = j >= 0 && j < r->N && same_here(&r->S[j], s);
    int ok1 = j + 1 >= 0 && j + 1 < r->N && same_here(&r->S[j + 1], s);
    if (ok0 && ok1) *out = colmix(r->C[j], r->C[j + 1], f);
    else if (ok0) *out = r->C[j];
    else if (ok1) *out = r->C[j + 1];
    else return 0;
    return 1;
}
void st_aa_borrow(int on) { AA_BORROW = on; }

// The fog in front of a sample, up to its depth: along its own line of sight at picture x, or (FOG_TWIN) along the line
// of sight to its twin in the central repeat, which gives every repeat the same fog.  A sky seen in the water keeps
// the haze of its whole reflected path, a phantom that of what it shows.
static inline void fog_col(const float *FT, const Samp *s, float x, Col *c) {
    float fx = FOGP[FOG_TWIN] > 0 ? s->x0 : x;
    float fs = s->haze_sep > 0 ? s->haze_sep : s->phantom_sep > 0 ? s->phantom_sep : s->sep;
    V3 z = fog_apply(FT, V(0, 0, 0), fs, fx);
    float T = fog_apply(FT, V(1, 1, 1), fs, fx).x - z.x;           // the fog's transmittance in front of the sample
    c->c = fog_apply(FT, c->c, fs, fx);
    c->i = mul(c->i, T);
    c->a = mul(c->a, T);
}

// stage 1: what every sample sees, and what it sees through a sheer surface
static void row_trace(Row *r) {
    for (int i = 0; i < r->N; i++) {
        float x = (i + 0.5f) / r->OSX;
        eye_sample(x, r->y, &r->S[i]);
        behind_sample(x, r->y, &r->S[i], &r->B[i]);
        r->nsheer += r->B[i].kind != SK_NONE;
        r->SEP[i] = samp_sep(&r->S[i], &r->B[i]);
    }
}
// stage 2: shade the central repeat (and the sky, which is cheap)
static void row_shade_central(Row *r) {
    for (int i = 0; i < r->N; i++) {
        const Samp *s = &r->S[i];
        if (is_sky(s)) {
            r->C[i] = sky_col(s, r->y);
        } else if (s->m == 0) {
            shade_own(r, s, &r->C[i]);
            r->nshaded++;
        }
    }
    for (int i = 0; r->nsheer && i < r->N; i++) {
        const Samp *b = &r->B[i];
        if (b->kind == SK_NONE || !(is_sky(b) || b->m == 0)) continue;
        if (is_sky(b)) {
            r->CB[i] = sky_col(b, r->y);
        } else {
            shade_own(r, b, &r->CB[i]);
            r->nshaded++;
        }
    }
}
// stage 3: every other repeat looks its light up in the central one (L: the row's samples, or what they see
// behind their veils)
static void light_repeats(Row *r, const Samp *L, Col *LC) {
    for (int i = 0; i < r->N; i++) {
        const Samp *s = &L[i];
        if (s->kind == SK_NONE || is_sky(s) || s->m == 0) continue;
        r->nlight[sample_light(r, s, &LC[i])]++;
    }
}
// stage 4: each sample's own highlights, kept apart until the edge samples have read the shared light
static void row_highlights(Row *r) {
    if (HL_DISP <= 0) return;
    r->K = malloc(sizeof(V3) * (size_t)r->N);
    if (r->K) {
        for (int i = 0; i < r->N; i++) r->K[i] = spec_fix(&r->S[i], &r->C[i]);
    }
    if (!r->K || !r->nsheer) return;
    r->KB = malloc(sizeof(V3) * (size_t)r->N);
    if (r->KB) {
        for (int i = 0; i < r->N; i++) r->KB[i] = r->B[i].kind == SK_NONE ? V(0, 0, 0) : spec_fix(&r->B[i], &r->CB[i]);
    }
}
// the finished light of regular sample i: its own highlights, the fog in front of it, and what it sees through a veil
static Col finished_light(const Row *r, int i) {
    float x = (i + 0.5f) / r->OSX;
    Col c = r->C[i];
    if (r->K) c.c = add(c.c, r->K[i]);
    if (r->FT) fog_col(r->FT, &r->S[i], x, &c);
    if (r->B[i].kind != SK_NONE) {
        Col cb = r->CB[i];
        if (r->KB) cb.c = add(cb.c, r->KB[i]);
        if (r->FT) fog_col(r->FT, &r->B[i], x, &cb);
        c = colblend(c, cb, r->S[i].al);
    }
    return c;
}
// do regular samples i and i + 1 see different things (another thing or depth, a crease, or through a veil)?
static int samples_differ(const Row *r, int i) {
    const Samp *a = &r->S[i], *b = &r->S[i + 1];
    if (a->kind != b->kind || a->obj != b->obj || a->mir != b->mir || fabsf(a->sep - b->sep) > 0.5f) return 1;
    if ((a->kind == SK_SURF || a->kind == SK_MIRROR) && dot(samp_normal(a), samp_normal(b)) < 0.95f) return 1;
    if (!r->nsheer) return 0;
    const Samp *ba = &r->B[i], *bb = &r->B[i + 1];
    return ba->kind != bb->kind || (ba->kind != SK_NONE && (ba->obj != bb->obj || fabsf(ba->sep - bb->sep) > 0.5f));
}
// is pixel x on an edge: do its samples (and its neighbours' nearest ones) see different things?
static int is_edge(const Row *r, int x) {
    int i0 = x * r->OSX - 1, i1 = x * r->OSX + r->OSX;
    if (i0 < 0) i0 = 0;
    if (i1 > r->N - 1) i1 = r->N - 1;
    for (int i = i0; i < i1; i++) {
        if (samples_differ(r, i)) return 1;
    }
    return 0;
}
// the light of an edge sample between the regular ones: the sky, or borrowed, or looked up; with its own highlights
// and the fog in front of it
static Col edge_light(Row *r, const Samp *s, float x) {
    Col c;
    if (is_sky(s)) {
        c = sky_col(s, r->y);
    } else {
        int borrowed = AA_BORROW && borrow_light(r, s, x, &c);
        if (!borrowed && sample_light(r, s, &c) == LIT_SHADED) r->nlight[LIT_SHADED]++;
        if (r->K) c.c = add(c.c, spec_fix(s, &c));
    }
    if (r->FT) fog_col(r->FT, s, x, &c);
    return c;
}
// an edge pixel: aa + 1 samples for each regular one, which sits in the middle of its group
static void edge_pixel(Row *r, int x) {
    int g = r->aa + 1, M = r->OSX * g;
    Col sum = {.c = V(0, 0, 0), .i = V(0, 0, 0), .a = V(0, 0, 0), .n = V(0, 0, 0)};
    float ssum = 0;
    for (int q = 0; q < M; q++) {
        if (q % g == r->aa / 2) {
            int i = x * r->OSX + q / g;
            col_add(&sum, finished_light(r, i));
            ssum += r->SEP[i];
            continue;
        }
        float xx = x + (q + 0.5f) / M;
        Samp se, be;
        eye_sample(xx, r->y, &se);
        Col c = edge_light(r, &se, xx);
        be.kind = SK_NONE;
        if (se.al > 0) {                                // sheer: and what is seen through it
            behind_sample(xx, r->y, &se, &be);
            c = colblend(c, edge_light(r, &be, xx), se.al);
        }
        col_add(&sum, c);
        ssum += samp_sep(&se, &be);
    }
    float k = (float)r->OSX / M;
    r->ec[x].c = mul(sum.c, k);
    r->ec[x].i = mul(sum.i, k);
    r->ec[x].a = mul(sum.a, k);
    r->ec[x].n = mul(sum.n, k);
    r->es[x] = ssum * k;
}
// stage 5: more samples where a pixel's samples see different things
static void row_edges(Row *r) {
    if (r->aa <= 0) return;
    for (int x = 0; x < W; x++) {
        r->edge[x] = is_edge(r, x);
        if (r->edge[x]) edge_pixel(r, x);
    }
}
// stage 6: every regular sample's finished light
static void row_finish(Row *r) {
    for (int i = 0; i < r->N; i++) r->C[i] = finished_light(r, i);
}
static void row_count(const Row *r) {
    #pragma omp atomic
    ST_SHADED += r->nshaded;
    #pragma omp atomic
    ST_REUSED += r->nlight[LIT_LOOKED_UP];
    #pragma omp atomic
    ST_MISS += r->nlight[LIT_SHADED];
    #pragma omp atomic
    ST_CACHED += r->nlight[LIT_KEPT];
}
// one row of samples (the buffers are the calling thread's scratch, each W * OSX long; edge, ec, es W long)
static void do_row(float y, int OSX, Samp *S, Col *C, float *SEP, uint32_t rowseed, const float *FT, MEnt *MC,
                   unsigned char *MN, int aa, unsigned char *edge, Col *ec, float *es, Samp *B, Col *CB) {
    Row r = {.y = y, .OSX = OSX, .N = W * OSX, .aa = aa, .rowseed = rowseed, .FT = FT, .S = S, .C = C, .SEP = SEP,
             .B = B, .CB = CB, .MC = MC, .MN = MN, .edge = edge, .ec = ec, .es = es};
    row_trace(&r);
    if (r.N > 0) memset(MN, 0, (size_t)r.N);
    row_shade_central(&r);
    light_repeats(&r, r.S, r.C);
    if (r.nsheer) light_repeats(&r, r.B, r.CB);
    row_highlights(&r);
    row_edges(&r);
    row_finish(&r);
    free(r.K);
    free(r.KB);
    row_count(&r);
}
