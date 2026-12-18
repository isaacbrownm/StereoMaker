// bounce.h - rays that bounce: reflections, refraction, bounce light (the path tracer) and shade().
//
// BOUNCE LIGHT: a path tracer.  From a shaded point, rays bounce through the scene (diffuse and glossy, through glass,
// off the water); at every vertex the sun and every sphere light (with their copies) are sampled with shadow rays, and
// a ray that escapes picks up the sky.  Glowing surfaces that are only the shell of a sphere light (lantern glass, a
// flame) are left out where a bounce ray meets them, because their light already arrives through that light; any other
// glowing surface (an imported Ke emitter, say) lights the scene through the paths.  Every random number comes from the
// sample's own generator, so a point and its copies get identical light.

// HIGHLIGHT RECORD: what the depth-0 shade() of a surface knew about its highlights (its material and Highlight), so
// that every sample can re-aim them at its own eye (spec_fix, render.h; water.h keeps it across the water's samples).
// REC_RO < 0: nothing recorded (glass, mirrors and emitters).
static __thread float REC_RO, REC_F0, REC_ME;   // roughness, specular F0, metalness
static __thread V3 REC_AL, REC_SV, REC_LP, REC_LI;   // albedo; Highlight: sun visibility, lamp position, lamp light

// DENOISER AUX: what the last depth-0 shade() saw: the bounce light it added, the reflectance that light was divided
// by, and the normal
static __thread V3 AUX_IND, AUX_ALB, AUX_N;

static __thread int SKIP_EMIT_T;                 // the next traced ray ignores emitters (set by rough glossy rays)

// ------------------------------------------------------------------------------------------------------------------
// small helpers

// c, scaled down to a luminance of at most cap
static inline V3 clamp_lum(V3 c, float cap) {
    float l = lum(c);
    return l > cap ? mul(c, cap / l) : c;
}

static inline V3 min1(V3 c) { return V(minf(1, c.x), minf(1, c.y), minf(1, c.z)); }

// the diffuse reflectance: what the specular reflection Fv leaves, of the dielectric part
static inline V3 mat_kd(const MatS *m, V3 Fv) { return mul(vm(m->alb, sub(V(1, 1, 1), Fv)), 1 - m->metal); }

// direction I refracted at normal n (facing I): eta the index ratio, ci = -dot(I, n), k >= 0 (no total reflection)
static inline V3 refract_dir(V3 I, V3 n, float eta, float ci, float k) {
    return nrm(add(mul(I, eta), mul(n, eta * ci - sqrtf(k))));
}

// a half vector drawn from the GGX normals of roughness a that the viewer Vv sees (t, b: N's basis).  In the frame
// (t, b, N) stretched by 1/a the visible normals form a spherical cap around the view (Dupuy & Benyoub 2023), so a
// reflected ray is seldom lost below the surface: rough surfaces get far less grain at grazing angles than with
// normals drawn from D cos.
static inline V3 ggx_vndf(V3 N, V3 t, V3 b, V3 Vv, float a, float u, float v) {
    V3 Vs = nrm(V(a * dot(Vv, t), a * dot(Vv, b), maxf(dot(Vv, N), 1e-3f)));   // the view, stretched
    float z = (1 - u) * (1 + Vs.z) - Vs.z, s = sqrtf(maxf(0, 1 - z * z)), ph = 2 * PI * v;
    V3 Hs = add(V(s * cosf(ph), s * sinf(ph), z), Vs);                           // a point of the cap, plus the view
    return nrm(add(add(mul(t, a * Hs.x), mul(b, a * Hs.y)), mul(N, Hs.z)));       // unstretched
}

// WORLD-LOCKED CELLS: the key of the cell of the canonical world that holds Pc (P: where it is shaded), k ray
// footprints wide, rounded up to a power of two so that neighbouring rays agree.  Dice keyed to it are the same in
// every copy and for both eyes, fixed to the thing like a texture.
static inline uint32_t world_cell(V3 Pc, V3 P, float k) {
    float cs = exp2f(ceilf(log2f(maxf(k * foot_px(P), 1e-3f))));
    return cell_key((int)floorf(Pc.x / cs), (int)floorf(Pc.y / cs), (int)floorf(Pc.z / cs));
}

// turn the normals toward the viewer (a surface seen from behind), and keep N off grazing angles
static void face_viewer(V3 *N, V3 *Ng, V3 *Ngw, V3 Vv, V3 Vw) {
    if (dot(*Ng, Vv) < 0) {
        *Ng = mul(*Ng, -1);
        *N = mul(*N, -1);
    }
    if (dot(*Ngw, Vw) < 0) *Ngw = mul(*Ngw, -1);
    if (dot(*N, Vv) < 0.02f) *N = nrm(add(*N, mul(Vv, 0.02f - dot(*N, Vv))));
}

// ------------------------------------------------------------------------------------------------------------------
// glass

// a ray meeting a glass surface: whether it enters, its direction I and the normal on its side n (real), the index
// ratio, the cosine of incidence, k (< 0: total internal reflection) and the Fresnel reflectance
typedef struct { int entering; V3 I, n; float eta, ci, k, F; } GlassHit;

// the index of the colour band being traced (see DISPERSION)
static inline float band_ior(const MatS *m) { return IOR_SPLIT && m->disp > 0 ? m->ior + IOR_SHIFT : m->ior; }

static GlassHit glass_meet(V3 I, V3 N, V3 Ng, float ior) {
    GlassHit s;
    s.entering = dot(I, Ng) < 0;
    s.I = I;
    s.n = s.entering ? N : mul(N, -1);
    s.eta = s.entering ? 1.0f / ior : ior;
    s.ci = -dot(I, s.n);
    s.k = 1 - s.eta * s.eta * (1 - s.ci * s.ci);
    float f0 = (1 - ior) / (1 + ior);
    f0 *= f0;
    s.F = s.k < 0 ? 1 : schlick(f0, s.ci);
    return s;
}

// ------------------------------------------------------------------------------------------------------------------
// ray footprints (see RAY FOOTPRINTS, world.h)

// the bundle arriving at a point: its width and its spread per unit of distance
typedef struct { float w, sp; } Foot;

// a point seen in a mirror or through a lens: its ray carries a footprint
static inline int via_optics(int depth) { return depth > 0 && FOOT_SEC; }

// seen directly, a point's bundle is one picture pixel, spreading as the eye's rays do; seen through optics, it is the
// bundle the ray brought
static inline Foot foot_here(V3 P, int depth) {
    Foot f;
    f.w = via_optics(depth) ? FOOT_W : px_world(P);
    f.sp = via_optics(depth) ? CUR_SP : 1.0f / D;
    return f;
}

// give the next traced ray (trace_rad) a footprint: width w where it leaves, spread sp
static inline void foot_launch(float w, float sp) {
    NEXT_ON = 1;
    NEXT_F0 = w;
    NEXT_SP = sp;
}

// ------------------------------------------------------------------------------------------------------------------
// light arriving along a ray

// WORLD-LOCKED DICE: what a mirror or a lens shows is lit with few samples, so it is grainy, and two eyes looking at
// one point of it through different pixels would roll different dice: grain that belongs to one eye.  The dice are
// keyed to the cell of the canonical world the ray lands in (a cell the size of its footprint), so both eyes see the
// same grain, fixed to the reflected thing like a texture.
static inline void world_dice(Rng *wl, const Geo *g, V3 P, int depth) {
    wl->s = hash32(world_cell(g->Pc, P, 4) ^ (uint32_t)(g->prim * 2654435761u) ^ (uint32_t)depth * 0x9e3779b9u);
}

// what a ray from o along d shows where it hits (h), shaded at lower quality.  vf: o, d are in the visible world;
// fon: the ray carries the footprint f0 (width at o), sp (spread)
static V3 shade_hit(V3 o, V3 d, Hit h, int vf, int fon, float f0, float sp, int depth, Rng *rng) {
    V3 P = add(o, mul(d, h.t));
    V3 Vin = vf ? (kh_of(h.prim) > 0 ? mul(d, -1) : cw_dir_real(P, mul(d, -1))) : w2r(P, mul(d, -1));
    if (vf && rh_of(h.prim)) Vin = rh_dir_real(h.prim, P, mul(d, -1));
    if (vf) P = model_point(h.prim, &h.u, &h.v, h.copy, P);        // lit as the modelled point it shows
    Geo g;
    hit_geo(h.prim, h.u, h.v, h.copy, P, &g);
    if (SKIP_EMIT_T && (int)MAT[g.mat * MS + MAT_TYPE] == MT_EMIT) return V(0, 0, 0);
    int keep = SKIP_EMIT_T;
    SKIP_EMIT_T = 0;
    float kf = FOOT_W, ks = CUR_SP;
    int kon = FOOT_SEC;
    Rng wl;
    if (fon) {
        FOOT_W = f0 + sp * h.t;
        CUR_SP = sp;
        FOOT_SEC = 1;
        if (WL_DICE) {
            world_dice(&wl, &g, P, depth);
            rng = &wl;
        }
    }
    V3 r = shade(&g, Vin, depth, rng);
    FOOT_W = kf;
    CUR_SP = ks;
    FOOT_SEC = kon;
    SKIP_EMIT_T = keep;
    return r;
}

// the start o is below the water's surface
static inline int under_water(V3 o) { return WATER && o.y > WY + 0.5f; }

// how far along d the ray from o meets the water's surface (1e30: never)
static inline float water_t(V3 o, V3 d) { return WATER && d.y > 1e-6f ? (WY - o.y) / d.y : 1e30f; }

// THE REFLECTION OF REAL WATER IN A VISIBLE WORLD st_round BUILT (cw_round_water).  The real mirror image, seen
// through the global map, is the visible world mirrored about the water's global-map place, so what the water shows
// along the real reflected ray o + t d is what that ray's image under the global map meets in the visible world: a
// curve, traced as chords.  The shear carries the family of these curves into itself (each curve keeps its picture
// row's height at every depth), so reflections repeat with the visible world's separations, under the things they
// mirror.  The curve keeps to its picture column's plane through the eye and bends only in height: at real depth u
// from the eye its picture height is the eye ray's mirror, linear in visible depth, plus 2 (WY - eye) D / u times a
// power of the visible depth, so a chord spanning a real depth ratio e^l sags by (1 - gamma) l^2 / 8 of that term.
// Each chord is as long as keeps the sag under a quarter pixel: long near the horizon, where most of a lake is.
// Under compression the curve only rises, so it ends once it is above everything.
// Returns 1 with the hit h on the chord *o + t *d.
static int refl_curve(V3 *o, V3 *d, Hit *h) {
    V3 Q0 = *o, rd = *d, a = water_vis_point(Q0);
    float dq = maxf(Q0.z - EYEP.z, 1e-3f), bend = WG < 1.0f ? 1.0f - WG : 0.0f;
    for (int k = 0; k < 64; k++) {
        if (bend > 0 && a.y < VIS_YTOP && rd.y < 0) break;
        float F = 2 * fabsf(WY - EYEP.y) * D / dq;                         // the bending term, in pixels
        float l = bend > 0 ? clampf(sqrtf(2.0f / (bend * maxf(F, 1.0f))), 0.02f, 1.0f) : 1e9f;
        float dn = l < 40 ? dq * expf(l) : 1e30f;
        float t = rd.z > 1e-6f && dn < 1e29f ? (dn - (Q0.z - EYEP.z)) / rd.z : 1e9f;
        V3 b = water_vis_point(add(Q0, mul(rd, minf(t, 1e9f)))), ab = sub(b, a);
        float L = len(ab);
        if (L > 0) {
            V3 u = mul(ab, 1.0f / L);
            if (trace(eye_scene(), a, u, 0, L, ST_CLOSEST, h)) {
                *o = a;
                *d = u;
                return 1;
            }
        }
        if (t >= 1e9f) break;
        a = b;
        dq = dn;
    }
    return 0;
}

// light arriving at o from direction d (warped): the closest hit, shaded at lower quality, or the sky.
// *tout (if not null): the distance to the hit (1e30: none)
static V3 trace_rad(V3 o, V3 d, int depth, Rng *rng, float *tout) {
    int vf = VIS_FIRST && CW && SCNV;          // CW: o, d are in the visible world (a reflection the eyes follow)
    int cv = vf && REFL_REAL;                  // ... or the real water's reflected ray, met as its curve (refl_curve)
    VIS_FIRST = 0;
    int fon = FOOT_ON && NEXT_ON;
    float f0 = NEXT_F0, sp = NEXT_SP;
    NEXT_ON = 0;
    if (tout) *tout = 1e30f;
    if (under_water(o)) return mul(slot3(WP, WAT_BODY), lum(sky_irr(V(0, -1, 0))) * 0.5f);
    float tmax = minf(1e9f, water_t(o, d));
    Hit h;
    if (cv ? refl_curve(&o, &d, &h) : trace(vf ? eye_scene() : SCN, o, d, 0, tmax, ST_CLOSEST, &h)) {
        if (tout) *tout = h.t;
        return shade_hit(o, d, h, vf, fon, f0, sp, depth, rng);
    }
    V3 dr = vf && !cv ? cw_dir_real(o, d) : w2r(o, d);
    if (fon && fabsf(sp) * D > 2.5f) return sky_dirx(dr, depth <= 2, 0, 1);    // a minified sky: its clouds' mean
    return sky_dir(dr, depth <= 2);         // includes the water's mirror of the sky for rays heading down
}

// ------------------------------------------------------------------------------------------------------------------
// bounce light: the path tracer

// a glowing surface near a sphere light (within 8 radii of its nearest copy) is that light's shell
static int emitter_backed(V3 P) {
    int nl, all;
    const int *ids = lights_near(P, &nl, &all);
    for (int q = 0; q < nl; q++) {
        const float *L = light_at(all ? q : ids[q]);
        V3 Lp = light_pos(L);
        V3 Lc = light_copy(L, roundf((P.x - Lp.x) / (A * Lp.z)));
        if (real_len(P, Lc) < 8 * L[LIGHT_RADIUS]) return 1;
    }
    return 0;
}

// sample a bounce direction from a surface's reflection: the diffuse lobe (cosine) or, with spec_ok, the GGX lobe
// (through its visible normals), picked by their expected weights.  Returns the weight f cos / pdf (0: the ray goes
// below the surface).
static V3 bsdf_sample(const MatS *m, V3 N, V3 Ng, V3 Vv, int spec_ok, float u1, float u2, float u3, V3 *L) {
    float nv = maxf(dot(N, Vv), 1e-3f);
    V3 F0 = mat_F0(m);
    V3 Fv = F_sch(F0, nv);
    V3 kd = mat_kd(m, Fv);
    float wd = lum(kd), ws = spec_ok ? lum(Fv) : 0;
    if (wd + ws <= 1e-6f) return V(0, 0, 0);
    float ps = ws / (wd + ws);                          // the chance of the glossy lobe (0.1 .. 0.9 if both can be)
    if (ps > 0 && ps < 1) ps = clampf(ps, 0.1f, 0.9f);
    V3 t, b;
    basis(N, &t, &b);
    if (ps < 1 && u3 >= ps) {                           // (u3 can round to 1: a pure metal has no diffuse lobe)
        float r = sqrtf(u1), ph = 2 * PI * u2;
        *L = add(circle_pt(t, b, r, ph), mul(N, sqrtf(maxf(0, 1 - u1))));
        if (dot(*L, Ng) <= 0) return V(0, 0, 0);
        return mul(kd, 1.0f / (1 - ps));
    }
    float a = maxf(m->rough * m->rough, 0.001f);
    V3 Hh = ggx_vndf(N, t, b, Vv, a, u1, u2);
    *L = refl(mul(Vv, -1), Hh);
    float nl = dot(N, *L), vh = dot(Vv, Hh);
    if (nl <= 0 || dot(*L, Ng) <= 0 || vh <= 0) return V(0, 0, 0);
    V3 F = F_sch(F0, vh);
    return mul(F, G_sm(nv, nl, a) / G1_smith(nv, a) / ps);  // f cos / pdf, the pdf of a visible normal: G1 D / (4 nv)
}

// a path being traced: where its next ray starts and goes, the light it has gathered, its throughput, and the glass
// it is inside (with that glass's absorption)
typedef struct { V3 o, d, Ls, thr, absorb; int inside; } Path;

// the path meets the water at distance tw: a mirror, with light from below
static void path_water(Path *p, float tw) {
    V3 Pw = add(p->o, mul(p->d, tw));
    float F = water_fresnel(p->d.y);
    p->Ls = add(p->Ls, vm(p->thr, mul(slot3(WP, WAT_BODY), (1 - F) * 0.6f)));
    p->thr = vm(p->thr, mul(slot3(WP, WAT_TINT), F));
    p->o = add(Pw, V(0, -eps_at(Pw), 0));
    p->d = V(p->d.x, -p->d.y, p->d.z);
}

// the path meets glass at P: it reflects or refracts, picked by Fresnel
static void path_glass(Path *p, const MatS *m, V3 P, V3 N, V3 Ng, V3 Vv, float e, Rng *rng) {
    GlassHit s = glass_meet(mul(Vv, -1), N, Ng, band_ior(m));
    V3 nw = n2w(P, s.n);
    if (rnd(rng) < s.F) {
        p->d = r2w(P, refl(s.I, s.n));
        p->o = add(P, mul(nw, e));
    } else {
        p->d = r2w(P, refract_dir(s.I, s.n, s.eta, s.ci, s.k));
        p->o = add(P, mul(nw, -e));
        p->inside = s.entering;
        p->absorb = m->absorb;
    }
}

// the path meets a mirror surface at P: like the water
static void path_mirror(Path *p, int mat, V3 P, V3 N, V3 Ngw, V3 Vv, float e) {
    Mir mr = mirror_of(mat, P.y);
    float F = mirror_F(&mr, Vv, N);
    p->Ls = add(p->Ls, vm(p->thr, mul(mirror_under(&mr), 1 - F)));
    p->thr = vm(p->thr, mul(mr.tint, F));
    p->o = add(P, mul(Ngw, e));
    p->d = r2w(P, refl(mul(Vv, -1), N));
    p->inside = 0;
}

// Russian roulette: end the path with a chance that grows as its throughput falls (0: ended)
static int roulette(Path *p, Rng *rng) {
    float q = clampf(maxf(p->thr.x, maxf(p->thr.y, p->thr.z)), 0.05f, 0.95f);
    if (rnd(rng) > q) return 0;
    p->thr = mul(p->thr, 1.0f / q);
    return 1;
}

// light arriving at o from direction d (warped, as traced), carried by a path of up to maxb bounces.  Water, mirrors
// and glass do not use up a bounce (up to 8 of them)
static V3 gi_path(V3 o, V3 d, int maxb, Rng *rng) {
    Path p = { o, d, V(0, 0, 0), V(1, 1, 1), V(0, 0, 0), 0 };
    for (int b = 0; b < maxb; b++) {
        if (under_water(p.o)) break;                                    // nothing comes back from under the water
        float tw = water_t(p.o, p.d);
        Hit h;
        if (!trace(SCN, p.o, p.d, 0, minf(AO_RANGE, minf(1e9f, tw)), ST_CLOSEST, &h)) {
            if (tw < 1e29f && tw <= AO_RANGE) {
                path_water(&p, tw);
                maxb += (b < 8);
                continue;
            }
            p.Ls = add(p.Ls, vm(p.thr, sky_dirx(w2r(p.o, p.d), 0, 0, 1)));  // the sky (or farther than AO_RANGE)
            break;
        }

        V3 P = add(p.o, mul(p.d, h.t));
        if (p.inside) p.thr = vm(p.thr, beer(p.absorb, WARP ? real_len(p.o, P) : h.t));
        Geo g;
        hit_geo(h.prim, h.u, h.v, h.copy, P, &g);
        V3 Vw = mul(p.d, -1), Vv = w2r(P, Vw);
        MatS m;
        V3 Nw;
        mat_eval(g.mat, &g, &m, &Nw, Vw);
        if (m.type == MT_EMIT) {
            if (!emitter_backed(P)) p.Ls = add(p.Ls, vm(p.thr, m.emis));
            break;
        }
        V3 N, Ng;
        real_normals(&g, Nw, &N, &Ng);
        V3 Ngw = g.Ng;
        float e = eps_at(P);
        if (m.type == MT_GLASS) {
            path_glass(&p, &m, P, N, Ng, Vv, e, rng);
            maxb += (b < 8);
            continue;
        }
        face_viewer(&N, &Ng, &Ngw, Vv, Vw);
        if (m.type == MT_MIRROR) {
            path_mirror(&p, g.mat, P, N, Ngw, Vv, e);
            maxb += (b < 8);
            continue;
        }

        // a surface: its direct light (the sun and lamps are sampled here), then the next bounce
        p.Ls = add(p.Ls, vm(p.thr, add(direct_light(&m, P, N, Ng, Ngw, Vv, Vw, 1, 1, GI_LBUDGET, 0, rng), m.emis)));
        if (b == maxb - 1) break;
        if (b >= 1 && !roulette(&p, rng)) break;
        V3 L;
        V3 wgt = bsdf_sample(&m, N, Ng, Vv, 1, rnd(rng), rnd(rng), rnd(rng), &L);
        if (lum(wgt) <= 0) break;
        p.thr = vm(p.thr, wgt);
        p.o = add(P, mul(Ngw, e));
        p.d = r2w(P, L);
        p.inside = 0;
    }
    return clamp_lum(p.Ls, GI_CLAMP);                                  // the rare stray bright path
}

// ------------------------------------------------------------------------------------------------------------------
// binocular materials.  They only make sense with optics on (each repeat seen from its own eye).

// THIN FILM (soap film, oil on water, mother-of-pearl, beetle shell): the reflected colour is the interference of the
// film's two faces, sin^2(pi * 2 n d cos(theta_t) / lambda) per wavelength.  It turns with the angle of view, so the
// two eyes see the same point in slightly different hues: the binocular colour lustre of a real pearl.
static V3 thinfilm(float cosv, float d_nm) {
    const float nf = 1.33f;
    float st2 = (1 - cosv * cosv) / (nf * nf), ct = sqrtf(maxf(0, 1 - st2)), opd = 2 * nf * d_nm * ct;
    float r = sinf(PI * opd / 650.0f), g = sinf(PI * opd / 532.0f), b = sinf(PI * opd / 450.0f);
    return V(r * r, g * g, b * b);
}

// a thin film over a surface colours what it reflects
static void film_tint(MatS *m, V3 N, V3 Vv) {
    V3 tf = add(V(0.12f, 0.12f, 0.12f), mul(thinfilm(maxf(dot(N, Vv), 0), m->film), 1.5f));
    if (m->metal > 0.5f) {
        m->alb = min1(vm(m->alb, tf));
    } else {
        m->metal = 0.6f;
        m->alb = mix3(m->alb, min1(tf), 0.6f);
    }
}

// GLITTER (metal flake, mica, frost, sequins, wet sand): the surface carries small mirror flakes, each tilted its own
// way (a die rolled on the flake's cell of the canonical thing, so every repeat has the same flakes).  A flake flashes
// when it throws the light at the eye; the next repeat's eye stands elsewhere, so other flakes flash for it.  Fused,
// the glints belong to one eye each: sparkle, as on the real thing (two eyes never see the same glints).
static V3 glitter(const Geo *g, const MatS *m, V3 N, V3 Vv, const Highlight *hl) {
    float fs = m->glit_px * DET_K * (D + maxf(g->P.z, 0)) / D;           // a flake, in engine units
    V3 q = mul(g->Pc, 1.0f / fs);
    uint32_t h = hash32(cell_key((int)floorf(q.x), (int)floorf(q.y), (int)floorf(q.z)) ^ 0x51ed27u);
    float u0 = (h & 0xffff) / 65536.0f;
    if (u0 > m->glit) return V(0, 0, 0);                                 // this cell holds no flake
    uint32_t h2 = hash32(h + 1), h3 = hash32(h + 2);
    float u1 = (h2 & 0xffff) / 65536.0f, u2 = (h2 >> 16) / 65536.0f;
    V3 t, b;
    basis(N, &t, &b);
    float tilt = 0.45f * sqrtf(u1), ph = 2 * PI * u2;                    // within about 25 degrees of the surface
    V3 nf = nrm(add(N, circle_pt(t, b, tanf(tilt), ph)));
    if (dot(nf, Vv) <= 0) return V(0, 0, 0);
    V3 tint = mix3(V(1, 1, 1), m->alb, 0.5f + 0.5f * m->metal);
    if (m->film > 0) {                                                    // each flake's film has its own thickness
        float d_nm = m->film * (0.7f + 0.6f * ((h3 & 0xff) / 255.0f));
        tint = vm(tint, add(V(0.15f, 0.15f, 0.15f), mul(thinfilm(dot(nf, Vv), d_nm), 1.7f)));
    }
    V3 out = V(0, 0, 0);
    if (lum(hl->sunvis) > 1e-4f && lum(SUN_C) > 0) {
        out = add(out, vm(vm(SUN_C, hl->sunvis), spec_only_f(nf, Vv, SUN_D, m->glit_ro)));
    }
    if (lum(hl->lamp_light) > 1e-6f) {
        out = add(out, vm(hl->lamp_light, spec_only_f(nf, Vv, nrm(sub(hl->lamp_pos, g->P)), m->glit_ro)));
    }
    return clamp_lum(vm(out, tint), 12.0f);
}

// ------------------------------------------------------------------------------------------------------------------
// shade(), glass: a Fresnel split into a reflected and a refracted ray, absorbed inside

// the reflectance per colour: Fresnel, or with a thin film its interference colours
static V3 glass_Fc(const MatS *m, const GlassHit *s) {
    if (m->film > 0 && s->k >= 0) {
        V3 tf = thinfilm(s->ci, m->film);
        return min1(add(mul(tf, 4 * s->F), V(0.02f, 0.02f, 0.02f)));
    }
    return V(s->F, s->F, s->F);
}

// DISPERSION: red, green and blue each take their own path through the glass (index - d/2, index, + d/2), and so does
// each eye: the colours of a prism or a cut stone lie at their own depths.  Adds each band's light to *out.
static void glass_dispersed(V3 *out, const MatS *m, const GlassHit *s, V3 P, V3 Pt, V3 Fc, Foot ft, int depth,
                            Rng *rng) {
    IOR_SPLIT = 1;
    for (int ch = 0; ch < 3; ch++) {
        IOR_SHIFT = (ch - 1) * 0.5f * m->disp;
        float ior = m->ior + IOR_SHIFT, et = s->entering ? 1.0f / ior : ior, kk = 1 - et * et * (1 - s->ci * s->ci);
        if (kk < 0) continue;
        V3 tdw = r2w(P, nrm(add(mul(s->I, et), mul(s->n, et * s->ci - sqrtf(kk)))));    // refract_dir, written out
        foot_launch(ft.w, ft.sp);
        Rng r3 = *rng;                                       // every band rolls the same dice
        float tt;
        V3 tc = trace_rad(Pt, tdw, depth + 1, &r3, &tt);
        if (WARP && tt < 1e29f) tt = real_len(Pt, add(Pt, mul(tdw, tt)));     // absorbed over the real length
        if (s->entering && tt < 1e29f) tc = vm(tc, beer(m->absorb, tt));
        if (ch == 0) out->x += tc.x * (1 - Fc.x);
        else if (ch == 1) out->y += tc.y * (1 - Fc.y);
        else out->z += tc.z * (1 - Fc.z);
    }
    IOR_SHIFT = 0;
    IOR_SPLIT = 0;
}

// the sun's glint on the glass, added to *out (Pr: the reflected ray's origin, for its shadow ray)
static void add_sun_glint(V3 *out, V3 P, V3 Pr, V3 n, V3 Vv, float F) {
    float nl = dot(n, SUN_D);
    if (nl > 0 && lum(SUN_C) > 0) {
        V3 Hh = nrm(add(Vv, SUN_D));
        float a2 = 0.0004f;
        float spec = D_ggx(maxf(dot(n, Hh), 0), a2) * 0.25f * F;
        if (lum(shadow(Pr, r2w(P, SUN_D), 1e9f)) > 0) {
            *out = add(*out, mul(SUN_C, minf(spec * nl, 40.0f) * dapple_at(P)));
        }
    }
}

// BIT-EXACT OUTPUT: GCC fuses multiply-adds (FMA) according to how the code around them is laid out and inlined, so
// moving arithmetic into helpers can change the last bits of a render.  So this stage stays out of line (inlined into
// shade() it compiles differently), its refracted ray stays inline (a helper around real_len changes how GCC inlines
// real_len everywhere), and only one of its refraction branches calls refract_dir.
__attribute__((noinline)) static V3 shade_glass(const Geo *g, const MatS *m, V3 N, V3 Ng, V3 Vv, int depth, Rng *rng) {
    V3 P = g->P;
    GlassHit s = glass_meet(mul(Vv, -1), N, Ng, band_ior(m));
    if (depth > 7) return sky_irr(s.n);
    float e = eps_at(P);
    V3 nw = n2w(P, s.n);
    V3 Pr = add(P, mul(nw, e)), Pt = add(P, mul(nw, -e));

    // the footprints: the face's curvature, as the ray meets it, focuses the reflected and the refracted bundle
    Foot f = foot_here(P, depth);
    float kap = (s.entering ? 1.0f : -1.0f) * g->curv, fh = f.w / maxf(s.ci, 0.2f);
    Foot fr = { f.w, f.sp + 2 * kap * fh };
    Foot ft = { f.w, f.sp * s.eta - kap * fh * (1 - s.eta) };

    foot_launch(fr.w, fr.sp);
    V3 rdw = r2w(P, refl(s.I, s.n));
    float tr;
    V3 rc = trace_rad(Pr, rdw, depth + 1, rng, &tr);
    if (!s.entering && tr < 1e29f) {                   // reflected inside: it crosses the glass, tinted as it goes
        if (WARP) tr = real_len(Pr, add(Pr, mul(rdw, tr)));
        rc = vm(rc, beer(m->absorb, tr));
    }
    V3 Fc = glass_Fc(m, &s);
    V3 out = vm(rc, Fc);
    if (s.k >= 0 && m->disp > 0 && !IOR_SPLIT && depth == 0) {
        glass_dispersed(&out, m, &s, P, Pt, Fc, ft, depth, rng);
    } else if (s.k >= 0) {
        // the refracted ray, absorbed on its way through when entering
        V3 tdw = r2w(P, refract_dir(s.I, s.n, s.eta, s.ci, s.k));
        foot_launch(ft.w, ft.sp);
        float tt;
        V3 tc = trace_rad(Pt, tdw, depth + 1, rng, &tt);
        if (WARP && tt < 1e29f) tt = real_len(Pt, add(Pt, mul(tdw, tt)));
        if (s.entering && tt < 1e29f) tc = vm(tc, beer(m->absorb, tt));
        out = add(out, vm(tc, sub(V(1, 1, 1), Fc)));
    }
    add_sun_glint(&out, P, Pr, s.n, Vv, s.F);
    return add(out, m->emis);
}

// ------------------------------------------------------------------------------------------------------------------
// shade(), the other surfaces

// a mirror surface met by a secondary ray: a plain mirror over its body colour.  ksgn: -1 seen from behind
static V3 shade_mirror_mat(const Geo *g, const MatS *m, V3 N, V3 Ngw, V3 Vv, float ksgn, int depth, Rng *rng) {
    V3 P = g->P;
    Mir mr = mirror_of(g->mat, P.y);
    V3 under = mirror_under(&mr);
    if (depth > 7) return under;
    float F = mirror_F(&mr, Vv, N);
    Foot f = foot_here(P, depth);
    foot_launch(f.w, f.sp + 2 * ksgn * g->curv * f.w);
    V3 L = trace_rad(add(P, mul(Ngw, eps_at(P))), r2w(P, refl(mul(Vv, -1), N)), depth + 1, rng, 0);
    return add(add(mul(vm(L, mr.tint), F), mul(under, 1 - F)), m->emis);
}

// keep what a depth-0 surface knew about its highlights for spec_fix
static void rec_highlight(const MatS *m, const Highlight *hl) {
    REC_RO = m->rough;
    REC_F0 = m->f0;
    REC_ME = m->metal;
    REC_AL = m->alb;
    REC_SV = hl->sunvis;
    REC_LP = hl->lamp_pos;
    REC_LI = hl->lamp_light;
}

// how many sky / bounce-light paths a surface gets (0: the sky's light alone)
static inline int bounce_rays(int depth) {
    // seen in a mirror or through a lens: quiet sky light, no one-sample bounce (its grain would differ per eye)
    if (via_optics(depth) && WL_DICE) return 0;
    return depth == 0 ? NS_AO : (depth <= 3 ? 1 : 0);
}

// full shading of a point (depth 0 = seen directly; deeper = seen in a reflection / through glass / as bounce light).
// Vv: the real direction toward the viewer (see DEPTH COMPRESSION).
// An opaque surface's stages stay inline here: split into functions, they compile to differently rounded arithmetic
// (see BIT-EXACT OUTPUT at shade_glass).
static V3 shade(const Geo *g, V3 Vv, int depth, Rng *rng) {
    V3 P = g->P, Vw = r2w(P, Vv);
    MatS m;
    V3 Nw;
    mat_eval(g->mat, g, &m, &Nw, Vw);
    V3 N, Ng;
    real_normals(g, Nw, &N, &Ng);
    V3 Ngw = g->Ng;
    if (depth == 0) {
        AUX_IND = V(0, 0, 0);
        AUX_ALB = V(0, 0, 0);
        AUX_N = Ng;
        REC_RO = -1;
    }
    if (m.type == MT_EMIT) return m.emis;
    if (m.type == MT_GLASS) return shade_glass(g, &m, N, Ng, Vv, depth, rng);
    float ksgn = dot(Ng, Vv) < 0 ? -1.0f : 1.0f;            // seen from behind, a convex face is a concave mirror
    face_viewer(&N, &Ng, &Ngw, Vv, Vw);
    float e = eps_at(P);
    if (m.type == MT_MIRROR) return shade_mirror_mat(g, &m, N, Ngw, Vv, ksgn, depth, rng);
    if (m.film > 0) film_tint(&m, N, Vv);

    // direct light, and glitter (which needs to know where the highlights come from)
    int ns_sun = depth == 0 ? NS_SUN : (depth == 1 ? 3 : 1);
    int ns_l = depth == 0 ? NS_LIGHT : 1;
    Highlight hl = { V(0, 0, 0), V(0, 0, 0), V(0, 0, 0) };
    V3 col = depth == 0 ? direct_light(&m, P, N, Ng, Ngw, Vv, Vw, ns_sun, ns_l, -1, &hl, rng)
                        : direct_light(&m, P, N, Ng, Ngw, Vv, Vw, ns_sun, ns_l, SEC_LBUDGET, 0, rng);
    if (m.glit > 0 && depth == 0) col = add(col, glitter(g, &m, N, Vv, &hl));
    if (depth == 0) rec_highlight(&m, &hl);

    // light focused by glass and mirrors
    V3 Po = add(P, mul(Ngw, e));
    V3 kd = mul(m.alb, 1 - m.metal);
    if (NPH > 0 && m.metal < 0.99f) col = add(col, vm(mul(kd, 1.0f / PI), caustic_E(P, Ng)));

    // sky light and bounce light, path traced.  Where the glossy reflection below traces the shiny lobe itself, the
    // paths take only the diffuse lobe; on rougher surfaces they take both.  With no paths: the sky's light alone.
    int gloss_traced = m.rough < 0.35f && depth < 3;
    int ngi = bounce_rays(depth);
    int maxb = depth == 0 ? GI_BOUNCES : 1;
    V3 gi = V(0, 0, 0), galb = V(0, 0, 0);
    if (ngi > 0) {
        float o1 = rnd(rng), o2 = rnd(rng);
        for (int i = 0; i < ngi; i++) {
            float u, v;
            r2(i, o1, o2, &u, &v);
            V3 L;
            V3 wgt = bsdf_sample(&m, N, Ng, Vv, !gloss_traced, u, v, (i + rnd(rng)) / ngi, &L);
            if (lum(wgt) <= 0) continue;
            gi = add(gi, vm(wgt, gi_path(Po, r2w(P, L), maxb, rng)));
        }
        gi = mul(gi, 1.0f / ngi);
        V3 Fv = F_sch(mat_F0(&m), maxf(dot(N, Vv), 1e-3f));
        galb = add(mat_kd(&m, Fv), gloss_traced ? V(0, 0, 0) : Fv);
    } else {
        gi = vm(kd, mul(sky_irr(N), 0.75f));
    }
    col = add(col, gi);
    if (depth == 0) {
        AUX_IND = gi;
        AUX_ALB = galb;
        AUX_N = N;
    }

    // the glossy reflection of the surroundings: traced through the GGX lobe or, deep in a chain of reflections, the
    // sky alone in the mirror direction
    float fspec = schlick(m.f0, maxf(dot(N, Vv), 0));
    V3 F0 = mat_F0(&m);
    if (gloss_traced) {
        // A mirror each eye looks into for itself (eyed).  Polished (rough <= 0.05): a true mirror, one ray.  Rougher:
        // the lobe's dice belong to the surface (a cell of the canonical world), not to the pixel, so both eyes meet
        // the same micro-surface and its grain fuses as a finish lying on the metal instead of fighting between eyes.
        int ng = depth == 0 ? NS_GLOSS : 1;
        V3 acc = V(0, 0, 0);
        V3 t, b;
        basis(N, &t, &b);
        float a = maxf(m.rough * m.rough, 0.001f);
        float o1 = rnd(rng), o2 = rnd(rng);
        int eyed = OPTICS && OPTW && (depth > 0 ? FOOT_SEC : 1) && WL_DICE;
        int perfect = eyed && m.rough <= 0.05f;
        if (perfect) {
            ng = 1;
        } else if (eyed) {
            uint32_t hh = hash32(world_cell(g->Pc, P, 2) ^ 0x7f4a7c15u);
            o1 = (hh & 0xffff) / 65536.0f;
            o2 = (hash32(hh + 1) & 0xffff) / 65536.0f;
        }
        for (int i = 0; i < ng; i++) {
            float u, v;
            r2(i, o1, o2, &u, &v);
            if (eyed) u = minf(u, 0.96f);                                // no far tail: it only makes fireflies
            // a GGX half vector drawn from D cos, written out (see BIT-EXACT OUTPUT)
            float ct = sqrtf((1 - u) / (1 + (a * a - 1) * u)), stt = sqrtf(maxf(0, 1 - ct * ct)), ph = 2 * PI * v;
            V3 Hh = add(add(mul(t, stt * cosf(ph)), mul(b, stt * sinf(ph))), mul(N, ct));
            if (perfect) Hh = N;
            V3 rd = refl(mul(Vv, -1), Hh);
            if (dot(rd, Ng) <= 0) rd = refl(mul(Vv, -1), N);
            V3 F = F_sch(F0, maxf(dot(Vv, Hh), 0));
            int keep = SKIP_EMIT_T;
            SKIP_EMIT_T = m.rough > 0.15f;
            Foot f = foot_here(P, depth);
            foot_launch(f.w, f.sp + 2 * ksgn * g->curv * f.w / maxf(dot(N, Vv), 0.2f) + 0.5f * a);    // a: lobe width
            V3 L = trace_rad(Po, r2w(P, rd), depth + 1, rng, 0);
            SKIP_EMIT_T = keep;
            acc = add(acc, vm(F, clamp_lum(L, 4.0f)));                   // clamp the rare stray highlight
        }
        col = add(col, mul(acc, 1.0f / ng));
    } else if (ngi == 0) {
        V3 rd = refl(mul(Vv, -1), N);
        V3 L = sky_dir(rd, 0);
        float occl = 0.5f + 0.5f * clampf(-rd.y * 3, 0, 1);         // heading down: half of it hidden
        col = add(col, mul(vm(F_sch(F0, maxf(dot(N, Vv), 0)), L),
                           (1 - m.rough) * 0.6f * occl * (m.metal > 0.5f ? 1 : fspec * 4)));
    }
    return add(col, m.emis);
}

// ------------------------------------------------------------------------------------------------------------------
