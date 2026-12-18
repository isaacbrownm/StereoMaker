// light.h - sphere lights and direct light.  Part of stracer.c (a unity build): included in order, never on its own.
// the sphere lights: every copy of every light that reaches P is a candidate, and all are sampled; with a budget
// (LBUDGET > 0) and more candidates than that, the strongest are sampled for sure and the rest by importance (each
// picked with a probability in proportion to the light it could bring, and weighted by 1 / that probability, so the
// mean is exact)
static int LBUDGET = 0, GI_LBUDGET = 2, SEC_LBUDGET = 6, ADAPT_NSL = 1;
// HIGHLIGHT DISPARITY (v12): what the depth-0 shading of a point knew about its highlights, so that every sample can
// re-aim them at its own eye (see spec_fix)
static int REC_SPEC; static float REC_RO, REC_F0, REC_ME, REC_TR; static V3 REC_AL, REC_SV, REC_LP, REC_LI;
#pragma omp threadprivate(REC_SPEC, REC_RO, REC_F0, REC_ME, REC_TR, REC_AL, REC_SV, REC_LP, REC_LI)
#define MAXCAND 256
// LIGHT GRID: lights binned by the height and depth their reach covers (the shear moves copies sideways only, so a
// point can be lit only by lights whose reach covers its own height and depth; the copies are then found directly).
// Built when there are many lights; lights are kept in order, so the result is the same as looking at every light.
static int LG_NY, LG_NZ, LG_DIRTY = 1; static float LG_Y0, LG_Z0, LG_CS; static int *LG_START, *LG_IDX;
static float light_reach_w(const float *L) {            // how far the light reaches in the warped world, generously
    float r = maxf(L[7], 8 * L[3]);                       // (8 radii: emitter_backed looks that far)
    if (!WARP) return r;
    float dL = L[2] - EYEP.z;
    float fa = wfac(V(0, 0, maxf(dL - r, 1.0f) + EYEP.z)), fb = wfac(V(0, 0, dL + r + EYEP.z));
    return r * 1.5f * maxf(fa, fb);
}
static void lgrid_build(void) {
    free(LG_START); free(LG_IDX); LG_START = LG_IDX = 0; LG_DIRTY = 0;
    if (NL <= 32) return;
    float y0 = 1e30f, y1 = -1e30f, z0 = 1e30f, z1 = -1e30f; double rs = 0;
    for (int i = 0; i < NL; i++) {
        const float *L = LT + i * 8; float r = light_reach_w(L);
        y0 = minf(y0, L[1] - r); y1 = maxf(y1, L[1] + r); z0 = minf(z0, L[2] - r); z1 = maxf(z1, L[2] + r); rs += r;
    }
    float cs = maxf((float)(rs / NL), maxf(y1 - y0, z1 - z0) / 256.0f);
    LG_Y0 = y0; LG_Z0 = z0; LG_CS = cs;
    LG_NY = (int)((y1 - y0) / cs) + 1; LG_NZ = (int)((z1 - z0) / cs) + 1;
    size_t nc = (size_t)LG_NY * LG_NZ;
    LG_START = calloc(nc + 1, sizeof(int));
    for (int pass = 0; pass < 2; pass++) {
        int *fill = pass ? calloc(nc, sizeof(int)) : 0;
        for (int i = 0; i < NL; i++) {
            const float *L = LT + i * 8; float r = light_reach_w(L);
            int a0 = (int)((L[1] - r - y0) / cs), a1 = (int)((L[1] + r - y0) / cs), b0 = (int)((L[2] - r - z0) / cs), b1 = (int)((L[2] + r - z0) / cs);
            if (a0 < 0) a0 = 0; if (b0 < 0) b0 = 0; if (a1 >= LG_NY) a1 = LG_NY - 1; if (b1 >= LG_NZ) b1 = LG_NZ - 1;
            for (int a = a0; a <= a1; a++) for (int b = b0; b <= b1; b++) {
                size_t c = (size_t)a * LG_NZ + b;
                if (!pass) LG_START[c + 1]++; else LG_IDX[LG_START[c] + fill[c]++] = i;
            }
        }
        if (!pass) { for (size_t c = 0; c < nc; c++) LG_START[c + 1] += LG_START[c]; LG_IDX = malloc(sizeof(int) * ((size_t)LG_START[nc] + 1)); }
        free(fill);
    }
}
// the lights that may reach P: a slice of LG_IDX, or every light
static inline const int *lights_near(V3 P, int *n, int *all) {
    if (!LG_START) { *all = 1; *n = NL; return 0; }
    *all = 0;
    int a = (int)floorf((P.y - LG_Y0) / LG_CS), b = (int)floorf((P.z - LG_Z0) / LG_CS);
    if (a < 0 || b < 0 || a >= LG_NY || b >= LG_NZ) { *n = 0; return 0; }
    size_t c = (size_t)a * LG_NZ + b; *n = LG_START[c + 1] - LG_START[c]; return LG_IDX + LG_START[c];
}
typedef struct { int li; V3 Lc; float dist, distw, est; V3 dn; } LCand;
static int light_cands(V3 P, V3 N, V3 Ng, float transl, LCand *C) {
    int n = 0;
    V3 Pr = unwarp(P); float fP = wfac(P);
    int nl_, all_; const int *ids = lights_near(P, &nl_, &all_);
    for (int q = 0; q < nl_; q++) {
        int li = all_ ? q : ids[q];
        const float *L = LT + li * 8;
        float lz = L[2], rng_ = L[7];
        float rw = WARP ? maxf(rng_ * 1.5f * maxf(fP, wfac(V(L[0], L[1], L[2]))), light_reach_w(L)) : rng_;
        int k0 = (int)floorf((P.x - L[0] - rw) / (A * lz)), k1 = (int)ceilf((P.x - L[0] + rw) / (A * lz));
        if (k1 - k0 > 12) { int mid = (k0 + k1) / 2; k0 = mid - 6; k1 = mid + 6; }
        int lob = (LOBJ && li < NLOBJ) ? LOBJ[li] : -1;
        for (int k = k0; k <= k1; k++) {
            if (lob >= 0 && !present(lob, k + VOFF)) continue;
            V3 Lc = V(L[0] + k * A * lz, L[1], L[2]);
            V3 dl = WARP ? sub(unwarp(Lc), Pr) : sub(Lc, P); float dist = len(dl);
            if (dist > rng_ || dist < 1e-3f) continue;
            V3 dn = mul(dl, 1.0f / dist);
            if (dot(Ng, dn) < -0.2f && transl <= 0) continue;
            if (n >= MAXCAND) return n;
            LCand *c = &C[n++];
            c->li = li; c->Lc = Lc; c->dist = dist; c->dn = dn; c->distw = WARP ? len(sub(Lc, P)) : dist;
            float win = 1 - sstep(0.6f * rng_, rng_, dist);
            c->est = lum(V(L[4], L[5], L[6])) * win / maxf(dist * dist, L[3] * L[3]) * (transl > 0 ? 1.0f : maxf(dot(N, dn), 0.05f));
        }
    }
    return n;
}
static V3 light_one(const MatS *m, V3 P, V3 Po, V3 N, V3 Vv, const LCand *c, int ns_l, Rng *rng) {
    const float *L = LT + c->li * 8;
    float dist = c->dist, rng_ = L[7];
    float win = 1 - sstep(0.6f * rng_, rng_, dist);
    V3 dn = c->dn;
    V3 lt, lb; basis(dn, &lt, &lb);
    float sinr = minf(L[3] / dist, 0.999f), cosr = sqrtf(1 - sinr * sinr);
    float tmax = WARP ? c->distw - L[3] * wfac(c->Lc) * 1.01f : dist - L[3] * 1.01f;
    V3 s = V(0, 0, 0); float o1 = rnd(rng), o2 = rnd(rng); float trs = 0; int ntr = 0;
    for (int i = 0; i < ns_l; i++) {
        float u, v; r2(i, o1, o2, &u, &v);
        float ct = 1 - u * (1 - cosr), stt = sqrtf(maxf(0, 1 - ct * ct)), ph = 2 * PI * v;
        V3 Ld = nrm(add(mul(dn, ct), add(mul(lt, stt * cosf(ph)), mul(lb, stt * sinf(ph)))));
        V3 f = brdf_eval(m, N, Vv, Ld);
        if (lum(f) <= 0) continue;
        V3 tr = shadow(Po, r2w(P, Ld), tmax);
        s = add(s, vm(f, tr)); trs += lum(tr); ntr++;
    }
    REC_TR = ntr ? trs / ntr : 0;
    // radiance of a sphere light of power C: irradiance ~ C / dist^2 (C is given as intensity)
    float inten = win / (dist * dist);
    return mul(vm(V(L[4], L[5], L[6]), s), inten / ns_l);
}

// direct light from the sun and the sphere lights (with their copies).  N, Ng, Vv: real (see DEPTH COMPRESSION);
// Ngw, Vw: the warped geometric normal and view direction, for the ray offsets.
// lbudget: how many sphere-light candidates get shadow rays (<0: the scene's LBUDGET; 0: every one).  With more
// candidates than that, the strongest (each above 1/lbudget of the total) are sampled for sure and the rest by
// importance, in stratified picks (each picked with a probability in proportion to the light it could bring and
// weighted by 1 / that probability, so the mean is exact).  Bounce-light vertices use a small budget: their light is
// denoised, and shadow rays to every copy of every lamp at every bounce were most of the render time.
static V3 direct_b(const MatS *m, V3 P, V3 N, V3 Ng, V3 Ngw, V3 Vv, V3 Vw, int ns_sun, int ns_l, int lbudget, Rng *rng);
static V3 direct(const MatS *m, V3 P, V3 N, V3 Ng, V3 Ngw, V3 Vv, V3 Vw, int ns_sun, int ns_l, Rng *rng) {
    return direct_b(m, P, N, Ng, Ngw, Vv, Vw, ns_sun, ns_l, -1, rng);
}
static V3 direct_b(const MatS *m, V3 P, V3 N, V3 Ng, V3 Ngw, V3 Vv, V3 Vw, int ns_sun, int ns_l, int lbudget, Rng *rng) {
    V3 acc = V(0, 0, 0);
    float e = eps_at(P);
    float sg = dot(Ngw, Vw) >= 0 ? 1.0f : -1.0f;
    V3 Po = add(P, mul(Ngw, e * sg));
    // sun
    if (lum(SUN_C) > 0 && ns_sun > 0 && (dot(Ng, SUN_D) > -0.15f || m->transl > 0)) {
        V3 st, sb; basis(SUN_D, &st, &sb);
        float o1 = rnd(rng), o2 = rnd(rng);
        V3 s = V(0, 0, 0), svs = V(0, 0, 0); int nsv = 0;
        for (int i = 0; i < ns_sun; i++) {
            float u, v; r2(i, o1, o2, &u, &v);
            float r = SUN_TAN * sqrtf(u), ph = 2 * PI * v;
            V3 L = nrm(add(SUN_D, add(mul(st, r * cosf(ph)), mul(sb, r * sinf(ph)))));
            V3 f = brdf_eval(m, N, Vv, L);
            if (lum(f) <= 0) continue;
            V3 Ps = (dot(N, L) < 0) ? add(P, mul(Ngw, -e * sg)) : Po;
            SH_SUN = 1; V3 tr = shadow(Ps, r2w(P, L), 1e9f); SH_SUN = 0;
            s = add(s, vm(f, tr)); svs = add(svs, tr); nsv++;
        }
        float dap = dapple_at(P);
        acc = add(acc, vm(SUN_C, mul(s, dap / ns_sun)));
        if (REC_SPEC) REC_SV = nsv ? mul(svs, dap / nsv) : V(0, 0, 0);
    }
    // sphere lights and their copies
    if (NL > 0 && ns_l > 0) {
        LCand C[MAXCAND];
        int n = light_cands(P, N, Ng, m->transl, C);
        int LB = lbudget >= 0 ? lbudget : LBUDGET;
        if (n <= LB || LB <= 0) {
            // every candidate is sampled; its soft-shadow rays follow its share: the strong ones get all ns_l, the weak
            // copies far off (most of them) one, so the time goes where the light is (no light is left out: exact mean)
            float emax = 0, best = 0; for (int i = 0; i < n; i++) emax = maxf(emax, C[i].est);
            for (int i = 0; i < n; i++) {
                int k = ns_l;
                if (ns_l > 1 && n > 4 && ADAPT_NSL) { float f = C[i].est / maxf(emax * 0.15f, 1e-30f); k = f >= 1 ? ns_l : 1 + (int)(f * (ns_l - 1)); }
                V3 lo = light_one(m, P, Po, N, Vv, &C[i], k, rng);
                acc = add(acc, lo);
                if (REC_SPEC && lum(lo) > best) {
                    const float *L_ = LT + C[i].li * 8; float win_ = 1 - sstep(0.6f * L_[7], L_[7], C[i].dist);
                    best = lum(lo); REC_LP = C[i].Lc; REC_LI = mul(V(L_[4], L_[5], L_[6]), win_ / (C[i].dist * C[i].dist) * REC_TR);
                }
            }
        } else {
            float tot = 0; for (int i = 0; i < n; i++) tot += C[i].est;
            float rest = 0; int ndet = 0;
            for (int i = 0; i < n; i++) {
                if (C[i].est * LB >= tot) { acc = add(acc, light_one(m, P, Po, N, Vv, &C[i], ns_l, rng)); ndet++; }
                else rest += C[i].est;
            }
            int picks = LB - ndet; if (picks < 1) picks = 1;
            if (rest > 0) {
                float off = rnd(rng), cum = 0; int i = 0, sel = -1;
                for (int p = 0; p < picks; p++) {                       // stratified: one pick in each 1/picks of the rest
                    float u = (p + off) / picks * rest;
                    while (i < n) {
                        if (C[i].est * LB >= tot) { i++; continue; }
                        if (cum + C[i].est >= u) { sel = i; break; }
                        cum += C[i].est; i++;
                    }
                    if (i >= n) { sel = -1; for (int j = n - 1; j >= 0; j--) if (C[j].est * LB < tot && C[j].est > 0) { sel = j; break; } }
                    if (sel < 0 || C[sel].est <= 0) continue;
                    acc = add(acc, mul(light_one(m, P, Po, N, Vv, &C[sel], ns_l, rng), rest / (C[sel].est * picks)));
                }
            }
        }
    }
    return acc;
}

// light arriving along a ray (closest hit, shaded at lower quality), or the sky
static int SKIP_EMIT_T;     // per-thread flag: the ray ignores emitters (set by rough glossy reflections)
#pragma omp threadprivate(SKIP_EMIT_T)
static V3 trace_rad(V3 o, V3 d, int depth, Rng *rng, float *tout) {
    Hit h;
    int vf = VIS_FIRST && CW && SCNV; VIS_FIRST = 0;      // CW: o, d are in the visible world (a reflection the eyes follow)
    float tw = 1e30f;
    int fon = FOOT_ON && NEXT_ON; float f0 = NEXT_F0, sp = NEXT_SP; NEXT_ON = 0;
    if (WATER) {
        if (o.y > WY + 0.5f) { if (tout) *tout = 1e30f; return mul(slot3(WP, WAT_BODY), lum(sky_irr(V(0, -1, 0))) * 0.5f); }
        if (d.y > 1e-6f) tw = (WY - o.y) / d.y;
    }
    if (vf ? eye_trace(o, d, 0, minf(1e9f, tw), ST_CLOSEST, &h) : world_trace(o, d, 0, minf(1e9f, tw), ST_CLOSEST, &h)) {
        if (tout) *tout = h.t;
        Geo g; V3 P = add(o, mul(d, h.t));
        V3 Vin = vf ? (kh_of(h.prim) > 0 ? mul(d, -1) : cw_dir_real(P, mul(d, -1))) : w2r(P, mul(d, -1));
        if (vf) P = model_point(h.prim, &h.u, &h.v, h.copy, P);    // lit as the modelled point it shows
        hit_geo(h.prim, h.u, h.v, h.copy, P, &g);
        if (SKIP_EMIT_T && (int)MAT[g.mat * MS + MAT_TYPE] == MT_EMIT) return V(0, 0, 0);
        int keep = SKIP_EMIT_T; SKIP_EMIT_T = 0;
        float kf = FOOT_W, ks = CUR_SP; int kon = FOOT_SEC;
        Rng wl;
        if (fon) {
            FOOT_W = f0 + sp * h.t; CUR_SP = sp; FOOT_SEC = 1;
            // WORLD-LOCKED DICE: what a mirror or a lens shows is lit with few samples, so it is grainy, and two eyes
            // looking at one point of it through different pixels would roll different dice: grain that belongs to
            // one eye.  The dice are keyed to the cell of the canonical world the ray lands in (a cell the size of
            // its footprint), so both eyes see the same grain, fixed to the reflected thing like a texture.
            if (WL_DICE) {
                float cs = exp2f(ceilf(log2f(maxf(4 * foot_px(P), 1e-3f))));
                uint32_t hh = hash32((uint32_t)(int)floorf(g.Pc.x / cs) * 73856093u ^ (uint32_t)(int)floorf(g.Pc.y / cs) * 19349663u
                                     ^ (uint32_t)(int)floorf(g.Pc.z / cs) * 83492791u ^ (uint32_t)(g.prim * 2654435761u) ^ (uint32_t)depth * 0x9e3779b9u);
                wl.s = hh; rng = &wl;
            }
        }
        V3 r = shade(&g, Vin, depth, rng);
        FOOT_W = kf; CUR_SP = ks; FOOT_SEC = kon;
        SKIP_EMIT_T = keep;
        return r;
    }
    if (tout) *tout = 1e30f;
    V3 dr_ = vf ? cw_dir_real(o, d) : w2r(o, d);
    if (fon && fabsf(sp) * D > 2.5f) return sky_dirx(dr_, depth <= 2, 0, 1);      // a minified sky: its clouds' mean, not their specks
    return sky_dir(dr_, depth <= 2);       // includes the water's mirror of the sky for rays heading down
}

// ------------------------------------------------------------------------------------------------------------------
