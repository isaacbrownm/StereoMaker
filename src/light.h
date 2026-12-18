// light.h - sphere lights and direct light.
// Every copy of every sphere light that reaches a point is a candidate for its light.  With a budget and more
// candidates than that, the strongest are sampled for sure and the rest by importance (each picked with a probability
// in proportion to the light it could bring, and weighted by 1 / that probability, so the mean is exact).

static int LBUDGET = 0;             // shadow-ray budget for sphere lights seen directly (0: every candidate)
static int GI_LBUDGET = 2;          // the same at bounce-light vertices (< 0: LBUDGET)
static int SEC_LBUDGET = 6;         // the same at points seen in a reflection or through glass (< 0: LBUDGET)
static int ADAPT_NSL = 1;           // 1: weak candidates get fewer soft-shadow rays than strong ones

// LIGHT GRID: lights binned by the height and depth their reach covers.  The shear moves copies sideways only, so a
// point can be lit only by lights whose reach covers its own height and depth; their copies are then found directly.
// Built when there are many lights; lights are kept in order, so the result is the same as looking at every light.
static int LG_DIRTY = 1;            // the lights or the warp changed: rebuild before rendering
static int LG_NY, LG_NZ;            // cells in height and depth
static float LG_Y0, LG_Z0, LG_CS;   // the grid's corner and cell size
static int *LG_START, *LG_IDX;      // cell c holds the lights LG_IDX[LG_START[c] .. LG_START[c + 1] - 1]

enum { MAXCAND = 256 };             // the most light copies one point samples

static inline const float *light_at(int li) { return LT + li * LIGHT_FLOATS; }
static inline V3 light_pos(const float *L) { return slot3(L, LIGHT_POS); }
static inline V3 light_col(const float *L) { return slot3(L, LIGHT_COL); }
static inline V3 light_copy(const float *L, float k) { return shear(light_pos(L), k); }

// a light's window: full strength out to 0.6 of its range, fading to nothing at the range
static inline float light_win(const float *L, float dist) {
    return 1 - sstep(0.6f * L[LIGHT_RANGE], L[LIGHT_RANGE], dist);
}

// a sphere light of power C gives an irradiance of about C / dist^2 (C is given as intensity), within its window
static inline float light_atten(const float *L, float dist) { return light_win(L, dist) / (dist * dist); }

// ------------------------------------------------------------------------------------------------------------------
// the light grid

// how far a light reaches in the warped world, generously (8 radii: emitter_backed looks that far)
static float light_reach_w(const float *L) {
    float r = maxf(L[LIGHT_RANGE], 8 * L[LIGHT_RADIUS]);
    if (!WARP) return r;
    float dL = light_pos(L).z - EYEP.z;
    float fa = wfac(V(0, 0, maxf(dL - r, 1.0f) + EYEP.z));
    float fb = wfac(V(0, 0, dL + r + EYEP.z));
    return r * 1.5f * maxf(fa, fb);
}

// the grid cell holding coordinate v along an axis that starts at v0 and has n cells
static inline int lgrid_cell(float v, float v0, int n) { return clampi((int)((v - v0) / LG_CS), 0, n - 1); }

// visit every (light, cell) pair the lights' reaches cover: count them (fill null) or list them (fill: the next free
// slot of each cell)
static void lgrid_pass(int *fill) {
    for (int i = 0; i < NL; i++) {
        const float *L = light_at(i);
        V3 p = light_pos(L);
        float r = light_reach_w(L);
        int a0 = lgrid_cell(p.y - r, LG_Y0, LG_NY);
        int a1 = lgrid_cell(p.y + r, LG_Y0, LG_NY);
        int b0 = lgrid_cell(p.z - r, LG_Z0, LG_NZ);
        int b1 = lgrid_cell(p.z + r, LG_Z0, LG_NZ);
        for (int a = a0; a <= a1; a++) {
            for (int b = b0; b <= b1; b++) {
                size_t c = (size_t)a * LG_NZ + b;
                if (fill) LG_IDX[LG_START[c] + fill[c]++] = i;
                else LG_START[c + 1]++;
            }
        }
    }
}

static void lgrid_build(void) {
    free(LG_START);
    free(LG_IDX);
    LG_START = LG_IDX = 0;
    LG_DIRTY = 0;
    if (NL <= 32) return;

    // the box the reaches cover; cells about as wide as the mean reach, at most 256 along the longer side
    float y0 = 1e30f, y1 = -1e30f, z0 = 1e30f, z1 = -1e30f;
    double rs = 0;
    for (int i = 0; i < NL; i++) {
        const float *L = light_at(i);
        V3 p = light_pos(L);
        float r = light_reach_w(L);
        y0 = minf(y0, p.y - r);
        y1 = maxf(y1, p.y + r);
        z0 = minf(z0, p.z - r);
        z1 = maxf(z1, p.z + r);
        rs += r;
    }
    LG_CS = maxf((float)(rs / NL), maxf(y1 - y0, z1 - z0) / 256.0f);
    LG_Y0 = y0;
    LG_Z0 = z0;
    LG_NY = (int)((y1 - y0) / LG_CS) + 1;
    LG_NZ = (int)((z1 - z0) / LG_CS) + 1;

    // a counting sort: count each cell's lights, turn the counts into starts, then list the lights in order
    size_t nc = (size_t)LG_NY * LG_NZ;
    LG_START = calloc(nc + 1, sizeof(int));
    lgrid_pass(0);
    for (size_t c = 0; c < nc; c++) LG_START[c + 1] += LG_START[c];
    LG_IDX = malloc(sizeof(int) * ((size_t)LG_START[nc] + 1));
    int *fill = calloc(nc, sizeof(int));
    lgrid_pass(fill);
    free(fill);
}

// the lights that may reach P: a slice of LG_IDX, or every light (*all = 1, returns null)
static inline const int *lights_near(V3 P, int *n, int *all) {
    if (!LG_START) {
        *all = 1;
        *n = NL;
        return 0;
    }
    *all = 0;
    int a = (int)floorf((P.y - LG_Y0) / LG_CS), b = (int)floorf((P.z - LG_Z0) / LG_CS);
    if (a < 0 || b < 0 || a >= LG_NY || b >= LG_NZ) {
        *n = 0;
        return 0;
    }
    size_t c = (size_t)a * LG_NZ + b;
    *n = LG_START[c + 1] - LG_START[c];
    return LG_IDX + LG_START[c];
}

// ------------------------------------------------------------------------------------------------------------------
// light candidates: the copies of the sphere lights that may light a point

// a copy of a light: which light, where (warped), its real distance and direction, its warped distance, and a rough
// estimate of the light it brings (for the budget)
typedef struct { int li; V3 Lc; float dist, distw, est; V3 dn; } LCand;

// how far from P (in x) to look for copies of light L: its range, stretched by the warp at P (fP) and at the light,
// and never less than the grid assumed
static inline float light_reach_at(const float *L, float fP) {
    if (!WARP) return L[LIGHT_RANGE];
    return maxf(L[LIGHT_RANGE] * 1.5f * maxf(fP, wfac(light_pos(L))), light_reach_w(L));
}

// The copies [k0, k1] of a point at depth z whose x lies within rw of dx from it (copy k is k A z along).  In front
// of the picture plane (z < 0) the copies run the other way; on it they are one point.
static void copies_within(float dx, float rw, float z, int *k0, int *k1) {
    float step = A * z;
    if (fabsf(step) < 1e-6f) {
        *k0 = *k1 = 0;
        return;
    }
    float a = clampf((dx - rw) / step, -1e6f, 1e6f), b = clampf((dx + rw) / step, -1e6f, 1e6f);
    *k0 = (int)floorf(minf(a, b));
    *k1 = (int)ceilf(maxf(a, b));
}

// the copies k0..k1 of light L that may reach P (at most 13, around the middle)
static void light_copies(const float *L, V3 P, float fP, int *k0, int *k1) {
    float rw = light_reach_at(L, fP);
    V3 p = light_pos(L);
    copies_within(P.x - p.x, rw, p.z, k0, k1);
    if (*k1 - *k0 > 12) {
        int mid = (*k0 + *k1) / 2;
        *k0 = mid - 6;
        *k1 = mid + 6;
    }
}

// copy Lc of light li as a candidate for P (Pr: P unwarped).  0: out of its range, or behind a surface that lets no
// light through
static int light_cand(LCand *c, int li, V3 Lc, V3 P, V3 Pr, V3 N, V3 Ng, float transl) {
    const float *L = light_at(li);
    V3 dl = WARP ? sub(unwarp(Lc), Pr) : sub(Lc, P);
    float dist = len(dl);
    if (dist > L[LIGHT_RANGE] || dist < 1e-3f) return 0;
    V3 dn = mul(dl, 1.0f / dist);
    if (dot(Ng, dn) < -0.2f && transl <= 0) return 0;
    c->li = li;
    c->Lc = Lc;
    c->dist = dist;
    c->dn = dn;
    c->distw = WARP ? len(sub(Lc, P)) : dist;
    float rad = L[LIGHT_RADIUS], facing = transl > 0 ? 1.0f : maxf(dot(N, dn), 0.05f);
    c->est = lum(light_col(L)) * light_win(L, dist) / maxf(dist * dist, rad * rad) * facing;
    return 1;
}

static int light_cands(V3 P, V3 N, V3 Ng, float transl, LCand *C) {
    int n = 0;
    V3 Pr = unwarp(P);
    float fP = wfac(P);
    int nl, all;
    const int *ids = lights_near(P, &nl, &all);
    for (int q = 0; q < nl; q++) {
        int li = all ? q : ids[q];
        const float *L = light_at(li);
        int lob = (LOBJ && li < NLOBJ) ? LOBJ[li] : -1;        // a light of an object comes and goes with it
        int k0, k1;
        light_copies(L, P, fP, &k0, &k1);
        for (int k = k0; k <= k1; k++) {
            if (lob >= 0 && !present(lob, k + VOFF)) continue;
            if (n >= MAXCAND) return n;
            n += light_cand(&C[n], li, light_copy(L, k), P, Pr, N, Ng, transl);
        }
    }
    return n;
}

// ------------------------------------------------------------------------------------------------------------------
// direct light

// a point in a circle of radius r at angle ph, in the plane of t and b
static inline V3 circle_pt(V3 t, V3 b, float r, float ph) { return add(mul(t, r * cosf(ph)), mul(b, r * sinf(ph))); }

// what the direct light of a point knew about its highlights: how much of the sun it sees, and the brightest lamp copy
// (where it is and the light it brings), so the highlights can be re-aimed at each eye later (spec_fix, render.h)
typedef struct { V3 sunvis, lamp_pos, lamp_light; } Highlight;

// a surface point being lit: its material, the point, the shadow-ray origin just off the surface, and the real
// normal and view direction (see DEPTH COMPRESSION)
typedef struct { const MatS *m; V3 P, Po, N, Vv; } LitPt;

// the light one candidate brings: ns_l shadow rays to points spread uniformly over the cone the sphere fills.
// *vis (if not null): the mean visibility of those rays
static V3 light_one(const LitPt *s, const LCand *c, int ns_l, Rng *rng, float *vis) {
    const float *L = light_at(c->li);
    float dist = c->dist, rad = L[LIGHT_RADIUS];
    V3 lt, lb;
    basis(c->dn, &lt, &lb);
    float sinr = minf(rad / dist, 0.999f), cosr = sqrtf(1 - sinr * sinr);
    float tmax = WARP ? c->distw - rad * wfac(c->Lc) * 1.01f : dist - rad * 1.01f;     // stop short of the sphere
    V3 sum = V(0, 0, 0);
    float o1 = rnd(rng), o2 = rnd(rng);
    float trs = 0;
    int ntr = 0;
    for (int i = 0; i < ns_l; i++) {
        float u, v;
        r2(i, o1, o2, &u, &v);
        float ct = 1 - u * (1 - cosr), stt = sqrtf(maxf(0, 1 - ct * ct)), ph = 2 * PI * v;
        V3 Ld = nrm(add(mul(c->dn, ct), circle_pt(lt, lb, stt, ph)));
        V3 f = brdf_eval(s->m, s->N, s->Vv, Ld);
        if (lum(f) <= 0) continue;
        V3 tr = shadow(s->Po, r2w(s->P, Ld), tmax);
        sum = add(sum, vm(f, tr));
        trs += lum(tr);
        ntr++;
    }
    if (vis) *vis = ntr ? trs / ntr : 0;
    float inten = light_atten(L, dist);
    return mul(vm(light_col(L), sum), inten / ns_l);
}

// the sun, through ns_sun shadow rays spread over its disc.  Pi: the ray origin on the far side of the surface, for
// light that comes through it (translucency)
static V3 direct_sun(const LitPt *s, V3 Pi, int ns_sun, Rng *rng, Highlight *hl) {
    V3 st, sb;
    basis(SUN_D, &st, &sb);
    float o1 = rnd(rng), o2 = rnd(rng);
    V3 sum = V(0, 0, 0), svs = V(0, 0, 0);
    int nsv = 0;
    for (int i = 0; i < ns_sun; i++) {
        float u, v;
        r2(i, o1, o2, &u, &v);
        float r = SUN_TAN * sqrtf(u), ph = 2 * PI * v;
        V3 L = nrm(add(SUN_D, circle_pt(st, sb, r, ph)));
        V3 f = brdf_eval(s->m, s->N, s->Vv, L);
        if (lum(f) <= 0) continue;
        V3 Ps = (dot(s->N, L) < 0) ? Pi : s->Po;
        SH_SUN = 1;
        V3 tr = shadow(Ps, r2w(s->P, L), 1e9f);
        SH_SUN = 0;
        sum = add(sum, vm(f, tr));
        svs = add(svs, tr);
        nsv++;
    }
    float dap = dapple_at(s->P);
    if (hl) hl->sunvis = nsv ? mul(svs, dap / nsv) : V(0, 0, 0);
    return vm(SUN_C, mul(sum, dap / ns_sun));
}

// soft-shadow rays for one of n candidates: the strong ones get all ns_l, weak copies far off (most of them) fewer,
// down to one, so the time goes where the light is (no light is left out: the mean stays exact)
static inline int lamp_rays(float est, float emax, int n, int ns_l) {
    if (ns_l <= 1 || n <= 4 || !ADAPT_NSL) return ns_l;
    float f = est / maxf(emax * 0.15f, 1e-30f);
    return f >= 1 ? ns_l : 1 + (int)(f * (ns_l - 1));
}

// the highlight follows the brightest lamp sampled so far (lo: its light here, vis: how much of it is unshadowed)
static void note_lamp(Highlight *hl, float *best, const LCand *c, V3 lo, float vis) {
    if (!hl || lum(lo) <= *best) return;
    const float *L = light_at(c->li);
    *best = lum(lo);
    hl->lamp_pos = c->Lc;
    hl->lamp_light = mul(light_col(L), light_atten(L, c->dist) * vis);
}

// every candidate sampled, added to *acc in order.  hl: records the brightest
static void lamps_all(V3 *acc, const LitPt *s, const LCand *C, int n, int ns_l, Rng *rng, Highlight *hl) {
    float emax = 0, best = 0;
    for (int i = 0; i < n; i++) emax = maxf(emax, C[i].est);
    for (int i = 0; i < n; i++) {
        float vis;
        V3 lo = light_one(s, &C[i], lamp_rays(C[i].est, emax, n, ns_l), rng, &vis);
        *acc = add(*acc, lo);
        note_lamp(hl, &best, &C[i], lo, vis);
    }
}

// a candidate strong enough (above 1/lb of the total) to be sampled for sure
static inline int cand_sure(const LCand *c, int lb, float tot) { return c->est * lb >= tot; }

// the weak candidate where the running sum of weak estimates (*cum, of the candidates before *i) first reaches u.
// The search goes on from *i, so stratified picks in increasing u walk the list once.  -1: none
static int pick_weak(const LCand *C, int n, int lb, float tot, float u, int *i, float *cum) {
    while (*i < n) {
        if (cand_sure(&C[*i], lb, tot)) {
            (*i)++;
            continue;
        }
        if (*cum + C[*i].est >= u) return *i;
        *cum += C[*i].est;
        (*i)++;
    }
    for (int j = n - 1; j >= 0; j--) {          // rounding left u past the end: the last weak candidate
        if (!cand_sure(&C[j], lb, tot) && C[j].est > 0) return j;
    }
    return -1;
}

// a budget of lb shadow-ray sets: the strong candidates for sure, the rest by importance in stratified picks, each
// weighted by 1 / the probability of its pick.  Added to *acc in order.  hl: records the brightest sampled
static void lamps_budget(V3 *acc, const LitPt *s, const LCand *C, int n, int lb, int ns_l, Rng *rng, Highlight *hl) {
    float tot = 0, best = 0;
    for (int i = 0; i < n; i++) tot += C[i].est;
    float rest = 0;
    int ndet = 0;
    for (int i = 0; i < n; i++) {
        if (cand_sure(&C[i], lb, tot)) {
            float vis;
            V3 lo = light_one(s, &C[i], ns_l, rng, &vis);
            *acc = add(*acc, lo);
            note_lamp(hl, &best, &C[i], lo, vis);
            ndet++;
        } else {
            rest += C[i].est;
        }
    }
    int picks = lb - ndet;
    if (picks < 1) picks = 1;
    if (rest > 0) {
        float off = rnd(rng), cum = 0;
        int i = 0;
        for (int p = 0; p < picks; p++) {               // one pick in each 1/picks of the rest
            float u = (p + off) / picks * rest;
            int sel = pick_weak(C, n, lb, tot, u, &i, &cum);
            if (sel < 0 || C[sel].est <= 0) continue;
            float vis;
            V3 lo = light_one(s, &C[sel], ns_l, rng, &vis);
            *acc = add(*acc, mul(lo, rest / (C[sel].est * picks)));
            note_lamp(hl, &best, &C[sel], lo, vis);
        }
    }
}

// direct light from the sun and the sphere lights (with their copies).  N, Ng, Vv: real (see DEPTH COMPRESSION);
// Ngw, Vw: the warped geometric normal and view direction, for the ray offsets.
// lbudget: how many sphere-light candidates get shadow rays (< 0: the scene's LBUDGET; 0: every one).  Bounce-light
// vertices use a small budget: their light is denoised, and shadow rays to every copy of every lamp at every bounce
// were most of the render time.
// hl (may be null): filled with what the highlights need (initialise it: parts that find nothing leave it alone)
static V3 direct_light(const MatS *m, V3 P, V3 N, V3 Ng, V3 Ngw, V3 Vv, V3 Vw, int ns_sun, int ns_l, int lbudget,
                       Highlight *hl, Rng *rng) {
    V3 acc = V(0, 0, 0);
    float e = eps_at(P);
    float sg = dot(Ngw, Vw) >= 0 ? 1.0f : -1.0f;
    LitPt s = { m, P, add(P, mul(Ngw, e * sg)), N, Vv };
    if (lum(SUN_C) > 0 && ns_sun > 0 && (dot(Ng, SUN_D) > -0.15f || m->transl > 0)) {
        acc = add(acc, direct_sun(&s, add(P, mul(Ngw, -e * sg)), ns_sun, rng, hl));
    }
    if (NL > 0 && ns_l > 0) {
        LCand C[MAXCAND];
        int n = light_cands(P, N, Ng, m->transl, C);
        int lb = lbudget >= 0 ? lbudget : LBUDGET;
        if (n <= lb || lb <= 0) lamps_all(&acc, &s, C, n, ns_l, rng, hl);
        else lamps_budget(&acc, &s, C, n, lb, ns_l, rng, hl);
    }
    return acc;
}

// direct light with the scene's budget and no highlight record (water.h)
static V3 direct(const MatS *m, V3 P, V3 N, V3 Ng, V3 Ngw, V3 Vv, V3 Vw, int ns_sun, int ns_l, Rng *rng) {
    return direct_light(m, P, N, Ng, Ngw, Vv, Vw, ns_sun, ns_l, -1, 0, rng);
}

// ------------------------------------------------------------------------------------------------------------------
