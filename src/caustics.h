// caustics.h - caustics: a photon map of the sunlight after glass and mirrors.
//
// A caustic-only photon map (Jensen 1996), built for stills: no roulette anywhere, so the only noise is the emission
// pattern, and that is stratified.
//  - emission: every triangle of a caster (glass, polished metal) in copies -K..K of the world gets jittered sun rays
//    in proportion to the area it shows the sun, each carrying SUN_C * that area / n; a ray counts only if nothing
//    stands between its point and the sun (so each bit of sunlight is counted once, at the first thing it meets);
//    a sphere or implicit caster gets them across a disc facing the sun that covers it, each traced to where it lands
//  - flight: Fresnel splits deterministically (both branches flown while they carry more than 2%), Beer absorption
//    inside, one refraction index per photon for dispersive glass (a continuous rainbow)
//  - stored where it first meets anything that is neither glass nor mirror, within the three middle domains (the
//    light of the picture is the light of the central repeat; its neighbours are needed for the blend across the seam)
//  - read: Epanechnikov disc, radius a few picture pixels at the receiver (wider when seen through optics: the ray
//    footprint again), flat-disc and normal tests against leaks
// The photon store (PH, NPH, PSTART, ...) is declared in material.h, which reads it before this part is included.

enum { CK_NONE = 0, CK_GLASS = 1, CK_METAL = 2 };      // what a material does to a photon

static inline int caster_kind(const float *M) {
    int type = (int)M[MAT_TYPE];
    if (type == MT_GLASS) return CK_GLASS;
    if (type == MT_STD && M[MAT_METAL] > 0.5f && M[MAT_ROUGH] <= 0.1f) return CK_METAL;
    return CK_NONE;
}

// ------------------------------------------------------------------------------------------------------------------
// the photon grid: a spatial hash of cells PH_RCELL / 2 wide

static inline void ph_cell(const float *p, int *c) {
    float k = 0.5f / PH_RCELL;
    c[0] = (int)floorf(p[0] * k);
    c[1] = (int)floorf(p[1] * k);
    c[2] = (int)floorf(p[2] * k);
}

static inline unsigned ph_hash(int x, int y, int z) { return cell_key(x, y, z) & (PHN - 1); }

static __thread int PH_SRC;            // the primitive emitting on this thread

// Threads append photons in whatever order they run; each photon keeps its emitter so that the map can be put in one
// fixed order afterwards (ph_sort), and every run sums the same photons in the same order.
static void ph_store(V3 P, V3 phi, V3 n) {
    #pragma omp critical(photon)
    {
        if (NPH >= PHCAP) {
            PHCAP = PHCAP ? PHCAP * 2 : 1 << 18;
            PH = (Photon *)realloc(PH, (size_t)PHCAP * sizeof(Photon));
        }
        Photon *q = &PH[NPH++];
        q->p[0] = P.x;
        q->p[1] = P.y;
        q->p[2] = P.z;
        q->e[0] = phi.x;
        q->e[1] = phi.y;
        q->e[2] = phi.z;
        q->n[0] = (signed char)(n.x * 127);
        q->n[1] = (signed char)(n.y * 127);
        q->n[2] = (signed char)(n.z * 127);
        q->src = PH_SRC;
    }
}

// the photons in the order of their emitters (stable: one emitter's photons are made in order on one thread)
static void ph_sort(void) {
    int *start = (int *)calloc((size_t)NPRIM + 1, sizeof(int));
    for (int i = 0; i < NPH; i++) start[PH[i].src + 1]++;
    for (int p = 0; p < NPRIM; p++) start[p + 1] += start[p];
    Photon *srt = (Photon *)malloc((size_t)NPH * sizeof(Photon));
    for (int i = 0; i < NPH; i++) srt[start[PH[i].src]++] = PH[i];
    free(PH);
    PH = srt;
    PHCAP = NPH;
    free(start);
}

// sorts the photons by hash bucket: PSTART[b] .. PSTART[b + 1] are bucket b's
static void ph_grid_build(void) {
    PHN = 1;
    while (PHN < (unsigned)NPH) PHN <<= 1;
    PSTART = (int *)calloc((size_t)PHN + 1, sizeof(int));
    unsigned *hb = (unsigned *)malloc((size_t)NPH * sizeof(unsigned));
    for (int i = 0; i < NPH; i++) {
        int c[3];
        ph_cell(PH[i].p, c);
        hb[i] = ph_hash(c[0], c[1], c[2]);
        PSTART[hb[i] + 1]++;
    }
    for (unsigned b = 0; b < PHN; b++) PSTART[b + 1] += PSTART[b];
    Photon *srt = (Photon *)malloc((size_t)NPH * sizeof(Photon));
    int *fill = (int *)calloc(PHN, sizeof(int));
    for (int i = 0; i < NPH; i++) srt[PSTART[hb[i]] + fill[hb[i]]++] = PH[i];
    free(PH);
    PH = srt;
    PHCAP = NPH;
    free(fill);
    free(hb);
}

// ------------------------------------------------------------------------------------------------------------------
// flight.  phi: the photon's power; cut: the power below which a branch is dropped; td: its place in the spectrum
// (-1 red .. 1 blue, for dispersive glass); dsp: it has passed dispersive glass; absorb: the glass it travels inside.

static void ph_interact(const Geo *g, V3 d, V3 phi, float cut, float td, int dsp, int depth);    // (mutual recursion)

static void ph_fly(V3 o, V3 d, V3 phi, float cut, float td, int dsp, int depth, const float *absorb) {
    if (depth > 12 || lum(phi) < cut) return;
    Hit h;
    if (!trace(SCN, o, d, 0, 1e9f, ST_CLOSEST, &h)) return;
    V3 P = add(o, mul(d, h.t));
    if (WATER && P.y > WY) return;
    if (absorb) phi = vm(phi, beer(slot3(absorb, 0), h.t));
    Geo g;
    hit_geo(h.prim, h.u, h.v, h.copy, P, &g);
    ph_interact(&g, d, phi, cut, td, dsp, depth);
}

// glass: the Fresnel share is reflected, the rest refracted (with the index of the photon's colour)
static void ph_glass(const Geo *g, const float *M, V3 d, V3 phi, float cut, float td, int dsp, int depth) {
    V3 P = g->P, N = g->N, Ng = g->Ng;
    float e = eps_at(P);
    int entering = dot(d, Ng) < 0;
    V3 n = entering ? N : mul(N, -1);
    if (dot(d, n) > -1e-4f) n = entering ? Ng : mul(Ng, -1);
    float ior = M[MAT_IOR] + 0.5f * M[MAT_DISP] * td, eta = entering ? 1.0f / ior : ior;
    float ci = -dot(d, n), k = 1 - eta * eta * (1 - ci * ci);
    float f0 = (1 - ior) / (1 + ior);
    f0 *= f0;
    float F = k < 0 ? 1.0f : schlick(f0, ci);
    if (M[MAT_DISP] > 0) dsp = 1;
    const float *absorb_out = entering ? 0 : M + MAT_ABSORB, *absorb_in = entering ? M + MAT_ABSORB : 0;
    ph_fly(add(P, mul(n, e)), refl(d, n), mul(phi, F), cut, td, dsp, depth + 1, absorb_out);
    if (k < 0) return;
    ph_fly(add(P, mul(n, -e)), refract_dir(d, n, eta, ci, k), mul(phi, 1 - F), cut, td, dsp, depth + 1, absorb_in);
}

// polished metal: a mirror tinted by its albedo
static void ph_metal(const Geo *g, const float *M, V3 d, V3 phi, float cut, float td, int dsp, int depth) {
    V3 N = g->N, Ng = g->Ng;
    V3 n = dot(d, Ng) < 0 ? N : mul(N, -1);
    if (dot(d, n) > -1e-4f) n = dot(d, Ng) < 0 ? Ng : mul(Ng, -1);
    ph_fly(add(g->P, mul(n, eps_at(g->P))), refl(d, n), vm(phi, slot3(M, MAT_ALB)), cut, td, dsp, depth + 1, 0);
}

static void ph_interact(const Geo *g, V3 d, V3 phi, float cut, float td, int dsp, int depth) {
    const float *M = MAT + (size_t)g->mat * MS;
    int ck = caster_kind(M);
    if (ck == CK_GLASS) {
        ph_glass(g, M, d, phi, cut, td, dsp, depth);
        return;
    }
    if (ck == CK_METAL) {
        ph_metal(g, M, d, phi, cut, td, dsp, depth);
        return;
    }
    if (depth == 0 || (int)M[MAT_TYPE] != MT_STD) return;                // emitters and floor mirrors keep nothing
    V3 P = g->P, Ng = g->Ng;
    if (fabsf(copyc(P)) > 1.6f) return;
    // dispersed: red .. green .. blue across the spectrum, each averaging 1
    if (dsp) phi = vm(phi, V(4 * maxf(0, -td), 2 * (1 - fabsf(td)), 4 * maxf(0, td)));
    ph_store(P, phi, dot(d, Ng) < 0 ? Ng : mul(Ng, -1));
}

// ------------------------------------------------------------------------------------------------------------------
// emission

// Triangle prim in copy k (corner a, edges e1, e2): sun rays spaced hk picture pixels at the triangle's depth, each
// from a point of the triangle (an R2 sequence) toward a jittered point of the sun's disc (tangents st, sb).
static void ph_emit(int prim, int k, V3 a, V3 e1, V3 e2, float hk, V3 st, V3 sb) {
    V3 ng = cross(e1, e2);
    float a2 = len(ng);
    if (a2 < 1e-12f) return;
    ng = mul(ng, 1.0f / a2);
    float Ap = 0.5f * a2 * fabsf(dot(ng, SUN_D));                           // the area it shows the sun
    if (Ap <= 0) return;
    V3 cen = add(a, mul(add(e1, e2), 1.0f / 3));
    float h = hk * (D + maxf(cen.z, 0)) / D;
    int n = (int)ceilf(Ap / (h * h));
    if (n > 20000) n = 20000;
    Rng rng = {hash32((uint32_t)prim * 2654435761u ^ (uint32_t)(k + 64) * 0x9e3779b1u)};
    float o1 = rnd(&rng), o2 = rnd(&rng), o3 = rnd(&rng);
    V3 flux = mul(SUN_C, Ap / n);
    float cut = 0.02f * lum(flux);
    for (int i = 0; i < n; i++) {
        float u, v;
        r2(i, o1, o2, &u, &v);
        if (u + v > 1) {
            u = 1 - u;
            v = 1 - v;
        }
        V3 P = add(a, add(mul(e1, u), mul(e2, v)));
        float q = SUN_TAN * sqrtf(rnd(&rng)), ph = 2 * PI * rnd(&rng);
        V3 L = nrm(add(SUN_D, add(mul(st, q * cosf(ph)), mul(sb, q * sinf(ph)))));
        float e = eps_at(P), sg = dot(ng, L) > 0 ? 1.0f : -1.0f;
        Hit hh;
        if (trace(SCN, add(P, mul(ng, e * sg)), L, 0, 1e9f, ST_CLOSEST, &hh)) continue;     // not the first thing met
        float td = 2 * (i * 0.7548777f + o3 - floorf(i * 0.7548777f + o3)) - 1;
        Geo g;
        hit_geo(prim, u, v, k, P, &g);
        ph_interact(&g, mul(L, -1), flux, cut, td, 0, 0);
    }
}

// Sphere or implicit prim in copy k: sun rays spaced hk picture pixels across a disc facing the sun that covers it.
// A sheared copy of a sphere is an ellipsoid, so each ray is traced at it from the sun's side and counts only if this
// is the first thing it meets there and nothing stands between that point and the sun; the rays that miss carry their
// share away, so the flux that lands is the sunlight on the shape as it is.
static void ph_emit_round(int prim, int k, V3 c, float R, float hk, V3 st, V3 sb) {
    float h = hk * (D + maxf(c.z, 0)) / D, Ap = PI * R * R;
    int n = (int)ceilf(Ap / (h * h));
    if (n > 400000) n = 400000;
    Rng rng = {hash32((uint32_t)prim * 2654435761u ^ (uint32_t)(k + 64) * 0x9e3779b1u)};
    float o1 = rnd(&rng), o2 = rnd(&rng), o3 = rnd(&rng);
    V3 flux = mul(SUN_C, Ap / n);
    float cut = 0.02f * lum(flux);
    for (int i = 0; i < n; i++) {
        float u, v;
        r2(i, o1, o2, &u, &v);
        float rad = R * sqrtf(u), ang = 2 * PI * v;
        float q = SUN_TAN * sqrtf(rnd(&rng)), ph = 2 * PI * rnd(&rng);
        V3 L = nrm(add(SUN_D, add(mul(st, q * cosf(ph)), mul(sb, q * sinf(ph)))));
        V3 O = add(add(c, mul(SUN_D, 2 * R)), add(mul(st, rad * cosf(ang)), mul(sb, rad * sinf(ang))));
        Hit hh;
        if (!trace(SCN, O, mul(L, -1), 0, 4 * R, ST_CLOSEST, &hh) || hh.prim != prim || hh.copy != k) continue;
        V3 P = add(O, mul(L, -hh.t));
        float hu = hh.u, hv = hh.v;                         // (an implicit's hit carries its normal in u, v)
        if (trace(SCN, add(P, mul(L, eps_at(P))), L, 0, 1e9f, ST_CLOSEST, &hh)) continue;     // in the shade
        float td = 2 * (i * 0.7548777f + o3 - floorf(i * 0.7548777f + o3)) - 1;
        Geo g;
        hit_geo(prim, hu, hv, k, P, &g);
        ph_interact(&g, mul(L, -1), flux, cut, td, 0, 0);
    }
}

// on: build the map (else drop it); rpx: gather radius in picture pixels (0: 2.5); kdisc: photons per gather disc
// (0: 150); copies: K, the copies -K..K that emit
void st_caustics(int on, float rpx, float kdisc, int copies) {
    NPH = 0;
    free(PSTART);
    PSTART = 0;
    if (!on || WARP || lum(SUN_C) <= 0) return;
    mats_check();
    PH_RPX = rpx > 0 ? rpx : 2.5f;
    float hk = PH_RPX * sqrtf(PI / (kdisc > 0 ? kdisc : 150.0f));     // ray spacing, in picture pixels at the caster
    V3 st, sb;
    basis(SUN_D, &st, &sb);
    #pragma omp parallel for schedule(dynamic, 64)
    for (int p = 0; p < NTRI; p++) {
        if (!caster_kind(MAT + (size_t)TM[p] * MS)) continue;
        const float *T = TV + (size_t)p * 9;
        PH_SRC = p;
        for (int k = -copies; k <= copies; k++) {
            V3 e1 = V(T[3] + k * A * T[5], T[4], T[5]), e2 = V(T[6] + k * A * T[8], T[7], T[8]);
            ph_emit(p, k, shear(V(T[0], T[1], T[2]), (float)k), e1, e2, hk, st, sb);
        }
    }
    #pragma omp parallel for schedule(dynamic, 1)
    for (int j = 0; j < NSPH; j++) {
        int p = NTRI + j;
        if (!caster_kind(MAT + (size_t)SM[j] * MS)) continue;
        const float *S = SPH + (size_t)j * 4;
        PH_SRC = p;
        // the shear makes copy k an ellipsoid whose longest half-axis is r (t + sqrt(t^2 + 4)) / 2 < r (1 + t), t = |kA|
        for (int k = -copies; k <= copies; k++)
            ph_emit_round(p, k, shear(V(S[0], S[1], S[2]), (float)k), 1.02f * S[3] * (1 + fabsf(k * A)), hk,
                          st, sb);
    }
    if (NPH == 0) return;
    ph_sort();
    double fs = 0;                         // the mean picture-pixel scale at the photons sets the grid's cell size
    for (int i = 0; i < NPH; i++) fs += (D + fmaxf(PH[i].p[2], 0)) / D;
    PH_RCELL = PH_RPX * (float)(fs / NPH) * 1.5f;
    ph_grid_build();
    fprintf(stderr, "caustics: %d photons kept, gather radius %.1f units\n", NPH, PH_RCELL);
}

// ------------------------------------------------------------------------------------------------------------------
// gathering

// the caustic irradiance at P (normal n), from the photons within a disc a few picture pixels wide
static V3 caustic_E(V3 P, V3 n) {
    float c = copyc(P);
    if (fabsf(c) > 1.5f) P = shear(P, -roundf(c));
    float r = clampf(PH_RPX * foot_px(P), 0.5f * PH_RCELL, PH_RCELL), r2_ = r * r;
    float lo[3] = {P.x - r, P.y - r, P.z - r}, hi[3] = {P.x + r, P.y + r, P.z + r};
    int c0[3], c1[3];
    ph_cell(lo, c0);
    ph_cell(hi, c1);
    V3 E_ = V(0, 0, 0);
    for (int z = c0[2]; z <= c1[2]; z++) for (int y = c0[1]; y <= c1[1]; y++) for (int x = c0[0]; x <= c1[0]; x++) {
        unsigned b = ph_hash(x, y, z);
        for (int i = PSTART[b]; i < PSTART[b + 1]; i++) {
            const Photon *q = &PH[i];
            int cc[3];
            ph_cell(q->p, cc);
            if (cc[0] != x || cc[1] != y || cc[2] != z) continue;            // another cell in the same bucket
            V3 dv = V(q->p[0] - P.x, q->p[1] - P.y, q->p[2] - P.z);
            float d2 = dot(dv, dv);
            if (d2 >= r2_ || fabsf(dot(dv, n)) > 0.3f * r) continue;         // outside the flat disc
            if (q->n[0] * n.x + q->n[1] * n.y + q->n[2] * n.z < 0.6f * 127) continue;    // another facing
            E_ = add(E_, mul(V(q->e[0], q->e[1], q->e[2]), 1 - d2 / r2_));
        }
    }
    return mul(E_, 2.0f / (PI * r2_));
}

// tools: the caustic irradiance at p (normal n), or -1 when there is no photon map
void st_caustic_probe(const float *p, const float *n, float *out) {
    if (NPH <= 0) {
        out[0] = out[1] = out[2] = -1;
        return;
    }
    V3 e = caustic_E(V(p[0], p[1], p[2]), V(n[0], n[1], n[2]));
    out[0] = e.x;
    out[1] = e.y;
    out[2] = e.z;
}

// tools: the positions of the first nmax photons (*n: how many were written)
void st_caustic_dump(float *out, int nmax, int *n) {
    int k = NPH < nmax ? NPH : nmax;
    for (int i = 0; i < k; i++) {
        out[i * 3] = PH[i].p[0];
        out[i * 3 + 1] = PH[i].p[1];
        out[i * 3 + 2] = PH[i].p[2];
    }
    *n = k;
}
