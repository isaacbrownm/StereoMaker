// caustics.h - caustics: a photon map of the sun light after glass and mirrors.  Part of stracer.c (a unity build): included in order, never on its own.
// ------------------------------------------------------------------------------------------------------------------
// v27 CAUSTICS.  A caustic-only photon map (Jensen 1996), built for stills: no roulette anywhere, so the only noise is
// the emission pattern, and that is stratified.
//  - emission: every triangle of a caster (glass, polished metal) in copies -K..K of the world gets jittered sun rays
//    in proportion to the area it shows the sun, each carrying SUN_C * that area / n; a ray counts only if nothing
//    stands between its point and the sun (so each bit of sunlight is counted once, at the first thing it meets)
//  - flight: Fresnel splits deterministically (both branches flown while they carry more than 2%), Beer absorption
//    inside, one refraction index per photon for dispersive glass (a continuous rainbow)
//  - stored where it first meets anything that is neither glass nor mirror, within the three middle domains (the
//    light of the picture is the light of the central repeat; its neighbours are needed for the blend across the seam)
//  - read: Epanechnikov disc, radius a few picture pixels at the receiver (wider when seen through optics: the ray
//    footprint again), flat-disc and normal tests against leaks
static inline int caster_kind(const float *M) {
    int type = (int)M[MAT_TYPE];
    if (type == MT_GLASS) return 1;
    if (type == MT_STD && M[MAT_METAL] > 0.5f && M[MAT_ROUGH] <= 0.1f) return 2;
    return 0;
}
static inline void ph_cell(const float *p, int *c) { float k = 0.5f / PH_RCELL; c[0] = (int)floorf(p[0] * k); c[1] = (int)floorf(p[1] * k); c[2] = (int)floorf(p[2] * k); }
static inline unsigned ph_hash(int x, int y, int z) { return ((unsigned)x * 73856093u ^ (unsigned)y * 19349663u ^ (unsigned)z * 83492791u) & (PHN - 1); }
static void ph_store(V3 P, V3 phi, V3 n) {
    #pragma omp critical(photon)
    {
        if (NPH >= PHCAP) { PHCAP = PHCAP ? PHCAP * 2 : 1 << 18; PH = (Photon *)realloc(PH, (size_t)PHCAP * sizeof(Photon)); }
        Photon *q = &PH[NPH++];
        q->p[0] = P.x; q->p[1] = P.y; q->p[2] = P.z; q->e[0] = phi.x; q->e[1] = phi.y; q->e[2] = phi.z;
        q->n[0] = (signed char)(n.x * 127); q->n[1] = (signed char)(n.y * 127); q->n[2] = (signed char)(n.z * 127);
    }
}
static void ph_interact(const Geo *g, V3 d, V3 phi, float cut, float td, int dsp, int depth);
static void ph_fly(V3 o, V3 d, V3 phi, float cut, float td, int dsp, int depth, const float *absorb) {
    if (depth > 12 || lum(phi) < cut) return;
    Hit h; if (!world_trace(o, d, 0, 1e9f, ST_CLOSEST, &h)) return;
    V3 P = add(o, mul(d, h.t));
    if (WATER && P.y > WY) return;
    if (absorb) phi = vm(phi, V(expf(-absorb[0] * h.t), expf(-absorb[1] * h.t), expf(-absorb[2] * h.t)));
    Geo g; hit_geo(h.prim, h.u, h.v, h.copy, P, &g);
    ph_interact(&g, d, phi, cut, td, dsp, depth);
}
static void ph_interact(const Geo *g, V3 d, V3 phi, float cut, float td, int dsp, int depth) {
    const float *M = MAT + (size_t)g->mat * MS; int ck = caster_kind(M);
    V3 P = g->P, N = g->N, Ng = g->Ng; float e = eps_at(P);
    if (ck == 1) {
        int entering = dot(d, Ng) < 0; V3 n = entering ? N : mul(N, -1);
        if (dot(d, n) > -1e-4f) n = entering ? Ng : mul(Ng, -1);
        float ior = M[MAT_IOR] + 0.5f * M[MAT_DISP] * td, eta = entering ? 1.0f / ior : ior;
        float ci = -dot(d, n), k = 1 - eta * eta * (1 - ci * ci);
        float f0 = (1 - ior) / (1 + ior); f0 *= f0;
        float F = k < 0 ? 1.0f : f0 + (1 - f0) * powf(1 - ci, 5);
        if (M[MAT_DISP] > 0) dsp = 1;
        ph_fly(add(P, mul(n, e)), refl(d, n), mul(phi, F), cut, td, dsp, depth + 1, entering ? 0 : M + MAT_ABSORB);
        if (k >= 0) ph_fly(add(P, mul(n, -e)), nrm(add(mul(d, eta), mul(n, eta * ci - sqrtf(k)))), mul(phi, 1 - F), cut, td, dsp, depth + 1, entering ? M + MAT_ABSORB : 0);
        return;
    }
    if (ck == 2) {
        V3 n = dot(d, Ng) < 0 ? N : mul(N, -1);
        if (dot(d, n) > -1e-4f) n = dot(d, Ng) < 0 ? Ng : mul(Ng, -1);
        ph_fly(add(P, mul(n, e)), refl(d, n), vm(phi, slot3(M, MAT_ALB)), cut, td, dsp, depth + 1, 0);
        return;
    }
    if (depth == 0 || (int)M[MAT_TYPE] != MT_STD) return;                       // emitters and floor mirrors keep nothing
    if (fabsf(copyc(P)) > 1.6f) return;
    if (dsp) phi = vm(phi, V(4 * maxf(0, -td), 2 * (1 - fabsf(td)), 4 * maxf(0, td)));      // red .. green .. blue, each averaging 1
    ph_store(P, phi, dot(d, Ng) < 0 ? Ng : mul(Ng, -1));
}
static void ph_emit(int prim, int k, V3 a, V3 e1, V3 e2, float hk, V3 st_, V3 sb_) {
    V3 ng = cross(e1, e2); float a2 = len(ng); if (a2 < 1e-12f) return;
    ng = mul(ng, 1.0f / a2);
    float Ap = 0.5f * a2 * fabsf(dot(ng, SUN_D)); if (Ap <= 0) return;
    V3 cen = add(a, mul(add(e1, e2), 1.0f / 3));
    float h = hk * (D + maxf(cen.z, 0)) / D;
    int n = (int)ceilf(Ap / (h * h)); if (n > 20000) n = 20000;
    Rng rng = {hash32((uint32_t)prim * 2654435761u ^ (uint32_t)(k + 64) * 0x9e3779b1u)};
    float o1 = rnd(&rng), o2 = rnd(&rng), o3 = rnd(&rng);
    V3 flux = mul(SUN_C, Ap / n); float cut = 0.02f * lum(flux);
    for (int i = 0; i < n; i++) {
        float u, v; r2(i, o1, o2, &u, &v); if (u + v > 1) { u = 1 - u; v = 1 - v; }
        V3 P = add(a, add(mul(e1, u), mul(e2, v)));
        float q = SUN_TAN * sqrtf(rnd(&rng)), ph = 2 * PI * rnd(&rng);
        V3 L = nrm(add(SUN_D, add(mul(st_, q * cosf(ph)), mul(sb_, q * sinf(ph)))));
        float e = eps_at(P), sg = dot(ng, L) > 0 ? 1.0f : -1.0f;
        Hit hh; if (world_trace(add(P, mul(ng, e * sg)), L, 0, 1e9f, ST_CLOSEST, &hh)) continue;       // something nearer the sun: not the first thing met
        float td = 2 * (i * 0.7548777f + o3 - floorf(i * 0.7548777f + o3)) - 1;
        Geo g; hit_geo(prim, u, v, k, P, &g);
        ph_interact(&g, mul(L, -1), flux, cut, td, 0, 0);
    }
}
void st_caustics(int on, float rpx, float kdisc, int copies) {
    NPH = 0; free(PSTART); PSTART = 0;
    if (!on || WARP || lum(SUN_C) <= 0) return;
    PH_RPX = rpx > 0 ? rpx : 2.5f;
    float hk = PH_RPX * sqrtf(PI / (kdisc > 0 ? kdisc : 150.0f));     // ray spacing, in picture pixels at the caster
    V3 st_, sb_; basis(SUN_D, &st_, &sb_);
    #pragma omp parallel for schedule(dynamic, 64)
    for (int p = 0; p < NTRI; p++) {
        if (!caster_kind(MAT + (size_t)TM[p] * MS)) continue;
        const float *T = TV + (size_t)p * 9;
        for (int k = -copies; k <= copies; k++)
            ph_emit(p, k, shear(V(T[0], T[1], T[2]), (float)k), V(T[3] + k * A * T[5], T[4], T[5]), V(T[6] + k * A * T[8], T[7], T[8]), hk, st_, sb_);
    }
    if (NPH == 0) return;
    double fs = 0; for (int i = 0; i < NPH; i++) fs += (D + fmaxf(PH[i].p[2], 0)) / D;
    PH_RCELL = PH_RPX * (float)(fs / NPH) * 1.5f;
    PHN = 1; while (PHN < (unsigned)NPH) PHN <<= 1;
    PSTART = (int *)calloc((size_t)PHN + 1, sizeof(int));
    unsigned *hb = (unsigned *)malloc((size_t)NPH * sizeof(unsigned));
    for (int i = 0; i < NPH; i++) { int c[3]; ph_cell(PH[i].p, c); hb[i] = ph_hash(c[0], c[1], c[2]); PSTART[hb[i] + 1]++; }
    for (unsigned b = 0; b < PHN; b++) PSTART[b + 1] += PSTART[b];
    Photon *srt = (Photon *)malloc((size_t)NPH * sizeof(Photon)); int *fill = (int *)calloc(PHN, sizeof(int));
    for (int i = 0; i < NPH; i++) srt[PSTART[hb[i]] + fill[hb[i]]++] = PH[i];
    free(PH); PH = srt; PHCAP = NPH; free(fill); free(hb);
    fprintf(stderr, "caustics: %d photons kept, gather radius %.1f units\n", NPH, PH_RCELL);
    if (getenv("CAUSTIC_DEBUG")) {
        float lo[3] = {1e30f, 1e30f, 1e30f}, hi[3] = {-1e30f, -1e30f, -1e30f}; double es = 0, ny = 0;
        for (int i = 0; i < NPH; i++) { for (int j = 0; j < 3; j++) { lo[j] = fminf(lo[j], PH[i].p[j]); hi[j] = fmaxf(hi[j], PH[i].p[j]); } es += PH[i].e[1]; ny += PH[i].n[1]; }
        fprintf(stderr, "  box x %.0f..%.0f  y %.0f..%.0f  z %.0f..%.0f   mean flux %.3g  mean ny %.1f  SUN_C %.2f %.2f %.2f  SUN_D %.2f %.2f %.2f  WY %.0f D %.0f A %.3f\n",
                lo[0], hi[0], lo[1], hi[1], lo[2], hi[2], es / NPH, ny / NPH, SUN_C.x, SUN_C.y, SUN_C.z, SUN_D.x, SUN_D.y, SUN_D.z, WY, D, A);
        int hist[8] = {0}; for (int i = 0; i < NPH; i++) { int b = (int)((PH[i].p[1] - lo[1]) / (hi[1] - lo[1] + 1e-6f) * 8); hist[b < 0 ? 0 : b > 7 ? 7 : b]++; }
        fprintf(stderr, "  y histogram: %d %d %d %d %d %d %d %d\n", hist[0], hist[1], hist[2], hist[3], hist[4], hist[5], hist[6], hist[7]);
    }
}
void st_caustic_probe(const float *p, const float *n, float *out);
static V3 caustic_E(V3 P, V3 n) {
    float c = copyc(P); if (fabsf(c) > 1.5f) P = shear(P, -roundf(c));
    float r = clampf(PH_RPX * foot_px(P), 0.5f * PH_RCELL, PH_RCELL), r2_ = r * r;
    float lo[3] = {P.x - r, P.y - r, P.z - r}, hi[3] = {P.x + r, P.y + r, P.z + r}; int c0[3], c1[3];
    ph_cell(lo, c0); ph_cell(hi, c1);
    V3 E_ = V(0, 0, 0);
    for (int z = c0[2]; z <= c1[2]; z++) for (int y = c0[1]; y <= c1[1]; y++) for (int x = c0[0]; x <= c1[0]; x++) {
        unsigned b = ph_hash(x, y, z);
        for (int i = PSTART[b]; i < PSTART[b + 1]; i++) {
            const Photon *q = &PH[i]; int cc[3]; ph_cell(q->p, cc);
            if (cc[0] != x || cc[1] != y || cc[2] != z) continue;
            V3 dv = V(q->p[0] - P.x, q->p[1] - P.y, q->p[2] - P.z); float d2 = dot(dv, dv);
            if (d2 >= r2_ || fabsf(dot(dv, n)) > 0.3f * r) continue;
            if (q->n[0] * n.x + q->n[1] * n.y + q->n[2] * n.z < 0.6f * 127) continue;
            E_ = add(E_, mul(V(q->e[0], q->e[1], q->e[2]), 1 - d2 / r2_));
        }
    }
    return mul(E_, 2.0f / (PI * r2_));
}
void st_caustic_probe(const float *p, const float *n, float *out) {
    if (NPH <= 0) { out[0] = out[1] = out[2] = -1; return; }
    V3 e = caustic_E(V(p[0], p[1], p[2]), V(n[0], n[1], n[2])); out[0] = e.x; out[1] = e.y; out[2] = e.z;
}
void st_caustic_dump(float *out, int nmax, int *n) { int k = NPH < nmax ? NPH : nmax; for (int i = 0; i < k; i++) { out[i * 3] = PH[i].p[0]; out[i * 3 + 1] = PH[i].p[1]; out[i * 3 + 2] = PH[i].p[2]; } *n = k; }
