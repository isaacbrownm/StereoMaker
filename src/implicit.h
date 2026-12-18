// implicit.h - implicit surfaces: signed distance fields traced in the sheared world.
//
// An implicit object is a signed distance function (SDF) of the canonical point, written as a small tree of nodes
// (primitives, booleans, transforms, displacement, fractals).  It rides in the sphere tree as its bounding sphere
// flagged ST_F_IMPL; sheartrace.h hands every copy's canonical ray (o + t d, d NOT unit length) to impl_hit(), which
// sphere-traces it with the exact step dt = f / |d| (the shear is linear, so the canonical ray is straight and t keeps
// its meaning).  Three rules make it a stereogram primitive rather than a raymarcher bolted on:
//   1. DEPTH-LOCKED PRECISION.  The hit tolerance is a fixed share of one picture pixel AT THE POINT'S DEPTH
//      (eps = IMP_PREC (D + z) / D), a function of the canonical point alone.  Twins in neighbouring repeats are
//      reached by rays of different directions; with a tolerance in t they would stop on different iso-levels of a
//      fractal and its fine relief would shimmer in disparity.  With it, both eyes stop on the same surface.
//   2. RELIEF SIZED IN PICTURE PIXELS, SHAPED AS BUILT (IM_DISP; sdf.relief).  Feature size is given in picture pixels
//      and converted ONCE per object at its depth ((D + z) / D world units per pixel), so the noise is isotropic and
//      locked to the object; its depth is a share of the feature size, i.e. true geometry.  Its disparity is then
//      what such a surface really gives: depth * size_px * E / (D + z) px.  (Measured: asking for a fixed
//      DISPARITY instead builds spikes - at 2.5 D one pixel of separation is 18 pixels of world depth - and rings
//      around the line of sight where the scale follows z.)  Bump maps only shade and look painted on; relief moves
//      the separation.  (Vision: bumps read at 0.3-1 c/deg, 1-10 arcmin; disparity gradient < ~1.2.)
//   3. THE NORMAL TRAVELS WITH THE HIT.  The gradient (tetrahedron taps, iq) is taken at the hit with the same
//      depth-locked step and packed into the hit's u, v (octahedral), so every consumer of a sample's normal - light
//      reuse between twins, edge tests, the denoiser - gets it without evaluating the field again.
// Distance estimators ported: Mandelbulb (iq), Mandelbox (Syntopia / Lowe, Knighty's +1 bound), Sierpinski KIFS
// (Syntopia), Menger (iq), Apollonian (iq), quaternion Julia; smooth booleans (iq); worley cells.

enum {
    IM_SPHERE = 1, IM_BOX, IM_TORUS, IM_CYL, IM_CAPSULE, IM_PLANE, IM_ELLIPSOID, IM_CONE,
    IM_UNION = 20, IM_SUB, IM_INTER, IM_SUNION, IM_SSUB, IM_SINTER,
    IM_XFORM = 40, IM_ROUND, IM_SHELL, IM_TWIST, IM_ELONG, IM_WRAP, IM_REPX, IM_SSPACE,
    IM_DISP = 60, IM_DISPP,
    IM_MBULB = 80, IM_MBOX, IM_KIFS, IM_MENGER, IM_APOLLO, IM_JULIA
};
#define IMPN 16                      // floats per node: op, child a, child b, 13 parameters
typedef struct {
    int off;                         // first node of its program in IMPP
    float kstep;                     // global step factor (<= 1) for fields that are not exact distances
    float prec;                      // hit tolerance, picture pixels at the point's depth
    float colA[3], colB[3];          // albedo multipliers at trap 0 and trap 1
    float tgam;                      // trap contrast
    int mn[2], mp[2]; float mr[2];   // MORPH: node, parameter and change per copy (node -1: none)
} ImpObj;
static int NIMP; static ImpObj *IMPO; static float *IMPP;    // the objects, and their programs (IMPN floats a node)
static int *SPHI, NSPHI;             // per sphere (NSPHI of them), its implicit object (-1: none)
static long IMP_STEPS, IMP_CALLS;    // march statistics (st_implicit_stats), added to from every thread
// stereo space: the march's ray direction (when IMP_DIRL), and |J d| / L, how much the field moves along it
static __thread int IMP_DIRL; static __thread V3 IMP_DIR; static __thread float IMP_JD;
// MORPH: the field of copy n has parameter mp of node mn changed by n * mr (two channels).  Set per evaluation.
static __thread int IM_MN0 = -1, IM_MN1 = -1, IM_MP0, IM_MP1; static __thread float IM_MD0, IM_MD1;

static inline void imp_morph(int k, int copy) {
    const ImpObj *ob = &IMPO[k];
    IM_MN0 = ob->mn[0]; IM_MP0 = ob->mp[0]; IM_MD0 = ob->mr[0] * (float)copy;
    IM_MN1 = ob->mn[1]; IM_MP1 = ob->mp[1]; IM_MD1 = ob->mr[1] * (float)copy;
}

static inline int imp_morphs(int k) { return k >= 0 && IMPO[k].mn[0] >= 0; }

static inline float imp_eps(float z, float prec) { return prec * (D + maxf(z, -0.9f * D)) / D; }

// worley F1 / F2 (distances to the nearest and second-nearest feature point) in unit cells; px > 0: periodic in x
// with period px cells (the cell index is wrapped before hashing, so a wrapped band's relief tiles exactly)
static void worley(V3 p, float *f1, float *f2, int px) {
    V3 c = V(floorf(p.x), floorf(p.y), floorf(p.z)); float d1 = 9, d2 = 9;
    for (int k = -1; k <= 1; k++) for (int j = -1; j <= 1; j++) for (int i = -1; i <= 1; i++) {
        V3 q = V(c.x + i, c.y + j, c.z + k);
        int hx = px > 0 ? wrapi((int)q.x, px) : (int)q.x;
        uint32_t h = hash32(cell_key(hx, (int)q.y, (int)q.z));
        V3 jit = V(0.1f + 0.8f * (h & 1023) / 1023.0f, 0.1f + 0.8f * ((h >> 10) & 1023) / 1023.0f,
                   0.1f + 0.8f * ((h >> 20) & 1023) / 1023.0f);
        V3 dd = sub(add(q, jit), p); float d = dot(dd, dd);
        if (d < d1) { d2 = d1; d1 = d; } else if (d < d2) d2 = d;
    }
    *f1 = sqrtf(d1); *f2 = sqrtf(d2);
}

static inline float rnoise(V3 q, int px) { return px > 0 ? noise3p(q.x, q.y, q.z, px) : noise3(q); }

// relief height in [-1, 1] (1: crest) at noise coordinate q; px > 0: periodic in x with period px (integer).
// kind: 0 bumps (fbm), 1 ridges, 2 cells (cobbles, scales), 3 grain (velvet, sand), 4 fibres (stretched along y:
// fur, bark, wood), 5 pits (craters, pores).  Every kind has a finite slope (RELIEF_LIP) so the march never
// overshoots (a flat-topped dome gives target rings; a sqrt grain has an infinite slope at 0).
static const float RELIEF_LIP[6] = {8.0f, 10.0f, 10.0f, 8.0f, 6.0f, 8.5f};   // measured max slopes, +5%
static float relief_h(V3 q, int kind, int oct, int px) {
    if (oct < 1) oct = 1;
    if (kind == 2) {                                         // rounded cobbles: a parabolic dome per cell
        float f1, f2; worley(q, &f1, &f2, px);
        float e = minf((f2 - f1) / 0.9f, 1.0f);               // 0 on the crevice; slope <= 2 / 0.9
        float h = -1 + 2 * (1 - (1 - e) * (1 - e));           // a dome rising from the crevice, flat (C1) on top
        if (oct > 1) h += 0.12f * rnoise(mul(q, 4.0f), px * 4);
        return clampf(h, -1, 1);
    }
    if (kind == 5) {
        float f1, f2; worley(q, &f1, &f2, px);
        float pit = -1 + 2 * sstep(0.08f, 0.5f, f1);
        if (oct > 1) pit += 0.2f * rnoise(mul(q, 3.0f), px * 3);
        return clampf(pit, -1, 1);
    }
    if (kind == 4) q = V(q.x, q.y * 0.1125f, q.z);        // fibres: stretched along y (x stays whole for tiling)
    int pp = px;
    float s = 0, a = 1, n = 0;
    for (int i = 0; i < oct; i++) {
        float v = rnoise(q, pp);
        if (kind == 1) v = 1 - 4 * fabsf(v);                // ridges
        else if (kind == 3 || kind == 4) v = v * (2 - fabsf(v));    // sharper grain, finite slope
        s += a * v; n += a; a *= 0.5f;
        if (pp > 0) { q = mul(q, 2.0f); pp *= 2; } else q = mul(q, 2.03f);
    }
    return clampf(s / n * (kind == 1 ? 1.0f : kind == 0 ? 3.0f : 1.6f), -1, 1);
}

// rotate in the plane (a, b) by angle w
static inline void rot2(float *a, float *b, float w) {
    float c = cosf(w), s = sinf(w), x = *a, y = *b;
    *a = c * x - s * y;
    *b = s * x + c * y;
}

static inline float smin(float a, float b, float k) {
    float h = clampf(0.5f + 0.5f * (b - a) / k, 0, 1);
    return b + (a - b) * h - k * h * (1 - h);
}

static inline float smax(float a, float b, float k) { return -smin(-a, -b, k); }

// the field of node n at canonical point p; tr: if not 0, receives the node's trap (colour coordinate)
static float ie(const float *P, int n, V3 p, float *tr) {
    const float *N = P + (size_t)n * IMPN, *q = N + 3;
    int op = (int)N[0], ca = (int)N[1], cb = (int)N[2];
    float qm[13];
    if (n == IM_MN0 || n == IM_MN1) {                       // morph: this node's parameters differ in this copy
        for (int i = 0; i < 13; i++) qm[i] = q[i];
        if (n == IM_MN0) qm[IM_MP0] += IM_MD0;
        if (n == IM_MN1) qm[IM_MP1] += IM_MD1;
        q = qm;
    }
    switch (op) {
    case IM_SPHERE: if (tr) *tr = 0.5f; return len(p) - q[0];
    case IM_BOX: {
        V3 d = V(fabsf(p.x) - q[0] + q[3], fabsf(p.y) - q[1] + q[3], fabsf(p.z) - q[2] + q[3]);
        if (tr) *tr = 0.5f;
        return len(V(maxf(d.x, 0), maxf(d.y, 0), maxf(d.z, 0))) + minf(maxf(d.x, maxf(d.y, d.z)), 0) - q[3];
    }
    case IM_TORUS: {
        float a = sqrtf(p.x * p.x + p.z * p.z) - q[0];
        if (tr) *tr = 0.5f;
        return sqrtf(a * a + p.y * p.y) - q[1];
    }
    case IM_CYL: {
        float dx = sqrtf(p.x * p.x + p.z * p.z) - q[0] + q[2], dy = fabsf(p.y) - q[1] + q[2];
        if (tr) *tr = 0.5f;
        return minf(maxf(dx, dy), 0) + sqrtf(maxf(dx, 0) * maxf(dx, 0) + maxf(dy, 0) * maxf(dy, 0)) - q[2];
    }
    case IM_CAPSULE: {
        V3 a = V(q[0], q[1], q[2]), b = V(q[3], q[4], q[5]), pa = sub(p, a), ba = sub(b, a);
        float h = clampf(dot(pa, ba) / maxf(dot(ba, ba), 1e-12f), 0, 1);
        if (tr) *tr = h;
        return len(sub(pa, mul(ba, h))) - (q[6] + (q[7] - q[6]) * h);       // radius tapers from q6 to q7
    }
    case IM_PLANE: if (tr) *tr = 0.5f; return dot(p, V(q[0], q[1], q[2])) + q[3];
    case IM_ELLIPSOID: {
        float k0 = len(V(p.x / q[0], p.y / q[1], p.z / q[2]));
        float k1 = len(V(p.x / (q[0] * q[0]), p.y / (q[1] * q[1]), p.z / (q[2] * q[2])));
        if (tr) *tr = 0.5f;
        return k1 > 1e-12f ? k0 * (k0 - 1) / k1 : -minf(q[0], minf(q[1], q[2]));
    }
    case IM_CONE: {                                          // capped cone along y: radius q0 at y=-h, q1 at y=+h, h=q2
        float r1 = q[0], r2 = q[1], h = q[2], rr = sqrtf(p.x * p.x + p.z * p.z);
        float k2x = r2 - r1, k2y = 2 * h;
        float cax = rr - minf(rr, p.y < 0 ? r1 : r2), cay = fabsf(p.y) - h;
        float t = clampf(((r2 - rr) * k2x + (h - p.y) * k2y) / (k2x * k2x + k2y * k2y), 0, 1);
        float cbx = rr - r2 + k2x * t, cby = p.y - h + k2y * t;
        float s = (cbx < 0 && cay < 0) ? -1.0f : 1.0f;
        if (tr) *tr = clampf(0.5f + 0.5f * p.y / h, 0, 1);
        return s * sqrtf(minf(cax * cax + cay * cay, cbx * cbx + cby * cby));
    }
    case IM_UNION: case IM_SUNION: {
        float ta = 0, tb = 0, a = ie(P, ca, p, tr ? &ta : 0), b = ie(P, cb, p, tr ? &tb : 0);
        if (op == IM_UNION) { if (tr) *tr = a < b ? ta : tb; return minf(a, b); }
        if (tr) { float h = clampf(0.5f + 0.5f * (b - a) / q[0], 0, 1); *tr = tb + (ta - tb) * h; }
        return smin(a, b, q[0]);
    }
    case IM_SUB: case IM_SSUB: {
        float ta = 0, a = ie(P, ca, p, tr ? &ta : 0), b = ie(P, cb, p, 0);
        if (tr) *tr = ta;
        return op == IM_SUB ? maxf(a, -b) : smax(a, -b, q[0]);
    }
    case IM_INTER: case IM_SINTER: {
        float ta = 0, a = ie(P, ca, p, tr ? &ta : 0), b = ie(P, cb, p, 0);
        if (tr) *tr = ta;
        return op == IM_INTER ? maxf(a, b) : smax(a, b, q[0]);
    }
    case IM_XFORM: {                     // p' = M (p - t); the field scaled by q12 (1 / largest stretch)
        V3 r = sub(p, V(q[9], q[10], q[11]));
        V3 pp = V(q[0] * r.x + q[1] * r.y + q[2] * r.z, q[3] * r.x + q[4] * r.y + q[5] * r.z,
                  q[6] * r.x + q[7] * r.y + q[8] * r.z);
        return ie(P, ca, pp, tr) * q[12];
    }
    case IM_ROUND: return ie(P, ca, p, tr) - q[0];
    case IM_SHELL: return fabsf(ie(P, ca, p, tr)) - q[0];
    case IM_TWIST: { float x = p.x, z = p.z; rot2(&x, &z, q[0] * p.y); return ie(P, ca, V(x, p.y, z), tr) * q[1]; }
    case IM_WRAP: {
        // WRAPPED FIELD: the child is built in BAND coordinates (x across, one repeat = q1 at the reference depth
        // q0) and must tile in x with period q1.  x~ = X q0 / Z is folded by the copy coordinate c = X / (a Z) =
        // x~ / q1, so the field is exactly periodic under the shear T (a world that repeats with the stereogram).
        // The fold's Lipschitz bound is the spectral norm of its Jacobian: rows (q0/Z, 0, -X q0/Z^2), (0,1,0), (0,0,1).
        float z = maxf(p.z, 1e-3f * D), a = q[0] / z, b = p.x * q[0] / (z * z);
        float xt = p.x * a, xf = xt - q[1] * floorf(xt / q[1] + 0.5f);
        float T = a * a + b * b + 1, L = sqrtf(0.5f * (T + sqrtf(maxf(T * T - 4 * a * a, 0))));
        return ie(P, ca, V(xf, p.y, p.z), tr) / maxf(L, 1e-3f);
    }
    case IM_SSPACE: {
        // STEREO SPACE.  The child is built in field coordinates that equal the world at the reference depth q0,
        // but its DEPTH is gained: with rho = D + Z, k = rho_b / rho,
        //     x~ = X k (or, q2 = 1, folded by the copy coordinate: c A Zb),  y~ = Yg + (Y - Yg) k,
        //     z~ = Zb + (Z - Zb) k / gain
        // (Yg = q4: the ground stays the ground, so things standing on it keep standing on it at every depth).
        // It is a projective map about the eye that fixes the plane Z = Zb: the field shows in the picture as built
        // (screen-locked), and a depth step dz~ in it becomes gain times the separation it would have as true shape.
        // Far things - flat in true stereo (1 px of separation is ~100 px of depth at s = 0.93 E) - get real relief.
        // z~ = Zb + rho_b / gain is infinitely far: stereo space reaches the sky.  The step is bounded by the map's
        // Lipschitz constant here, and by its derivative along the ray in impl_hit (the exact sheared-step idea).
        float Zb = q[0], g = q[1], rb = D + Zb, rr = maxf(D + p.z, 1e-3f * D), k = rb / rr, kp = -k / rr;
        float a, b;
        V3 m;
        if (q[2] > 0) {
            float z = maxf(p.z, 1e-3f * D), xt = p.x * Zb / z;
            m.x = xt - q[3] * floorf(xt / q[3] + 0.5f);
            a = Zb / z;
            b = -p.x * Zb / (z * z);
        } else {
            m.x = p.x * k;
            a = k;
            b = p.x * kp;
        }
        m.y = q[4] + (p.y - q[4]) * k;              // q4: the anchor plane y (the ground) stays put
        m.z = Zb + (p.z - Zb) * k / g;
        float c = (p.y - q[4]) * kp, w = k * k / g;
        // spectral norm of J = [[a,0,b],[0,k,c],[0,0,w]]: power iteration on J^T J (4 rounds from (b, c, w) + (1,1,1))
        float v0 = 1 + fabsf(b), v1 = 1 + fabsf(c), v2 = 1 + w, lam = 1;
        for (int it = 0; it < 4; it++) {
            float j0 = a * v0 + b * v2, j1 = k * v1 + c * v2, j2 = w * v2;            // J v
            float t0 = a * j0, t1 = k * j1, t2 = b * j0 + c * j1 + w * j2;           // J^T J v
            float nn = sqrtf(t0 * t0 + t1 * t1 + t2 * t2); lam = nn / maxf(sqrtf(v0 * v0 + v1 * v1 + v2 * v2), 1e-20f);
            v0 = t0 / nn; v1 = t1 / nn; v2 = t2 / nn;
        }
        float L = sqrtf(maxf(lam, 1e-12f)) * 1.02f;
        if (IMP_DIRL) {                                     // the march asks for the bound along its own ray
            V3 dd = IMP_DIR;
            float jx = a * dd.x + b * dd.z, jy = k * dd.y + c * dd.z, jz = w * dd.z;
            IMP_JD = sqrtf(jx * jx + jy * jy + jz * jz) / L;       // <= 1: how much less the field moves along d
        }
        return ie(P, ca, m, tr) / L;
    }
    case IM_REPX: { float xf = p.x - q[0] * floorf(p.x / q[0] + 0.5f); return ie(P, ca, V(xf, p.y, p.z), tr); }
    case IM_ELONG: {
        V3 h = V(q[0], q[1], q[2]);
        V3 r = V(p.x - clampf(p.x, -h.x, h.x), p.y - clampf(p.y, -h.y, h.y), p.z - clampf(p.z, -h.z, h.z));
        return ie(P, ca, r, tr);
    }
    case IM_DISP: case IM_DISPP: {
        // q: 0 amplitude, 1 feature size, 2 octaves, 3 kind, 4..6 seed offset, 7 trap mix (0: child's trap, 1: height),
        //    8 bias (extra inward offset, share of amp), 9 period in x in noise units (0: none; else a whole number)
        // The relief CARVES: crests lie on the base surface and crevices amp below it, so the outline keeps the base
        // shape (a fair A/B against bump shading) and the base field stays a lower bound outside it.
        float tc = 0, f = ie(P, ca, p, tr ? &tc : 0);
        float amp = q[0], size = q[1];
        if (op == IM_DISPP) {                               // (legacy) perceptual units
            float zz = D + maxf(p.z, -0.9f * D);
            amp = q[0] * zz * zz / (E * D); size = q[1] * zz / D;
        }
        int kind = (int)q[3]; if (kind < 0 || kind > 5) kind = 0;
        float L = 1 + 0.5f * amp * RELIEF_LIP[kind] / size;
        if (f > amp * 0.25f + 1e-6f) {                      // outside the carved shell: the base field bounds it
            if (tr) *tr = tc;
            return f;
        }
        V3 nq = V(p.x / size + q[4], p.y / size + q[5], p.z / size + q[6]);
        if (op == IM_DISPP) { float zz = D + maxf(p.z, -0.9f * D); nq.z = D * logf(zz) / q[1] + q[6]; }
        int px = q[9] > 0 ? (int)lroundf(q[9]) : 0;
        float hh = relief_h(nq, kind, (int)q[2], px);
        if (tr) *tr = tc + (clampf(0.5f + 0.5f * hh, 0, 1) - tc) * q[7];
        float fc = (f + amp * (0.5f * (1 - hh) + q[8])) / L;
        return f > 0 ? maxf(f, fc) : fc;                  // both bound the distance outside the base
    }
    case IM_MBULB: {                                         // q0 power, q1 iterations
        V3 w = p; float m = dot(w, w), dz = 1, pw = q[0], trap = 1e9f; int it = (int)q[1];
        for (int i = 0; i < it; i++) {
            float r = sqrtf(m); if (r < 1e-12f) break;
            dz = pw * powf(r, pw - 1) * dz + 1;
            float b = pw * acosf(clampf(w.y / r, -1, 1)), a = pw * atan2f(w.x, w.z), rp = powf(r, pw);
            w = add(p, mul(V(sinf(b) * sinf(a), cosf(b), sinf(b) * cosf(a)), rp));
            trap = minf(trap, dot(w, w)); m = dot(w, w);
            if (m > 256) break;
        }
        if (tr) *tr = clampf(sqrtf(trap), 0, 1);
        return 0.25f * logf(maxf(m, 1e-12f)) * sqrtf(m) / dz;
    }
    case IM_MBOX: {                      // q0 scale, q1 min radius^2, q2 fixed radius^2, q3 iterations
        V3 z = p; float dr = 1, sc = q[0], mr2 = q[1], fr2 = q[2], trap = 1e9f; int it = (int)q[3];
        for (int i = 0; i < it; i++) {
            z = V(clampf(z.x, -1, 1) * 2 - z.x, clampf(z.y, -1, 1) * 2 - z.y, clampf(z.z, -1, 1) * 2 - z.z);
            float r2 = dot(z, z);
            if (r2 < mr2) { float k = fr2 / mr2; z = mul(z, k); dr *= k; }
            else if (r2 < fr2) { float k = fr2 / r2; z = mul(z, k); dr *= k; }
            z = add(mul(z, sc), p); dr = dr * fabsf(sc) + 1;
            trap = minf(trap, r2);
        }
        if (tr) *tr = clampf(sqrtf(trap) * 0.6f, 0, 1);
        return len(z) / fabsf(dr);
    }
    case IM_KIFS: {                                          // Sierpinski tetrahedron: q0 scale, q1 iterations
        V3 z = p; float sc = q[0], trap = 1e9f; int it = (int)q[1];
        for (int i = 0; i < it; i++) {
            if (z.x + z.y < 0) { float t = -z.y; z.y = -z.x; z.x = t; }
            if (z.x + z.z < 0) { float t = -z.z; z.z = -z.x; z.x = t; }
            if (z.y + z.z < 0) { float t = -z.z; z.z = -z.y; z.y = t; }
            z = sub(mul(z, sc), mul(V(1, 1, 1), sc - 1));
            trap = minf(trap, dot(z, z));
        }
        if (tr) *tr = clampf(sqrtf(trap) * 0.35f, 0, 1);
        return (len(z) - 1.5f) * powf(sc, -(float)it);
    }
    case IM_MENGER: {                                        // q0 iterations; the cube [-1, 1]^3
        V3 a0 = V(fabsf(p.x) - 1, fabsf(p.y) - 1, fabsf(p.z) - 1);
        float d = len(V(maxf(a0.x, 0), maxf(a0.y, 0), maxf(a0.z, 0))) + minf(maxf(a0.x, maxf(a0.y, a0.z)), 0);
        float s = 1, trap = 0; int it = (int)q[0];
        for (int m = 0; m < it; m++) {
            V3 a = V(fmodf(p.x * s + 300, 2) - 1, fmodf(p.y * s + 300, 2) - 1, fmodf(p.z * s + 300, 2) - 1);
            s *= 3;
            V3 r = V(fabsf(1 - 3 * fabsf(a.x)), fabsf(1 - 3 * fabsf(a.y)), fabsf(1 - 3 * fabsf(a.z)));
            float da = maxf(r.x, r.y), db = maxf(r.y, r.z), dc = maxf(r.z, r.x);
            float c = (minf(da, minf(db, dc)) - 1) / s;
            if (c > d) { d = c; trap = (float)(m + 1) / it; }
        }
        if (tr) *tr = trap;
        return d;
    }
    case IM_APOLLO: {                                        // q0 s (1.0-1.3), q1 iterations: period 2 in every axis
        V3 w = p; float sc = 1, s = q[0]; int it = (int)q[1];
        for (int i = 0; i < it; i++) {
            w = V(-1 + 2 * (0.5f * w.x + 0.5f - floorf(0.5f * w.x + 0.5f)),
                  -1 + 2 * (0.5f * w.y + 0.5f - floorf(0.5f * w.y + 0.5f)),
                  -1 + 2 * (0.5f * w.z + 0.5f - floorf(0.5f * w.z + 0.5f)));
            float r2 = maxf(dot(w, w), 1e-9f), k = s / r2; w = mul(w, k); sc *= k;
        }
        if (tr) *tr = clampf(logf(sc) * 0.12f, 0, 1);
        return 0.25f * fabsf(w.y) / sc;
    }
    case IM_JULIA: {                     // quaternion Julia, c = q0..q3, q4 iterations (slice w = 0)
        float zx = p.x, zy = p.y, zz = p.z, zw = 0, dx = 1, dy = 0, dzz = 0, dw = 0, trap = 1e9f; int it = (int)q[4];
        for (int i = 0; i < it; i++) {
            // dz = 2 z dz ; z = z^2 + c (quaternions)
            float ndx = 2 * (zx * dx - zy * dy - zz * dzz - zw * dw), ndy = 2 * (zx * dy + zy * dx);
            float ndz = 2 * (zx * dzz + zz * dx), ndw = 2 * (zx * dw + zw * dx);
            dx = ndx; dy = ndy; dzz = ndz; dw = ndw;
            float nx = zx * zx - zy * zy - zz * zz - zw * zw + q[0], ny = 2 * zx * zy + q[1];
            float nz = 2 * zx * zz + q[2], nw = 2 * zx * zw + q[3];
            zx = nx; zy = ny; zz = nz; zw = nw;
            float m2 = zx * zx + zy * zy + zz * zz + zw * zw; trap = minf(trap, m2);
            if (m2 > 256) break;
        }
        float r = sqrtf(zx * zx + zy * zy + zz * zz + zw * zw), dr = sqrtf(dx * dx + dy * dy + dzz * dzz + dw * dw);
        if (tr) *tr = clampf(sqrtf(trap), 0, 1);
        return 0.5f * r * logf(maxf(r, 1e-9f)) / maxf(dr, 1e-9f);
    }
    }
    if (tr) *tr = 0.5f;
    return 1e9f;
}

// octahedral normal encoding (into a hit's u, v)
static inline void oct_enc(V3 n, float *u, float *v) {
    float s = fabsf(n.x) + fabsf(n.y) + fabsf(n.z); float x = n.x / s, y = n.y / s;
    if (n.z < 0) {
        float ox = (1 - fabsf(y)) * (x >= 0 ? 1 : -1), oy = (1 - fabsf(x)) * (y >= 0 ? 1 : -1);
        x = ox;
        y = oy;
    }
    *u = x; *v = y;
}

static inline V3 oct_dec(float u, float v) {
    V3 n = V(u, v, 1 - fabsf(u) - fabsf(v));
    if (n.z < 0) {
        float ox = (1 - fabsf(v)) * (u >= 0 ? 1 : -1), oy = (1 - fabsf(u)) * (v >= 0 ? 1 : -1);
        n.x = ox;
        n.y = oy;
    }
    return nrm(n);
}

// the implicit object a primitive bounds (-1: none); a table made for another set of spheres serves none
static inline int imp_of(int prim) {
    return (NSPHI == NSPH && prim >= NTRI && prim < NPRIM) ? SPHI[prim - NTRI] : -1;
}
static V3 imp_normal(int k, V3 p) {
    const float *P = IMPP + IMPO[k].off; float h = imp_eps(p.z, IMPO[k].prec);
    float a = ie(P, 0, V(p.x + h, p.y - h, p.z - h), 0), b = ie(P, 0, V(p.x - h, p.y - h, p.z + h), 0);
    float c = ie(P, 0, V(p.x - h, p.y + h, p.z - h), 0), d = ie(P, 0, V(p.x + h, p.y + h, p.z + h), 0);
    return nrm(V(a - b - c + d, -a - b + c + d, -a + b - c + d));
}

// the sheartrace callback: first hit of implicit object (sphere prim) in (tmin, tmax) along canonical o + t d
static int impl_hit(void *user, int prim, const float o[3], const float d[3], float tmin, float tmax, int mode,
                    float *t, float *u, float *v) {
    (void)user; (void)mode;
    int j = prim - NTRI, k = imp_of(prim); if (k < 0) return 0;
    const ImpObj *ob = &IMPO[k]; const float *P = IMPP + ob->off;
    if (ob->mn[0] >= 0) imp_morph(k, st_current_copy() + VOFF); else IM_MN0 = IM_MN1 = -1;
    V3 O = V(o[0], o[1], o[2]), Dv = V(d[0], d[1], d[2]), C = V(SPH[j * 4], SPH[j * 4 + 1], SPH[j * 4 + 2]);
    float R = SPH[j * 4 + 3];
    float a = dot(Dv, Dv), dl = sqrtf(a); V3 oc = sub(O, C);
    float b = dot(oc, Dv), c = dot(oc, oc) - R * R, disc = b * b - a * c;
    if (disc < 0) return 0;
    float sq = sqrtf(disc), t0 = maxf((-b - sq) / a, tmin), t1 = minf((-b + sq) / a, tmax);
    if (t0 >= t1) return 0;
    float tt = t0, ks = ob->kstep / dl;
    int dirl = (int)P[0] == IM_SSPACE;          // stereo space at the root: step by the bound along the ray
    IMP_DIRL = dirl; if (dirl) IMP_DIR = mul(Dv, 1.0f / dl);
    IMP_JD = 1;
    V3 q = add(O, mul(Dv, tt)); float f = ie(P, 0, q, 0), e = imp_eps(q.z, ob->prec);
    int steps = 0;
    if (f < 2 * e && f > -e) {
        // the ray starts on the surface (a shadow or bounce ray leaving it): walk out before looking for a hit.  A ray
        // that goes INTO the surface finds the field falling below -e at once: that is its hit.
        for (int i = 0; i < 24 && f < 2 * e; i++) {
            tt += maxf(fabsf(f), e) / dl; steps++;
            if (tt >= t1) { IMP_DIRL = 0; return 0; }
            q = add(O, mul(Dv, tt)); f = ie(P, 0, q, 0); e = imp_eps(q.z, ob->prec);
            if (f < -e) break;
        }
    }
    int hit = 0;
    for (int i = 0; i < 700; i++, steps++) {
        if (f < e) { hit = 1; break; }
        if (dirl && IMP_JD < 1) tt += maxf(f, minf(0.7f * f / maxf(IMP_JD, 1e-4f), 0.12f * (D + maxf(q.z, 0)))) * ks;
        else tt += f * ks;
        if (tt >= t1) break;
        q = add(O, mul(Dv, tt)); f = ie(P, 0, q, 0); e = imp_eps(q.z, ob->prec);
    }
    if (!hit && f < 4 * e && tt < t1) hit = 1;               // a grazing ray that ran out of steps on the surface
    __atomic_fetch_add(&IMP_STEPS, steps, __ATOMIC_RELAXED);
    __atomic_fetch_add(&IMP_CALLS, 1, __ATOMIC_RELAXED);
    IMP_DIRL = 0;
    if (!hit) return 0;
    *t = tt;
    oct_enc(imp_normal(k, q), u, v);
    return 1;
}

// the trap (colour coordinate) at canonical point p
static float imp_trap(int k, V3 p, int copy) {
    if (IMPO[k].mn[0] >= 0) imp_morph(k, copy); else IM_MN0 = IM_MN1 = -1;
    float tr = 0.5f; ie(IMPP + IMPO[k].off, 0, p, &tr); return clampf(tr, 0, 1);
}

static int rh_sph_hit(void *user, int prim, const float o[3], const float d[3], float tmin, float tmax, int mode,
                      float *t, float *u, float *v);       // round.h: spheres seen through a stereo homology

// Both worlds (modelled and visible) trace the implicit surfaces.  The table survives a new st_geometry with the same
// spheres; with other spheres it serves none until st_implicits sends one for them.  A visible world with spheres
// under a homology meets them (and the implicit surfaces they bound) through rh_sph_hit.
static void implicit_attach(void) {
    st_implicit_fn f = NIMP > 0 && NSPHI == NSPH ? impl_hit : 0;
    if (SCN) st_set_implicit(SCN, f, 0);
    if (SCNV) st_set_implicit(SCNV, RH_SPH ? rh_sph_hit : f, 0);
}
// whether the program from node off (child indices counted from it) stays within its np nodes, so a mistake in it
// is refused instead of read past the end
static int program_ok(const float *prog, int np, int off, int node, int depth) {
    if (off < 0 || off + node >= np || depth > 64) return 0;
    const float *N = prog + (size_t)(off + node) * IMPN;
    int op = (int)N[0];
    if (op >= IM_UNION && op <= IM_SINTER)
        return (int)N[1] > node && (int)N[2] > node && program_ok(prog, np, off, (int)N[1], depth + 1) &&
               program_ok(prog, np, off, (int)N[2], depth + 1);
    if (op >= IM_XFORM && op < IM_MBULB) return (int)N[1] > node && program_ok(prog, np, off, (int)N[1], depth + 1);
    return 1;
}

// API: n objects (16 floats each: off, kstep, prec, colA[3], colB[3], tgam, then two morphs of three floats: node + 1
// (0: none), parameter (0..12), change per copy), np nodes of program, sphi: per sphere (NSPH), its implicit object
// or -1 (0: none).  An object whose program reaches outside its nodes is left out (its sphere is drawn plain) and said
// on stderr.  Call after st_geometry.
void st_implicits(int n, const float *objs, int np, const float *prog, const int *sphi) {
    free(IMPO); free(IMPP); free(SPHI); IMPO = 0; IMPP = 0; SPHI = 0; NIMP = n;
    RD_STALE = 1;
    NSPHI = 0;
    if (n <= 0) { implicit_attach(); return; }
    IMPO = calloc((size_t)n, sizeof(ImpObj));
    for (int i = 0; i < n; i++) {
        const float *q = objs + i * 16; ImpObj *ob = &IMPO[i];
        ob->off = (int)q[0] * IMPN; ob->kstep = q[1] > 0 ? q[1] : 1; ob->prec = q[2] > 0 ? q[2] : 0.15f;
        for (int c = 0; c < 3; c++) { ob->colA[c] = q[3 + c]; ob->colB[c] = q[6 + c]; }
        ob->tgam = q[9] > 0 ? q[9] : 1;
        for (int c = 0; c < 2; c++) {
            ob->mn[c] = q[10 + 3 * c] > 0 ? (int)q[10 + 3 * c] - 1 : -1;
            ob->mp[c] = (int)q[11 + 3 * c];
            ob->mr[c] = q[12 + 3 * c];
            if (ob->mp[c] < 0 || ob->mp[c] >= 13) ob->mn[c] = -1;      // a parameter a node does not have
        }
        if (ob->mn[0] < 0 && ob->mn[1] >= 0) {     // a single morph sits in channel 0
            ob->mn[0] = ob->mn[1];
            ob->mp[0] = ob->mp[1];
            ob->mr[0] = ob->mr[1];
            ob->mn[1] = -1;
        }
    }
    IMPP = malloc(sizeof(float) * IMPN * (size_t)np); memcpy(IMPP, prog, sizeof(float) * IMPN * (size_t)np);
    SPHI = malloc(sizeof(int) * (size_t)(NSPH + 1)); NSPHI = NSPH;
    for (int j = 0; j < NSPH; j++) {
        int k = sphi ? sphi[j] : -1;
        if (k >= n) k = -1;
        if (k >= 0 && !program_ok(prog, np, IMPO[k].off / IMPN, 0, 0)) {
            fprintf(stderr, "st_implicits: object %d's program reaches outside its %d nodes: left out\n", k, np);
            k = -1;
        }
        SPHI[j] = k;
    }
    implicit_attach();
}

// tools: the march's call and step counts since the last call (then reset)
void st_implicit_stats(double *out) {
    out[0] = (double)IMP_CALLS;
    out[1] = (double)IMP_STEPS;
    IMP_CALLS = 0;
    IMP_STEPS = 0;
}

// tools: a compiled program that is not uploaded, at a list of canonical points (tight bounds before the build)
void st_field_eval(const float *prog, int n, const float *pts, float *out) {
    IM_MN0 = IM_MN1 = -1;
    for (int i = 0; i < n; i++) out[i] = ie(prog, 0, V(pts[i * 3], pts[i * 3 + 1], pts[i * 3 + 2]), 0);
}

// tools: relief height samples (for measuring each kind's slope)
void st_relief_eval(int kind, int oct, int px, int n, const float *pts, float *out) {
    for (int i = 0; i < n; i++) out[i] = relief_h(V(pts[i * 3], pts[i * 3 + 1], pts[i * 3 + 2]), kind, oct, px);
}

// tools: implicit object k's field at a list of canonical points (bounds, slices, tests)
void st_implicit_eval(int k, int n, const float *pts, float *out) {
    if (k < 0 || k >= NIMP) return;
    IM_MN0 = IM_MN1 = -1;                                    // (the shading of a copy may have left its morph set)
    for (int i = 0; i < n; i++) out[i] = ie(IMPP + IMPO[k].off, 0, V(pts[i * 3], pts[i * 3 + 1], pts[i * 3 + 2]), 0);
}