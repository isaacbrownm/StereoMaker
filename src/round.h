// round.h - roundness: every compact thing seen through its own stereo homology, so it looks as round as it is.
//
// WHY THINGS LOOK FLAT.  Relief from disparity is scaled by the distance the brain believes the thing is at: a depth
// step seen with angular disparity eta reads as eta Dh^2 / I, and the thing's width as theta Dh, so its perceived
// depth-to-width ratio (its roundness) is the true one times Dh / d - d the distance its separation puts it at.  In a
// stereogram the eyes focus on the screen whatever they converge on, and vergence alone is a weak cue: Dh grows only
// as d^0.3 around the distance seen true (Johnston 1991: true near 80 cm, flattened beyond; Ranson et al. 2025; Watt
// et al. 2005: focus fixed on the screen pulls it further toward the screen).  A thing at ten viewing distances is
// perceived at about two: it looks five times too flat, and depth compression (the warp) flattens it again by gamma.
//
// THE CURE: A STEREO RIG PER THING.  A stereo homology (world.h) maps a thing to the visible world so that its
// separations are s' = s'_a + alpha (s - s_a): the picture is unchanged, the thing stays where the layout puts it
// (its anchor s'_a), and its own relief is alpha times the true one, exactly - straight edges stay straight, flat
// faces flat, a sphere a quadric, the light computed on the real thing.  Its perceived roundness is
//        rho = alpha Dh(d'_a) / d_a        (d_a its true distance, d'_a where the visible world puts it)
// so alpha = rho_target d_a / Dh(d'_a) makes it look exactly as round as it is, at any distance and under any warp.
//
// WHAT LIMITS IT (and keeps the picture easy to fuse):
//  * the disparity gradient inside the thing - alpha times its true gradient - stays under RD_GMAX over 90% of it
//    (Burt & Julesz 1980: fusion fails near 1); the true gradient grows without bound only at silhouettes;
//  * its separations stay within the picture's budget (RD_SMAX: nothing reaches the eyes' parallel limit);
//  * things in line keep their order and a share RD_GAP of the gap between them (relief never runs into a neighbour);
//  * things that touch share one rig (one alpha, one anchor), so what stands on or in another stays there;
//  * a thing that stands on an extended thing (the ground) is anchored where it touches it, with at least the
//    ground's own gain, so it stays standing there and nothing the ground hides comes out in front.  The water is such
//    a thing too: what pierces it is anchored at its waterline.
// Extended things (the ground, a terrain, anything clipped to its repeat or deeper than it is near) keep the global
// map: a continuous surface running from near to far cannot be round everywhere within a finite separation budget
// (the perceived log-depth it can span is bounded: see test/roundness.md), so their large-scale slant is the budget.
// The water stays the real plane: the eyes see it at its global-map place, it hides what is deeper than it in the real
// world, and its reflections are met along the global map's image of the real reflected ray (render.h, bounce.h).

static float RD[RD_NSLOT];          // the st_round parameters (RD_ slots, scene.h)
static int *RTH;                    // while the visible world is built: each primitive's thing (a connected part)

static inline float sep_at_d(float d) { return E * (1.0f - D / d); }          // separation at engine depth d
static inline float d_at_sep(float s) { return D * E / (E - s); }             // and back
static inline float glob_vis_d(float d) { return WG != 1.0f ? vis_depth(d) : d; }    // the global map (CW warp)

// the distance the viewer perceives a thing at, whose vergence distance is dv (engine units)
static float perceived_d(float dv) {
    float c = RD[RD_C], a = RD[RD_A];
    return powf(RD[RD_D0] * D, 1 - c - a) * powf(D, a) * powf(maxf(dv, 1e-3f), c);
}

// ------------------------------------------------------------------------------------------------------------------
// SPHERES THROUGH A HOMOLOGY.  A homology maps lines to lines, so a visible ray crossing the visible image of sphere
// j is the image of a real line: map two of its points back, meet the real sphere (or the implicit surface it bounds)
// on that line, and map the hit forward.  Order along the line is kept, so the first real hit is the first visible.

// the part (t0, t1) of ray o + t d inside the homology's valid side (1 - beta d' > 0) and in bounding sphere S
static int rh_span(int prim, const float *S, V3 o, V3 d, float *t0, float *t1) {
    V3 oc = sub(o, V(S[0], S[1], S[2]));
    float a = dot(d, d), b = dot(oc, d), c = dot(oc, oc) - S[3] * S[3], disc = b * b - a * c;
    if (disc <= 0) return 0;
    float sq = sqrtf(disc);
    *t0 = maxf(*t0, (-b - sq) / a);
    *t1 = minf(*t1, (-b + sq) / a);
    float be = RHB[prim];
    if (be > 0 && d.z != 0) {                       // the plane d' = 1 / beta maps to infinity
        float tp = (1.0f / be - (o.z - EYEP.z)) / d.z;
        if (d.z > 0) *t1 = minf(*t1, tp * 0.9999f);
        else *t0 = maxf(*t0, tp * 1.0001f);
    }
    return *t0 < *t1;
}

static int rh_sph_hit(void *user, int prim, const float o[3], const float d[3], float tmin, float tmax, int mode,
                      float *t, float *u, float *v) {
    if (!rh_of(prim)) return impl_hit(user, prim, o, d, tmin, tmax, mode, t, u, v);
    V3 O = V(o[0], o[1], o[2]), Dv = V(d[0], d[1], d[2]);
    float t0 = tmin, t1 = tmax;
    if (!rh_span(prim, SPHV + (size_t)(prim - NTRI) * 4, O, Dv, &t0, &t1)) return 0;
    V3 R0 = rh_inv(prim, add(O, mul(Dv, t0))), R1 = rh_inv(prim, add(O, mul(Dv, t1)));
    V3 Rd = sub(R1, R0);
    float tau;
    if (imp_of(prim) >= 0) {
        float r0[3] = {R0.x, R0.y, R0.z}, rd[3] = {Rd.x, Rd.y, Rd.z};
        if (!impl_hit(user, prim, r0, rd, 0, 1, mode, &tau, u, v)) return 0;
    } else {
        const float *S = SPH + (size_t)(prim - NTRI) * 4;
        V3 oc = sub(R0, V(S[0], S[1], S[2]));
        float a = dot(Rd, Rd), b = dot(oc, Rd), c = dot(oc, oc) - S[3] * S[3], disc = b * b - a * c;
        if (disc < 0 || a <= 0) return 0;
        float sq = sqrtf(disc);
        tau = (-b - sq) / a;
        if (tau <= 1e-6f) tau = (-b + sq) / a;
        if (tau <= 1e-6f || tau >= 1) return 0;
        *u = *v = 0;
    }
    V3 Ph = rh_fwd(prim, add(R0, mul(Rd, tau)));
    float th = dot(sub(Ph, O), Dv) / dot(Dv, Dv);
    if (!(th > tmin && th < tmax)) return 0;
    *t = th;
    return 1;
}

// ------------------------------------------------------------------------------------------------------------------
// THE THINGS: the connected parts of the objects, each with its extent; compact things that touch are joined into
// one rig.

typedef struct {
    float slo, shi;                 // real separation range
    float dmin, dmax;               // real engine depth range
    float bmn[3], bmx[3];           // real box
    float x0, x1, y0, y1;           // picture box (central view)
    int used, ext, root;
} RThing;

typedef struct { int rig; float g, w; } RGrad;       // a sample of a rig's true disparity gradient and its area

typedef struct {
    float slo, shi, x0, x1, y0, y1;
    float sa, da;                   // the anchor: real separation and depth
    float sv0, sva;                 // its ideal visible separation, and where it sits (moved only to fit the budget)
    float al, alg;                  // the gain alpha, and the global map's own gain at the anchor
    float g90;                      // the 90th percentile (by picture area) of the true disparity gradient
    float sc;                       // the nearest separation where it touches an extended thing
    int used, touch;                // touch: it stands on an extended thing (the ground), anchored where it touches
} RRig;

static int rfind(RThing *T, int i) {
    while (T[i].root != i) i = T[i].root = T[T[i].root].root;
    return i;
}

static void rthing_add(RThing *T, V3 P, float rad) {
    float d = P.z - EYEP.z;
    float lo = maxf(d - rad, 1e-3f), hi = d + rad;
    float k = D / maxf(lo, 1e-3f), px = XC + P.x * D / maxf(d, 1e-3f), py = YH + P.y * D / maxf(d, 1e-3f);
    if (!T->used) {
        T->used = 1;
        T->slo = T->dmin = 1e30f;
        T->shi = T->dmax = -1e30f;
        T->x0 = T->y0 = 1e30f;
        T->x1 = T->y1 = -1e30f;
        for (int a = 0; a < 3; a++) {
            T->bmn[a] = 1e30f;
            T->bmx[a] = -1e30f;
        }
    }
    T->dmin = minf(T->dmin, lo);
    T->dmax = maxf(T->dmax, hi);
    T->slo = minf(T->slo, sep_at_d(lo));
    T->shi = maxf(T->shi, sep_at_d(hi));
    T->x0 = minf(T->x0, px - rad * k);
    T->x1 = maxf(T->x1, px + rad * k);
    T->y0 = minf(T->y0, py - rad * k);
    T->y1 = maxf(T->y1, py + rad * k);
    float c[3] = {P.x, P.y, P.z};
    for (int a = 0; a < 3; a++) {
        T->bmn[a] = minf(T->bmn[a], c[a] - rad);
        T->bmx[a] = maxf(T->bmx[a], c[a] + rad);
    }
}

static inline V3 tri_corner(int p, int q) {
    const float *T = TV + (size_t)p * 9;
    return q == 0 ? V(T[0], T[1], T[2]) : V(T[0] + T[3 * q], T[1] + T[3 * q + 1], T[2] + T[3 * q + 2]);
}

// a point's place in the central picture and its separation
static inline void pic_of(V3 P, float *x, float *y, float *s) {
    float d = maxf(P.z - EYEP.z, 1e-3f);
    *x = XC + P.x * D / d;
    *y = YH + P.y * D / d;
    *s = sep_at_d(d);
}

static int rgrad_cmp(const void *a, const void *b) {
    const RGrad *p = a, *q = b;
    if (p->rig != q->rig) return p->rig - q->rig;
    return (p->g > q->g) - (p->g < q->g);
}

// the true disparity gradient of each triangle (separation is affine across a flat triangle in the picture), and of
// each sphere's rings (E tan(slant) / d), with their picture areas
static int rig_gradients(RThing *T, RGrad *G) {
    int n = 0;
    for (int p = 0; p < NTRI; p++) {
        int r = rfind(T, RTH[p]);
        if (T[r].ext) continue;
        float x[3], y[3], s[3];
        for (int q = 0; q < 3; q++) pic_of(tri_corner(p, q), x + q, y + q, s + q);
        float ax = x[1] - x[0], ay = y[1] - y[0], bx = x[2] - x[0], by = y[2] - y[0];
        float det = ax * by - ay * bx;
        if (fabsf(det) < 1e-6f) continue;
        float ds1 = s[1] - s[0], ds2 = s[2] - s[0];
        float gx = (ds1 * by - ds2 * ay) / det, gy = (ds2 * ax - ds1 * bx) / det;
        G[n].rig = r;
        G[n].g = sqrtf(gx * gx + gy * gy);
        G[n].w = 0.5f * fabsf(det);
        n++;
    }
    for (int j = 0; j < NSPH; j++) {
        int r = rfind(T, RTH[NTRI + j]);
        if (T[r].ext) continue;
        const float *S = SPH + (size_t)j * 4;
        float d = maxf(S[2] - EYEP.z, 1e-3f), rp = S[3] * D / d;
        for (int k = 0; k < 8; k++) {
            float q = (k + 0.5f) / 8;
            G[n].rig = r;
            G[n].g = E * q / sqrtf(1 - q * q) / d;
            G[n].w = 2 * PI * q / 8 * rp * rp;
            n++;
        }
    }
    qsort(G, (size_t)n, sizeof(RGrad), rgrad_cmp);
    return n;
}

// ------------------------------------------------------------------------------------------------------------------
// THE GAINS

static inline float rig_back(const RRig *g) { return g->sva + g->al * (g->shi - g->sa); }
static inline float rig_front(const RRig *g) { return g->sva - g->al * (g->sa - g->slo); }

// Anchors beyond the budget (things nearly at infinity when the world is not compressed enough) are brought inside
// it by a knee that keeps their order: [k, E) -> [k, smax) linearly, k = smax - 2 (E - smax).  Piled up at the
// limit instead, things in line would have no room left for any relief.
static inline float sep_knee(float s, float smax) {
    float k = smax - 2 * (E - smax);
    return s <= k ? s : k + (s - k) * (smax - k) / (E - k);
}

// the least gain a rig may be flattened to: what keeps it as round as the global map alone shows it (rho goes as
// alpha Dh(d'_a), so one brought nearer needs more), so no thing comes out flatter than without st_round.  One that
// stands on the ground stays at its place there and so keeps at least the ground's own gain.
static inline float rig_floor(const RRig *g) {
    return g->alg * perceived_d(glob_vis_d(g->da)) / perceived_d(d_at_sep(minf(g->sva, 0.999f * E)));
}

// Fit a rig into the separation budget [smin, smax].  Where its relief would run past the far limit it moves forward,
// but only by RD_MOVE of its own visible depth (further, it would leave its place among the other things: its size,
// haze and what it stands in front of would say one distance, its separation another), and the rest is flattened.
// A rig that stands on the ground stays where it touches and is only flattened.
static void rig_fit(RRig *g, float smin, float smax) {
    if (g->touch) {
        float w = g->shi - g->sa;
        if (rig_back(g) > smax && w > 0) g->al = maxf(rig_floor(g), (smax - g->sva) / w);
        return;
    }
    float over = rig_back(g) - smax;
    if (over > 0) {
        float move = minf(over, RD[RD_MOVE] * g->al * (g->shi - g->slo));
        g->sva -= move;
        float w = g->shi - g->sa;
        if (over > move && w > 0) g->al = maxf(rig_floor(g), (smax - g->sva) / w);
    }
    float under = smin - rig_front(g);
    if (under > 0) {
        g->sva += under;
        float w = g->shi - g->slo;
        if (rig_back(g) > smax && w > 0) {
            g->al = (smax - smin) / w;
            g->sva = smin + g->al * (g->sa - g->slo);
        }
    }
}

// RIGS IN LINE.  Every thing repeats along its whole picture row (one copy per separation), so two things that share
// picture rows cross somewhere in the stereogram.  Where they do and one lies wholly in front of the other, the front
// one's relief must not reach the back one's: in those rows a's deepest point (separation amax) and b's nearest (bmin)
// keep a share RD_GAP of the gap the global map leaves.  Found on bands of picture rows (the eyes are side by side:
// the other eye's view shifts a thing along its row, never across rows), each primitive with the separations it has
// within the band (a triangle clipped to it: separation is affine across a flat triangle in the picture), so a tall
// thing is held only where it is crossed.
typedef struct { int cell, rig; float lo, hi; } RCell;
typedef struct { int a, b; float amax, bmin; } RPair;

static int rcell_cmp(const void *p, const void *q) {
    const RCell *a = p, *b = q;
    if (a->cell != b->cell) return a->cell - b->cell;
    return a->rig - b->rig;
}
static int rpair_cmp(const void *p, const void *q) {
    const RPair *a = p, *b = q;
    if (a->a != b->a) return a->a - b->a;
    return a->b - b->b;
}

static void rcell_put(RCell **C, int *n, int *cap, int cell, int rig, float lo, float hi) {
    if (*n == *cap) {
        *cap = *cap * 2 + 1024;
        *C = realloc(*C, sizeof(RCell) * (size_t)*cap);
    }
    RCell c = {cell, rig, lo, hi};
    (*C)[(*n)++] = c;
}

// the separation range of triangle (y[q], s[q]) within picture rows [ya, yb]: its corners there and where its edges
// cross the band's two lines
static int tri_band(const float *y, const float *s, float ya, float yb, float *lo, float *hi) {
    int any = 0;
    *lo = 1e30f;
    *hi = -1e30f;
    for (int q = 0; q < 3; q++) {
        int r = (q + 1) % 3;
        if (y[q] >= ya && y[q] <= yb) {
            *lo = minf(*lo, s[q]);
            *hi = maxf(*hi, s[q]);
            any = 1;
        }
        float lines[2] = {ya, yb};
        for (int l = 0; l < 2; l++) {
            float t = (lines[l] - y[q]) / (y[r] - y[q]);
            if (y[r] == y[q] || !(t > 0 && t < 1)) continue;
            float sv = s[q] + t * (s[r] - s[q]);
            *lo = minf(*lo, sv);
            *hi = maxf(*hi, sv);
            any = 1;
        }
    }
    return any;
}

// the pairs of rigs in line, each with a's deepest and b's nearest separation in the rows where they cross
static RPair *rig_pairs(RThing *T, int *npair) {
    float cs = maxf(4.0f, H / 90.0f);
    int gh = (int)(H / cs) + 1, n = 0, cap = 0;
    RCell *C = 0;
    for (int p = 0; p < NTRI; p++) {
        int r = rfind(T, RTH[p]);
        if (T[r].ext) continue;
        float x[3], y[3], s[3];
        for (int q = 0; q < 3; q++) pic_of(tri_corner(p, q), x + q, y + q, s + q);
        int j0 = (int)floorf(minf(y[0], minf(y[1], y[2])) / cs), j1 = (int)floorf(maxf(y[0], maxf(y[1], y[2])) / cs);
        for (int j = j0 < 0 ? 0 : j0; j <= j1 && j < gh; j++) {
            float lo, hi;
            if (!tri_band(y, s, j * cs, (j + 1) * cs, &lo, &hi)) continue;
            rcell_put(&C, &n, &cap, j, r, lo, hi);
        }
    }
    for (int j = 0; j < NSPH; j++) {
        int r = rfind(T, RTH[NTRI + j]);
        if (T[r].ext) continue;
        const float *S = SPH + (size_t)j * 4;
        float x, y, sc, d = maxf(S[2] - EYEP.z, 1e-3f), rp = S[3] * D / maxf(d - S[3], 1e-3f);
        pic_of(V(S[0], S[1], S[2]), &x, &y, &sc);
        int j0 = (int)floorf((y - rp) / cs), j1 = (int)floorf((y + rp) / cs);
        for (int k = j0 < 0 ? 0 : j0; k <= j1 && k < gh; k++)
            rcell_put(&C, &n, &cap, k, r, sep_at_d(maxf(d - S[3], 1e-3f)), sep_at_d(d + S[3]));
    }
    qsort(C, (size_t)n, sizeof(RCell), rcell_cmp);
    int m = 0;                                          // one entry per (band, rig)
    for (int k = 0; k < n; k++) {
        if (m > 0 && C[m - 1].cell == C[k].cell && C[m - 1].rig == C[k].rig) {
            C[m - 1].lo = minf(C[m - 1].lo, C[k].lo);
            C[m - 1].hi = maxf(C[m - 1].hi, C[k].hi);
        } else {
            C[m++] = C[k];
        }
    }
    int np = 0, pcap = 0;
    RPair *P = 0;
    for (int k = 0; k < m;) {
        int e = k;
        while (e < m && C[e].cell == C[k].cell) e++;
        for (int u = k; u < e; u++) for (int v = k; v < e; v++) {
            if (u == v || C[u].hi >= C[v].lo) continue;          // u wholly in front of v in this band
            if (np == pcap) {
                pcap = pcap * 2 + 256;
                P = realloc(P, sizeof(RPair) * (size_t)pcap);
            }
            RPair q = {C[u].rig, C[v].rig, C[u].hi, C[v].lo};
            P[np++] = q;
        }
        k = e;
    }
    free(C);
    qsort(P, (size_t)np, sizeof(RPair), rpair_cmp);
    int w = 0;                                          // one entry per pair: the tightest values
    for (int k = 0; k < np; k++) {
        if (w > 0 && P[w - 1].a == P[k].a && P[w - 1].b == P[k].b) {
            P[w - 1].amax = maxf(P[w - 1].amax, P[k].amax);
            P[w - 1].bmin = minf(P[w - 1].bmin, P[k].bmin);
        } else {
            P[w++] = P[k];
        }
    }
    *npair = w;
    return P;
}

// a rig at gain al, placed from its ideal anchor into the budget
static RRig rig_at(const RRig *g, float al, float smin, float smax) {
    RRig t = *g;
    t.al = al;
    t.sva = t.sv0;
    rig_fit(&t, smin, smax);
    return t;
}

// how far b's relief stays behind a's where they cross, less the share RD_GAP of the gap the global gains leave
static float rig_slack(const RRig *a, const RRig *b, const RPair *q) {
    float ra = q->amax - a->sa, rb = b->sa - q->bmin;            // the reliefs that face each other
    float g0 = (b->sva - b->alg * rb) - (a->sva + a->alg * ra);
    return (b->sva - b->al * rb) - (a->sva + a->al * ra) - RD[RD_GAP] * maxf(g0, 0);
}

// Both rigs of a pair are flattened by one factor until their relief fits the gap where they cross.  Each is placed
// again from its ideal anchor at every trial: a deep rig pushed forward by the budget goes back as it flattens, so
// a pair whose anchors the budget crossed is untangled with the least loss, never flattened to nothing.
static int rig_order(RRig *R, const RPair *P, int np, float smin, float smax) {
    int changed = 0;
    for (int k = 0; k < np; k++) {
        RRig *a = R + P[k].a, *b = R + P[k].b;
        if (rig_slack(a, b, P + k) >= -1e-6f * E) continue;
        float lo = 0, hi = 1;
        for (int it = 0; it < 24; it++) {
            float m = 0.5f * (lo + hi);
            RRig ta = rig_at(a, maxf(a->al * m, rig_floor(a)), smin, smax);
            RRig tb = rig_at(b, maxf(b->al * m, rig_floor(b)), smin, smax);
            if (rig_slack(&ta, &tb, P + k) >= 0) lo = m; else hi = m;
        }
        *a = rig_at(a, maxf(a->al * lo, rig_floor(a)), smin, smax);
        *b = rig_at(b, maxf(b->al * lo, rig_floor(b)), smin, smax);
        changed = 1;
    }
    return changed;
}

// the point of triangle (a, b, c) nearest to p (Ericson, Real-Time Collision Detection, 5.1.5)
static V3 tri_nearest(V3 p, V3 a, V3 b, V3 c) {
    V3 ab = sub(b, a), ac = sub(c, a), ap = sub(p, a);
    float d1 = dot(ab, ap), d2 = dot(ac, ap);
    if (d1 <= 0 && d2 <= 0) return a;
    V3 bp = sub(p, b);
    float d3 = dot(ab, bp), d4 = dot(ac, bp);
    if (d3 >= 0 && d4 <= d3) return b;
    float vc = d1 * d4 - d3 * d2;
    if (vc <= 0 && d1 >= 0 && d3 <= 0) return add(a, mul(ab, d1 / (d1 - d3)));
    V3 cp = sub(p, c);
    float d5 = dot(ab, cp), d6 = dot(ac, cp);
    if (d6 >= 0 && d5 <= d6) return c;
    float vb = d5 * d2 - d1 * d6;
    if (vb <= 0 && d2 >= 0 && d6 <= 0) return add(a, mul(ac, d2 / (d2 - d6)));
    float va = d3 * d6 - d5 * d4;
    if (va <= 0 && d4 - d3 >= 0 && d5 - d6 >= 0) return add(b, mul(sub(c, b), (d4 - d3) / ((d4 - d3) + (d5 - d6))));
    float den = 1.0f / (va + vb + vc);
    return add(a, add(mul(ab, vb * den), mul(ac, vc * den)));
}

// RIGS THAT STAND ON AN EXTENDED THING.  Anchored anywhere but where it touches, a thing's gain would carry the
// contact off the ground's global map: the ground would cut into it, or what the ground hides (a mountain's skirt
// below the surface) would come out in front of it.  Anchored at its nearest contact with at least the ground's own
// gain, all of it stays behind the ground in front of it (to first order in the global map's curvature), and it
// still stands on the ground.  A contact is a vertex (a sphere's nearest point) within a hair of an extended triangle.
static void rig_contacts(RThing *T, RRig *R, int nobj) {
    float *box = malloc(sizeof(float) * 7 * ((size_t)nobj + 1));          // per rig: padded box and pad
    for (int i = 0; i < nobj; i++) {
        float *b = box + 7 * i;
        for (int k = 0; k < 3; k++) {
            b[k] = 1e30f;
            b[3 + k] = -1e30f;
        }
    }
    for (int i = 0; i < nobj; i++) {
        if (!T[i].used || T[i].ext) continue;
        float *b = box + 7 * T[i].root;
        for (int k = 0; k < 3; k++) {
            b[k] = minf(b[k], T[i].bmn[k]);
            b[3 + k] = maxf(b[3 + k], T[i].bmx[k]);
        }
    }
    int *cand = 0, nc = 0, ccap = 0;                    // (rig, extended triangle) pairs whose boxes meet
    for (int r = 0; r < nobj; r++) {
        if (!R[r].used) continue;
        float *b = box + 7 * r;
        b[6] = 2e-3f * len(V(b[3] - b[0], b[4] - b[1], b[5] - b[2]));
        for (int p = 0; p < NTRI; p++) {
            if (!T[RTH[p]].ext) continue;
            int meet = 1;
            for (int k = 0; k < 3 && meet; k++) {
                float lo = 1e30f, hi = -1e30f;
                for (int q = 0; q < 3; q++) {
                    V3 P = tri_corner(p, q);
                    float c = k == 0 ? P.x : k == 1 ? P.y : P.z;
                    lo = minf(lo, c);
                    hi = maxf(hi, c);
                }
                if (hi < b[k] - b[6] || lo > b[3 + k] + b[6]) meet = 0;
            }
            if (!meet) continue;
            if (nc + 2 > ccap) {
                ccap = ccap * 2 + 256;
                cand = realloc(cand, sizeof(int) * (size_t)ccap);
            }
            cand[nc++] = r;
            cand[nc++] = p;
        }
    }
    int *first = calloc((size_t)nobj + 2, sizeof(int)), *mine = malloc(sizeof(int) * ((size_t)NPRIM + 1));
    for (int t = 0; t < NPRIM; t++) {                   // every rig's own primitives, in one list by rig
        int o = RTH[t];
        if (o >= 0 && o < nobj && !T[o].ext) first[T[o].root + 2]++;
    }
    for (int r = 0; r < nobj; r++) first[r + 2] += first[r + 1];
    for (int t = 0; t < NPRIM; t++) {
        int o = RTH[t];
        if (o >= 0 && o < nobj && !T[o].ext) mine[first[T[o].root + 1]++] = t;
    }
    for (int k = 0; k < nc; k += 2) {
        int r = cand[k], p = cand[k + 1];
        V3 A = tri_corner(p, 0), B = tri_corner(p, 1), C = tri_corner(p, 2);
        float pad = box[7 * r + 6];
        for (int m = first[r]; m < first[r + 1]; m++) {
            int t = mine[m];
            if (t >= NTRI) {
                const float *S = SPH + (size_t)(t - NTRI) * 4;
                V3 Q = tri_nearest(V(S[0], S[1], S[2]), A, B, C);
                if (len(sub(Q, V(S[0], S[1], S[2]))) > S[3] + pad) continue;
                R[r].sc = R[r].touch ? minf(R[r].sc, sep_at_d(Q.z - EYEP.z)) : sep_at_d(Q.z - EYEP.z);
                R[r].touch = 1;
                continue;
            }
            for (int q = 0; q < 3; q++) {
                V3 P = tri_corner(t, q);
                if (len(sub(tri_nearest(P, A, B, C), P)) > pad) continue;
                R[r].sc = R[r].touch ? minf(R[r].sc, sep_at_d(P.z - EYEP.z)) : sep_at_d(P.z - EYEP.z);
                R[r].touch = 1;
            }
        }
    }
    // the water is an extended thing too: a thing that pierces it is anchored at its nearest waterline point, so it
    // meets the water where the global map shows the water
    for (int r = 0; r < nobj && WATER; r++) {
        const float *b = box + 7 * r;
        if (!R[r].used || b[1] > WY + b[6] || b[4] < WY - b[6]) continue;
        for (int m = first[r]; m < first[r + 1]; m++) {
            int t = mine[m];
            float z = 1e30f;
            if (t >= NTRI) {
                const float *S = SPH + (size_t)(t - NTRI) * 4;
                float h = WY - S[1], q = S[3] * S[3] - h * h;
                if (q >= 0) z = S[2] - sqrtf(q);
            } else for (int q = 0; q < 3; q++) {
                V3 P = tri_corner(t, q), Q = tri_corner(t, (q + 1) % 3);
                float a = P.y - WY, c = Q.y - WY;
                if (fabsf(a) <= b[6]) z = minf(z, P.z);
                else if ((a < 0) != (c < 0)) z = minf(z, P.z + (Q.z - P.z) * a / (a - c));
            }
            if (z > 1e29f) continue;
            float s = sep_at_d(maxf(z - EYEP.z, 1e-3f));
            R[r].sc = R[r].touch ? minf(R[r].sc, s) : s;
            R[r].touch = 1;
        }
    }
    free(first);
    free(mine);
    free(cand);
    free(box);
}

// ------------------------------------------------------------------------------------------------------------------
// THE VISIBLE WORLD

// the visible place of modelled point P under the global map (extended things)
static inline V3 glob_vis_point(V3 P) {
    float d = maxf(P.z - EYEP.z, 1e-3f);
    return add(EYEP, mul(sub(P, EYEP), glob_vis_d(d) / d));
}

// a sphere's visible bounding sphere: the image of its box's corners (a homology keeps convexity on its valid side)
static void rh_bound_sphere(int prim, const float *S, float *out) {
    V3 c[8], m = V(0, 0, 0);
    for (int k = 0; k < 8; k++) {
        V3 P = V(S[0] + (k & 1 ? S[3] : -S[3]), S[1] + (k & 2 ? S[3] : -S[3]), S[2] + (k & 4 ? S[3] : -S[3]));
        c[k] = rh_fwd(prim, P);
        m = add(m, mul(c[k], 0.125f));
    }
    float r = 0;
    for (int k = 0; k < 8; k++) r = maxf(r, len(sub(c[k], m)));
    out[0] = m.x;
    out[1] = m.y;
    out[2] = m.z;
    out[3] = r * 1.001f + 1e-3f;
}

typedef struct { int obj, k[3], tri; } RCorner;

static int rcorner_cmp(const void *a, const void *b) {
    const RCorner *p = a, *q = b;
    if (p->obj != q->obj) return p->obj < q->obj ? -1 : 1;
    for (int i = 0; i < 3; i++) if (p->k[i] != q->k[i]) return p->k[i] < q->k[i] ? -1 : 1;
    return 0;
}

static int ufind(int *U, int i) {
    while (U[i] != i) i = U[i] = U[U[i]];
    return i;
}

// An imported model often comes as one object (a table setting, a forest, a street), and its parts at different
// depths each need their own gain.  So a thing is a connected part of an object: its triangles that share a corner
// (on a grid finer than any feature; a seam the grid splits is joined again below, as the parts touch), or one
// sphere.  Fills RTH; returns the number of things.
static int round_things(void) {
    RTH = malloc(sizeof(int) * ((size_t)NPRIM + 1));
    float ext = 1e-30f;
    for (int p = 0; p < NTRI; p++) for (int q = 0; q < 3; q++) {
        V3 P = tri_corner(p, q);
        ext = maxf(ext, maxf(fabsf(P.x), maxf(fabsf(P.y), fabsf(P.z))));
    }
    float cell = 1e-5f * ext;
    RCorner *C = malloc(sizeof(RCorner) * (3 * (size_t)NTRI + 1));
    int *U = malloc(sizeof(int) * ((size_t)NTRI + 1));
    for (int p = 0; p < NTRI; p++) {
        U[p] = p;
        for (int q = 0; q < 3; q++) {
            V3 P = tri_corner(p, q);
            RCorner c = {TO[p], {(int)floorf(P.x / cell), (int)floorf(P.y / cell), (int)floorf(P.z / cell)}, p};
            C[3 * p + q] = c;
        }
    }
    qsort(C, 3 * (size_t)NTRI, sizeof(RCorner), rcorner_cmp);
    for (int k = 1; k < 3 * NTRI; k++)
        if (!rcorner_cmp(C + k - 1, C + k)) U[ufind(U, C[k - 1].tri)] = ufind(U, C[k].tri);
    int n = 0;
    for (int p = 0; p < NTRI; p++) RTH[p] = -1;
    for (int p = 0; p < NTRI; p++) {
        int r = ufind(U, p);
        if (RTH[r] < 0) RTH[r] = n++;
        RTH[p] = RTH[r];
    }
    for (int j = 0; j < NSPH; j++) RTH[NTRI + j] = n++;
    free(C);
    free(U);
    return n;
}

static int round_build(void) {
    int nobj = round_things();
    RThing *T = calloc((size_t)nobj + 1, sizeof(RThing));
    for (int i = 0; i < nobj; i++) T[i].root = i;

    // every thing's extent; extended things keep the global map
    for (int p = 0; p < NTRI; p++) {
        for (int q = 0; q < 3; q++) rthing_add(T + RTH[p], tri_corner(p, q), 0);
        if (PF[p] & ST_F_CLIP) T[RTH[p]].ext = 1;
    }
    for (int j = 0; j < NSPH; j++) {
        const float *S = SPH + (size_t)j * 4;
        rthing_add(T + RTH[NTRI + j], V(S[0], S[1], S[2]), S[3]);
    }
    for (int i = 0; i < nobj; i++) {
        RThing *t = T + i;
        if (!t->used) continue;
        if ((t->dmax - t->dmin) / maxf(t->dmin, 1e-3f) >= RD[RD_COMPACT] || t->dmin < 0.2f * D) t->ext = 1;
    }

    // compact things whose boxes touch share one rig
    for (int i = 0; i < nobj; i++) for (int j = i + 1; j < nobj; j++) {
        RThing *a = T + i, *b = T + j;
        if (!a->used || !b->used || a->ext || b->ext) continue;
        int touch = 1;
        for (int k = 0; k < 3; k++) {
            float pad = 1e-3f * (a->bmx[k] - a->bmn[k] + b->bmx[k] - b->bmn[k]) + 1e-3f;
            if (a->bmx[k] + pad < b->bmn[k] || b->bmx[k] + pad < a->bmn[k]) touch = 0;
        }
        if (touch) T[rfind(T, i)].root = rfind(T, j);
    }
    for (int i = 0; i < nobj; i++) rfind(T, i);

    // each rig's extent, anchor and ideal gain
    RRig *R = calloc((size_t)nobj + 1, sizeof(RRig));
    for (int i = 0; i < nobj; i++) {
        RThing *t = T + i;
        if (!t->used || t->ext) continue;
        RRig *g = R + t->root;
        if (!g->used) {
            g->used = 1;
            g->slo = g->x0 = g->y0 = 1e30f;
            g->shi = g->x1 = g->y1 = -1e30f;
        }
        g->slo = minf(g->slo, t->slo);
        g->shi = maxf(g->shi, t->shi);
        g->x0 = minf(g->x0, t->x0);
        g->x1 = maxf(g->x1, t->x1);
        g->y0 = minf(g->y0, t->y0);
        g->y1 = maxf(g->y1, t->y1);
    }
    RGrad *G = malloc(sizeof(RGrad) * ((size_t)NTRI + 8 * (size_t)NSPH + 1));
    int ng = rig_gradients(T, G);
    for (int k = 0; k < ng;) {                      // the area-weighted 90th percentile per rig
        int r = G[k].rig, e = k;
        float wt = 0, acc = 0;
        while (e < ng && G[e].rig == r) wt += G[e++].w;
        for (int m = k; m < e; m++) {
            acc += G[m].w;
            if (acc >= 0.9f * wt) {
                R[r].g90 = G[m].g;
                break;
            }
        }
        k = e;
    }
    free(G);

    rig_contacts(T, R, nobj);
    float smax = RD[RD_SMAX] * E, smin = 1e30f;
    for (int p = 0; p < NTRI; p++) for (int q = 0; q < 3; q++) {
        V3 P = tri_corner(p, q);
        smin = minf(smin, sep_at_d(glob_vis_d(maxf(P.z - EYEP.z, 1e-3f))));
    }
    for (int j = 0; j < NSPH; j++) {
        const float *S = SPH + (size_t)j * 4;
        smin = minf(smin, sep_at_d(glob_vis_d(maxf(S[2] - S[3] - EYEP.z, 1e-3f))));
    }
    smin = maxf(smin, sep_at_d(D + slab_near(0)));     // nothing nearer than the world slab's near side
    for (int i = 0; i < nobj; i++) {
        RRig *g = R + i;
        if (!g->used) continue;
        g->sa = g->touch ? g->sc : 0.5f * (g->slo + g->shi);
        g->da = d_at_sep(g->sa);
        float dva = glob_vis_d(g->da);
        g->sv0 = g->sva = g->touch ? sep_at_d(dva) : sep_knee(sep_at_d(dva), smax);
        g->alg = WG * g->da / dva;
        g->al = RD[RD_TARGET] * g->da / perceived_d(dva);
        if (g->g90 > 0) g->al = minf(g->al, RD[RD_GMAX] / g->g90);
        g->al = maxf(g->al, rig_floor(g));
        rig_fit(g, smin, smax);
    }
    int np = 0;
    RPair *P = rig_pairs(T, &np);
    for (int it = 0; it < 32 && rig_order(R, P, np, smin, smax); it++) {
    }
    free(P);

    // the homologies, the visible triangles and spheres
    NRH = NPRIM;
    RHA = calloc((size_t)NPRIM + 1, sizeof(float));
    RHB = calloc((size_t)NPRIM + 1, sizeof(float));
    for (int p = 0; p < NPRIM; p++) {
        int o = RTH[p];
        if (o < 0 || o >= nobj || T[o].ext) continue;
        RRig *g = R + T[o].root;
        float dva = d_at_sep(g->sva);
        RHA[p] = g->al;
        RHB[p] = 1.0f / dva - g->al / g->da;
    }
    float *tri = malloc(sizeof(float) * 9 * ((size_t)NTRI + 1));
    for (int p = 0; p < NTRI; p++) for (int q = 0; q < 3; q++) {
        V3 P = tri_corner(p, q);
        V3 Q = rh_of(p) ? rh_fwd(p, P) : glob_vis_point(P);
        tri[p * 9 + q * 3] = Q.x;
        tri[p * 9 + q * 3 + 1] = Q.y;
        tri[p * 9 + q * 3 + 2] = Q.z;
    }
    unsigned char *flags = malloc((size_t)NPRIM + 1);
    memcpy(flags, PF, (size_t)NPRIM);
    SPHV = malloc(sizeof(float) * 4 * ((size_t)NSPH + 1));
    for (int j = 0; j < NSPH; j++) {
        const float *S = SPH + (size_t)j * 4;
        if (rh_of(NTRI + j)) {
            rh_bound_sphere(NTRI + j, S, SPHV + (size_t)j * 4);
            flags[NTRI + j] |= ST_F_IMPL;
            RH_SPH = 1;
        } else if (PF[NTRI + j] & ST_F_IMPL) {      // an implicit is marched in modelled space: its bound stays there
            memcpy(SPHV + (size_t)j * 4, S, sizeof(float) * 4);
        } else {                                    // the global map at its centre, as a similarity about the eye
            float d = maxf(S[2] - EYEP.z, 1e-3f), k = glob_vis_d(d) / d;
            V3 C = add(EYEP, mul(sub(V(S[0], S[1], S[2]), EYEP), k));
            float *o = SPHV + (size_t)j * 4;
            o[0] = C.x;
            o[1] = C.y;
            o[2] = C.z;
            o[3] = S[3] * k;
        }
    }
    int nodes = visible_build(tri, flags);
    free(tri);
    free(flags);
    free(R);
    free(T);
    free(RTH);
    RTH = 0;
    return nodes;
}

// A WORLD BROUGHT IN WARPED.  Under st_warp the caller hands over the world already compressed (every corner moved
// along its eye ray to d' = dn (d / dn)^gamma, every sphere scaled about the eye), lit through the warp's Jacobian.
// The homologies need the real shapes, so st_round takes the warp off the modelled world - exactly: corners and
// spheres go back along their eye rays, normals and tangents through the Jacobian - and keeps the warp as the global
// map of the two worlds.  Turned off, it puts the warp back.  Bounded implicits keep their own frames and stay.
static void *RD_UNWARPED;           // the modelled world st_round took the warp off (0: none)

static inline V3 depth_move(V3 P, int back) {
    float d = maxf(P.z - EYEP.z, 1e-3f);
    return add(EYEP, mul(sub(P, EYEP), (back ? real_depth(d) : vis_depth(d)) / d));
}

// back = 1: warped -> real, 0: real -> warped (WARP must be on: the direction maps read it)
static void world_rewarp(int back) {
    float *tri = malloc(sizeof(float) * 9 * ((size_t)NTRI + 1));
    for (int p = 0; p < NTRI; p++) for (int q = 0; q < 3; q++) {
        V3 P = tri_corner(p, q), Q = depth_move(P, back);
        V3 n = slot3(TN, p * 9 + q * 3), m = back ? n2r(P, n) : n2w(Q, n);
        for (int a = 0; a < 3; a++) {
            tri[p * 9 + q * 3 + a] = a == 0 ? Q.x : a == 1 ? Q.y : Q.z;
            TN[p * 9 + q * 3 + a] = a == 0 ? m.x : a == 1 ? m.y : m.z;
        }
        if (!TTAN) continue;
        V3 t = slot3(TTAN, p * 9 + q * 3), u = back ? w2r(P, t) : r2w(Q, t);
        TTAN[p * 9 + q * 3] = u.x;
        TTAN[p * 9 + q * 3 + 1] = u.y;
        TTAN[p * 9 + q * 3 + 2] = u.z;
    }
    for (int p = 0; p < NTRI; p++) {
        tri_edges(tri + p * 9, TV + p * 9);
        TUVS[p] = tex_stretch(tri + p * 9, TUV + p * 6);
    }
    for (int j = 0; j < NSPH; j++) {
        float *S = SPH + (size_t)j * 4;
        if (PF[NTRI + j] & ST_F_IMPL) continue;
        V3 C = V(S[0], S[1], S[2]), Q = depth_move(C, back);
        float k = (Q.z - EYEP.z) / maxf(C.z - EYEP.z, 1e-3f);
        S[0] = Q.x;
        S[1] = Q.y;
        S[2] = Q.z;
        S[3] *= k;
    }
    float *pmn = malloc(sizeof(float) * 3 * NPRIM), *pmx = malloc(sizeof(float) * 3 * NPRIM);
    for (int p = 0; p < NPRIM; p++) prim_bounds(p, pmn + p * 3, pmx + p * 3);
    world_slab(pmn, pmx);
    CEXT = copy_extent(tri, pmn, pmx);
    free(pmn);
    free(pmx);
    free(tri);
    st_free(SCN);
    SCN = st_build(NTRI, TV, NSPH, SPH, PF);
    world_setup(SCN, BMIN, BMAX, CEXT);
    implicit_attach();
    LG_DIRTY = 1;
}

static int round_set(const float *p);

// p (RD_NSLOT floats, 0: the default): RD_ON = 1 builds the visible world with a homology per compact thing (call
// after st_geometry, st_implicits and st_warp_cw / st_warp; the global map, if any, is kept for extended things);
// RD_ON = 0 (or p = 0) goes back to one world, or under st_warp_cw to the global map alone.  Returns the number of
// visible BVH nodes.
// st_round is on by default: a scene that never calls it gets it, with the default parameters, at each render after
// anything it builds on changed (round_auto).  Calling it, with RD_ON = 1 or 0, takes that choice for the scene.
int st_round(const float *p) {
    RD_USER = 1;
    return round_set(p);
}

// st_round by default off (0) or on again (1): the next render builds the scene that way, taking back any choice made
// with st_round.  Off keeps a global depth map (st_warp_cw) on its own.
void st_round_auto(int on) {
    RD_USER = 0;
    RD_AUTO = on;
    RD_STALE = 1;
}

// st_round by default, at a render: built again after the camera, the geometry, the implicits, the warp or the water
// changed.  A scene with no compact thing (nothing for st_round to round) gets the global map alone, or one world.
static __attribute__((noinline)) void round_auto(void) {
    if (RD_USER || !RD_STALE || NPRIM == 0) return;
    RD_STALE = 0;
    float p[RD_NSLOT] = {1};
    round_set(RD_AUTO ? p : 0);
    int any = 0;
    for (int q = 0; q < NRH && !any; q++) any = RHA[q] > 0;
    if (RD_AUTO && !any && WG == 1.0f) round_set(0);           // (under a global map it is that map alone)
    if (FG) st_fog_grid(FG_NC, FG_NY, FG_NS, FG_S0, FG_S1);         // the fog grid was made on the world before
}

static int round_set(const float *p) {
    static const float def[RD_NSLOT] = {0, 1.0f, 0.3f, 0.15f, 1.33f, 0.5f, 0.97f, 0.25f, 1.0f, 0.5f};
    for (int i = 0; i < RD_NSLOT; i++) RD[i] = p && p[i] != 0 ? p[i] : def[i];
    visible_free();
    if (RD_UNWARPED && RD_UNWARPED != SCN) RD_UNWARPED = 0;           // new geometry came in since
    if (!p || p[RD_ON] <= 0 || NPRIM == 0) {
        if (RD_UNWARPED) {
            WARP = 1;
            world_rewarp(0);
            RD_UNWARPED = 0;
            CW = 0;
            return 0;
        }
        CW = WG != 1.0f && CW;
        if (!CW || NPRIM == 0) return 0;
        RD[RD_COMPACT] = -1;                        // the global map's own visible world: every thing extended
        return round_build();
    }
    if (WARP && RD_UNWARPED != SCN) {               // (taken off once: a later st_warp only sets the map)
        world_rewarp(1);
        RD_UNWARPED = SCN;
    }
    CW = 1;
    WARP = 0;
    return round_build();
}
