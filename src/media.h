// media.h - participating media: height fog, volumes, the froxel fog grid.  Part of stracer.c (a unity build): included in order, never on its own.
// participating medium: low mist over the water plus haze, in lumps laid out per repeat
static float fog_density(V3 p) {
    // a height fog with soft lumps; the lumps live in each repeat's own frame (periodic in the copy coordinate)
    float hgt = WY - p.y;                                 // height above the water
    float haze = FOGP[FOG_HAZE_H] > 0 ? FOGP[FOG_HAZE] * expf(-maxf(hgt, 0) / FOGP[FOG_HAZE_H]) : FOGP[FOG_HAZE];
    float base = FOGP[FOG_MIST] * expf(-maxf(hgt, 0) / FOGP[FOG_MIST_H]) + haze;
    float c = copyc(p);
    float n = fbmp(c * FOGP[FOG_LUMP_CELLS], p.y / FOGP[FOG_LUMP_SIZE], p.z / FOGP[FOG_LUMP_SIZE], (int)FOGP[FOG_LUMP_CELLS], 4) * 0.5f + 0.5f;
    float lump = sstep(FOGP[FOG_LUMP_LEVEL], FOGP[FOG_LUMP_LEVEL] + 0.35f, n);
    float fade = FOGP[FOG_FADE_Z1] > 0 ? 1 - sstep(FOGP[FOG_FADE_Z0], FOGP[FOG_FADE_Z1], p.z) : 1;     // the air thins out into the sky
    return base * (FOGP[FOG_LUMP_FLOOR] + (1 - FOGP[FOG_LUMP_FLOOR]) * lump) * fade;
}
// ------------------------------------------------------------------------------------------------------------------
// VOLUMES: shaped, noisy pockets of medium - fog banks, cloud banks, mist pockets, glowing magical mist - placed in the
// canonical repeat and repeated like everything else (their density is periodic in the copy coordinate).  Per volume:
// the VOL_ slots in scene.h.
static int FG_ON_ = 0;
void st_volumes(int n, const float *p) {
    NVOL = n < MAXVOL ? (n > 0 ? n : 0) : MAXVOL;
    if (NVOL) memcpy(VOLP, p, sizeof(float) * VS * NVOL);
}
static float vol_one(const float *Vp, V3 P) {
    V3 C = slot3(Vp, VOL_CENTRE);
    float soft = maxf(Vp[VOL_SOFT], 0.02f), sc = maxf(Vp[VOL_FEATURE], 1e-3f), amt = Vp[VOL_NOISE];
    int box = (int)Vp[VOL_SHAPE] == 1;
    if (Vp[VOL_BAND] > 0) {                                     // a band across the repeat
        float dy = (P.y - C.y) / Vp[VOL_HALF + 1], dz = (P.z - C.z) / Vp[VOL_HALF + 2];
        float q = box ? maxf(fabsf(dy), fabsf(dz)) : sqrtf(dy * dy + dz * dz);
        if (q >= 1) return 0;
        float base = 1 - sstep(1 - soft, 1, q);
        int per = (int)Vp[VOL_BAND];
        float c = copyc(P);
        // lumps at the feature size, then wisps three times finer eating into the edges (soft, torn, never a ruled line)
        float n = fbmp(c * per + Vp[VOL_SEED], P.y / sc, P.z / sc, per, 4) * 0.5f + 0.5f;
        float m = (1 - amt) + amt * sstep(0.25f, 0.75f, n);
        float d = base * m;
        if (amt > 0) {
            float n2 = fbmp(c * per * 3 + Vp[VOL_SEED] + 11.3f, P.y * 3 / sc, P.z * 3 / sc, per * 3, 3) * 0.5f + 0.5f;
            d -= amt * 0.9f * (1 - base) * (1 - n2) + amt * 0.25f * (1 - n2) * (1 - n);
        }
        return Vp[VOL_SIGMA] * clampf(d * (1 + 0.5f * amt), 0, 1);
    }
    float c0 = copyc(P) - copyc(C); int k0 = (int)floorf(c0 + 0.5f);
    float dens = 0;
    for (int k = k0 - 1; k <= k0 + 1; k++) {
        V3 Q = shear(P, (float)-k);                       // P moved into the volume's own repeat
        float dx = (Q.x - C.x) / Vp[VOL_HALF], dy = (Q.y - C.y) / Vp[VOL_HALF + 1], dz = (Q.z - C.z) / Vp[VOL_HALF + 2];
        float q = box ? maxf(fabsf(dx), maxf(fabsf(dy), fabsf(dz))) : sqrtf(dx * dx + dy * dy + dz * dz);
        if (q >= 1) continue;
        float base = 1 - sstep(1 - soft, 1, q);
        float n = fbmp((Q.x - C.x) / sc + 37.0f + Vp[VOL_SEED], (Q.y - C.y) / sc, (Q.z - C.z) / sc, 4096, 4) * 0.5f + 0.5f;
        float m = (1 - amt) + amt * sstep(0.25f, 0.75f, n);
        float d = base * m;
        if (amt > 0) {
            float n2 = fbmp((Q.x - C.x) * 3 / sc + 91.0f + Vp[VOL_SEED], (Q.y - C.y) * 3 / sc, (Q.z - C.z) * 3 / sc, 4096, 3) * 0.5f + 0.5f;
            d -= amt * 0.9f * (1 - base) * (1 - n2) + amt * 0.25f * (1 - n2) * (1 - n);
        }
        dens += Vp[VOL_SIGMA] * clampf(d * (1 + 0.5f * amt), 0, 1);
    }
    return dens;
}
static float vols_at(V3 P) { float d = 0; for (int i = 0; i < NVOL; i++) d += vol_one(VOLP + i * VS, P); return d; }
static float fog_density(V3 p);
// the whole medium at P: extinction, scattering (per channel) and emission, per engine unit
static void medium_at(V3 P, float *sig, V3 *scat, V3 *emis) {
    float rb = FG_ON_ ? fog_density(P) * FOGP[FOG_DENSITY] : 0;
    float s = rb; V3 sc = V(rb * FOGP[FOG_ALBEDO], rb * FOGP[FOG_ALBEDO], rb * FOGP[FOG_ALBEDO]), em = V(0, 0, 0);
    for (int i = 0; i < NVOL; i++) {
        const float *Vp = VOLP + i * VS;
        float d = vol_one(Vp, P); if (d <= 0) continue;
        s += d; sc = add(sc, mul(slot3(Vp, VOL_ALB), d)); em = add(em, mul(slot3(Vp, VOL_EMIS), d));
    }
    *sig = s; *scat = sc; *emis = em;
}
static float medium_sig(V3 P) { return (FG_ON_ ? fog_density(P) * FOGP[FOG_DENSITY] : 0) + vols_at(P); }
// optical depth of the shaped volumes along a ray, marched only where the ray is inside a volume's height and depth range
static float vol_tau(V3 o, V3 d, float L) {
    float tau = 0;
    for (int i = 0; i < NVOL; i++) {
        const float *Vp = VOLP + i * VS;
        float t0 = 0, t1 = L;
        // the slab in y and in z that holds the volume (all its copies share them)
        float lo[2] = {Vp[VOL_CENTRE + 1] - Vp[VOL_HALF + 1], Vp[VOL_CENTRE + 2] - Vp[VOL_HALF + 2]};
        float hi[2] = {Vp[VOL_CENTRE + 1] + Vp[VOL_HALF + 1], Vp[VOL_CENTRE + 2] + Vp[VOL_HALF + 2]}, oo[2] = {o.y, o.z}, dd[2] = {d.y, d.z};
        for (int a = 0; a < 2 && t0 < t1; a++) {
            if (fabsf(dd[a]) < 1e-9f) { if (oo[a] < lo[a] || oo[a] > hi[a]) t1 = -1; continue; }
            float ta = (lo[a] - oo[a]) / dd[a], tb = (hi[a] - oo[a]) / dd[a];
            if (ta > tb) { float tt = ta; ta = tb; tb = tt; }
            t0 = maxf(t0, ta); t1 = minf(t1, tb);
        }
        if (t1 <= t0) continue;
        int n = 10; float dt = (t1 - t0) / n;
        for (int k = 0; k < n; k++) tau += vol_one(Vp, add(o, mul(d, t0 + (k + 0.5f) * dt))) * dt;
    }
    return tau;
}
// optical depth of the whole medium from P toward direction d over length L (for the medium's own shadows)
static float medium_tau(V3 P, V3 d, float L, int n) {
    float tau = 0, t0 = 0;
    for (int i = 0; i < n; i++) {
        float t1 = L * ((i + 1.0f) / n) * ((i + 1.0f) / n), tm = 0.5f * (t0 + t1);
        tau += medium_sig(add(P, mul(d, tm))) * (t1 - t0); t0 = t1;
    }
    return tau;
}

// ------------------------------------------------------------------------------------------------------------------
// fog as a canonical froxel grid.  Cell (c, y, s): the point at separation s on the eye's ray through picture row y and
// copy coordinate c, unfolded through the water mirror.  Each cell stores extinction and in-scattered light, blended
// across the repeat edge like the surfaces, so the grid is periodic in c.  Every sample then marches its own ray
// through the grid up to its own depth: fog and light shafts get continuous depth, with no shadow rays per sample.
static int FG_NC, FG_NY, FG_NS; static float FG_S0, FG_S1;
static inline float zof(float s) { return D * s / (E - s); }
static void fog_cell(float c, float y, float s, float *out) {
    float Z = zof(s);
    V3 acc = V(0, 0, 0); float ws = 0, sig = 0;
    for (int k = -1; k <= 1; k++) {
        float w = pwin(c + k); if (w <= 1e-4f) continue;
        float x = XC + (c + k) * s;
        V3 dv = V(x - XC, y - YH, D); float dl = len(dv); V3 d = mul(dv, 1.0f / dl);
        float t = (Z + D) / d.z;
        float tw = (WATER && d.y > 1e-6f) ? (WY - EYEP.y) / d.y : 1e30f;
        V3 P, vdir; float Fw = 1; V3 tint = V(1, 1, 1);
        if (t < tw) { P = add(EYEP, mul(d, t)); vdir = d; }
        else {
            V3 Pw = add(EYEP, mul(d, tw)); vdir = V(d.x, -d.y, d.z); P = add(Pw, mul(vdir, t - tw));
            float cc = fabsf(d.y); Fw = clampf((WP[WAT_F0] + (1 - WP[WAT_F0]) * powf(1 - cc, 5)) * WP[WAT_REFL], 0, 1); tint = slot3(WP, WAT_TINT);
        }
        float sig_t; V3 scat, emis;
        medium_at(P, &sig_t, &scat, &emis);
        V3 Pm = P, vr = vdir;                  // CW: the cell is in the visible world; its light comes from the real one
        if (CW) { Pm = cw_real(P); vr = cw_dir_real(P, vdir); }
        if (k == 0 || ws == 0) sig = sig_t;
        V3 Ls = V(0, 0, 0);
        float tau_up = 0;
        if (sig_t > 1e-9f) {
            float g = FOGP[FOG_G], g2 = g * g;
            if (lum(SUN_C) > 0) {
                float mu = dot(vr, SUN_D);
                V3 sd = CW ? cw_dir_vis(P, SUN_D) : r2w(P, SUN_D);
                V3 tr = shadow_geo(Pm, CW ? SUN_D : sd, 1e9f);
                // the medium's own shadow toward the sun, and light scattered many times inside it (octaves of
                // weaker extinction, softer phase, smaller share: dense mist glows instead of going grey)
                float tau = (FOGP[FOG_SELF_SHADOW] > 0 && (tr.x + tr.y + tr.z) > 0) ? medium_tau(P, sd, FOGP[FOG_SHADOW_LEN], 12) : 0;
                int oct = (int)FOGP[FOG_OCTAVES];
                float acc_ph = 0, ea = 1, eb = 1, ec = 1;
                for (int o = 0; o <= oct; o++) {
                    float go = g * ec, go2 = go * go;
                    float ph = (1 - go2) / (4 * PI * powf(1 + go2 - 2 * go * mu, 1.5f));
                    ph = (1 - FOGP[FOG_ISO]) * ph + FOGP[FOG_ISO] / (4 * PI);
                    acc_ph += eb * ph * expf(-ea * tau);
                    ea *= 0.45f; eb *= 0.55f; ec *= 0.5f;
                }
                Ls = mul(vm(SUN_C, tr), acc_ph * dapple_at(Pm));
            }
            if (FOGP[FOG_SELF_SHADOW] > 0) tau_up = medium_tau(P, V(0, -1, 0), FOGP[FOG_SHADOW_LEN] * 0.5f, 6);
            int nl_, all_; const int *ids = lights_near(Pm, &nl_, &all_);
            for (int qq = 0; qq < nl_; qq++) {
                int li = all_ ? qq : ids[qq];
                const float *L = LT + li * 8;
                float lz = L[2], rr = L[7];
                float rw = WARP ? rr * 1.5f * maxf(wfac(P), wfac(V(L[0], L[1], L[2]))) : rr;
                int k0 = (int)floorf((Pm.x - L[0] - rw) / (A * lz)), k1 = (int)ceilf((Pm.x - L[0] + rw) / (A * lz));
                if (k1 - k0 > 10) {                        // a lamp reaching many repeats: its 11 copies nearest to P
                    int mid = (int)floorf((Pm.x - L[0]) / (A * lz) + 0.5f); k0 = mid - 5; k1 = mid + 5;
                }
                for (int q = k0; q <= k1; q++) {
                    V3 Lc = V(L[0] + q * A * lz, L[1], L[2]); V3 dl2 = WARP ? sub(unwarp(Lc), unwarp(P)) : sub(Lc, Pm); float dist = len(dl2);
                    if (dist > rr) continue;
                    V3 dn = mul(dl2, 1.0f / dist);
                    float mu2 = dot(vr, dn);
                    float ph2 = (1 - g2) / (4 * PI * powf(1 + g2 - 2 * g * mu2, 1.5f)) * 0.6f + 0.4f / (4 * PI);
                    float win = 1 - sstep(0.6f * rr, rr, dist);
                    V3 tr = WARP ? shadow(P, nrm(sub(Lc, P)), len(sub(Lc, P)) - L[3] * wfac(Lc) * 1.01f) : shadow(Pm, dn, dist - L[3] * 1.01f);
                    Ls = add(Ls, mul(vm(V(L[4], L[5], L[6]), tr), ph2 * win / maxf(dist * dist, 4 * L[3] * L[3])));
                }
            }
            Ls = add(Ls, mul(sky_irr(V(0, -1, 0)), FOGP[FOG_SKY_LIGHT] / (4 * PI) * 4 * expf(-0.6f * tau_up)));
            if (FOGP[FOG_GLOW] + FOGP[FOG_GLOW + 1] + FOGP[FOG_GLOW + 2] > 0) {          // a broad glow low in the sky, toward the sun's azimuth
                V3 gd = nrm(V(SUN_D.x, 0, SUN_D.z));
                float mu3 = dot(vdir, gd), g3 = FOGP[FOG_GLOW_G], g32 = g3 * g3;
                float ph3 = (1 - g32) / (4 * PI * powf(1 + g32 - 2 * g3 * mu3, 1.5f));
                Ls = add(Ls, mul(slot3(FOGP, FOG_GLOW), ph3));
            }
            Ls = add(vm(vm(Ls, tint), mul(scat, Fw)), vm(emis, mul(tint, Fw)));
        }
        acc = add(acc, mul(Ls, w)); ws += w;
    }
    out[0] = sig; out[1] = acc.x / ws; out[2] = acc.y / ws; out[3] = acc.z / ws;
}
void st_fog_grid(int nc, int ny, int ns, float s0, float s1) {
    if (LG_DIRTY) lgrid_build();
    free(FG); FG_NC = nc; FG_NY = ny; FG_NS = ns; FG_S0 = s0; FG_S1 = s1;
    FG_NK = (int)ceilf(ns / 0.75f); FG_DS = (s1 - s0) / FG_NK;
    free(FGK); FGK = malloc(sizeof(float) * 4 * FG_NK);
    for (int k = 0; k < FG_NK; k++) {
        float sa = s0 + k * FG_DS, sb = sa + FG_DS, sm = sa + 0.5f * FG_DS;
        float fs = (sm - s0) / (s1 - s0) * ns - 0.5f; int i0 = (int)floorf(fs); float ts = fs - i0;
        if (i0 < 0) { i0 = 0; ts = 0; } if (i0 > ns - 2) { i0 = ns - 2; ts = 1; } if (ns < 2) { i0 = 0; ts = 0; }
        FGK[k * 4 + 0] = (WARP || CW) ? real_depth(D + zof(sb)) - real_depth(D + zof(sa)) : zof(sb) - zof(sa);   // real lengths
        FGK[k * 4 + 1] = 1.0f / sm; FGK[k * 4 + 2] = (float)i0; FGK[k * 4 + 3] = ts;
    }
    FG = malloc(sizeof(float) * 4 * (size_t)nc * ny * ns);
    #pragma omp parallel for schedule(dynamic, 1) collapse(2)
    for (int kz = 0; kz < ns; kz++) for (int j = 0; j < ny; j++) {
        float s = s0 + (kz + 0.5f) * (s1 - s0) / ns, y = (j + 0.5f) * H / ny;
        for (int i = 0; i < nc; i++) fog_cell((i + 0.5f) / nc - 0.5f, y, s, FG + (((size_t)kz * ny + j) * nc + i) * 4);
    }
}
void st_fog_off(void) { free(FG); FG = 0; }
// The fog in front of a sample depends on its line of sight (picture x, y) and how deep it reaches (its separation).
// For each picture row the grid is first cut to a 2D slice (separation x copy coordinate) at that row; then every
// picture column marches its own line of sight once through the slice, writing the light gathered and the
// transmittance at every node.  A sample reads its column (interpolated between the two nearest) at its own depth.
static void fog_table(float y, float *SL, float *FT) {
    float fy = y / H * FG_NY - 0.5f; int y0 = (int)floorf(fy); float ty = fy - y0; int y1 = y0 + 1;
    if (y0 < 0) { y0 = 0; ty = 0; } if (y1 > FG_NY - 1) y1 = FG_NY - 1; if (y0 > FG_NY - 1) y0 = FG_NY - 1;
    for (int k = 0; k < FG_NS; k++) {
        const float *a = FG + (((size_t)k * FG_NY + y0) * FG_NC) * 4, *b = FG + (((size_t)k * FG_NY + y1) * FG_NC) * 4;
        float *o = SL + (size_t)k * FG_NC * 4;
        for (int i = 0; i < FG_NC * 4; i++) o[i] = a[i] + (b[i] - a[i]) * ty;
    }
    float dyy = y - YH;
    for (int x = 0; x < W; x++) {
        float xc = x + 0.5f - XC;
        float raylen = sqrtf(xc * xc + dyy * dyy + D * D) / D;
        float *o = FT + (size_t)x * (FG_NK + 1) * 4;
        float T = 1, Lr = 0, Lg = 0, Lb = 0;
        o[0] = 1; o[1] = o[2] = o[3] = 0;
        int s1off = FG_NS > 1 ? FG_NC * 4 : 0;
        for (int k = 0; k < FG_NK; k++) {
            const float *K = FGK + k * 4;
            float dt = K[0] * raylen;
            float c = xc * K[1]; c -= floorf(c + 0.5f);
            float fc = (c + 0.5f) * FG_NC - 0.5f; if (fc < 0) fc += FG_NC;
            int c0 = (int)fc; float tc = fc - c0; if (c0 >= FG_NC) c0 -= FG_NC;
            int c1 = c0 + 1; if (c1 >= FG_NC) c1 = 0;
            float ts = K[3];
            const float *r0 = SL + (size_t)K[2] * FG_NC * 4, *r1 = r0 + s1off;
            const float *p00 = r0 + c0 * 4, *p01 = r0 + c1 * 4, *p10 = r1 + c0 * 4, *p11 = r1 + c1 * 4;
            float v[4];
            for (int q = 0; q < 4; q++) {
                float lo = p00[q] + (p01[q] - p00[q]) * tc, hi = p10[q] + (p11[q] - p10[q]) * tc;
                v[q] = lo + (hi - lo) * ts;
            }
            float sig = v[0], st = expf(-sig * dt), f = sig > 1e-12f ? (1 - st) / sig : dt;
            Lr += v[1] * T * f; Lg += v[2] * T * f; Lb += v[3] * T * f; T *= st;
            o[(k + 1) * 4 + 0] = T; o[(k + 1) * 4 + 1] = Lr; o[(k + 1) * 4 + 2] = Lg; o[(k + 1) * 4 + 3] = Lb;
        }
    }
}
static V3 fog_apply(const float *FT, V3 col, float sep, float x) {
    float s_end = minf(sep, FG_S1);
    if (s_end <= FG_S0) return col;
    float u = (s_end - FG_S0) / FG_DS; int k = (int)floorf(u); float f = u - k;
    if (k >= FG_NK) { k = FG_NK - 1; f = 1; }
    float fx = x - 0.5f; int x0 = (int)floorf(fx); float tx = fx - x0; int x1 = x0 + 1;
    if (x0 < 0) { x0 = 0; tx = 0; } if (x1 > W - 1) x1 = W - 1; if (x0 > W - 1) x0 = W - 1;
    float r[4];
    for (int q = 0; q < 4; q++) {
        const float *a = FT + ((size_t)x0 * (FG_NK + 1) + k) * 4, *b = FT + ((size_t)x1 * (FG_NK + 1) + k) * 4;
        float va = a[q] + (a[4 + q] - a[q]) * f, vb = b[q] + (b[4 + q] - b[q]) * f;
        r[q] = va + (vb - va) * tx;
    }
    return V(r[1] + col.x * r[0], r[2] + col.y * r[0], r[3] + col.z * r[0]);
}

