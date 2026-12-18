// media.h - participating media: the height fog, shaped volumes, and the froxel grid that carries their light.

static int HFOG_ON;                    // the height fog is part of the medium (set by st_fog_params)
static float *FG;                      // the froxel grid (see THE FROXEL GRID; 0: no fog)
static int FG_NC, FG_NY, FG_NS;        // its size: copy coordinate x picture row x separation
static float FG_S0, FG_S1;             // the separations it spans
static int FG_NK;                      // march steps through it (see READING THE GRID)
static float FG_DS;                    // one step's separation
static float *FGK;                     // per step: depth covered, 1 / separation, grid slot and weight in s

// fbm noise rescaled to 0..1, periodic in x with period px
static inline float fbm01(float x, float y, float z, int px, int oct) { return fbmp(x, y, z, px, oct) * 0.5f + 0.5f; }

// Henyey-Greenstein phase function: the share of light turned through an angle of cosine mu (anisotropy g)
static inline float hg(float g, float mu) {
    float g2 = g * g;
    return (1 - g2) / (4 * PI * powf(1 + g2 - 2 * g * mu, 1.5f));
}

// ------------------------------------------------------------------------------------------------------------------
// HEIGHT FOG: low mist over the water plus haze, in soft lumps.  The lumps live in each repeat's own frame (periodic in
// the copy coordinate), so every repeat shows the same fog.
static float fog_density(V3 p) {
    float hgt = WY - p.y;                                                    // height above the water
    // (a layer with no height given is even, as thick at every height)
    float haze = FOGP[FOG_HAZE_H] > 0 ? FOGP[FOG_HAZE] * expf(-maxf(hgt, 0) / FOGP[FOG_HAZE_H]) : FOGP[FOG_HAZE];
    float base = FOGP[FOG_MIST_H] > 0 ? FOGP[FOG_MIST] * expf(-maxf(hgt, 0) / FOGP[FOG_MIST_H]) + haze
                                       : FOGP[FOG_MIST] + haze;
    float lump = 1;
    if (FOGP[FOG_LUMP_SIZE] > 0) {                                           // (no lump size: no lumps)
        int cells = (int)FOGP[FOG_LUMP_CELLS];
        float n = fbm01(copyc(p) * FOGP[FOG_LUMP_CELLS], p.y / FOGP[FOG_LUMP_SIZE], p.z / FOGP[FOG_LUMP_SIZE], cells,
                        4);
        lump = sstep(FOGP[FOG_LUMP_LEVEL], FOGP[FOG_LUMP_LEVEL] + 0.35f, n);
    }
    // the air thins out into the sky
    float fade = FOGP[FOG_FADE_Z1] > 0 ? 1 - sstep(FOGP[FOG_FADE_Z0], FOGP[FOG_FADE_Z1], p.z) : 1;
    return base * (FOGP[FOG_LUMP_FLOOR] + (1 - FOGP[FOG_LUMP_FLOOR]) * lump) * fade;
}

// ------------------------------------------------------------------------------------------------------------------
// VOLUMES: shaped, noisy pockets of medium - fog banks, cloud banks, mist pockets, glowing magical mist - placed in the
// canonical repeat and repeated like everything else (their density is periodic in the copy coordinate).  Per volume:
// the VOL_ slots in scene.h.
// the height fog and the medium's light: 32 floats (the FOG_ slots in scene.h)
void st_fog_params(const float *p) {
    memcpy(FOGP, p, sizeof(float) * 32);
    HFOG_ON = 1;
}

void st_volumes(int n, const float *p) {
    NVOL = n < MAXVOL ? (n > 0 ? n : 0) : MAXVOL;
    if (NVOL) memcpy(VOLP, p, sizeof(float) * VS * NVOL);
}

// the volume's distance measure in units of its half-size (1 on its outline): a box or an ellipsoid
static inline float vol_radius3(float dx, float dy, float dz, int box) {
    return box ? maxf(fabsf(dx), maxf(fabsf(dy), fabsf(dz))) : sqrtf(dx * dx + dy * dy + dz * dz);
}
// the same in height and depth alone (a band)
static inline float vol_radius2(float dy, float dz, int box) {
    return box ? maxf(fabsf(dy), fabsf(dz)) : sqrtf(dy * dy + dz * dz);
}

// The density from the smooth shape (base: 1 inside, falling to 0 at the outline) and the noise: lumps at the feature
// size (n), then wisps three times finer (n2, only read when there is noise) eating into the edges, so the outline is
// soft and torn, never a ruled line.
static float vol_shape(const float *Vp, float base, float n, float n2) {
    float amt = Vp[VOL_NOISE];
    float m = (1 - amt) + amt * sstep(0.25f, 0.75f, n);
    float d = base * m;
    if (amt > 0) d -= amt * 0.9f * (1 - base) * (1 - n2) + amt * 0.25f * (1 - n2) * (1 - n);
    return Vp[VOL_SIGMA] * clampf(d * (1 + 0.5f * amt), 0, 1);
}

// a band across the whole repeat, shaped in height and depth; its noise has VOL_BAND cells per repeat
static float vol_band(const float *Vp, V3 P) {
    V3 C = slot3(Vp, VOL_CENTRE);
    float dy = (P.y - C.y) / Vp[VOL_HALF + 1], dz = (P.z - C.z) / Vp[VOL_HALF + 2];
    float q = vol_radius2(dy, dz, (int)Vp[VOL_SHAPE] == 1);
    if (q >= 1) return 0;
    float base = 1 - sstep(1 - maxf(Vp[VOL_SOFT], 0.02f), 1, q);
    float sc = maxf(Vp[VOL_FEATURE], 1e-3f);
    int per = (int)Vp[VOL_BAND];
    float cp = copyc(P) * per;
    float n = fbm01(cp + Vp[VOL_SEED], P.y / sc, P.z / sc, per, 4);
    float n2 = 0;
    if (Vp[VOL_NOISE] > 0) n2 = fbm01(cp * 3 + Vp[VOL_SEED] + 11.3f, P.y * 3 / sc, P.z * 3 / sc, per * 3, 3);
    return vol_shape(Vp, base, n, n2);
}

// a blob: one shape per repeat, so the three copies nearest to P are summed
static float vol_blob(const float *Vp, V3 P) {
    V3 C = slot3(Vp, VOL_CENTRE);
    float soft = maxf(Vp[VOL_SOFT], 0.02f), sc = maxf(Vp[VOL_FEATURE], 1e-3f);
    int box = (int)Vp[VOL_SHAPE] == 1;
    int k0 = (int)floorf(copyc(P) - copyc(C) + 0.5f);
    float dens = 0;
    for (int k = k0 - 1; k <= k0 + 1; k++) {
        V3 r = sub(shear(P, (float)-k), C);                  // P moved into the volume's own repeat, about its centre
        float q = vol_radius3(r.x / Vp[VOL_HALF], r.y / Vp[VOL_HALF + 1], r.z / Vp[VOL_HALF + 2], box);
        if (q >= 1) continue;
        float base = 1 - sstep(1 - soft, 1, q);
        float n = fbm01(r.x / sc + 37.0f + Vp[VOL_SEED], r.y / sc, r.z / sc, 4096, 4);
        float n2 = 0;
        if (Vp[VOL_NOISE] > 0) n2 = fbm01(r.x * 3 / sc + 91.0f + Vp[VOL_SEED], r.y * 3 / sc, r.z * 3 / sc, 4096, 3);
        dens += vol_shape(Vp, base, n, n2);
    }
    return dens;
}

static float vol_one(const float *Vp, V3 P) { return Vp[VOL_BAND] > 0 ? vol_band(Vp, P) : vol_blob(Vp, P); }

static float vols_at(V3 P) {
    float d = 0;
    for (int i = 0; i < NVOL; i++) d += vol_one(VOLP + i * VS, P);
    return d;
}

// ------------------------------------------------------------------------------------------------------------------
// THE WHOLE MEDIUM: the height fog plus the volumes.

// Where the water is real (cw_round_water) the mist hugs the real plane, so a visible-world cell reads its height at
// its real point: read at the visible point, the cells between the visible water and the plane y = WY count as under
// water and get the full mist.  (Out of line: inlined, it changes how the callers fuse their arithmetic.)
static __attribute__((noinline)) float fog_density_rw(V3 P) { return fog_density(cw_real(P)); }
static inline float hfog_sig(V3 P) {
    if (!HFOG_ON) return 0;
    return (cw_round_water() ? fog_density_rw(P) : fog_density(P)) * FOGP[FOG_DENSITY];
}

// extinction, scattering (per channel) and emission at P, per engine unit
static void medium_at(V3 P, float *sig, V3 *scat, V3 *emis) {
    float rb = hfog_sig(P);
    float s = rb;
    V3 sc = V(rb * FOGP[FOG_ALBEDO], rb * FOGP[FOG_ALBEDO], rb * FOGP[FOG_ALBEDO]);
    V3 em = V(0, 0, 0);
    for (int i = 0; i < NVOL; i++) {
        const float *Vp = VOLP + i * VS;
        float d = vol_one(Vp, P);
        if (d <= 0) continue;
        s += d;
        sc = add(sc, mul(slot3(Vp, VOL_ALB), d));
        em = add(em, mul(slot3(Vp, VOL_EMIS), d));
    }
    *sig = s;
    *scat = sc;
    *emis = em;
}

static float medium_sig(V3 P) { return hfog_sig(P) + vols_at(P); }

// clips [*t0, *t1] of the ray o + t d to the slab in y and z that holds volume Vp (all its copies share it)
static void vol_slab_clip(const float *Vp, V3 o, V3 d, float *t0, float *t1) {
    float lo[2] = {Vp[VOL_CENTRE + 1] - Vp[VOL_HALF + 1], Vp[VOL_CENTRE + 2] - Vp[VOL_HALF + 2]};
    float hi[2] = {Vp[VOL_CENTRE + 1] + Vp[VOL_HALF + 1], Vp[VOL_CENTRE + 2] + Vp[VOL_HALF + 2]};
    float oo[2] = {o.y, o.z}, dd[2] = {d.y, d.z};
    for (int a = 0; a < 2 && *t0 < *t1; a++) {
        if (fabsf(dd[a]) < 1e-9f) {
            if (oo[a] < lo[a] || oo[a] > hi[a]) *t1 = -1;
            continue;
        }
        float ta = (lo[a] - oo[a]) / dd[a], tb = (hi[a] - oo[a]) / dd[a];
        if (ta > tb) {
            float tt = ta;
            ta = tb;
            tb = tt;
        }
        *t0 = maxf(*t0, ta);
        *t1 = minf(*t1, tb);
    }
}

// optical depth of the shaped volumes along a ray, marched only where the ray is inside a volume's height and depth
// range
static float vol_tau(V3 o, V3 d, float L) {
    float tau = 0;
    for (int i = 0; i < NVOL; i++) {
        const float *Vp = VOLP + i * VS;
        float t0 = 0, t1 = L;
        vol_slab_clip(Vp, o, d, &t0, &t1);
        if (t1 <= t0) continue;
        int n = 10;
        float dt = (t1 - t0) / n;
        for (int k = 0; k < n; k++) tau += vol_one(Vp, add(o, mul(d, t0 + (k + 0.5f) * dt))) * dt;
    }
    return tau;
}

// optical depth of the whole medium from P toward direction d over length L, in n steps that grow with the distance
// (for the medium's own shadows)
static float medium_tau(V3 P, V3 d, float L, int n) {
    float tau = 0, t0 = 0;
    for (int i = 0; i < n; i++) {
        float t1 = L * ((i + 1.0f) / n) * ((i + 1.0f) / n), tm = 0.5f * (t0 + t1);
        tau += medium_sig(add(P, mul(d, tm))) * (t1 - t0);
        t0 = t1;
    }
    return tau;
}

// ------------------------------------------------------------------------------------------------------------------
// THE FROXEL GRID.  Cell (c, y, s): the point at separation s on the eye's ray through picture row y and copy
// coordinate c, unfolded through the water mirror.  Each cell stores extinction and in-scattered light, blended across
// the repeat edge like the surfaces, so the grid is periodic in c.  Every sample then marches its own ray through the
// grid up to its own depth: fog and light shafts get continuous depth, with no shadow rays per sample.

static inline float zof(float s) { return D * s / (E - s); }        // the depth Z seen at separation s

// The phase of sunlight, with the medium's optical depth tau toward the sun.  Light scattered many times inside the
// medium is added as octaves of weaker extinction, softer phase and smaller share: dense mist glows instead of going
// grey.
static float fog_sun_phase(float mu, float tau) {
    float g = FOGP[FOG_G];
    int oct = (int)FOGP[FOG_OCTAVES];
    float acc_ph = 0, ea = 1, eb = 1, ec = 1;
    for (int o = 0; o <= oct; o++) {
        float ph = hg(g * ec, mu);
        ph = (1 - FOGP[FOG_ISO]) * ph + FOGP[FOG_ISO] / (4 * PI);
        acc_ph += eb * ph * expf(-ea * tau);
        ea *= 0.45f;
        eb *= 0.55f;
        ec *= 0.5f;
    }
    return acc_ph;
}

// Sunlight scattered toward vr at P (Pm: P in the modelled world, where shadows are traced), shadowed by the scene and,
// with FOG_SELF_SHADOW, by the medium itself.
static V3 fog_sun_light(V3 P, V3 Pm, V3 vr) {
    if (lum(SUN_C) <= 0) return V(0, 0, 0);
    float mu = dot(vr, SUN_D);
    V3 sd = CW ? cw_dir_vis(P, SUN_D) : r2w(P, SUN_D);
    V3 tr = shadow_geo(Pm, CW ? SUN_D : sd, 1e9f);
    int self_shadow = FOGP[FOG_SELF_SHADOW] > 0 && (tr.x + tr.y + tr.z) > 0;
    float tau = self_shadow ? medium_tau(P, sd, FOGP[FOG_SHADOW_LEN], 12) : 0;
    return mul(vm(SUN_C, tr), fog_sun_phase(mu, tau) * dapple_at(Pm));
}

// The copies [k0, k1] of lamp L whose range may reach P: a lamp reaching many repeats keeps its 11 copies nearest to P.
static void fog_lamp_copies(const float *L, V3 P, V3 Pm, int *k0, int *k1) {
    V3 Lp = light_pos(L);
    float range = L[LIGHT_RANGE];
    float rw = WARP ? range * 1.5f * maxf(wfac(P), wfac(Lp)) : range;
    *k0 = (int)floorf((Pm.x - Lp.x - rw) / (A * Lp.z));
    *k1 = (int)ceilf((Pm.x - Lp.x + rw) / (A * Lp.z));
    if (*k1 - *k0 > 10) {
        int mid = (int)floorf((Pm.x - Lp.x) / (A * Lp.z) + 0.5f);
        *k0 = mid - 5;
        *k1 = mid + 5;
    }
}

// Lamp light scattered toward vr at P, added to acc: every copy of every lamp in range, faded out toward the edge of
// its range, with a phase softened toward isotropic.
static V3 fog_lamp_light(V3 acc, V3 P, V3 Pm, V3 vr) {
    float g = FOGP[FOG_G];
    int nl, all;
    const int *ids = lights_near(Pm, &nl, &all);
    for (int i = 0; i < nl; i++) {
        const float *L = light_at(all ? i : ids[i]);
        float radius = L[LIGHT_RADIUS], range = L[LIGHT_RANGE];
        int k0, k1;
        fog_lamp_copies(L, P, Pm, &k0, &k1);
        for (int q = k0; q <= k1; q++) {
            V3 Lc = light_copy(L, (float)q);
            V3 dl = WARP ? sub(unwarp(Lc), unwarp(P)) : sub(Lc, Pm);
            float dist = len(dl);
            if (dist > range) continue;
            V3 dn = mul(dl, 1.0f / dist);
            float ph = hg(g, dot(vr, dn)) * 0.6f + 0.4f / (4 * PI);
            float win = light_win(L, dist);
            V3 tr = WARP ? shadow(P, nrm(sub(Lc, P)), len(sub(Lc, P)) - radius * wfac(Lc) * 1.01f)
                         : shadow(Pm, dn, dist - radius * 1.01f);
            acc = add(acc, mul(vm(light_col(L), tr), ph * win / maxf(dist * dist, 4 * radius * radius)));
        }
    }
    return acc;
}

// Sky light scattered toward vdir, added to Ls: the sky above (dimmed by the medium's own optical depth tau_up above
// the point), and a broad glow low in the sky toward the sun's azimuth.
static V3 fog_sky_light(V3 Ls, V3 vdir, float tau_up) {
    Ls = add(Ls, mul(sky_irr(V(0, -1, 0)), FOGP[FOG_SKY_LIGHT] / (4 * PI) * 4 * expf(-0.6f * tau_up)));
    if (FOGP[FOG_GLOW] + FOGP[FOG_GLOW + 1] + FOGP[FOG_GLOW + 2] > 0) {
        V3 gd = nrm(V(SUN_D.x, 0, SUN_D.z));
        Ls = add(Ls, mul(slot3(FOGP, FOG_GLOW), hg(FOGP[FOG_GLOW_G], dot(vdir, gd))));
    }
    return Ls;
}

// One cell: out = extinction (the central copy's), then the light the medium scatters toward the eye, blended across
// the repeat edge.  The eye ray, the water's reflection and the final mix stay together in this function: split apart,
// the compiler fuses their multiply-adds differently and the result changes in its last bit.
// a fog cell's line of sight d meets the water at length tw; where the water is real (cw_round_water) the cell, in
// the visible world, meets it at its global-map place.  (Out of line: in fog_cell it changes how the compiler fuses
// that function's arithmetic.)
static __attribute__((noinline)) float fog_water_t(V3 d, float tw) {
    if (tw > 1e29f) return tw;
    float dw = maxf(tw * d.z, 1e-3f);
    return tw * (WG != 1.0f ? vis_depth(dw) : dw) / dw;
}
static void fog_cell(float c, float y, float s, float *out) {
    float Z = zof(s);
    V3 acc = V(0, 0, 0);
    float ws = 0, sig = 0;
    for (int k = -1; k <= 1; k++) {
        float w = pwin(c + k);
        if (w <= 1e-4f) continue;
        // the point at depth Z on the eye's ray; a ray that meets the water goes on reflected (vdir), and the light
        // found there reaches the eye as the water's Fresnel reflection (Fw), tinted
        float x = XC + (c + k) * s;
        V3 dv = V(x - XC, y - YH, D);
        float dl = len(dv);
        V3 d = mul(dv, 1.0f / dl);
        float t = (Z + D) / d.z;
        float tw = (WATER && d.y > 1e-6f) ? (WY - EYEP.y) / d.y : 1e30f;
        if (cw_round_water()) tw = fog_water_t(d, tw);
        V3 P, vdir;
        float Fw = 1;
        V3 tint = V(1, 1, 1);
        if (t < tw) {
            P = add(EYEP, mul(d, t));
            vdir = d;
        } else {
            V3 Pw = add(EYEP, mul(d, tw));
            vdir = V(d.x, -d.y, d.z);
            P = add(Pw, mul(vdir, t - tw));
            Fw = water_fresnel(fabsf(d.y));
            tint = slot3(WP, WAT_TINT);
        }
        float sig_t;
        V3 scat, emis;
        medium_at(P, &sig_t, &scat, &emis);
        if (k == 0 || ws == 0) sig = sig_t;
        V3 Ls = V(0, 0, 0);
        if (sig_t > 1e-9f) {
            V3 Pm = P, vr = vdir;          // CW: the cell is in the visible world; its light comes from the real one
            if (CW) {
                Pm = cw_real(P);
                vr = cw_dir_real(P, vdir);
            }
            Ls = fog_sun_light(P, Pm, vr);
            float tau_up = 0;
            if (FOGP[FOG_SELF_SHADOW] > 0) tau_up = medium_tau(P, V(0, -1, 0), FOGP[FOG_SHADOW_LEN] * 0.5f, 6);
            Ls = fog_lamp_light(Ls, P, Pm, vr);
            Ls = fog_sky_light(Ls, vdir, tau_up);
            Ls = add(vm(vm(Ls, tint), mul(scat, Fw)), vm(emis, mul(tint, Fw)));
        }
        acc = add(acc, mul(Ls, w));
        ws += w;
    }
    out[0] = sig;
    out[1] = acc.x / ws;
    out[2] = acc.y / ws;
    out[3] = acc.z / ws;
}

// March step k of the per-row fog table (FGK): the depth it covers (real lengths), 1 / its middle separation, and the
// grid slot below it in separation with the weight of the one above.
static void fog_step(int k, int ns, float s0, float s1, float *K) {
    float sa = s0 + k * FG_DS, sb = sa + FG_DS, sm = sa + 0.5f * FG_DS;
    float fs = (sm - s0) / (s1 - s0) * ns - 0.5f;
    int i0 = (int)floorf(fs);
    float ts = fs - i0;
    if (i0 < 0) {
        i0 = 0;
        ts = 0;
    }
    if (i0 > ns - 2) {
        i0 = ns - 2;
        ts = 1;
    }
    if (ns < 2) {
        i0 = 0;
        ts = 0;
    }
    K[0] = (WARP || CW) ? real_depth(D + zof(sb)) - real_depth(D + zof(sa)) : zof(sb) - zof(sa);
    K[1] = 1.0f / sm;
    K[2] = (float)i0;
    K[3] = ts;
}

// (st_round by default, building the visible world at the render, builds this grid again on it: round_auto)
void st_fog_grid(int nc, int ny, int ns, float s0, float s1) {
    if (LG_DIRTY) lgrid_build();
    free(FG);
    FG_NC = nc;
    FG_NY = ny;
    FG_NS = ns;
    FG_S0 = s0;
    FG_S1 = s1;
    FG_NK = (int)ceilf(ns / 0.75f);
    FG_DS = (s1 - s0) / FG_NK;
    free(FGK);
    FGK = malloc(sizeof(float) * 4 * FG_NK);
    for (int k = 0; k < FG_NK; k++) fog_step(k, ns, s0, s1, FGK + k * 4);
    FG = malloc(sizeof(float) * 4 * (size_t)nc * ny * ns);
    #pragma omp parallel for schedule(dynamic, 1) collapse(2)
    for (int kz = 0; kz < ns; kz++) for (int j = 0; j < ny; j++) {
        float s = s0 + (kz + 0.5f) * (s1 - s0) / ns, y = (j + 0.5f) * H / ny;
        for (int i = 0; i < nc; i++) fog_cell((i + 0.5f) / nc - 0.5f, y, s, FG + (((size_t)kz * ny + j) * nc + i) * 4);
    }
}

void st_fog_off(void) {
    free(FG);
    FG = 0;
}

// ------------------------------------------------------------------------------------------------------------------
// READING THE GRID.  The fog in front of a sample depends on its line of sight (picture x, y) and how deep it reaches
// (its separation).  For each picture row the grid is first cut to a 2D slice (separation x copy coordinate) at that
// row; then every picture column marches its own line of sight once through the slice, writing the light gathered and
// the transmittance at every node.  A sample reads its column (interpolated between the two nearest) at its own depth.

// the two nodes (0 .. n - 1) around position f in node units, clamped at both ends; *t: the weight of the second
static inline int fog_nodes(float f, int n, int *i1, float *t) {
    int i0 = (int)floorf(f);
    *t = f - i0;
    *i1 = i0 + 1;
    if (i0 < 0) {
        i0 = 0;
        *t = 0;
    }
    if (*i1 > n - 1) *i1 = n - 1;
    if (i0 > n - 1) i0 = n - 1;
    return i0;
}

// SL: the grid at picture row y (FG_NS x FG_NC cells)
static void fog_slice(float y, float *SL) {
    int y1;
    float ty;
    int y0 = fog_nodes(y / H * FG_NY - 0.5f, FG_NY, &y1, &ty);
    for (int k = 0; k < FG_NS; k++) {
        const float *a = FG + (((size_t)k * FG_NY + y0) * FG_NC) * 4, *b = FG + (((size_t)k * FG_NY + y1) * FG_NC) * 4;
        float *o = SL + (size_t)k * FG_NC * 4;
        for (int i = 0; i < FG_NC * 4; i++) o[i] = a[i] + (b[i] - a[i]) * ty;
    }
}

// the slice at march step K, for the line of sight at picture offset xc: v = extinction, light
static void fog_slice_at(const float *SL, const float *K, float xc, float *v) {
    float c = xc * K[1];
    c -= floorf(c + 0.5f);
    float fc = (c + 0.5f) * FG_NC - 0.5f;
    if (fc < 0) fc += FG_NC;
    int c0 = (int)fc;
    float tc = fc - c0;
    if (c0 >= FG_NC) c0 -= FG_NC;
    int c1 = c0 + 1;
    if (c1 >= FG_NC) c1 = 0;
    float ts = K[3];
    const float *r0 = SL + (size_t)K[2] * FG_NC * 4, *r1 = r0 + (FG_NS > 1 ? FG_NC * 4 : 0);
    const float *p00 = r0 + c0 * 4, *p01 = r0 + c1 * 4, *p10 = r1 + c0 * 4, *p11 = r1 + c1 * 4;
    for (int q = 0; q < 4; q++) {
        float lo = p00[q] + (p01[q] - p00[q]) * tc, hi = p10[q] + (p11[q] - p10[q]) * tc;
        v[q] = lo + (hi - lo) * ts;
    }
}

// FT: per picture column, at every node of the march, the transmittance and the light gathered so far
static void fog_table(float y, float *SL, float *FT) {
    fog_slice(y, SL);
    float dyy = y - YH;
    for (int x = 0; x < W; x++) {
        float xc = x + 0.5f - XC;
        float raylen = sqrtf(xc * xc + dyy * dyy + D * D) / D;
        float *o = FT + (size_t)x * (FG_NK + 1) * 4;
        float T = 1, Lr = 0, Lg = 0, Lb = 0;
        o[0] = 1;
        o[1] = o[2] = o[3] = 0;
        for (int k = 0; k < FG_NK; k++) {
            const float *K = FGK + k * 4;
            float dt = K[0] * raylen;
            float v[4];
            fog_slice_at(SL, K, xc, v);
            float sig = v[0], st = expf(-sig * dt), f = sig > 1e-12f ? (1 - st) / sig : dt;
            Lr += v[1] * T * f;
            Lg += v[2] * T * f;
            Lb += v[3] * T * f;
            T *= st;
            float *ok = o + (k + 1) * 4;
            ok[0] = T;
            ok[1] = Lr;
            ok[2] = Lg;
            ok[3] = Lb;
        }
    }
}

// col seen through the fog of the line of sight at picture x, up to separation sep
static V3 fog_apply(const float *FT, V3 col, float sep, float x) {
    float s_end = minf(sep, FG_S1);
    if (s_end <= FG_S0) return col;
    float u = (s_end - FG_S0) / FG_DS;
    int k = (int)floorf(u);
    float f = u - k;
    if (k >= FG_NK) {
        k = FG_NK - 1;
        f = 1;
    }
    int x1;
    float tx;
    int x0 = fog_nodes(x - 0.5f, W, &x1, &tx);
    const float *a = FT + ((size_t)x0 * (FG_NK + 1) + k) * 4, *b = FT + ((size_t)x1 * (FG_NK + 1) + k) * 4;
    float r[4];
    for (int q = 0; q < 4; q++) {
        float va = a[q] + (a[4 + q] - a[q]) * f, vb = b[q] + (b[4 + q] - b[q]) * f;
        r[q] = va + (vb - va) * tx;
    }
    return V(r[1] + col.x * r[0], r[2] + col.y * r[0], r[3] + col.z * r[0]);
}
