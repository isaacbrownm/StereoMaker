// sky.h - the sky: gradient, HDRI panorama, clouds, stars, sky irradiance.
// Part of stracer.c (a unity build): included in order, never on its own.
//
// Radiance by direction (Y is down, so "up" is -Y and a direction's elevation is e = -d.y).  Everything in the sky
// lies at infinity and is laid out in the copy coordinate u = d.x / (A d.z), periodic per repeat: every repeat shows
// the same sky, and the sky joins its own copies.

// ------------------------------------------------------------------------------------------------------------------
// shared state and small helpers
static int SKY_LITE;                 // per thread: bounce rays see the clouds' average, not their detail
static float CL_UOVR = 1e30f;        // per thread: a cloud deck point's own copy coordinate (1e30: none, use the ray's)
static float SKY_SEP = 0;            // per thread: the separation of the sky sample being shaded (render.h)
#pragma omp threadprivate(SKY_LITE, CL_UOVR, SKY_SEP)

// the copy coordinate of a sky direction; on the deck (render.h sets CL_UOVR) the deck point's own
static inline float sky_u(V3 d) { return CL_UOVR < 1e29f ? CL_UOVR : copyc(d); }

// the cloud deck's height in the pattern's units: a direction at elevation e meets it at ground distance (this / e)
static inline float deck_height(void) { return maxf(SKYP[SKY_DECK_H] > 0 ? SKYP[SKY_DECK_H] : 1.0f, 0.05f); }

// the water's reflectance at cos(incidence) c: Schlick's Fresnel, scaled by the water's reflectance setting
static inline float water_fresnel(float c) {
    return clampf((WP[WAT_F0] + (1 - WP[WAT_F0]) * powf(1 - c, 5)) * WP[WAT_REFL], 0, 1);
}

// the sun disc's limb darkening at mu = cos(angle to the sun's centre), inside the disc
static inline float sun_limb(float mu) {
    float r = (1 - mu) / (1 - SUN_COS);          // distance from the centre, in disc radii
    return 1 - 0.6f * r * r;
}

// ------------------------------------------------------------------------------------------------------------------
// HDRI SKY: an equirectangular panorama (RGBE), camera-relative: its middle column is straight ahead, turned by ENV_ROT
// to the right.  It lights the scene from the whole sphere.  The visible sky is its true slice straight ahead (one
// repeat is about E / D radians wide), tiled like every other part of the backdrop, with a wider blend across the
// repeat edges (ENV_BLEND) so the slice's two ends cross-fade instead of meeting at a seam.
static int ENV;                      // a panorama is loaded
static int ENV_W, ENV_H;             // its size, pixels
static unsigned char *ENVPX;         // its pixels, RGBE
static float ENV_ROT;                // its turn to the right (radians)
static float ENV_STR = 1;            // its brightness
static int ENV_BACK = 1;             // shown as the backdrop (0: the procedural sky is shown, the panorama only lights)
static float ENV_BLEND = 0.25f;      // the cross-fade across the repeat edges of the visible slice
static float ENV_DISC;               // the sun disc's brightness added to it
#define ENV_LW 128
#define ENV_LH 64
static float ENV_LR[ENV_LW * ENV_LH * 3];         // the panorama averaged down, for irradiance and bounce light

static inline V3 rgbe_px(const unsigned char *p) {
    if (!p[3]) return V(0, 0, 0);
    float f = ldexpf(1.0f, (int)p[3] - 136);
    return V((p[0] + 0.5f) * f, (p[1] + 0.5f) * f, (p[2] + 0.5f) * f);
}

static inline void env_uv(V3 d, float *u, float *v) {
    float az = atan2f(d.x, d.z) + ENV_ROT, el = asinf(clampf(-d.y, -1, 1));
    *u = az / (2 * PI) + 0.5f;
    *u -= floorf(*u);
    *v = 0.5f - el / PI;
}

// the four texels and weights of a bilinear lookup in a w x h panorama: wraps around in x, clamps in y
typedef struct { int xa, xb, y0, y1; float tx, ty; } EnvTap;

static inline EnvTap env_tap(V3 d, int w, int h) {
    float u, v;
    env_uv(d, &u, &v);
    float fx = u * w - 0.5f, fy = clampf(v * h - 0.5f, 0, h - 1.001f);
    int x0 = (int)floorf(fx), y0 = (int)fy;
    EnvTap k;
    k.tx = fx - x0;
    k.ty = fy - y0;
    k.xa = ((x0 % w) + w) % w;
    k.xb = (k.xa + 1) % w;
    k.y0 = y0;
    k.y1 = y0 + 1 < h ? y0 + 1 : y0;
    return k;
}

static inline V3 env_px(int x, int y) { return rgbe_px(ENVPX + ((size_t)y * ENV_W + x) * 4); }
static inline V3 env_lr_px(int x, int y) { return slot3(ENV_LR, (y * ENV_LW + x) * 3); }

static V3 env_at(V3 d) {             // the panorama in direction d
    EnvTap k = env_tap(d, ENV_W, ENV_H);
    V3 a = mix3(env_px(k.xa, k.y0), env_px(k.xb, k.y0), k.tx);
    V3 b = mix3(env_px(k.xa, k.y1), env_px(k.xb, k.y1), k.tx);
    return mul(mix3(a, b, k.ty), ENV_STR);
}

static V3 env_lr(V3 d) {             // the panorama averaged down, in direction d
    EnvTap k = env_tap(d, ENV_LW, ENV_LH);
    V3 a = mix3(env_lr_px(k.xa, k.y0), env_lr_px(k.xb, k.y0), k.tx);
    V3 b = mix3(env_lr_px(k.xa, k.y1), env_lr_px(k.xb, k.y1), k.tx);
    return mul(mix3(a, b, k.ty), ENV_STR);
}

static V3 env_sky(V3 d, int with_sun) {     // the panorama, with the sun's disc drawn in when it is lit
    V3 c = env_at(d);
    if (with_sun && lum(SUN_C) > 0) {
        float mu = dot(d, SUN_D);
        if (mu > SUN_COS) c = add(c, mul(SUN_C, ENV_DISC * sun_limb(mu)));
    }
    return c;
}

// ------------------------------------------------------------------------------------------------------------------
// CLOUDS: a lit cloud layer in true perspective, still at infinity (every repeat shows the same sky).  The layer is a
// sheet of cloud seen from below; a direction at elevation e meets it at ground distance Z ~ 1/e.  Its pattern lives in
// (copy coordinate u, log Z): periodic in u, so the sky joins its own copies.  Cells per repeat double each time Z
// doubles (two levels blended, as surface detail does), so a cloud keeps its world size: wide and tall overhead, small
// and flattened toward the horizon, as a real deck in perspective.
// Types (SKY_CLOUD_TYPE): 1 cumulus (heaped, billowing), 2 stratocumulus (a broken deck of rolls), 3 cirrus (wisps).
//
// CLOUD BODY.  A flat sheet in perspective is squashed by the sine of its elevation: low in the sky - which is all the
// sky a landscape picture shows - every cloud would be a horizontal dash, and horizontal dashes carry no horizontal
// disparity: nothing for two eyes to match.  Real clouds are not flat: below the elevation where the squash would pass
// their own height-to-width ratio (CL_ASPECT) one sees their sides, and they stop flattening.  So past that distance
// the pattern's depth coordinate grows with the logarithm of distance (a conformal map: a cell keeps the aspect
// CL_ASPECT on screen while it goes on shrinking toward the horizon).  CL_ASPECT = 0: the flat sheet.
static float CL_ASPECT = 0.5f;               // the cloud body's height-to-width ratio (0: a flat sheet)
static __thread int CL_FLAT;                 // per thread: marched columns have real height, so keep the true sheet

void st_cloud_aspect(float a) { CL_ASPECT = a; }

// the deck's settings, with their defaults
typedef struct {
    int type;              // SKY_CLOUD_TYPE
    float cov, soft;       // coverage, edge softness
    float seed;
    float sigma;           // extinction
    float R;               // layer height / cloud size
} CloudDeck;

static CloudDeck cloud_deck(void) {
    CloudDeck k;
    k.type = (int)SKYP[SKY_CLOUD_TYPE];
    k.cov = SKYP[SKY_CLOUD_COVER];
    k.soft = maxf(SKYP[SKY_CLOUD_SOFT], 0.05f);
    k.seed = SKYP[SKY_CLOUD_SEED];
    k.sigma = SKYP[SKY_CLOUD_SIGMA] > 0 ? SKYP[SKY_CLOUD_SIGMA] : 4.0f;
    k.R = SKYP[SKY_CLOUD_R] > 0 ? SKYP[SKY_CLOUD_R] : 2.5f;
    return k;
}

// periodic cellular noise (F1, about 0..1), period px in x: the billows of a cloud deck that joins its own copies
static float worley2p(float x, float y, int px, float seed) {
    int ix = (int)floorf(x), iy = (int)floorf(y);
    float best = 9;
    uint32_t sd = hash32((uint32_t)(seed * 1000.0f));
    for (int a = -1; a <= 1; a++) {
        for (int b = -1; b <= 1; b++) {
            int cx = ix + a, cy = iy + b, wx = px > 0 ? ((cx % px) + px) % px : cx;
            uint32_t h = hash32((uint32_t)wx * 73856093u ^ (uint32_t)cy * 19349663u ^ sd);
            float fx = cx + (h & 0xffff) / 65536.0f, fy = cy + (hash32(h) & 0xffff) / 65536.0f;   // the cell's point
            float dx = x - fx, dy = y - fy, d2 = dx * dx + dy * dy;
            if (d2 < best) best = d2;
        }
    }
    return sqrtf(best);
}

// a pattern's cells per repeat pc, in whole powers of two (capped at 2^Lmax): the level k below it, and the smooth
// blend weight toward level k + 1
static inline float pow2_level(float pc, float Lmax, int *k) {
    float L = log2f(pc);
    if (L > Lmax) L = Lmax;
    *k = (int)floorf(L);
    float fr = L - *k;
    return fr * fr * (3 - 2 * fr);
}

// billows: inverted cellular noise, the 'cauliflower' of cumulus (Perlin-Worley, as in Schneider's Nubis and Singh &
// Kumar 2025, arXiv 2502.08107), eroded at a finer scale so edges fray instead of blur.  Each scale fades in only
// where its cells span a few pixels (mn: the level's cell size in pixels); 0.55 is the mean it fades from.
static float cloud_billows(float qx, float qy, int per, float mn, int type, float seed) {
    float wb = clampf((mn / 2.0f - 1.5f) / 2.5f, 0, 1), we = clampf((mn / 6.0f - 1.5f) / 2.5f, 0, 1);
    if (wb <= 0) return 0.55f;
    float b = 1 - worley2p(qx * 2.0f + 1.7f, qy * 2.0f, per * 2, seed + 4.4f) * 1.35f;
    if (we > 0) {
        float erode = 1 - worley2p(qx * 6.0f, qy * 6.0f, per * 6, seed + 9.7f);
        b -= we * 0.35f * erode * (type == 1 ? 1.0f : 0.5f);
    }
    return 0.55f + (b - 0.55f) * wb;
}

// the deck's pattern (about 0..1) at one level: (qx, qy) in cells, per cells per repeat, mn the cell size in pixels
static float cloud_pattern(float qx, float qy, int per, float mn, int type, float seed) {
    if (type == 3) {                                            // cirrus: long streaks, combed sideways
        float w = fbmp_bl(qx * 0.5f, qy * 2.2f, seed + 3.3f, per / 2 > 0 ? per / 2 : 1, 4, mn / 2.2f);
        float fine = fbmp_bl(qx * 2.0f + 2.0f * w, qy * 6.0f, seed + 9.1f, per * 2, 3, mn / 6.0f);
        return 0.5f + 0.9f * w + 0.35f * fine;
    }
    float a = fbmp_bl(qx, qy, seed, per, 5, mn);
    float b = cloud_billows(qx, qy, per, mn, type, seed);
    float n = 0.5f + (type == 2 ? 0.95f * a + 0.10f * (b - 0.55f) : 0.85f * a + 0.28f * (b - 0.55f));
    if (type == 2) n += 0.15f * sinf(qy * 2.2f + 3.0f * a);     // stratocumulus: rolls across the view
    return n;
}

// the pattern's depth coordinate at ground distance Zh: the true distance, or past the cloud body's distance its
// logarithm (see CLOUD BODY)
static inline float cloud_body_z(float Zh) {
    float Zq = Zh;
    if (CL_ASPECT > 0 && !CL_FLAT) {
        float Za = deck_height() / CL_ASPECT;
        if (Zh > Za) Zq = Za * (1 + logf(Zh / Za));
    }
    return Zq;
}

// a cell's height on the picture as a share of its width: the sheet's own perspective (sin of the elevation), held up
// by the cloud body's aspect; a marched column keeps its full width
static inline float cloud_squash(float Zh) {
    float hsq = deck_height() / maxf(Zh, 1e-3f);
    if (CL_FLAT) {
        hsq = 1;
    } else if (CL_ASPECT > 0 && hsq < CL_ASPECT) {
        hsq = CL_ASPECT;
    }
    if (hsq > 1) hsq = 1;
    return hsq;
}

// cloud density (0..1) at copy coordinate u and ground distance Zh (in layer heights); R: layer height / cloud size
static float cloud_dens(float u, float Zh, int type, float seed, float R, float cov, float soft) {
    // cells per repeat at that distance: the repeat's width there over the cloud size (A Zh R), two levels blended
    int k;
    float fr = pow2_level(maxf(A * Zh * R, 1.0f), 8, &k);
    float Zq = cloud_body_z(Zh);
    float hsq = cloud_squash(Zh);
    float out = 0;
    for (int j = 0; j < 2; j++) {
        int per = 1 << (k + j);
        float qx = u * per, qy = Zq * R;                        // isotropic on the layer (exactly so at pc = per)
        float mn = E / per * hsq;                               // a cell's smaller side on the picture, pixels
        float n = cloud_pattern(qx, qy, per, mn, type, seed);
        float d = sstep(1 - cov, 1 - cov + soft, n);
        out += (j ? fr : 1 - fr) * d;
    }
    return out;
}

// ------------------------------------------------------------------------------------------------------------------
// cloud lighting shared by the flat layer and the columns: a phase function with a strong forward lobe (silver linings
// toward the sun), multiple scattering in octaves, the afterglow from below at dusk, and aerial perspective

// dual-lobe Henyey-Greenstein phase at mu = cos(angle to the sun): a forward lobe and a soft back lobe; about 1 on
// average, up to about 3 near the sun
static inline float cloud_phase(float mu) {
    float g1 = 0.78f, g2 = -0.25f;
    float hg1 = (1 - g1 * g1) / powf(1 + g1 * g1 - 2 * g1 * mu, 1.5f);
    float hg2 = (1 - g2 * g2) / powf(1 + g2 * g2 - 2 * g2 * mu, 1.5f);
    return 0.30f * hg1 + 0.70f * hg2;
}

static inline float sun_up(void) { return sstep(-0.02f, 0.06f, -SUN_D.y); }      // 1 by day, 0 once the sun has set

// the light on a cloud's sunlit side: the sky's lit-cloud colour plus the sun itself
static inline V3 cloud_sunlit(float sunup) {
    return add(mul(slot3(SKYP, SKY_CLOUD_LIT), 0.45f), mul(SUN_C, 0.13f * sunup));
}

// multiple scattering through optical depth tau, in n octaves: each with weaker extinction (times ka), a smaller share
// (times kb) and a flatter phase than the last - so clouds glow and never go grey
static inline float cloud_octaves(float tau, float ph, int n, float ka, float kb) {
    float ms = 0, ea = 1, eb = 1;
    for (int o = 0; o < n; o++) {
        ms += eb * expf(-tau * ea) * (o == 0 ? ph : 1.0f + (ph - 1) * 0.3f);
        ea *= ka;
        eb *= kb;
    }
    return ms;
}

// the afterglow / a low sun lighting the undersides from the horizon at dusk: the strength of the sky's glow colour
static inline float cloud_afterglow(float mu) {
    float lowsun = sstep(0.12f, -0.02f, -SUN_D.y) * sstep(-0.25f, 0.4f, mu);
    return SKYP[SKY_GLOW_STR] * lowsun * 0.35f;
}

// a cloud's opacity on the picture.  Aerial perspective: the far deck dissolves into the sky behind it (fading it
// into a fixed horizon colour left far clouds dark against a sunset glow, their pixel-sized cores showing as specks),
// and it is gone at the horizon itself.
static inline float cloud_opacity(float alpha, float e) {
    float haze = expf(-e * 28.0f);
    return alpha * SKYP[SKY_CLOUD_ALPHA] * (1 - 0.6f * haze) * (1 - 0.75f * haze) * sstep(0.0005f, 0.006f, e);
}

// ------------------------------------------------------------------------------------------------------------------
// CLOUD COLUMNS: cumulus with a body.  The flat layer is a sheet: seen from below every cloud is a flat cut-out, and
// toward the horizon they shrink into thin dashes.  Here each cloud of the deck's pattern is a column standing on the
// deck - a flat base and a domed top Hc deck heights higher where its coverage is thickest - and the eye ray is marched
// through the slab: overhead it meets flat grey bases with bright rims; low in the sky it runs nearly level and passes
// the sides of towers, so far clouds stack into a bank of heads, lit on the sun's side, as real cumulus do.  Light
// inside a column comes down from its top toward the sun (the path to the top or to its side, whichever is shorter),
// with multiple-scattering octaves and the dual-lobe phase of the deck; sky light is weaker low in the column (dark
// bases).  Same pattern, same copy coordinate (periodic: the sky still joins its copies), same depth.

// a column's top over the coverage ramp: a dome
static float column_dome(float den, float Hc) {
    float d = clampf(den * 1.6f, 0, 1);
    return Hc * sqrtf(d * (2.0f - d));
}

// lumps: cellular bumps a third of a cloud across, whose pattern shifts with height - the cauliflower of a cumulus
// head; periodic in u (two levels blended by distance, as cloud_dens)
static float cloud_lumps(float u, float t, float h, float R, float seed) {
    int k;
    float fr = pow2_level(maxf(A * t * R * 3.0f, 1.0f), 9, &k);
    float out = 0;
    for (int j = 0; j < 2; j++) {
        int per = 1 << (k + j);
        float v = 1 - worley2p(u * per, t * R * 3.0f + h * R * 2.4f, per, seed + 2.2f) * 1.2f;
        out += (j ? fr : 1 - fr) * v;
    }
    return clampf(out, 0, 1);
}

// occupancy (0..1) of the column field at (u, t, h): t the pattern's ground distance (deck heights), h the height
// above the base
static inline float column_occ(const CloudDeck *k, float u, float t, float h, float Hc) {
    if (h < 0 || h > Hc * 1.3f) return 0;
    float den = cloud_dens(u, t, k->type, k->seed, k->R, k->cov, k->soft * 3.5f);
    if (den < 0.002f) return 0;
    float lp = cloud_lumps(u, t, h, k->R, k->seed);
    den = clampf(den + 0.22f * (lp - 0.45f) * sstep(0.0f, 0.15f, den), 0, 1);
    float top = column_dome(den, Hc) * (0.8f + 0.4f * lp) * (k->type == 2 ? 0.5f : 1.0f);
    return sstep(-0.03f, 0.03f, top - h) * sstep(0.0f, 0.04f, den);
}

// where the ray enters a column between t = a0 (clear) and a1 (inside): bisection
static float column_surface(const CloudDeck *k, float u, float a0, float a1, float t0, float Zb, float Hc) {
    for (int b = 0; b < 6; b++) {
        float tm = 0.5f * (a0 + a1);
        if (column_occ(k, u, tm, (tm - t0) / Zb, Hc) > 0.5f) {
            a1 = tm;
        } else {
            a0 = tm;
        }
    }
    return a1;
}

// the path light takes into the columns: toward the sun along its heading on the ground (sx, sz), rising by `rise` per
// unit of ground path; or, after sunset (up), straight up, the afterglow lighting them from above
typedef struct { int up; float sx, sz, rise; } LightPath;

static inline LightPath light_path(int up) {
    LightPath lp;
    float sh = sqrtf(maxf(SUN_D.x * SUN_D.x + SUN_D.z * SUN_D.z, 1e-8f));
    lp.up = up;
    lp.sx = SUN_D.x / sh;
    lp.sz = SUN_D.z / sh;
    lp.rise = -SUN_D.y / maxf(sh, 0.05f);
    return lp;
}

// optical depth from a point in the columns along the light's path, in 4 growing steps (in cloud sizes).  The step's
// slope stays a choice inside the product: precomputed, the compiler fuses the multiply-add and the last bits change.
static float column_light_depth(const CloudDeck *k, const LightPath *lp, float u, float t, float h, float Hc,
                                float sigm, float size) {
    float tl = 0, stp = size * 0.08f, ds = 0;
    for (int i = 0; i < 4; i++) {
        ds += stp;
        float uk = lp->up ? u : u + lp->sx * ds / (A * t);
        float tk = lp->up ? t : t + lp->sz * ds;
        float hk = h + (lp->up ? 1.0f : lp->rise) * ds;
        tl += sigm * stp * column_occ(k, uk, tk, hk, Hc);
        stp *= 2.0f;
    }
    return tl;
}

// radiance scattered toward the eye at a point in a column: light from the sun through optical depth tl, the
// "powder" darkening of thin edges facing away from the sun, and sky light, weaker low in the column (dark bases)
static inline V3 column_radiance(float tl, float h, float Hc, float mu, float ph, V3 litc, V3 shade) {
    float ms = cloud_octaves(tl, ph, 4, 0.3f, 0.55f);
    float powder = 1 - expf(-0.5f * tl - 0.2f);
    float pw = 0.65f + 0.35f * (mu > 0 ? 1.0f : powder);
    float amb = 0.35f + 0.65f * clampf(h / maxf(Hc * 0.7f, 1e-3f), 0, 1);
    return add(mul(litc, ms * pw), mul(shade, 0.45f + 0.6f * amb));
}

// march the ray at elevation e through the slab of columns standing on the deck at ground distance Zb
static void cloud_columns(const CloudDeck *k, float u, float e, float mu, float Zb, V3 *ccol, float *calpha) {
    float Hc = SKYP[SKY_TOWER_H];                          // tower height, in deck heights
    float size = 1.0f / k->R;                              // a cloud's width, in deck heights
    float sigm = k->sigma * 5.0f / size;                   // extinction per deck height of path (~20 across a cloud)
    float t0 = Zb, t1 = Zb * (1 + Hc);                     // path along the ray (deck heights): base .. top of the slab
    float dtc = minf(size * 0.05f, (t1 - t0) / 24.0f), dt = dtc;

    float sunup = sun_up();
    LightPath lp = light_path(sunup < 0.05f);
    V3 shade = slot3(SKYP, SKY_CLOUD_SHADE);
    V3 litc = cloud_sunlit(sunup);
    float ph = cloud_phase(mu);
    if (lp.up) {                                              // after sunset: lit from above by the afterglow, no lobe
        litc = mul(slot3(SKYP, SKY_CLOUD_LIT), 0.6f);
        ph = 1.0f;
    }

    V3 Ls = V(0, 0, 0);
    float Tv = 1.0f;                                       // transmittance so far
    int n = 0, inside = 0;
    float tprev = t0;
    for (float t = t0 + dt * 0.5f; t < t1 * 1.04f && n < 128; t += dt, n++) {
        float h = (t - t0) / Zb;                           // height above the base, deck heights
        float rho = column_occ(k, u, t, h, Hc);
        if (rho < 0.01f) {                                 // clear air: stride on
            tprev = t;
            dt = minf(dt * 1.1f, size * 0.035f);
            continue;
        }
        if (!inside) {                                     // the cloud's surface: find it, then walk in
            t = column_surface(k, u, tprev, t, t0, Zb, Hc);
            h = (t - t0) / Zb;
            rho = maxf(rho, 0.5f);
            inside = 1;
            dt = dtc;
        }
        float tau = sigm * rho * dt;
        float tl = column_light_depth(k, &lp, u, t, h, Hc, sigm, size);
        V3 Lp = column_radiance(tl, h, Hc, mu, ph, litc, shade);
        float a = 1 - expf(-tau);
        Ls = add(Ls, mul(Lp, Tv * a));
        Tv *= 1 - a;
        if (Tv < 0.02f) break;
    }

    float alpha = 1 - Tv;
    if (alpha < 0.003f) {
        *calpha = 0;
        *ccol = V(0, 0, 0);
        return;
    }
    V3 c = mul(Ls, 1.0f / alpha);
    c = add(c, mul(slot3(SKYP, SKY_GLOW), cloud_afterglow(mu)));
    *ccol = c;
    *calpha = cloud_opacity(alpha, e);
}

// ------------------------------------------------------------------------------------------------------------------
// the flat cloud layer: self-shadowing along the layer toward the sun (dark cores, lit edges), the "powder" darkening
// of thin edges facing away from the sun, multiple scattering, sky light from above and the afterglow from below

// bounce light: the layer's mean colour and cover, smooth (no detail to alias)
static void cloud_mean(float cov, float e, V3 *ccol, float *calpha) {
    float a = cov * 0.85f * sstep(0.0f, 0.05f, e);
    *ccol = mix3(slot3(SKYP, SKY_CLOUD_SHADE), slot3(SKYP, SKY_CLOUD_LIT), 0.45f);
    *calpha = a * SKYP[SKY_CLOUD_ALPHA];
}

// self-shadow: optical depth toward the sun along the layer, in a few growing steps (in cloud sizes); a low sun crosses
// more cloud.  Cirrus casts none.
static float layer_sun_depth(const CloudDeck *k, float u, float Zh, float thick) {
    V3 sh = V(SUN_D.x, 0, SUN_D.z);
    float shl = len(sh);
    float tau_s = 0;
    if (k->type != 3 && shl > 1e-4f) {
        sh = mul(sh, 1.0f / shl);
        float stp = 0.18f, hs = deck_height();
        for (int i = 1; i <= 3; i++) {
            float dX = sh.x * stp / k->R, dZ = sh.z * stp / k->R;             // layer heights
            if (CL_ASPECT > 0 && Zh * CL_ASPECT > hs) dZ *= Zh * CL_ASPECT / hs;   // cloud body: that much deeper there
            tau_s += cloud_dens(u + dX / (A * Zh), Zh + dZ, k->type, k->seed, k->R, k->cov, k->soft) * stp * 3.0f;
            stp *= 1.9f;
        }
        float sel = clampf(-SUN_D.y, 0.02f, 1.0f);
        tau_s *= k->sigma * 0.5f / sqrtf(sel) * thick;
    }
    return tau_s;
}

// the cloud deck in direction d (elevation e, mu = cos(angle to the sun)): its colour and opacity
static void cloud_layer(V3 d, float e, float mu, V3 *ccol, float *calpha) {
    *calpha = 0;
    *ccol = V(0, 0, 0);
    CloudDeck k = cloud_deck();
    float u = sky_u(d);
    float Zh = deck_height() / maxf(e, 0.003f);                    // ground distance, layer heights
    if (SKY_LITE) {
        cloud_mean(k.cov, e, ccol, calpha);
        return;
    }
    if (SKYP[SKY_TOWER_H] > 0 && k.type != 3) {
        CL_FLAT = 1;
        cloud_columns(&k, u, e, mu, Zh, ccol, calpha);
        CL_FLAT = 0;
        return;
    }
    float den = cloud_dens(u, Zh, k.type, k.seed, k.R, k.cov, k.soft);
    if (den < 0.003f) return;

    // optical depth along the view: thicker toward the horizon, where the line of sight runs along the deck
    float thick = k.type == 3 ? 0.25f : 1.0f;
    float tv = k.sigma * thick * den * (0.6f + 0.4f / sqrtf(maxf(e * 4, 0.08f)));
    float alpha = 1 - expf(-tv);
    // toward the sun: through the layer, and through its own depth
    float tau_s = layer_sun_depth(&k, u, Zh, thick);
    tau_s += k.sigma * 0.25f * den * thick;

    float ms = cloud_octaves(tau_s, cloud_phase(mu), 3, 0.35f, 0.5f);
    float powder = 1 - expf(-2.2f * tv);
    float pw = 0.55f + 0.45f * (mu > 0 ? 1.0f : powder);
    V3 litc = cloud_sunlit(sun_up());
    V3 shade = slot3(SKYP, SKY_CLOUD_SHADE);
    // toward the sun, cores thicker than about one optical depth go dark and thin edges glow (silver linings).  The
    // colour stays one expression: naming its two weights changes which products the compiler fuses.
    float back = sstep(0.55f, 0.95f, mu);
    float core = 1 - back * 0.75f * (1 - expf(-0.6f * maxf(tv - 1.0f, 0.0f)));
    float rim = back * 1.6f * tv * expf(1 - tv) * (1 - den * 0.5f);
    V3 c = add(mul(litc, ms * pw * core + rim * 0.5f), mul(shade, (0.5f + 0.5f * (1 - den)) * (1 - 0.35f * back)));
    c = add(c, mul(slot3(SKYP, SKY_GLOW), cloud_afterglow(mu) * (0.4f + 0.6f * den)));
    *ccol = c;
    *calpha = cloud_opacity(alpha, e);
}

// ------------------------------------------------------------------------------------------------------------------
// the procedural sky: gradient and sun glow, clouds, stars, Milky Way, aurora, sun disc.  Each layer below takes the
// colour so far and returns it with the layer added or blended over it.

// the clear sky: zenith-to-horizon gradient (the horizon may take another colour away from the sun), the ground colour
// below the horizon, and the sun's glow: around the sun, and in a broad band along the horizon toward it
static V3 sky_gradient(float e, float mu) {
    V3 zen = slot3(SKYP, SKY_ZENITH), hor = slot3(SKYP, SKY_HORIZON), gnd = slot3(SKYP, SKY_GROUND);
    V3 away = slot3(SKYP, SKY_HORIZON_AWAY);
    if (away.x + away.y + away.z > 0) hor = mix3(away, hor, sstep(-0.6f, 0.95f, mu));
    V3 c;
    if (e >= 0) {
        c = mix3(zen, hor, powf(1 - e, SKYP[SKY_GRADIENT]));
    } else {
        c = mix3(hor, gnd, sstep(0, 0.08f, -e));
    }
    float hz = expf(-fabsf(e) * SKYP[SKY_GLOW_HUG]);                       // the glow hugs the horizon
    float halo = expf((mu - 1) / SKYP[SKY_GLOW_WIDTH]) + 0.3f * powf(maxf(mu, 0), 6) * hz;
    float g = SKYP[SKY_GLOW_STR] * halo + SKYP[SKY_GLOW_WIDE] * hz * powf(maxf(mu, 0), 2);
    return add(c, mul(slot3(SKYP, SKY_GLOW), g));
}

static V3 sky_cloud_layer(V3 c, V3 d, float e, float mu) {
    V3 cc;
    float ca;
    cloud_layer(d, e, mu, &cc, &ca);
    return ca > 0 ? mix3(c, cc, clampf(ca, 0, 1)) : c;
}

// stratus streaks (cloud type 0) low over the horizon, laid out per repeat (periodic in u); the bands crowd toward the
// horizon like a deck in perspective, and their undersides catch the afterglow
static V3 sky_stratus(V3 c, V3 d, float e, float mu) {
    float u = copyc(d);
    int per = (int)SKYP[SKY_STRATUS_CELLS] > 0 ? (int)SKYP[SKY_STRATUS_CELLS] : 2;
    float seed = SKYP[SKY_CLOUD_SEED];
    float qx = u * per;
    float qy = logf(e) * SKYP[SKY_CLOUD_R];
    float zf = 1 - sstep(SKYP[SKY_STRATUS_TOP] * 0.5f, SKYP[SKY_STRATUS_TOP], e);    // only low over the horizon
    float n = fbmp(qx, qy, seed, per, 5) * 0.5f + 0.5f;
    float m = fbmp(qx * 0.5f + 3.1f, qy * 0.35f, seed + 5.7f, per, 3) * 0.5f + 0.5f;
    float cov = SKYP[SKY_CLOUD_COVER] * (0.6f + 0.8f * m);
    float den = sstep(1 - cov, 1 - cov + SKYP[SKY_CLOUD_SOFT], n) * zf;
    if (den <= 0.002f) return c;
    float hy = 0.12f;
    float ny = fbmp(qx, qy + hy, seed, per, 4) - fbmp(qx, qy - hy, seed, per, 4);       // the band's slope
    float lit = clampf(0.5f - ny / (2 * hy) * SKYP[SKY_STRATUS_LIGHT], 0, 1.3f);       // the underside faces the glow
    float glow = powf(maxf(mu, 0), 8) * 0.6f + 0.4f;
    V3 sunc = slot3(SKYP, SKY_CLOUD_LIT), shad = slot3(SKYP, SKY_CLOUD_SHADE);
    V3 cc = mix3(shad, mul(sunc, glow), lit * (1 - sstep(0.0f, SKYP[SKY_STRATUS_TOP], e) * 0.5f));
    return mix3(c, cc, den * SKYP[SKY_CLOUD_ALPHA]);
}

// stars: one per cell of a grid in (u, elevation el), each a small soft spot; the sum of the spots near (u, el)
static float star_field(float u, float el) {
    int nu = (int)SKYP[SKY_STAR_CELLS];
    float cu = 1.0f / nu, ce = SKYP[SKY_STAR_CELL_EL];                 // cell size: u units, radians
    float fu = (u + 0.5f) / cu, fe = el / ce;
    int iu = (int)floorf(fu), ie = (int)floorf(fe);
    float sg = SKYP[SKY_STAR_SIZE];
    float star = 0;
    for (int a = -1; a <= 1; a++) {
        for (int b = -1; b <= 1; b++) {
            int ju = ((iu + a) % nu + nu) % nu, je = ie + b;
            uint32_t hsh = hash32((uint32_t)ju * 73856093u ^ (uint32_t)je * 19349663u ^ 0x5bd1e995u);
            float p = (hsh & 0xffff) / 65536.0f;
            if (p > SKYP[SKY_STAR_SHARE]) continue;                    // an empty cell
            uint32_t h2 = hash32(hsh), h3 = hash32(h2);
            float su = (iu + a + 0.1f + 0.8f * (h2 & 0xffff) / 65536.0f) * cu - 0.5f;   // the star, inside its cell
            float se = (ie + b + 0.1f + 0.8f * (h3 & 0xffff) / 65536.0f) * ce;
            float dxp = (u - su) * E, dyp = (el - se) * D;             // picture pixels
            float br = powf((h3 >> 16) / 65536.0f, 6.0f);              // mostly faint, a few bright
            star += br * expf(-(dxp * dxp + dyp * dyp) / (2 * sg * sg));
        }
    }
    return star;
}

static V3 sky_stars(V3 c, V3 d, float e) {          // the stars fade into the glow toward the horizon
    float star = star_field(sky_u(d), asinf(clampf(e, -1, 1)));       // on the deck: its own copy coordinate
    float vis = sstep(SKYP[SKY_STAR_FADE0], SKYP[SKY_STAR_FADE1], e);
    return add(c, mul(V(0.9f, 0.95f, 1.0f), star * SKYP[SKY_STARS] * vis));
}

// the Milky Way: a band of unresolved starlight with dark dust lanes and a dusting of faint stars, laid along a gentle
// wave so it joins its copies
static V3 sky_milky_way(V3 c, float u, float el, float vis) {
    float ec = SKYP[SKY_MILKY_EL] + 0.035f * sinf(6.2832f * u + 1.3f), w = 0.05f;
    float dd = (el - ec) / w, band = expf(-dd * dd);
    if (band <= 0.01f) return c;
    float n = fbmp(u * 6, el * 60, 17.7f, 6, 5) * 0.5f + 0.5f;
    float dust = fbmp(u * 4 + 9.3f, el * 40, 23.1f, 4, 4) * 0.5f + 0.5f;
    float lane = sstep(0.52f, 0.72f, dust) * expf(-dd * dd * 2.5f);
    float speck = powf(maxf(fbmp(u * 96, el * 900, 5.5f, 96, 2) * 0.5f + 0.5f, 0), 9.0f) * 6.0f;
    float glow = band * (0.45f + 0.75f * n) * (1 - 0.75f * lane) + band * speck;
    V3 col = mix3(V(0.75f, 0.80f, 1.0f), V(1.0f, 0.92f, 0.80f), expf(-dd * dd * 3));      // a warm core
    return add(c, mul(col, glow * SKYP[SKY_MILKY] * 0.02f * vis));
}

// aurora: folded curtains of light, green below and red-violet above, with fine vertical rays
static V3 sky_aurora(V3 c, float u, float el, float vis) {
    float eb = SKYP[SKY_AURORA_BASE] > 0 ? SKYP[SKY_AURORA_BASE] : 0.03f;
    float hh = SKYP[SKY_AURORA_HEIGHT] > 0 ? SKYP[SKY_AURORA_HEIGHT] : 0.09f;
    if (el <= eb - 0.01f) return c;
    float x = u * 3;
    float fold = fbmp(x, el * 3, 41.0f, 3, 3);
    float sheet = fabsf(fbmp(x + 0.8f * fold, 0.37f, 47.0f, 3, 4));
    float cur = powf(maxf(1 - sheet * 3.2f, 0), 4.0f);                 // thin bright folds
    float rays = 0.55f + 0.45f * (fbmp(x * 14, el * 2, 53.0f, 42, 2) * 0.5f + 0.5f);
    float t = (el - eb) / hh;
    float prof = sstep(-0.12f, 0.05f, t) * expf(-maxf(t, 0) * 1.6f);   // a sharp foot, a long fading top
    V3 col = mix3(slot3(SKYP, SKY_AURORA_LO), slot3(SKYP, SKY_AURORA_HI), sstep(0.15f, 1.1f, t));
    return add(c, mul(col, cur * rays * prof * SKYP[SKY_AURORA] * 0.05f * vis));
}

static V3 sky_procedural(V3 d, int with_sun) {
    float e = -d.y;
    float mu = dot(d, SUN_D);
    V3 c = sky_gradient(e, mu);
    int clouds = SKYP[SKY_CLOUD_COVER] > 0 && d.z > 0.05f;
    if (clouds && SKYP[SKY_CLOUD_TYPE] > 0 && e > 0.0005f) {
        c = sky_cloud_layer(c, d, e, mu);
    } else if (clouds && e > 0.0015f) {
        c = sky_stratus(c, d, e, mu);
    }
    if (SKYP[SKY_STARS] > 0 && e > 0.01f && d.z > 0.05f) c = sky_stars(c, d, e);
    // the night sky's Milky Way and aurora: at infinity (they fuse with the stars), periodic in the copy coordinate
    if ((SKYP[SKY_MILKY] > 0 || SKYP[SKY_AURORA] > 0) && e > 0.0f && d.z > 0.05f && !SKY_LITE) {
        // BUG(next step): the Milky Way and aurora use d.x / (A d.z) where the stars and clouds use CL_UOVR (sky_u)
        float u = copyc(d), el = asinf(clampf(e, -1, 1));
        float vis = sstep(0.0f, 0.03f, e);
        if (SKYP[SKY_MILKY] > 0) c = sky_milky_way(c, u, el, vis);
        if (SKYP[SKY_AURORA] > 0) c = sky_aurora(c, u, el, vis);
    }
    if (with_sun && mu > SUN_COS) c = add(c, mul(SUN_C, SKYP[SKY_SUN_DISC] * sun_limb(mu)));
    return c;
}

// ------------------------------------------------------------------------------------------------------------------
// the sky by direction, as rays see it

// the sky itself, as if there were no water.  proc: the procedural sky even when a panorama is set.
static V3 sky_open(V3 d, int with_sun, int proc) {
    return ENV && !proc ? env_sky(d, with_sun) : sky_procedural(d, with_sun);
}

// the sky in direction d; rays heading down see the water's mirror of it, over the water's body colour.  lr: the
// low-detail sky, for bounce light and irradiance - the panorama averaged down, or the clouds' mean.
static V3 sky_dirx(V3 d, int with_sun, int proc, int lr) {
    int lr_panorama = ENV && lr && !proc;
    if (WATER && d.y > 0) {
        // BUG(next step): with lr set and no panorama, the sky seen in the water is not given SKY_LITE (full detail)
        float F = water_fresnel(d.y);
        V3 dr = V(d.x, -d.y, d.z);
        V3 r = lr_panorama ? env_lr(dr) : sky_open(dr, 0, proc);
        return add(mul(vm(r, slot3(WP, WAT_TINT)), F), mul(slot3(WP, WAT_BODY), (1 - F) * 0.6f));
    }
    if (lr_panorama) return env_lr(d);
    if (!lr) return sky_open(d, with_sun, proc);
    SKY_LITE = 1;
    V3 r = sky_open(d, with_sun, proc);
    SKY_LITE = 0;
    return r;
}

static V3 sky_dir(V3 d, int with_sun) { return sky_dirx(d, with_sun, 0, 0); }    // the sky as the eye sees it

// ------------------------------------------------------------------------------------------------------------------
// irradiance from the open sky (no occlusion) for a normal, tabulated over the sphere of normals
#define IRW 64
#define IRH 32
static V3 IRR[IRW * IRH];            // by (theta from +y, phi around y): the sky's mean radiance over a cosine lobe

static inline V3 irr_normal(int i, int j) {     // the normal at the centre of table cell (i, j)
    float th = (j + 0.5f) / IRH * PI, ph = (i + 0.5f) / IRW * 2 * PI;
    return V(sinf(th) * cosf(ph), cosf(th), sinf(th) * sinf(ph));
}

static V3 sky_irr_raw(V3 n) {        // cosine-weighted mean of the sky around n, over a fixed R2 point set
    V3 t, b;
    basis(n, &t, &b);
    V3 acc = V(0, 0, 0);
    int N = 256;
    for (int i = 0; i < N; i++) {
        float u, v;
        r2(i, 0.13f, 0.71f, &u, &v);
        float r = sqrtf(u), ph = 2 * PI * v;
        V3 dd = add(add(mul(t, r * cosf(ph)), mul(b, r * sinf(ph))), mul(n, sqrtf(maxf(0, 1 - u))));
        acc = add(acc, sky_dir(dd, 0));
    }
    return mul(acc, 1.0f / N);
}

// with a panorama: the exact cosine-weighted mean over the averaged-down panorama (with the water)
static void irr_from_panorama(void) {
    static V3 Ld[ENV_LW * ENV_LH], Dd[ENV_LW * ENV_LH];     // each averaged-down pixel's radiance and direction
    static float Wd[ENV_LW * ENV_LH];                       // and solid angle
    for (int j = 0; j < ENV_LH; j++) {
        for (int i = 0; i < ENV_LW; i++) {
            int q = j * ENV_LW + i;
            float el = (0.5f - (j + 0.5f) / ENV_LH) * PI, az = ((i + 0.5f) / ENV_LW - 0.5f) * 2 * PI - ENV_ROT;
            Dd[q] = V(sinf(az) * cosf(el), -sinf(el), cosf(az) * cosf(el));
            Ld[q] = sky_dirx(Dd[q], 0, 0, 1);
            Wd[q] = cosf(el) * (2 * PI / ENV_LW) * (PI / ENV_LH);
        }
    }
    #pragma omp parallel for
    for (int j = 0; j < IRH; j++) {
        for (int i = 0; i < IRW; i++) {
            V3 n = irr_normal(i, j), acc = V(0, 0, 0);
            for (int q = 0; q < ENV_LW * ENV_LH; q++) {
                float c = dot(n, Dd[q]);
                if (c > 0) acc = add(acc, mul(Ld[q], c * Wd[q]));
            }
            IRR[j * IRW + i] = mul(acc, 1.0f / PI);
        }
    }
}

static void irr_init(void) {
    if (ENV) {
        irr_from_panorama();
        return;
    }
    #pragma omp parallel for
    for (int j = 0; j < IRH; j++) {
        for (int i = 0; i < IRW; i++) IRR[j * IRW + i] = sky_irr_raw(irr_normal(i, j));
    }
}

static V3 sky_irr(V3 n) {            // mean radiance of the unoccluded sky seen by a cosine lobe around n
    float th = acosf(clampf(n.y, -1, 1)), ph = atan2f(n.z, n.x);
    if (ph < 0) ph += 2 * PI;
    float fy = th / PI * IRH - 0.5f, fx = ph / (2 * PI) * IRW - 0.5f;
    int y0 = (int)floorf(fy), x0 = (int)floorf(fx);
    float ty = fy - y0, tx = fx - x0;
    int y1 = y0 + 1;
    if (y0 < 0) y0 = 0;
    if (y1 > IRH - 1) y1 = IRH - 1;
    if (y0 > IRH - 1) y0 = IRH - 1;
    int xa = ((x0 % IRW) + IRW) % IRW, xb = (xa + 1) % IRW;
    V3 a = mix3(IRR[y0 * IRW + xa], IRR[y0 * IRW + xb], tx);
    V3 c = mix3(IRR[y1 * IRW + xa], IRR[y1 * IRW + xb], tx);
    return mix3(a, c, ty);
}
