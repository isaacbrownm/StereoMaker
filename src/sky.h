// sky.h - the sky: gradient, HDRI panorama, clouds, stars, sky irradiance.  Part of stracer.c (a unity build): included in order, never on its own.
// ------------------------------------------------------------------------------------------------------------------
// sky: gradient, sun glow, sun disc, a cloud deck (radiance by direction; Y is down so "up" is -Y)
// HDRI SKY: an equirectangular panorama (RGBE), camera-relative: its middle column is straight ahead, turned by ENV_ROT
// to the right.  It lights the scene from the whole sphere.  The visible sky is its true slice straight ahead (one
// repeat is about E / D radians wide), tiled like every other part of the backdrop, with a wider blend across the repeat
// edges (ENV_BLEND) so the slice's two ends cross-fade instead of meeting at a seam.  ENV_BACK = 0: the procedural sky is
// shown instead, and the panorama only lights.
static int ENV, ENV_W, ENV_H, ENV_BACK = 1; static unsigned char *ENVPX; static float ENV_ROT, ENV_STR = 1, ENV_BLEND = 0.25f, ENV_DISC;
#define ENV_LW 128
#define ENV_LH 64
static float ENV_LR[ENV_LW * ENV_LH * 3];         // the panorama averaged down, for irradiance and bounce light
static inline V3 rgbe_px(const unsigned char *p) { if (!p[3]) return V(0, 0, 0); float f = ldexpf(1.0f, (int)p[3] - 136); return V((p[0] + 0.5f) * f, (p[1] + 0.5f) * f, (p[2] + 0.5f) * f); }
static inline void env_uv(V3 d, float *u, float *v) {
    float az = atan2f(d.x, d.z) + ENV_ROT, el = asinf(clampf(-d.y, -1, 1));
    *u = az / (2 * PI) + 0.5f; *u -= floorf(*u); *v = 0.5f - el / PI;
}
static V3 env_at(V3 d) {
    float u, v; env_uv(d, &u, &v);
    float fx = u * ENV_W - 0.5f, fy = clampf(v * ENV_H - 0.5f, 0, ENV_H - 1.001f);
    int x0 = (int)floorf(fx), y0 = (int)fy; float tx = fx - x0, ty = fy - y0;
    int xa = ((x0 % ENV_W) + ENV_W) % ENV_W, xb = (xa + 1) % ENV_W, y1 = y0 + 1 < ENV_H ? y0 + 1 : y0;
    V3 a = mix3(rgbe_px(ENVPX + ((size_t)y0 * ENV_W + xa) * 4), rgbe_px(ENVPX + ((size_t)y0 * ENV_W + xb) * 4), tx);
    V3 b = mix3(rgbe_px(ENVPX + ((size_t)y1 * ENV_W + xa) * 4), rgbe_px(ENVPX + ((size_t)y1 * ENV_W + xb) * 4), tx);
    return mul(mix3(a, b, ty), ENV_STR);
}
static V3 env_lr(V3 d) {
    float u, v; env_uv(d, &u, &v);
    float fx = u * ENV_LW - 0.5f, fy = clampf(v * ENV_LH - 0.5f, 0, ENV_LH - 1.001f);
    int x0 = (int)floorf(fx), y0 = (int)fy; float tx = fx - x0, ty = fy - y0;
    int xa = ((x0 % ENV_LW) + ENV_LW) % ENV_LW, xb = (xa + 1) % ENV_LW, y1 = y0 + 1 < ENV_LH ? y0 + 1 : y0;
    const float *p = ENV_LR;
    V3 a = mix3(V(p[(y0 * ENV_LW + xa) * 3], p[(y0 * ENV_LW + xa) * 3 + 1], p[(y0 * ENV_LW + xa) * 3 + 2]), V(p[(y0 * ENV_LW + xb) * 3], p[(y0 * ENV_LW + xb) * 3 + 1], p[(y0 * ENV_LW + xb) * 3 + 2]), tx);
    V3 b = mix3(V(p[(y1 * ENV_LW + xa) * 3], p[(y1 * ENV_LW + xa) * 3 + 1], p[(y1 * ENV_LW + xa) * 3 + 2]), V(p[(y1 * ENV_LW + xb) * 3], p[(y1 * ENV_LW + xb) * 3 + 1], p[(y1 * ENV_LW + xb) * 3 + 2]), tx);
    return mul(mix3(a, b, ty), ENV_STR);
}
static V3 sky_dir0x(V3 d, int with_sun, int proc);
static int SKY_LITE;                         // per-thread: bounce rays see the clouds' average, not their detail
#pragma omp threadprivate(SKY_LITE)
static float CL_UOVR = 1e30f, SKY_SEP = 0;    // per-thread: a cloud deck point's own copy coordinate; the sky sample's separation
#pragma omp threadprivate(CL_UOVR, SKY_SEP)
// the water's mirror of the sky for rays heading down; proc: the procedural sky even when a panorama is set; lr: the
// panorama averaged down (bounce light, irradiance)
static V3 sky_dirx(V3 d, int with_sun, int proc, int lr) {
    if (WATER && d.y > 0) {
        float c = d.y, F = clampf((WP[WAT_F0] + (1 - WP[WAT_F0]) * powf(1 - c, 5)) * WP[WAT_REFL], 0, 1);
        V3 dr = V(d.x, -d.y, d.z);
        V3 r = (ENV && lr && !proc) ? env_lr(dr) : sky_dir0x(dr, 0, proc);
        return add(mul(vm(r, slot3(WP, WAT_TINT)), F), mul(slot3(WP, WAT_BODY), (1 - F) * 0.6f));
    }
    if (ENV && lr && !proc) return env_lr(d);
    if (lr) { SKY_LITE = 1; V3 r = sky_dir0x(d, with_sun, proc); SKY_LITE = 0; return r; }
    return sky_dir0x(d, with_sun, proc);
}
static V3 sky_dir(V3 d, int with_sun) { return sky_dirx(d, with_sun, 0, 0); }

// CLOUDS v12: a lit cloud layer in true perspective, still at infinity (every repeat shows the same sky).  The layer is
// a sheet of cloud seen from below; a direction at elevation e meets it at ground distance Z ~ 1/e.  Its pattern lives
// in (copy coordinate u, log Z): periodic in u, so the sky joins its own copies.  Cells per repeat double each time Z
// doubles (two levels blended, as surface detail does), so a cloud keeps its world size: wide and tall overhead,
// small and flattened toward the horizon, as a real deck in perspective.  Light: a phase function with a strong forward
// lobe (silver linings toward the sun), self-shadowing along the layer toward the sun (dark cores, lit edges), the
// "powder" darkening of thin edges facing away from the sun, multiple scattering in octaves, sky light from above and
// the afterglow from below at dusk, and aerial perspective (far clouds fade into the horizon haze).
// type (SKY_CLOUD_TYPE): 1 cumulus (heaped, billowing), 2 stratocumulus (a broken deck of rolls), 3 cirrus (high wisps)

// periodic cellular noise (F1, about 0..1), period px in x: the billows of a cloud deck that joins its own copies
static float worley2p(float x, float y, int px, float seed) {
    int ix = (int)floorf(x), iy = (int)floorf(y); float best = 9;
    uint32_t sd = hash32((uint32_t)(seed * 1000.0f));
    for (int a = -1; a <= 1; a++) for (int b = -1; b <= 1; b++) {
        int cx = ix + a, cy = iy + b, wx = px > 0 ? ((cx % px) + px) % px : cx;
        uint32_t h = hash32((uint32_t)wx * 73856093u ^ (uint32_t)cy * 19349663u ^ sd);
        float fx = cx + (h & 0xffff) / 65536.0f, fy = cy + (hash32(h) & 0xffff) / 65536.0f;
        float dx = x - fx, dy = y - fy, d2 = dx * dx + dy * dy;
        if (d2 < best) best = d2;
    }
    return sqrtf(best);
}
// CLOUD BODY (v27).  A flat sheet in perspective is squashed by the sine of its elevation: low in the sky - which is
// all the sky a landscape picture shows - every cloud became a horizontal dash, and horizontal dashes carry no
// horizontal disparity: nothing for two eyes to match.  Real clouds are not flat: below the elevation where the
// squash would pass their own height-to-width ratio (CL_ASPECT) one sees their sides, and they stop flattening.  So
// past that distance the pattern's depth coordinate grows with the logarithm of distance (a conformal map: a cell
// keeps the aspect CL_ASPECT on screen while it goes on shrinking toward the horizon).  0: the flat sheet of v12-v26.
static float CL_ASPECT = 0.5f;
static __thread int CL_FLAT;                 // the marched columns have real height: they keep the true sheet
void st_cloud_aspect(float a) { CL_ASPECT = a; }
static float cloud_dens(float u, float Zh, int type, float seed, float R, float cov, float soft) {
    // Zh: ground distance to the point of the layer, in layer heights; R: layer height / cloud size.  Cells per
    // repeat at that distance: the repeat's width there over the cloud size (A Zh R), in whole powers of two, blended
    float pc = maxf(A * Zh * R, 1.0f), L = log2f(pc); if (L > 8) L = 8;
    int k = (int)floorf(L); float fr = L - k; fr = fr * fr * (3 - 2 * fr);
    float out = 0, Zq = Zh;
    if (CL_ASPECT > 0 && !CL_FLAT) {
        float Za = maxf(SKYP[SKY_DECK_H] > 0 ? SKYP[SKY_DECK_H] : 1.0f, 0.05f) / CL_ASPECT;
        if (Zh > Za) Zq = Za * (1 + logf(Zh / Za));
    }
    // a cell's smaller side on the picture, pixels: its width, times the squash of its height (the sheet's own
    // perspective, sin of the elevation, or the cloud body's aspect where that holds it up)
    float hsq = maxf(SKYP[SKY_DECK_H] > 0 ? SKYP[SKY_DECK_H] : 1.0f, 0.05f) / maxf(Zh, 1e-3f);
    if (CL_FLAT) hsq = 1; else if (CL_ASPECT > 0 && hsq < CL_ASPECT) hsq = CL_ASPECT;
    if (hsq > 1) hsq = 1;
    for (int j = 0; j < 2; j++) {
        int per = 1 << (k + j);
        float qx = u * per, qy = Zq * R;                           // isotropic on the layer (exactly so at pc = per)
        float mn = E / per * hsq;
        float n;
        if (type == 3) {                                          // cirrus: long streaks, combed sideways
            float w = fbmp_bl(qx * 0.5f, qy * 2.2f, seed + 3.3f, per / 2 > 0 ? per / 2 : 1, 4, mn / 2.2f);
            n = 0.5f + 0.9f * w + 0.35f * fbmp_bl(qx * 2.0f + 2.0f * w, qy * 6.0f, seed + 9.1f, per * 2, 3, mn / 6.0f);
        } else {
            float a = fbmp_bl(qx, qy, seed, per, 5, mn);
            // billows: inverted cellular noise, the 'cauliflower' of cumulus (Perlin-Worley, as in Schneider's Nubis
            // and Singh & Kumar 2025, arXiv 2502.08107), eroded at a finer scale so edges fray instead of blur
            float wb = clampf((mn / 2.0f - 1.5f) / 2.5f, 0, 1), we = clampf((mn / 6.0f - 1.5f) / 2.5f, 0, 1);
            float b = 0.55f;
            if (wb > 0) {
                b = 1 - worley2p(qx * 2.0f + 1.7f, qy * 2.0f, per * 2, seed + 4.4f) * 1.35f;
                if (we > 0) b -= we * 0.35f * (1 - worley2p(qx * 6.0f, qy * 6.0f, per * 6, seed + 9.7f)) * (type == 1 ? 1.0f : 0.5f);
                b = 0.55f + (b - 0.55f) * wb;
            }
            n = 0.5f + (type == 2 ? 0.95f * a + 0.10f * (b - 0.55f) : 0.85f * a + 0.28f * (b - 0.55f));
            if (type == 2) n += 0.15f * sinf(qy * 2.2f + 3.0f * a);                                  // rolls across the view
        }
        float d = sstep(1 - cov, 1 - cov + soft, n);
        out += (j ? fr : 1 - fr) * d;
    }
    return out;
}
// CLOUD COLUMNS v24: cumulus with a body.  The v12 deck is a sheet: seen from below every cloud is a flat cut-out and
// toward the horizon they shrink into thin dashes.  Here each cloud of the deck's pattern is a column standing on the
// deck - a flat base and a domed top Hc deck heights higher where its coverage is thickest - and the eye ray is
// marched through the slab: overhead it meets flat grey bases with bright rims; low in the sky it runs nearly level
// and passes the sides of towers, so far clouds stack into a bank of heads, lit on the sun's side, as real cumulus
// do.  Light inside a column comes down from its top toward the sun (the path to the top or to its side, whichever is
// shorter), with multiple-scattering octaves and the dual-lobe phase of the deck; sky light is weaker low in the
// column (dark bases).  Same pattern, same copy coordinate (periodic: the sky still joins its copies), same depth.
static float sclouds_T(float den, float Hc) { float d = clampf(den * 1.6f, 0, 1); return Hc * sqrtf(d * (2.0f - d)); }   // a dome over the coverage ramp
// lumps: cellular bumps a third of a cloud across, whose pattern shifts with height - the cauliflower of a cumulus
// head; periodic in u (two levels blended by distance, as cloud_dens)
static float cloud_lumps(float u, float t, float h, float R, float seed) {
    float pc = maxf(A * t * R * 3.0f, 1.0f), L = log2f(pc); if (L > 9) L = 9;
    int k = (int)floorf(L); float fr = L - k, out = 0; fr = fr * fr * (3 - 2 * fr);
    for (int j = 0; j < 2; j++) {
        int per = 1 << (k + j);
        float v = 1 - worley2p(u * per, t * R * 3.0f + h * R * 2.4f, per, seed + 2.2f) * 1.2f;
        out += (j ? fr : 1 - fr) * v;
    }
    return clampf(out, 0, 1);
}
// occupancy of the column field at (u, t, h): t the pattern's ground distance (deck heights), h height above the base
static inline float sclouds_occ(float u, float t, float h, int type, float seed, float R, float cov, float soft, float Hc) {
    if (h < 0 || h > Hc * 1.3f) return 0;
    float den = cloud_dens(u, t, type, seed, R, cov, soft * 3.5f);
    if (den < 0.002f) return 0;
    float lp = cloud_lumps(u, t, h, R, seed);
    den = clampf(den + 0.22f * (lp - 0.45f) * sstep(0.0f, 0.15f, den), 0, 1);
    float T = sclouds_T(den, Hc) * (0.8f + 0.4f * lp) * (type == 2 ? 0.5f : 1.0f);
    return sstep(-0.03f, 0.03f, T - h) * sstep(0.0f, 0.04f, den);
}
static void cloud_columns(float u, float e, float mu, float Zb, float R, float cov, float soft, float seed, int type,
                          float sig, V3 *ccol, float *calpha) {
    float Hc = SKYP[SKY_TOWER_H];                                   // tower height, in deck heights
    float size = 1.0f / R;                                 // a cloud's width, in deck heights
    float sigm = sig * 5.0f / size;                        // extinction per deck height of path (~20 across a cloud)
    float sun_e = -SUN_D.y, sh = sqrtf(maxf(SUN_D.x * SUN_D.x + SUN_D.z * SUN_D.z, 1e-8f));
    float sx = SUN_D.x / sh, sz = SUN_D.z / sh, sun_h = sh;
    float t0 = Zb, t1 = Zb * (1 + Hc);                     // path along the ray (deck heights): base .. top of the slab
    float dtc = minf(size * 0.05f, (t1 - t0) / 24.0f), dt = dtc, Tv = 1.0f;
    // a jittered start, periodic in u (the sky must join its copies): no stair steps between samples
    float fu = u - floorf(u);
    uint32_t hj = hash32((uint32_t)(fu * 8192.0f) * 2654435761u ^ (uint32_t)(e * 65536.0f) * 40503u);
    float jit = 0.5f + 0.0f * (hj & 0xffff) / 65536.0f;
    V3 Ls = V(0, 0, 0);
    V3 lit = slot3(SKYP, SKY_CLOUD_LIT), shade = slot3(SKYP, SKY_CLOUD_SHADE);
    float sunup = sstep(-0.02f, 0.06f, -SUN_D.y);
    V3 litc = add(mul(lit, 0.45f), mul(SUN_C, 0.13f * sunup));
    float g1 = 0.78f, g2 = -0.25f;
    float hg1 = (1 - g1 * g1) / powf(1 + g1 * g1 - 2 * g1 * mu, 1.5f), hg2 = (1 - g2 * g2) / powf(1 + g2 * g2 - 2 * g2 * mu, 1.5f);
    float ph = 0.30f * hg1 + 0.70f * hg2;
    if (sunup < 0.05f) { litc = mul(lit, 0.6f); ph = 1.0f; }       // after sunset: lit from above by the afterglow, no lobe
    int n = 0, inside = 0; float tprev = t0;
    for (float t = t0 + dt * jit; t < t1 * 1.04f && n < 128; t += dt, n++) {
        float h = (t - t0) / Zb;                           // height above the base, deck heights
        float rho = sclouds_occ(u, t, h, type, seed, R, cov, soft, Hc);
        if (rho < 0.01f) { tprev = t; dt = minf(dt * 1.1f, size * 0.035f); continue; }   // clear air: stride on
        if (!inside) {                                     // the cloud's surface: find it (bisection), then walk in
            float a0 = tprev, a1 = t;
            for (int b = 0; b < 6; b++) {
                float tm = 0.5f * (a0 + a1);
                if (sclouds_occ(u, tm, (tm - t0) / Zb, type, seed, R, cov, soft, Hc) > 0.5f) a1 = tm; else a0 = tm;
            }
            t = a1; h = (t - t0) / Zb; rho = maxf(rho, 0.5f); inside = 1; dt = dtc;
        }
        float tau = sigm * rho * dt;
        // light from the sun: march toward it through the column field (4 growing steps, in cloud sizes)
        // (after sunset the afterglow lights them from above: march straight up)
        float tl = 0, stp = size * 0.08f, ds = 0;
        int up = sunup < 0.05f;
        for (int k = 0; k < 4; k++) {
            ds += stp;
            float uk = up ? u : u + sx * ds / (A * t), tk = up ? t : t + sz * ds, hk = h + (up ? 1.0f : sun_e / maxf(sun_h, 0.05f)) * ds;
            tl += sigm * stp * sclouds_occ(uk, tk, hk, type, seed, R, cov, soft, Hc);
            stp *= 2.0f;
        }
        float ms = 0, ea = 1, eb = 1;
        for (int o = 0; o < 4; o++) { ms += eb * expf(-tl * ea) * (o == 0 ? ph : 1.0f + (ph - 1) * 0.3f); ea *= 0.3f; eb *= 0.55f; }
        float powder = 1 - expf(-0.5f * tl - 0.2f);
        float pw = 0.65f + 0.35f * (mu > 0 ? 1.0f : powder);
        float Tt = Hc;                                     // sky light: weaker low in the column (dark bases)
        float amb = 0.35f + 0.65f * clampf(h / maxf(Tt * 0.7f, 1e-3f), 0, 1);
        V3 Lp = add(mul(litc, ms * pw), mul(shade, 0.45f + 0.6f * amb));
        float a = 1 - expf(-tau);
        Ls = add(Ls, mul(Lp, Tv * a)); Tv *= 1 - a;
        if (Tv < 0.02f) break;
    }
    float alpha = 1 - Tv;
    if (alpha < 0.003f) { *calpha = 0; *ccol = V(0, 0, 0); return; }
    V3 c = mul(Ls, 1.0f / alpha);
    float lowsun = sstep(0.12f, -0.02f, -SUN_D.y) * sstep(-0.25f, 0.4f, mu);
    c = add(c, mul(slot3(SKYP, SKY_GLOW), SKYP[SKY_GLOW_STR] * lowsun * 0.35f));
    // aerial perspective: the far deck dissolves into the sky BEHIND it (v27; up to v26 into the plain horizon
    // colour, so against a sunset glow far clouds stayed dark and their pixel-sized cores showed as specks)
    float haze = expf(-e * 28.0f);
    *ccol = c; *calpha = alpha * SKYP[SKY_CLOUD_ALPHA] * (1 - 0.6f * haze) * (1 - 0.75f * haze) * sstep(0.0005f, 0.006f, e);
}
static void cloud_layer(V3 d, float e, float mu, V3 *ccol, float *calpha) {
    *calpha = 0; *ccol = V(0, 0, 0);
    int type = (int)SKYP[SKY_CLOUD_TYPE];
    float cov = SKYP[SKY_CLOUD_COVER], soft = maxf(SKYP[SKY_CLOUD_SOFT], 0.05f), seed = SKYP[SKY_CLOUD_SEED], sig = SKYP[SKY_CLOUD_SIGMA] > 0 ? SKYP[SKY_CLOUD_SIGMA] : 4.0f;
    int per0 = (int)SKYP[SKY_STRATUS_CELLS] > 0 ? (int)SKYP[SKY_STRATUS_CELLS] : 2;
    float u = CL_UOVR < 1e29f ? CL_UOVR : d.x / (A * d.z);
    float R = SKYP[SKY_CLOUD_R] > 0 ? SKYP[SKY_CLOUD_R] : 2.5f;
    float Zh = maxf(SKYP[SKY_DECK_H] > 0 ? SKYP[SKY_DECK_H] : 1.0f, 0.05f) / maxf(e, 0.003f);     // ground distance, layer heights
    if (SKY_LITE) {                                                 // bounce light: the layer's mean, smooth
        float a = cov * 0.85f * sstep(0.0f, 0.05f, e);
        *ccol = mix3(slot3(SKYP, SKY_CLOUD_SHADE), slot3(SKYP, SKY_CLOUD_LIT), 0.45f); *calpha = a * SKYP[SKY_CLOUD_ALPHA];
        return;
    }
    (void)per0;
    if (SKYP[SKY_TOWER_H] > 0 && type != 3) { CL_FLAT = 1; cloud_columns(u, e, mu, Zh, R, cov, soft, seed, type, sig, ccol, calpha); CL_FLAT = 0; return; }
    float den = cloud_dens(u, Zh, type, seed, R, cov, soft);
    if (den < 0.003f) return;
    // optical depth along the view: thicker toward the horizon, where the line of sight runs along the deck
    float thick = type == 3 ? 0.25f : 1.0f;
    float tv = sig * thick * den * (0.6f + 0.4f / sqrtf(maxf(e * 4, 0.08f)));
    float alpha = 1 - expf(-tv);
    // self-shadow: march toward the sun along the layer, a few growing steps (in cloud sizes)
    V3 sh = V(SUN_D.x, 0, SUN_D.z); float shl = len(sh);
    float tau_s = 0;
    if (type != 3 && shl > 1e-4f) {
        sh = mul(sh, 1.0f / shl);
        float stp = 0.18f, hs = maxf(SKYP[SKY_DECK_H] > 0 ? SKYP[SKY_DECK_H] : 1.0f, 0.05f);
        for (int i = 1; i <= 3; i++) {
            float dX = sh.x * stp / R, dZ = sh.z * stp / R;         // layer heights
            if (CL_ASPECT > 0 && Zh * CL_ASPECT > hs) dZ *= Zh * CL_ASPECT / hs;   // cloud body: a cloud is that much deeper there
            tau_s += cloud_dens(u + dX / (A * Zh), Zh + dZ, type, seed, R, cov, soft) * stp * 3.0f;
            stp *= 1.9f;
        }
        float sel = clampf(-SUN_D.y, 0.02f, 1.0f);                  // a low sun crosses more cloud
        tau_s *= sig * 0.5f / sqrtf(sel) * thick;
    }
    tau_s += sig * 0.25f * den * thick;                             // and its own depth
    // phase: forward lobe (silver lining) + a soft back lobe
    float g1 = 0.78f, g2 = -0.25f;
    float hg1 = (1 - g1 * g1) / powf(1 + g1 * g1 - 2 * g1 * mu, 1.5f), hg2 = (1 - g2 * g2) / powf(1 + g2 * g2 - 2 * g2 * mu, 1.5f);
    float ph = 0.30f * hg1 + 0.70f * hg2;                           // ~1 on average, up to ~3 near the sun
    // multiple scattering in octaves: weaker extinction, flatter phase, smaller share (clouds glow, never go grey)
    float ms = 0, ea = 1, eb = 1;
    for (int o = 0; o < 3; o++) { ms += eb * expf(-tau_s * ea) * (o == 0 ? ph : 1.0f + (ph - 1) * 0.3f); ea *= 0.35f; eb *= 0.5f; }
    float powder = 1 - expf(-2.2f * tv);                            // thin edges facing away from the sun stay darker
    float pw = 0.55f + 0.45f * (mu > 0 ? 1.0f : powder);
    V3 lit = slot3(SKYP, SKY_CLOUD_LIT), shade = slot3(SKYP, SKY_CLOUD_SHADE);
    float sunup = sstep(-0.02f, 0.06f, -SUN_D.y);
    V3 litc = add(mul(lit, 0.45f), mul(SUN_C, 0.13f * sunup));     // the sky's lit-cloud colour plus the sun itself
    // toward the sun, cores thicker than about one optical depth go dark and thin edges glow (silver linings)
    float back = sstep(0.55f, 0.95f, mu);
    float core = 1 - back * 0.75f * (1 - expf(-0.6f * maxf(tv - 1.0f, 0.0f)));
    float rim = back * 1.6f * tv * expf(1 - tv) * (1 - den * 0.5f);
    V3 c = add(mul(litc, ms * pw * core + rim * 0.5f), mul(shade, (0.5f + 0.5f * (1 - den)) * (1 - 0.35f * back)));
    // the afterglow / low sun lights the undersides from the horizon (dusk)
    float lowsun = sstep(0.12f, -0.02f, -SUN_D.y) * sstep(-0.25f, 0.4f, mu);
    c = add(c, mul(slot3(SKYP, SKY_GLOW), SKYP[SKY_GLOW_STR] * lowsun * 0.35f * (0.4f + 0.6f * den)));
    // aerial perspective: the far deck fades into the horizon
    // aerial perspective: the far deck dissolves into the sky BEHIND it (v27; up to v26 into the plain horizon
    // colour, so against a sunset glow far clouds stayed dark and their pixel-sized cores showed as specks)
    float haze = expf(-e * 28.0f);
    *ccol = c; *calpha = alpha * SKYP[SKY_CLOUD_ALPHA] * (1 - 0.6f * haze) * (1 - 0.75f * haze) * sstep(0.0005f, 0.006f, e);
}
static V3 sky_dir0x(V3 d, int with_sun, int proc) {
    if (ENV && !proc) {
        V3 c = env_at(d);
        if (with_sun && lum(SUN_C) > 0) {
            float mu = dot(d, SUN_D);
            if (mu > SUN_COS) { float r = (1 - mu) / (1 - SUN_COS); c = add(c, mul(SUN_C, ENV_DISC * (1 - 0.6f * r * r))); }
        }
        return c;
    }
    float e = -d.y;
    V3 zen = slot3(SKYP, SKY_ZENITH), hor = slot3(SKYP, SKY_HORIZON), gnd = slot3(SKYP, SKY_GROUND);
    V3 c;
    float mu0 = dot(d, SUN_D);
    if (SKYP[SKY_HORIZON_AWAY] + SKYP[SKY_HORIZON_AWAY + 1] + SKYP[SKY_HORIZON_AWAY + 2] > 0) hor = mix3(slot3(SKYP, SKY_HORIZON_AWAY), hor, sstep(-0.6f, 0.95f, mu0));
    if (e >= 0) { float t = powf(1 - e, SKYP[SKY_GRADIENT]); c = mix3(zen, hor, t); }
    else { float t = sstep(0, 0.08f, -e); c = mix3(hor, gnd, t); }
    float mu = dot(d, SUN_D);
    V3 glow = slot3(SKYP, SKY_GLOW);
    float hz = expf(-fabsf(e) * SKYP[SKY_GLOW_HUG]);                       // the glow hugs the horizon
    float g = SKYP[SKY_GLOW_STR] * (expf((mu - 1) / SKYP[SKY_GLOW_WIDTH]) + 0.3f * powf(maxf(mu, 0), 6) * hz) + SKYP[SKY_GLOW_WIDE] * hz * powf(maxf(mu, 0), 2);
    c = add(c, mul(glow, g));
    // clouds: stratus streaks low over the horizon, laid out per repeat (periodic in the copy coordinate
    // u = dx / (a dz)) so the sky is seamless from repeat to repeat; their undersides catch the afterglow
    if (SKYP[SKY_CLOUD_COVER] > 0 && SKYP[SKY_CLOUD_TYPE] > 0 && e > 0.0005f && d.z > 0.05f) {      // v12 lit cloud layers
        V3 cc; float ca; cloud_layer(d, e, mu0, &cc, &ca);
        if (ca > 0) c = mix3(c, cc, clampf(ca, 0, 1));
    } else if (SKYP[SKY_CLOUD_COVER] > 0 && e > 0.0015f && d.z > 0.05f) {
        float u = d.x / (A * d.z);
        int per = (int)SKYP[SKY_STRATUS_CELLS] > 0 ? (int)SKYP[SKY_STRATUS_CELLS] : 2;
        float qx = u * per;
        float qy = logf(e) * SKYP[SKY_CLOUD_R];                       // bands crowd toward the horizon like a deck in perspective
        float zf = 1 - sstep(SKYP[SKY_STRATUS_TOP] * 0.5f, SKYP[SKY_STRATUS_TOP], e);  // only low over the horizon
        float n = fbmp(qx, qy, SKYP[SKY_CLOUD_SEED], per, 5) * 0.5f + 0.5f;
        float m = fbmp(qx * 0.5f + 3.1f, qy * 0.35f, SKYP[SKY_CLOUD_SEED] + 5.7f, per, 3) * 0.5f + 0.5f;
        float cov = SKYP[SKY_CLOUD_COVER] * (0.6f + 0.8f * m);
        float den = sstep(1 - cov, 1 - cov + SKYP[SKY_CLOUD_SOFT], n) * zf;
        if (den > 0.002f) {
            float hy = 0.12f;
            float ny = fbmp(qx, qy + hy, SKYP[SKY_CLOUD_SEED], per, 4) - fbmp(qx, qy - hy, SKYP[SKY_CLOUD_SEED], per, 4);
            float lit = clampf(0.5f - ny / (2 * hy) * SKYP[SKY_STRATUS_LIGHT], 0, 1.3f);   // the underside faces the glow below
            float glow = powf(maxf(mu, 0), 8) * 0.6f + 0.4f;
            V3 sunc = slot3(SKYP, SKY_CLOUD_LIT), shad = slot3(SKYP, SKY_CLOUD_SHADE);
            V3 cc = mix3(shad, mul(sunc, glow), lit * (1 - sstep(0.0f, SKYP[SKY_STRATUS_TOP], e) * 0.5f));
            c = mix3(c, cc, den * SKYP[SKY_CLOUD_ALPHA]);
        }
    }
    // stars: one per cell of a grid in (u, elevation), each a small soft spot; they fade into the glow
    if (SKYP[SKY_STARS] > 0 && e > 0.01f && d.z > 0.05f) {
        float u = CL_UOVR < 1e29f ? CL_UOVR : d.x / (A * d.z), el = asinf(clampf(e, -1, 1));   // on the dome: its own copy coordinate
        int nu = (int)SKYP[SKY_STAR_CELLS];
        float cu = 1.0f / nu, ce = SKYP[SKY_STAR_CELL_EL];                 // cell size: u units, radians
        float fu = (u + 0.5f) / cu, fe = el / ce;
        int iu = (int)floorf(fu), ie = (int)floorf(fe);
        float star = 0;
        for (int a = -1; a <= 1; a++) for (int b = -1; b <= 1; b++) {
            int ju = ((iu + a) % nu + nu) % nu, je = ie + b;
            uint32_t hsh = hash32((uint32_t)ju * 73856093u ^ (uint32_t)je * 19349663u ^ 0x5bd1e995u);
            float p = (hsh & 0xffff) / 65536.0f;
            if (p > SKYP[SKY_STAR_SHARE]) continue;
            uint32_t h2 = hash32(hsh), h3 = hash32(h2);
            float su = (iu + a + 0.1f + 0.8f * (h2 & 0xffff) / 65536.0f) * cu - 0.5f;
            float se = (ie + b + 0.1f + 0.8f * (h3 & 0xffff) / 65536.0f) * ce;
            float dxp = (u - su) * E, dyp = (el - se) * D;            // picture pixels
            float br = powf((h3 >> 16) / 65536.0f, 6.0f);
            float sg = SKYP[SKY_STAR_SIZE];
            star += br * expf(-(dxp * dxp + dyp * dyp) / (2 * sg * sg));
        }
        float vis = sstep(SKYP[SKY_STAR_FADE0], SKYP[SKY_STAR_FADE1], e);
        c = add(c, mul(V(0.9f, 0.95f, 1.0f), star * SKYP[SKY_STARS] * vis));
    }
    // v12 NIGHT SKY.  The Milky Way: a band of unresolved starlight with dark dust lanes and a dusting of faint stars,
    // laid along a gentle wave so it joins its copies; and aurora: folded curtains of light, green below and red-violet
    // above, with fine vertical rays.  Both at infinity (they fuse with the stars); both periodic in the copy coordinate.
    if ((SKYP[SKY_MILKY] > 0 || SKYP[SKY_AURORA] > 0) && e > 0.0f && d.z > 0.05f && !SKY_LITE) {
        float u = d.x / (A * d.z), el = asinf(clampf(e, -1, 1));
        float vis = sstep(0.0f, 0.03f, e);
        if (SKYP[SKY_MILKY] > 0) {
            float ec = SKYP[SKY_MILKY_EL] + 0.035f * sinf(6.2832f * u + 1.3f), w = 0.05f;
            float dd = (el - ec) / w, band = expf(-dd * dd);
            if (band > 0.01f) {
                float n = fbmp(u * 6, el * 60, 17.7f, 6, 5) * 0.5f + 0.5f;
                float lane = sstep(0.52f, 0.72f, fbmp(u * 4 + 9.3f, el * 40, 23.1f, 4, 4) * 0.5f + 0.5f) * expf(-dd * dd * 2.5f);
                float speck = powf(maxf(fbmp(u * 96, el * 900, 5.5f, 96, 2) * 0.5f + 0.5f, 0), 9.0f) * 6.0f;
                float glow = band * (0.45f + 0.75f * n) * (1 - 0.75f * lane) + band * speck;
                V3 col = mix3(V(0.75f, 0.80f, 1.0f), V(1.0f, 0.92f, 0.80f), expf(-dd * dd * 3));
                c = add(c, mul(col, glow * SKYP[SKY_MILKY] * 0.02f * vis));
            }
        }
        if (SKYP[SKY_AURORA] > 0) {
            float eb = SKYP[SKY_AURORA_BASE] > 0 ? SKYP[SKY_AURORA_BASE] : 0.03f, hh = SKYP[SKY_AURORA_HEIGHT] > 0 ? SKYP[SKY_AURORA_HEIGHT] : 0.09f;
            if (el > eb - 0.01f) {
                float x = u * 3;
                float fold = fbmp(x, el * 3, 41.0f, 3, 3);
                float cur = powf(maxf(1 - fabsf(fbmp(x + 0.8f * fold, 0.37f, 47.0f, 3, 4)) * 3.2f, 0), 4.0f);   // thin bright folds
                float rays = 0.55f + 0.45f * (fbmp(x * 14, el * 2, 53.0f, 42, 2) * 0.5f + 0.5f);
                float t = (el - eb) / hh;
                float prof = sstep(-0.12f, 0.05f, t) * expf(-maxf(t, 0) * 1.6f);
                V3 lo = slot3(SKYP, SKY_AURORA_LO), hi = slot3(SKYP, SKY_AURORA_HI);
                V3 col = mix3(lo, hi, sstep(0.15f, 1.1f, t));
                c = add(c, mul(col, cur * rays * prof * SKYP[SKY_AURORA] * 0.05f * vis));
            }
        }
    }
    if (with_sun && mu > SUN_COS) {
        float r = (1 - mu) / (1 - SUN_COS);
        c = add(c, mul(SUN_C, SKYP[SKY_SUN_DISC] * (1 - 0.6f * r * r)));
    }
    return c;
}
// irradiance from the open sky for a normal (no occlusion), tabulated by direction
#define IRW 64
#define IRH 32
static V3 IRR[IRW * IRH];
static V3 sky_irr_raw(V3 n) {
    V3 t, b; basis(n, &t, &b); V3 acc = V(0, 0, 0); int N = 256;
    for (int i = 0; i < N; i++) {
        float u, v; r2(i, 0.13f, 0.71f, &u, &v);
        float r = sqrtf(u), ph = 2 * PI * v;
        V3 dd = add(add(mul(t, r * cosf(ph)), mul(b, r * sinf(ph))), mul(n, sqrtf(maxf(0, 1 - u))));
        acc = add(acc, sky_dir(dd, 0));
    }
    return mul(acc, 1.0f / N);
}
static void irr_init(void) {
    if (ENV) {                 // a panorama: the exact cosine-weighted mean over the averaged-down panorama (with the water)
        static V3 Ld[ENV_LW * ENV_LH], Dd[ENV_LW * ENV_LH]; static float Wd[ENV_LW * ENV_LH];
        for (int j = 0; j < ENV_LH; j++) for (int i = 0; i < ENV_LW; i++) {
            float el = (0.5f - (j + 0.5f) / ENV_LH) * PI, az = ((i + 0.5f) / ENV_LW - 0.5f) * 2 * PI - ENV_ROT;
            V3 d = V(sinf(az) * cosf(el), -sinf(el), cosf(az) * cosf(el));
            Dd[j * ENV_LW + i] = d; Ld[j * ENV_LW + i] = sky_dirx(d, 0, 0, 1);
            Wd[j * ENV_LW + i] = cosf(el) * (2 * PI / ENV_LW) * (PI / ENV_LH);
        }
        #pragma omp parallel for
        for (int j = 0; j < IRH; j++) for (int i = 0; i < IRW; i++) {
            float th = (j + 0.5f) / IRH * PI, ph = (i + 0.5f) / IRW * 2 * PI;
            V3 n = V(sinf(th) * cosf(ph), cosf(th), sinf(th) * sinf(ph)), acc = V(0, 0, 0);
            for (int q = 0; q < ENV_LW * ENV_LH; q++) { float c = dot(n, Dd[q]); if (c > 0) acc = add(acc, mul(Ld[q], c * Wd[q])); }
            IRR[j * IRW + i] = mul(acc, 1.0f / PI);
        }
        return;
    }
    #pragma omp parallel for
    for (int j = 0; j < IRH; j++) for (int i = 0; i < IRW; i++) {
        float th = (j + 0.5f) / IRH * PI, ph = (i + 0.5f) / IRW * 2 * PI;
        V3 n = V(sinf(th) * cosf(ph), cosf(th), sinf(th) * sinf(ph));
        IRR[j * IRW + i] = sky_irr_raw(n);
    }
}
static V3 sky_irr(V3 n) {   // mean radiance of the unoccluded sky seen by a cosine lobe around n
    float th = acosf(clampf(n.y, -1, 1)), ph = atan2f(n.z, n.x); if (ph < 0) ph += 2 * PI;
    float fy = th / PI * IRH - 0.5f, fx = ph / (2 * PI) * IRW - 0.5f;
    int y0 = (int)floorf(fy), x0 = (int)floorf(fx); float ty = fy - y0, tx = fx - x0;
    int y1 = y0 + 1; if (y0 < 0) y0 = 0; if (y1 > IRH - 1) y1 = IRH - 1; if (y0 > IRH - 1) y0 = IRH - 1;
    int xa = ((x0 % IRW) + IRW) % IRW, xb = (xa + 1) % IRW;
    V3 a = mix3(IRR[y0 * IRW + xa], IRR[y0 * IRW + xb], tx), c = mix3(IRR[y1 * IRW + xa], IRR[y1 * IRW + xb], tx);
    return mix3(a, c, ty);
}

// ------------------------------------------------------------------------------------------------------------------
