// denoise.h - the denoiser for bounce light.  Part of stracer.c (a unity build): included in order, never on its own.
//
// DENOISER for the path-traced bounce light (an edge-aware a-trous wavelet filter, after Dammertz et al. 2010 and
// SVGF).  Only the bounce light is filtered, divided by the reflectance it was multiplied by, so textures stay sharp;
// then it is multiplied back and put in place of the noisy bounce light.  Neighbours count only if they lie on the same
// surface: the same facing (normal) and the same depth, where depth is the separation compared against the plane
// through the pixel (so a slanted wall or the water still counts as one surface).  A neighbour's light counts less the
// more it differs from the pixel's own, measured against the local noise.  The separation is identical in every repeat
// and so is the bounce light, so a repeat and its copies are filtered alike and still fuse.
// Buffers: rgb (H*W*3) is changed in place; sep (H*W) and aux (H*W*9) as st_render_aux wrote them.  aux per pixel:
// the bounce light (0-2), its reflectance (3-5) and the normal (6-8).

// the rows being filtered and the filter's working buffers
typedef struct {
    int w, h;                      // size of the rows [y0, y1)
    const float *S, *X;            // their separation and aux
    float *L, *var;                // demodulated light and the variance of its luminance
    float *gx, *gy;                // the separation's slope
    unsigned char *ok;             // the pixel has a reflectance to demodulate by
} DnRows;

static inline float dn_lum(const float *L, size_t i) { return lum(V(L[i * 3], L[i * 3 + 1], L[i * 3 + 2])); }

// how alike two normals face (their dot product)
static inline float dn_facing(const float *ni, const float *nj) {
    return ni[0] * nj[0] + ni[1] * nj[1] + ni[2] * nj[2];
}

// Demodulate: the light arriving, before the surface's reflectance.  Also the separation's slope, taken on the side
// that continues the surface (the smaller step).
static void dn_demodulate(DnRows *R) {
    int Wd = R->w, Hd = R->h;
    const float *S = R->S;
    #pragma omp parallel for
    for (int y = 0; y < Hd; y++) for (int x = 0; x < Wd; x++) {
        size_t i = (size_t)y * Wd + x;
        const float *a = R->X + i * 9;
        int good = a[3] + a[4] + a[5] > 3e-3f;
        R->ok[i] = good;
        for (int c = 0; c < 3; c++) R->L[i * 3 + c] = good ? a[c] / maxf(a[3 + c], 1e-3f) : 0;
        int xl = x > 0 ? x - 1 : x, xr = x < Wd - 1 ? x + 1 : x, yu = y > 0 ? y - 1 : y, yd = y < Hd - 1 ? y + 1 : y;
        float dl = S[i] - S[(size_t)y * Wd + xl], dr = S[(size_t)y * Wd + xr] - S[i];
        float du = S[i] - S[(size_t)yu * Wd + x], dd = S[(size_t)yd * Wd + x] - S[i];
        R->gx[i] = fabsf(dl) < fabsf(dr) ? dl : dr;
        R->gy[i] = fabsf(du) < fabsf(dd) ? du : dd;
    }
}

// the noise: the luminance variance over a 7 x 7 window on the same surface
static void dn_variance(DnRows *R) {
    int Wd = R->w, Hd = R->h;
    const float *S = R->S, *L = R->L;
    #pragma omp parallel for
    for (int y = 0; y < Hd; y++) for (int x = 0; x < Wd; x++) {
        size_t i = (size_t)y * Wd + x;
        if (!R->ok[i]) {
            R->var[i] = 0;
            continue;
        }
        float s1 = 0, s2 = 0, w = 0, lp = dn_lum(L, i);
        for (int dy = -3; dy <= 3; dy++) for (int dx = -3; dx <= 3; dx++) {
            int xx = x + dx, yy = y + dy;
            if (xx < 0 || yy < 0 || xx >= Wd || yy >= Hd) continue;
            size_t j = (size_t)yy * Wd + xx;
            if (!R->ok[j]) continue;
            if (fabsf(S[j] - S[i] - R->gx[i] * dx - R->gy[i] * dy) > 1.0f) continue;
            float l = dn_lum(L, j);
            s1 += l;
            s2 += l * l;
            w += 1;
        }
        R->var[i] = w > 1 ? maxf(s2 / w - (s1 / w) * (s1 / w), 0) : lp * lp;
    }
}

// One a-trous pass with taps step pixels apart: R->L, R->var filtered into L2, var2.  The weights: the B3 spline, then
// the same facing (normal), the same surface (separation against the pixel's plane) and light within the local noise.
static void dn_atrous_pass(const DnRows *R, int step, float sig_l, float sig_n, float sig_s, float *L2, float *var2) {
    static const float hk[5] = {1.0f / 16, 1.0f / 4, 3.0f / 8, 1.0f / 4, 1.0f / 16};
    int Wd = R->w, Hd = R->h;
    const float *S = R->S, *X = R->X, *L = R->L, *var = R->var;
    #pragma omp parallel for schedule(dynamic, 8)
    for (int y = 0; y < Hd; y++) for (int x = 0; x < Wd; x++) {
        size_t i = (size_t)y * Wd + x;
        if (!R->ok[i]) {
            for (int c = 0; c < 3; c++) L2[i * 3 + c] = L[i * 3 + c];
            var2[i] = var[i];
            continue;
        }
        const float *np_ = X + i * 9 + 6;
        float lp = dn_lum(L, i);
        float sl = sig_l * sqrtf(var[i]) + 1e-4f;
        float wsum = 0, r = 0, g = 0, b = 0, vs = 0;
        for (int ky = -2; ky <= 2; ky++) for (int kx = -2; kx <= 2; kx++) {
            int xx = x + kx * step, yy = y + ky * step;
            if (xx < 0 || yy < 0 || xx >= Wd || yy >= Hd) continue;
            size_t j = (size_t)yy * Wd + xx;
            if (!R->ok[j]) continue;
            const float *q = X + j * 9;
            float wn = powf(maxf(0, np_[0] * q[6] + np_[1] * q[7] + np_[2] * q[8]), sig_n);
            float ds = fabsf(S[j] - S[i] - R->gx[i] * kx * step - R->gy[i] * ky * step);
            float wsep = expf(-ds / (sig_s * (1 + 0.1f * step)));
            float lq = dn_lum(L, j);
            float wl = expf(-fabsf(lq - lp) / sl);
            float w = hk[kx + 2] * hk[ky + 2] * wn * wsep * wl;
            wsum += w;
            r += w * L[j * 3];
            g += w * L[j * 3 + 1];
            b += w * L[j * 3 + 2];
            vs += w * w * var[j];
        }
        float iw = 1.0f / maxf(wsum, 1e-12f);
        L2[i * 3] = r * iw;
        L2[i * 3 + 1] = g * iw;
        L2[i * 3 + 2] = b * iw;
        var2[i] = vs * iw * iw;
    }
}

// The filtered demodulated light of rows [y0, y1) (*L_out, H*W*3 for those rows) and which pixels have one (*ok_out).
// The caller frees both.
static void denoise_L(int W_, int y0, int y1, const float *sep, const float *aux, int iters,
                      float sig_l, float sig_n, float sig_s, float **L_out, unsigned char **ok_out) {
    DnRows R;
    R.w = W_;
    R.h = y1 - y0;
    size_t n = (size_t)R.w * R.h;
    R.S = sep + (size_t)y0 * R.w;
    R.X = aux + (size_t)y0 * R.w * 9;
    R.L = malloc(sizeof(float) * 3 * n);
    R.var = malloc(sizeof(float) * n);
    R.gx = malloc(sizeof(float) * n);
    R.gy = malloc(sizeof(float) * n);
    R.ok = malloc(n);
    float *L2 = malloc(sizeof(float) * 3 * n), *var2 = malloc(sizeof(float) * n);
    dn_demodulate(&R);
    dn_variance(&R);
    for (int it = 0; it < iters; it++) {
        dn_atrous_pass(&R, 1 << it, sig_l, sig_n, sig_s, L2, var2);
        float *t = R.L;
        R.L = L2;
        L2 = t;
        t = R.var;
        R.var = var2;
        var2 = t;
    }
    free(L2);
    free(R.var);
    free(var2);
    free(R.gx);
    free(R.gy);
    *L_out = R.L;
    *ok_out = R.ok;
}

// puts the light L back on the surfaces: the noisy bounce light in rgb is replaced by L times the reflectance
static void remodulate(int W_, int y0, int y1, float *rgb, const float *aux, const float *L, const unsigned char *ok) {
    size_t n = (size_t)W_ * (y1 - y0);
    const float *X = aux + (size_t)y0 * W_ * 9;
    #pragma omp parallel for
    for (size_t i = 0; i < n; i++) {
        if (!ok[i]) continue;
        const float *a = X + i * 9;
        float *o = rgb + ((size_t)y0 * W_) * 3 + i * 3;
        for (int c = 0; c < 3; c++) o[c] = maxf(0, o[c] - a[c] + a[3 + c] * L[i * 3 + c]);
    }
}

// H_ is not needed (the rows are [y0, y1)); it stays in the signature the Python side calls
void st_denoise(int W_, int H_, int y0, int y1, float *rgb, const float *sep, const float *aux, int iters,
                float sig_l, float sig_n, float sig_s) {
    (void)H_;
    float *L;
    unsigned char *ok;
    denoise_L(W_, y0, y1, sep, aux, iters, sig_l, sig_n, sig_s, &L, &ok);
    remodulate(W_, y0, y1, rgb, aux, L, ok);
    free(L);
    free(ok);
}

// ------------------------------------------------------------------------------------------------------------------
// TWIN-SPACE DENOISING.  Every pixel's bounce light is taken from its twin in the central repeat (the same surface
// point, found by wrapping the pixel into the central repeat at its own separation), so every repeat carries exactly
// the same cleaned light: identical by construction, not just alike.  Pixels whose twin the central repeat doesn't
// show (half-occlusions: hidden there behind something nearer) keep their own filtered light.  src (may be 0): another
// estimate of the demodulated light for columns [bx0, bx1) (a heavier denoiser run on the central repeat alone) that
// the twins are taken from instead; a pixel left with its own light is then scaled by how much src differs from the
// plain filter on the nearest pixel of its surface along the row that does have a twin, so the two meet without a step.

// where the twins' light is read
typedef struct {
    const float *L;                // the plain filter's light (every column)
    const float *src;              // the heavier estimate for columns [bx0, bx1), or 0
    int w, bx0, bx1;
} DnTwinSrc;

// the light that pixel j lends as a twin: src's where src covers it, else the plain filter's
static inline const float *dn_twin_light(const DnTwinSrc *T, size_t j) {
    int x = (int)(j % T->w);
    if (!T->src || x < T->bx0 || x >= T->bx1) return T->L + j * 3;
    return T->src + ((size_t)(j / T->w) * (T->bx1 - T->bx0) + j % T->w - T->bx0) * 3;
}

static inline void dn_copy3(float *o, const float *a) {
    for (int c = 0; c < 3; c++) o[c] = a[c];
}

// Lt: every pixel's light taken from its twin in the central repeat (tw[i] = 1), or its own filtered light where the
// central repeat doesn't show its twin: the two pixels around the twin must lie on the pixel's surface (the same
// separation within tol, the same facing).
static void dn_twins(const DnTwinSrc *T, int h, const float *S, const float *X, const unsigned char *ok, float xc,
                     float tol, float *Lt, unsigned char *tw) {
    int Wd = T->w;
    const float *L = T->L;
    #pragma omp parallel for schedule(dynamic, 4)
    for (int y = 0; y < h; y++) for (int x = 0; x < Wd; x++) {
        size_t i = (size_t)y * Wd + x;
        dn_copy3(Lt + i * 3, L + i * 3);
        if (!ok[i]) continue;
        float s = S[i];
        if (s <= 1) continue;
        float px = x + 0.5f, u = px - xc + 0.5f * s;
        u -= floorf(u / s) * s;
        float xt = xc - 0.5f * s + u - 0.5f;                 // the twin, in pixel coordinates (centres at integers)
        if (fabsf(xt - x) < 1e-3f) {                         // the pixel is its own twin
            dn_copy3(Lt + i * 3, dn_twin_light(T, i));
            tw[i] = 1;
            continue;
        }
        int j0 = (int)floorf(xt);
        float f = xt - j0;
        const float *ni = X + i * 9 + 6;
        int v0 = 0, v1 = 0;
        for (int q = 0; q < 2; q++) {
            int jx = j0 + q;
            if (jx < 0 || jx >= Wd) continue;
            size_t j = (size_t)y * Wd + jx;
            int good = ok[j] && fabsf(S[j] - s) < tol && dn_facing(ni, X + j * 9 + 6) > 0.9f;
            if (q == 0) v0 = good;
            else v1 = good;
        }
        size_t j0i = (size_t)y * Wd + j0, j1i = j0i + 1;
        if (v0 && v1) {
            const float *a = dn_twin_light(T, j0i), *b = dn_twin_light(T, j1i);
            for (int c = 0; c < 3; c++) Lt[i * 3 + c] = a[c] + (b[c] - a[c]) * f;
            tw[i] = 1;
        } else if (v0 && f < 0.5f) {
            dn_copy3(Lt + i * 3, dn_twin_light(T, j0i));
            tw[i] = 1;
        } else if (v1 && f >= 0.5f) {
            dn_copy3(Lt + i * 3, dn_twin_light(T, j1i));
            tw[i] = 1;
        }
    }
}

// The pixels left with their own light (no twin) are scaled to the level of src: by the ratio src / plain filter on
// the nearest pixel of the same surface along the row (within 64 pixels) that has a twin.
static void dn_match_level(const DnTwinSrc *T, int h, const float *S, const float *X, const unsigned char *ok,
                           float tol, float *Lt, const unsigned char *tw) {
    int Wd = T->w;
    const float *L = T->L;
    #pragma omp parallel for schedule(dynamic, 4)
    for (int y = 0; y < h; y++) for (int x = 0; x < Wd; x++) {
        size_t i = (size_t)y * Wd + x;
        if (!ok[i] || tw[i]) continue;
        const float *ni = X + i * 9 + 6;
        for (int d = 1; d <= 64; d++) {
            int found = -1;
            for (int sgn = -1; sgn <= 1 && found < 0; sgn += 2) {
                int xx = x + sgn * d;
                if (xx < 0 || xx >= Wd) continue;
                size_t j = (size_t)y * Wd + xx;
                int same = fabsf(S[j] - S[i]) < tol + 0.02f * d && dn_facing(ni, X + j * 9 + 6) > 0.9f;
                if (tw[j] && same) found = (int)j;
            }
            if (found < 0) continue;
            for (int c = 0; c < 3; c++) {
                float r = Lt[found * 3 + c] / maxf(L[found * 3 + c], 1e-6f);
                Lt[i * 3 + c] = L[i * 3 + c] * clampf(r, 0.5f, 2.0f);
            }
            break;
        }
    }
}

void st_denoise_twin(int W_, int H_, int y0, int y1, float *rgb, const float *sep, const float *aux, int iters,
                     float sig_l, float sig_n, float sig_s, float xc, float tol, const float *src, int bx0, int bx1) {
    (void)H_;
    float *L;
    unsigned char *ok;
    denoise_L(W_, y0, y1, sep, aux, iters, sig_l, sig_n, sig_s, &L, &ok);
    int h = y1 - y0;
    size_t n = (size_t)W_ * h;
    const float *S = sep + (size_t)y0 * W_, *X = aux + (size_t)y0 * W_ * 9;
    DnTwinSrc T = {L, src, W_, bx0, bx1};
    float *Lt = malloc(sizeof(float) * 3 * n);
    unsigned char *tw = calloc(n, 1);
    dn_twins(&T, h, S, X, ok, xc, tol, Lt, tw);
    if (src) dn_match_level(&T, h, S, X, ok, tol, Lt, tw);
    remodulate(W_, y0, y1, rgb, aux, Lt, ok);
    free(L);
    free(ok);
    free(Lt);
    free(tw);
}
