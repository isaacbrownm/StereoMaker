// denoise.h - the denoiser for bounce light.  Part of stracer.c (a unity build): included in order, never on its own.
// ------------------------------------------------------------------------------------------------------------------
// ------------------------------------------------------------------------------------------------------------------
// DENOISER for the path-traced bounce light (an edge-aware a-trous wavelet filter, after Dammertz et al. 2010 and
// SVGF).  Only the bounce light is filtered, divided by the reflectance it was multiplied by, so textures stay sharp;
// then it is multiplied back and put in place of the noisy bounce light.  Neighbours count only if they lie on the same
// surface: the same facing (normal) and the same depth, where depth is the separation compared against the plane
// through the pixel (so a slanted wall or the water still counts as one surface).  A neighbour's light counts less the
// more it differs from the pixel's own, measured against the local noise.  The separation is identical in every repeat
// and so is the bounce light, so a repeat and its copies are filtered alike and still fuse.
// rgb (H*W*3) is changed in place; aux (H*W*9) as st_render_aux wrote it.  Rows [y0, y1) are filtered.
static void denoise_L(int W_, int H_, int y0, int y1, const float *sep, const float *aux, int iters,
                      float sig_l, float sig_n, float sig_s, float **L_out, unsigned char **ok_out) {
    int Wd = W_, Hd = y1 - y0; size_t n = (size_t)Wd * Hd;
    float *L = malloc(sizeof(float) * 3 * n), *L2 = malloc(sizeof(float) * 3 * n), *var = malloc(sizeof(float) * n), *var2 = malloc(sizeof(float) * n);
    float *gx = malloc(sizeof(float) * n), *gy = malloc(sizeof(float) * n); unsigned char *ok = malloc(n);
    const float *S = sep + (size_t)y0 * Wd, *X = aux + (size_t)y0 * Wd * 9;
    // demodulate: the light arriving, before the surface's reflectance
    #pragma omp parallel for
    for (int y = 0; y < Hd; y++) for (int x = 0; x < Wd; x++) {
        size_t i = (size_t)y * Wd + x; const float *a = X + i * 9;
        int good = a[3] + a[4] + a[5] > 3e-3f;
        ok[i] = good;
        for (int c = 0; c < 3; c++) L[i * 3 + c] = good ? a[c] / maxf(a[3 + c], 1e-3f) : 0;
        int xl = x > 0 ? x - 1 : x, xr = x < Wd - 1 ? x + 1 : x, yu = y > 0 ? y - 1 : y, yd = y < Hd - 1 ? y + 1 : y;
        // the separation's slope, taken on the side that continues the surface (the smaller step)
        float dl = S[i] - S[(size_t)y * Wd + xl], dr = S[(size_t)y * Wd + xr] - S[i];
        float du = S[i] - S[(size_t)yu * Wd + x], dd = S[(size_t)yd * Wd + x] - S[i];
        gx[i] = fabsf(dl) < fabsf(dr) ? dl : dr; gy[i] = fabsf(du) < fabsf(dd) ? du : dd;
    }
    // the noise: the luminance variance over a small window on the same surface
    #pragma omp parallel for
    for (int y = 0; y < Hd; y++) for (int x = 0; x < Wd; x++) {
        size_t i = (size_t)y * Wd + x; if (!ok[i]) { var[i] = 0; continue; }
        float s1 = 0, s2 = 0, w = 0, lp = lum(V(L[i * 3], L[i * 3 + 1], L[i * 3 + 2]));
        for (int dy = -3; dy <= 3; dy++) for (int dx = -3; dx <= 3; dx++) {
            int xx = x + dx, yy = y + dy; if (xx < 0 || yy < 0 || xx >= Wd || yy >= Hd) continue;
            size_t j = (size_t)yy * Wd + xx; if (!ok[j]) continue;
            if (fabsf(S[j] - S[i] - gx[i] * dx - gy[i] * dy) > 1.0f) continue;
            float l = lum(V(L[j * 3], L[j * 3 + 1], L[j * 3 + 2])); s1 += l; s2 += l * l; w += 1;
        }
        var[i] = w > 1 ? maxf(s2 / w - (s1 / w) * (s1 / w), 0) : lp * lp;
    }
    static const float hk[5] = {1.0f / 16, 1.0f / 4, 3.0f / 8, 1.0f / 4, 1.0f / 16};
    for (int it = 0; it < iters; it++) {
        int step = 1 << it;
        #pragma omp parallel for schedule(dynamic, 8)
        for (int y = 0; y < Hd; y++) for (int x = 0; x < Wd; x++) {
            size_t i = (size_t)y * Wd + x;
            if (!ok[i]) { L2[i * 3] = L[i * 3]; L2[i * 3 + 1] = L[i * 3 + 1]; L2[i * 3 + 2] = L[i * 3 + 2]; var2[i] = var[i]; continue; }
            const float *a = X + i * 9; V3 np_ = V(a[6], a[7], a[8]);
            float lp = lum(V(L[i * 3], L[i * 3 + 1], L[i * 3 + 2]));
            float sl = sig_l * sqrtf(var[i]) + 1e-4f;
            float wsum = 0, r = 0, g = 0, b = 0, vs = 0;
            for (int ky = -2; ky <= 2; ky++) for (int kx = -2; kx <= 2; kx++) {
                int xx = x + kx * step, yy = y + ky * step;
                if (xx < 0 || yy < 0 || xx >= Wd || yy >= Hd) continue;
                size_t j = (size_t)yy * Wd + xx; if (!ok[j]) continue;
                const float *q = X + j * 9;
                float wn = powf(maxf(0, np_.x * q[6] + np_.y * q[7] + np_.z * q[8]), sig_n);
                float ds = fabsf(S[j] - S[i] - gx[i] * kx * step - gy[i] * ky * step);
                float wsep = expf(-ds / (sig_s * (1 + 0.1f * step)));
                float lq = lum(V(L[j * 3], L[j * 3 + 1], L[j * 3 + 2]));
                float wl = expf(-fabsf(lq - lp) / sl);
                float w = hk[kx + 2] * hk[ky + 2] * wn * wsep * wl;
                wsum += w; r += w * L[j * 3]; g += w * L[j * 3 + 1]; b += w * L[j * 3 + 2]; vs += w * w * var[j];
            }
            float iw = 1.0f / maxf(wsum, 1e-12f);
            L2[i * 3] = r * iw; L2[i * 3 + 1] = g * iw; L2[i * 3 + 2] = b * iw; var2[i] = vs * iw * iw;
        }
        float *t = L; L = L2; L2 = t; t = var; var = var2; var2 = t;
    }
    free(L2); free(var); free(var2); free(gx); free(gy);
    *L_out = L; *ok_out = ok;
    (void)H_;
}
static void remodulate(int W_, int y0, int y1, float *rgb, const float *aux, const float *L, const unsigned char *ok) {
    size_t n = (size_t)W_ * (y1 - y0); const float *X = aux + (size_t)y0 * W_ * 9;
    #pragma omp parallel for
    for (size_t i = 0; i < n; i++) {
        if (!ok[i]) continue;
        const float *a = X + i * 9; float *o = rgb + ((size_t)y0 * W_) * 3 + i * 3;
        for (int c = 0; c < 3; c++) o[c] = maxf(0, o[c] - a[c] + a[3 + c] * L[i * 3 + c]);
    }
}
void st_denoise(int W_, int H_, int y0, int y1, float *rgb, const float *sep, const float *aux, int iters,
                float sig_l, float sig_n, float sig_s) {
    float *L; unsigned char *ok;
    denoise_L(W_, H_, y0, y1, sep, aux, iters, sig_l, sig_n, sig_s, &L, &ok);
    remodulate(W_, y0, y1, rgb, aux, L, ok);
    free(L); free(ok);
}
// TWIN-SPACE DENOISING.  Every pixel's bounce light is taken from its twin in the central repeat (the same surface
// point, found by wrapping the pixel into the central repeat at its own separation), so every repeat carries exactly the
// same cleaned light: identical by construction, not just alike.  Pixels whose twin the central repeat doesn't show
// (half-occlusions: hidden there behind something nearer) keep their own filtered light.  src (may be 0): another
// estimate of the demodulated light for columns [bx0, bx1) (a heavier denoiser run on the central repeat alone) that the
// twins are taken from instead; a pixel left with its own light is then scaled by how much src differs from the plain
// filter on the nearest pixel of its surface along the row that does have a twin, so the two meet without a step.
void st_denoise_twin(int W_, int H_, int y0, int y1, float *rgb, const float *sep, const float *aux, int iters,
                     float sig_l, float sig_n, float sig_s, float xc, float tol, const float *src, int bx0, int bx1) {
    float *L; unsigned char *ok;
    denoise_L(W_, H_, y0, y1, sep, aux, iters, sig_l, sig_n, sig_s, &L, &ok);
    int Wd = W_, Hd = y1 - y0; size_t n = (size_t)Wd * Hd;
    const float *S = sep + (size_t)y0 * Wd, *X = aux + (size_t)y0 * Wd * 9;
    float *Lt = malloc(sizeof(float) * 3 * n); unsigned char *tw = calloc(n, 1);
    #define SRC(j) ((src && (int)((j) % Wd) >= bx0 && (int)((j) % Wd) < bx1) ? src + ((size_t)((j) / Wd) * (bx1 - bx0) + (j) % Wd - bx0) * 3 : L + (size_t)(j) * 3)
    #pragma omp parallel for schedule(dynamic, 4)
    for (int y = 0; y < Hd; y++) for (int x = 0; x < Wd; x++) {
        size_t i = (size_t)y * Wd + x;
        for (int c = 0; c < 3; c++) Lt[i * 3 + c] = L[i * 3 + c];
        if (!ok[i]) continue;
        float s = S[i]; if (s <= 1) continue;
        float px = x + 0.5f, u = px - xc + 0.5f * s; u -= floorf(u / s) * s;
        float xt = xc - 0.5f * s + u - 0.5f;                 // the twin, in pixel coordinates (centres at integers)
        if (fabsf(xt - x) < 1e-3f) { if (src) { const float *q = SRC(i); for (int c = 0; c < 3; c++) Lt[i * 3 + c] = q[c]; tw[i] = 1; } else tw[i] = 1; continue; }
        int j0 = (int)floorf(xt); float f = xt - j0;
        const float *ni = X + i * 9 + 6;
        int v0 = 0, v1 = 0;
        for (int q = 0; q < 2; q++) {
            int jx = j0 + q; if (jx < 0 || jx >= Wd) continue;
            size_t j = (size_t)y * Wd + jx; const float *nj = X + j * 9 + 6;
            int good = ok[j] && fabsf(S[j] - s) < tol && ni[0] * nj[0] + ni[1] * nj[1] + ni[2] * nj[2] > 0.9f;
            if (q == 0) v0 = good; else v1 = good;
        }
        size_t j0i = (size_t)y * Wd + j0, j1i = j0i + 1;
        if (v0 && v1) { const float *a = SRC(j0i), *b = SRC(j1i); for (int c = 0; c < 3; c++) Lt[i * 3 + c] = a[c] + (b[c] - a[c]) * f; tw[i] = 1; }
        else if (v0 && f < 0.5f) { const float *a = SRC(j0i); for (int c = 0; c < 3; c++) Lt[i * 3 + c] = a[c]; tw[i] = 1; }
        else if (v1 && f >= 0.5f) { const float *b = SRC(j1i); for (int c = 0; c < 3; c++) Lt[i * 3 + c] = b[c]; tw[i] = 1; }
    }
    if (src) {                                           // the pixels left with their own light: match the level of src
        #pragma omp parallel for schedule(dynamic, 4)
        for (int y = 0; y < Hd; y++) for (int x = 0; x < Wd; x++) {
            size_t i = (size_t)y * Wd + x; if (!ok[i] || tw[i]) continue;
            const float *ni = X + i * 9 + 6;
            for (int d = 1; d <= 64; d++) {
                int found = -1;
                for (int sgn = -1; sgn <= 1 && found < 0; sgn += 2) {
                    int xx = x + sgn * d; if (xx < 0 || xx >= Wd) continue;
                    size_t j = (size_t)y * Wd + xx; const float *nj = X + j * 9 + 6;
                    if (tw[j] && fabsf(S[j] - S[i]) < tol + 0.02f * d && ni[0] * nj[0] + ni[1] * nj[1] + ni[2] * nj[2] > 0.9f) found = (int)j;
                }
                if (found >= 0) {
                    for (int c = 0; c < 3; c++) {
                        float r = Lt[found * 3 + c] / maxf(L[found * 3 + c], 1e-6f);
                        Lt[i * 3 + c] = L[i * 3 + c] * clampf(r, 0.5f, 2.0f);
                    }
                    break;
                }
            }
        }
    }
    #undef SRC
    remodulate(W_, y0, y1, rgb, aux, Lt, ok);
    free(L); free(ok); free(Lt); free(tw);
}

