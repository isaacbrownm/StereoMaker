// check.h - THE RENDER, CHECKED: does the picture fuse, and where not, why - in words, thing by thing.
//
// A stereogram can be right in every number and still not fuse: a surface with no texture gives the eyes nothing to
// match, a pattern that repeats finer than the separation offers them a wrong depth, a thing hidden behind another
// never shows.  So the layer looks at what it made the way the eyes will: it finds, for every textured pixel, the
// separation at which the picture best matches itself (normalised cross-correlation of a small window, the test a
// fusing visual system passes), and compares it with the separation the engine meant.  The share that agrees is how
// well each thing fuses.  The check is made on a copy at most CHECK_W wide (fusion is judged at a viewing size, not
// at the pixel), and its findings join the scene's report (compose.h, say()).

#define CHECK_W 960                // the width the picture is judged at
#define CHECK_WIN 4                // the match window's half size (pixels of the check copy)
#define CHECK_TEX 0.012f           // the least contrast (grey level s.d. in a window) that the eyes can match
#define CHECK_TOL 1.0f             // a match this close to the meant separation (check pixels) is right
#define CHECK_RIVAL 0.04f          // a second match this close in correlation makes the depth ambiguous

typedef struct { long px, tex, right, rival; } Fuse;

// box sums of a w x h image over (2 CHECK_WIN + 1)^2 windows (an integral image, edges clamped)
static void box_sum(const float *a, int w, int h, float *out) {
    double *I = calloc((size_t)(w + 1) * (h + 1), sizeof(double));
    for (int y = 0; y < h; y++) for (int x = 0; x < w; x++)
        I[(size_t)(y + 1) * (w + 1) + x + 1] = a[(size_t)y * w + x] + I[(size_t)y * (w + 1) + x + 1]
                                              + I[(size_t)(y + 1) * (w + 1) + x] - I[(size_t)y * (w + 1) + x];
    for (int y = 0; y < h; y++) for (int x = 0; x < w; x++) {
        int x0 = x - CHECK_WIN < 0 ? 0 : x - CHECK_WIN, x1 = x + CHECK_WIN + 1 > w ? w : x + CHECK_WIN + 1;
        int y0 = y - CHECK_WIN < 0 ? 0 : y - CHECK_WIN, y1 = y + CHECK_WIN + 1 > h ? h : y + CHECK_WIN + 1;
        double s = I[(size_t)y1 * (w + 1) + x1] - I[(size_t)y0 * (w + 1) + x1] - I[(size_t)y1 * (w + 1) + x0]
                 + I[(size_t)y0 * (w + 1) + x0];
        out[(size_t)y * w + x] = (float)(s / ((x1 - x0) * (y1 - y0)));
    }
    free(I);
}

// how well the picture fuses: per object (index obj + 1; 0 the sky and pixels of several things), the pixels it
// covers, those with texture enough to match, those that match at the meant separation, and those with a rival
static void fuse_measure(const Image *im, float exposure, Fuse *f, int nobj) {
    int W = SC.w, H = SC.h, k = (W + CHECK_W - 1) / CHECK_W, w = W / k, h = H / k;
    size_t n = (size_t)w * h;
    float *g = malloc(sizeof(float) * n), *sep = malloc(sizeof(float) * n), *mean = malloc(sizeof(float) * n);
    float *var = malloc(sizeof(float) * n), *t = malloc(sizeof(float) * n), *ab = malloc(sizeof(float) * n);
    float *best = malloc(sizeof(float) * n), *bs = malloc(sizeof(float) * n), *second = malloc(sizeof(float) * n);
    int *obj = malloc(sizeof(int) * n);
    // the check copy: grey levels as shown (tone curve and sRGB), the meant separation, the object of each pixel
    for (int y = 0; y < h; y++) for (int x = 0; x < w; x++) {
        double l = 0, s = 0;
        int o = -2;
        for (int j = 0; j < k; j++) for (int i = 0; i < k; i++) {
            size_t p = (size_t)(y * k + j) * W + x * k + i;
            float v = 0.2126f * im->rgb[p * 3] + 0.7152f * im->rgb[p * 3 + 1] + 0.0722f * im->rgb[p * 3 + 2];
            l += lin2srgb(aces(isfinite(v) && v > 0 ? v * exposure : 0));
            s += im->sep[p];
            int q = (int)im->dep[p * 3 + 2];
            o = o == -2 || o == q ? q : -1;
        }
        size_t p = (size_t)y * w + x;
        g[p] = (float)(l / (k * k));
        sep[p] = (float)(s / (k * k)) / k;
        obj[p] = o;
    }
    box_sum(g, w, h, mean);
    for (size_t p = 0; p < n; p++) t[p] = g[p] * g[p];
    box_sum(t, w, h, var);
    for (size_t p = 0; p < n; p++) {
        var[p] = maxf(var[p] - mean[p] * mean[p], 0);
        best[p] = second[p] = -2;
        bs[p] = 0;
    }
    // every separation the picture can hold: the correlation of each window with the window s pixels to its right
    int s0 = (int)(0.25f * SC.E / k), s1 = (int)(SC.E / k) + 2;
    for (int s = s0; s <= s1; s++) {
        for (int y = 0; y < h; y++) for (int x = 0; x < w; x++) {
            size_t p = (size_t)y * w + x;
            t[p] = x + s < w ? g[p] * g[p + s] : g[p] * g[p];
        }
        box_sum(t, w, h, ab);
        for (int y = 0; y < h; y++) for (int x = 0; x + s < w; x++) {
            size_t p = (size_t)y * w + x;
            float d = sqrtf(var[p] * var[p + s]);
            float c = d > 1e-9f ? (ab[p] - mean[p] * mean[p + s]) / d : -1;
            if (c > best[p]) {
                if (fabsf(bs[p] - s) > 2) second[p] = best[p];
                best[p] = c;
                bs[p] = (float)s;
            } else if (c > second[p] && fabsf(bs[p] - s) > 2) second[p] = c;
        }
    }
    memset(f, 0, sizeof(Fuse) * (nobj + 1));
    for (int y = 0; y < h; y++) for (int x = 0; x < w; x++) {
        size_t p = (size_t)y * w + x;
        int o = obj[p] >= 0 && obj[p] < nobj ? obj[p] + 1 : 0;
        f[o].px++;
        if (sqrtf(var[p]) < CHECK_TEX || sep[p] <= 0 || x + s1 >= w) continue;
        f[o].tex++;
        if (fabsf(bs[p] - sep[p]) <= CHECK_TOL + 0.5f) f[o].right++;
        if (second[p] > best[p] - CHECK_RIVAL) f[o].rival++;
    }
    free(g); free(sep); free(mean); free(var); free(t); free(ab); free(best); free(bs); free(second); free(obj);
}

// the whole check, its findings added to the report
static void scene_check(const Image *im) {
    int W = SC.w, H = SC.h;
    size_t n = (size_t)W * H;
    long bad = 0, bright = 0, dark = 0;
    for (size_t p = 0; p < n; p++) {
        float r = im->rgb[p * 3], g = im->rgb[p * 3 + 1], b = im->rgb[p * 3 + 2];
        if (!isfinite(r) || !isfinite(g) || !isfinite(b)) {
            bad++;
            continue;
        }
        float v = lin2srgb(aces((0.2126f * r + 0.7152f * g + 0.0722f * b) * im->exposure));
        bright += v > 0.97f;
        dark += v < 0.04f;
    }
    if (bad) say("error", "%ld pixels have no colour (not a number): this is a fault of the engine", bad);
    if (bright > (long)(n / 20)) say("warning", "%.0f%% of the picture is blown out to white: lower exposure, or "
                                     "dim the lamps", 100.0 * bright / n);
    if (dark > (long)(n / 3)) say("warning", "%.0f%% of the picture is nearly black, where the eyes have nothing to "
                                  "fuse: raise exposure, add lamps, or choose a brighter mood", 100.0 * dark / n);
    int shown = SC.ground || SC.water || SC.nterr;
    for (const Thing *t = SC.th; t < SC.th + SC.nth; t++) shown |= t->fit >= 0 && (t->t0 < t->t1 || t->s0 < t->s1);
    if (!shown) {
        say("warning", "the scene has nothing to see, so the picture is only sky: add a ground, mountains, water or "
            "a thing");
        return;
    }
    // thing by thing (object o + 1 is thing o; object 0 the land)
    int nobj = SC.nth + 1;
    Fuse *f = malloc(sizeof(Fuse) * (nobj + 1));
    fuse_measure(im, im->exposure, f, nobj);
    long tex = 0, right = 0, rival = 0, all = 0;
    for (int o = 0; o <= nobj; o++) {
        all += f[o].px;
        tex += f[o].tex;
        right += f[o].right;
        rival += f[o].rival;
    }
    say("picture", "fuses at %.0f%%: of the pixels with texture enough to match (%.0f%% of the picture), that share "
        "shows the depth it should", 100.0 * right / maxf((float)tex, 1), 100.0 * tex / maxf((float)all, 1));
    if (rival > tex / 10) say("warning", "%.0f%% of the textured picture matches at two depths: a pattern repeats "
                              "about as often as the picture does; vary the materials", 100.0 * rival / maxf(tex, 1));
    for (int i = 0; i < SC.nth; i++) {
        const Thing *t = &SC.th[i];
        const Fuse *q = &f[i + 2];
        if (t->fit < 0 || t->outside) continue;
        if (t->t0 == t->t1 && t->s0 == t->s1) continue;    // no shape: a bare lamp, or a model that did not load
        if (q->px == 0 && t->kind == K_LAMP) continue;   // a lamp out of view still lights the scene
        if (q->px == 0) {
            say("warning", "\"%s\" (line %d) is not seen: it is hidden behind something nearer, out of the frame, "
                "or too small", t->name, t->line);
            continue;
        }
        float share = 100.0f * q->px / all, ok = q->tex ? 100.0f * q->right / q->tex : 0;
        float textured = 100.0f * q->tex / q->px;
        if (q->px < 150)
            say("warning", "\"%s\" (line %d) is tiny in the picture (%ld pixels): too small for its depth to show; "
                "make it larger or bring it nearer", t->name, t->line, q->px);
        else if (q->tex < 20 || textured < 25)
            say("warning", "\"%s\" (line %d) shows almost no texture (%.0f%% of its %.1f%% of the picture): the eyes "
                "can only fuse its outline; give it a patterned material or more light", t->name, t->line, textured,
                share);
        else if (ok < 60)
            say("warning", "\"%s\" (line %d) is hard to fuse: %.0f%% of it shows its depth (glass, a mirror or a "
                "fine repeating pattern can mislead the eyes; a plainer material or a larger size helps)", t->name,
                t->line, ok);
        else say("ok", "\"%s\": fuses at %.0f%% (%.1f%% of the picture)", t->name, ok, share);
    }
    if (f[1].tex > 20) say("ok", "the ground and the land: fuse at %.0f%%", 100.0f * f[1].right / f[1].tex);
    free(f);
    // what the lamps light: a lamp that leaves its surroundings dark is wasted
    for (int i = 0; i < SC.nlamp; i++)
        if (SC.lamp[i].bright < 0.05f)
            say("warning", "lamp %d is almost off (brightness %.2f)", i + 1, SC.lamp[i].bright);
    // caustics: glass under the sun that focuses no light
    int glass = 0;
    for (int i = 0; i < SC.nmat; i++) glass |= SC.mat[i].p.type == MT_GLASS;
    if (glass && SC.sun_el > 0) {
        float ph[3];
        int nph = 0;
        st_caustic_dump(ph, 1, &nph);
        if (!nph) say("note", "the glass focuses no sunlight onto anything (no caustic): a light behind or beside "
                      "the viewer and a surface behind the glass show one");
    }
}
