// png.h - PNG files: reading the colour images a scene's models and panels use (import.h), and writing the
// stereogram and its depth picture.  zlib does the compression either way.

// ------------------------------------------------------------------------------------------------------------------
// READING: any of its colour types at 8 or 16 bits (not interlaced), to RGBA8

static uint32_t get32(const unsigned char *p) {
    return (uint32_t)p[0] << 24 | (uint32_t)p[1] << 16 | (uint32_t)p[2] << 8 | p[3];
}

static unsigned char *png_decode(const unsigned char *b, long n, int *w, int *h) {
    static const unsigned char sig[8] = {137, 80, 78, 71, 13, 10, 26, 10};
    if (n < 33 || memcmp(b, sig, 8)) return 0;
    int W = (int)get32(b + 16), H = (int)get32(b + 20), depth = b[24], ct = b[25], lace = b[28];
    static const int chans[7] = {1, 0, 3, 1, 2, 0, 4};
    if (W <= 0 || H <= 0 || W > 16384 || H > 16384 || ct > 6 || !chans[ct] || lace || (depth != 8 && depth != 16 &&
                                                                                      !(ct == 3 && depth < 8)))
        return 0;
    unsigned char pal[256 * 4];
    memset(pal, 255, sizeof pal);
    size_t zn = 0, zc = 1 << 16;
    unsigned char *z = malloc(zc);
    for (long p = 8; p + 12 <= n;) {
        uint32_t len = get32(b + p);
        const unsigned char *d = b + p + 8;
        if (p + 12 + (long)len > n) break;
        if (!memcmp(b + p + 4, "PLTE", 4))
            for (uint32_t i = 0; i < len / 3 && i < 256; i++) memcpy(pal + i * 4, d + i * 3, 3);
        if (!memcmp(b + p + 4, "tRNS", 4) && ct == 3)
            for (uint32_t i = 0; i < len && i < 256; i++) pal[i * 4 + 3] = d[i];
        if (!memcmp(b + p + 4, "IDAT", 4)) {
            while (zn + len > zc) z = realloc(z, zc *= 2);
            memcpy(z + zn, d, len);
            zn += len;
        }
        if (!memcmp(b + p + 4, "IEND", 4)) break;
        p += 12 + len;
    }
    int bpp = chans[ct] * depth / 8, bits = chans[ct] * depth;
    size_t stride = ((size_t)W * bits + 7) / 8;
    uLongf rn = (stride + 1) * H;
    unsigned char *raw = malloc(rn), *out = 0;
    if (uncompress(raw, &rn, z, zn) == Z_OK && rn == (stride + 1) * H) {
        int sb = bpp > 0 ? bpp : 1;                     // the filter's byte distance
        for (int y = 0; y < H; y++) {
            unsigned char *r = raw + y * (stride + 1), *row = r + 1, *up = y ? row - (stride + 1) : 0;
            for (size_t i = 0; i < stride; i++) {
                int left = i >= (size_t)sb;
                int a = left ? row[i - sb] : 0, u = up ? up[i] : 0, c = up && left ? up[i - sb] : 0;
                int pr = a + u - c, pa = abs(pr - a), pb = abs(pr - u), pc = abs(pr - c);
                int add = r[0] == 1 ? a : r[0] == 2 ? u : r[0] == 3 ? (a + u) / 2
                        : r[0] == 4 ? (pa <= pb && pa <= pc ? a : pb <= pc ? u : c) : 0;
                row[i] = (unsigned char)(row[i] + add);
            }
        }
        out = malloc((size_t)W * H * 4);
        for (int y = 0; y < H; y++) for (int x = 0; x < W; x++) {
            const unsigned char *row = raw + y * (stride + 1) + 1;
            unsigned char *o = out + ((size_t)y * W + x) * 4;
            int k = depth == 16 ? 2 : 1;                 // 16 bits: the high byte
            if (ct == 3) {
                int idx = depth == 8 ? row[x]
                                     : (row[x * depth / 8] >> (8 - depth - (x * depth) % 8)) & ((1 << depth) - 1);
                memcpy(o, pal + idx * 4, 4);
                continue;
            }
            const unsigned char *s = row + (size_t)x * chans[ct] * k;
            int g = s[0], al = 255;
            if (ct == 0 || ct == 4) {
                o[0] = o[1] = o[2] = (unsigned char)g;
                if (ct == 4) al = s[k];
            } else {
                o[0] = s[0];
                o[1] = s[k];
                o[2] = s[2 * k];
                if (ct == 6) al = s[3 * k];
            }
            o[3] = (unsigned char)al;
        }
        *w = W;
        *h = H;
    }
    free(z);
    free(raw);
    return out;
}

// ------------------------------------------------------------------------------------------------------------------
// WRITING: a filmic tone curve, then an 8-bit sRGB PNG

static float aces(float x) { return clampf((x * (2.51f * x + 0.03f)) / (x * (2.43f * x + 0.59f) + 0.14f), 0, 1); }
static float lin2srgb(float x) { return x <= 0.0031308f ? 12.92f * x : 1.055f * powf(x, 1 / 2.4f) - 0.055f; }

static void put32(unsigned char *p, uint32_t v) {
    p[0] = (unsigned char)(v >> 24);
    p[1] = (unsigned char)(v >> 16);
    p[2] = (unsigned char)(v >> 8);
    p[3] = (unsigned char)v;
}

static void png_chunk(FILE *f, const char *type, const unsigned char *data, uint32_t n) {
    unsigned char h[8];
    put32(h, n);
    memcpy(h + 4, type, 4);
    fwrite(h, 1, 8, f);
    if (n) fwrite(data, 1, n, f);
    uint32_t crc = (uint32_t)crc32(crc32(0, (const unsigned char *)type, 4), data, n);
    put32(h, crc);
    fwrite(h, 1, 4, f);
}

// 8-bit RGB rows (w * 3 bytes each) to a PNG file
static int png_save(const char *path, int w, int h, const unsigned char *px) {
    size_t row = (size_t)w * 3 + 1, n = row * h;
    unsigned char *raw = malloc(n);
    for (int y = 0; y < h; y++) {
        raw[y * row] = 0;
        memcpy(raw + y * row + 1, px + (size_t)y * w * 3, (size_t)w * 3);
    }
    uLongf zn = compressBound(n);
    unsigned char *z = malloc(zn);
    compress2(z, &zn, raw, n, 6);
    free(raw);
    FILE *f = fopen(path, "wb");
    if (!f) {
        free(z);
        return 0;
    }
    static const unsigned char sig[8] = {137, 80, 78, 71, 13, 10, 26, 10};
    unsigned char ih[13] = {0};
    put32(ih, (uint32_t)w);
    put32(ih + 4, (uint32_t)h);
    ih[8] = 8;                                     // 8 bits, RGB
    ih[9] = 2;
    fwrite(sig, 1, 8, f);
    png_chunk(f, "IHDR", ih, 13);
    png_chunk(f, "IDAT", z, (uint32_t)zn);
    png_chunk(f, "IEND", 0, 0);
    free(z);
    return fclose(f) == 0;
}

// API: a render's linear colour (w * h * 3) as a PNG: times exposure, through the tone curve, to sRGB, dithered
int st_write_png(const char *path, int w, int h, const float *rgb, float exposure) {
    unsigned char *px = malloc((size_t)w * h * 3);
    for (size_t i = 0; i < (size_t)w * h * 3; i++) {
        int x = (int)(i / 3 % w), y = (int)(i / 3 / w), c = (int)(i % 3);
        float v = rgb[i] * exposure;
        float dither = ((((x * 73 + y * 151 + c * 37) * 2654435761u) >> 24) / 255.0f - 0.5f) / 255.0f;
        px[i] = (unsigned char)(clampf(lin2srgb(aces(v > 0 && isfinite(v) ? v : 0)) + dither, 0, 1) * 255 + 0.5f);
    }
    int ok = png_save(path, w, h, px);
    free(px);
    return ok;
}

// the separation as a picture: near bright, far dark (the sky black)
static int depth_png(const char *path, int w, int h, const float *sep, float e) {
    unsigned char *px = malloc((size_t)w * h * 3);
    for (size_t i = 0; i < (size_t)w * h; i++) {
        float s = sep[i] > 0 ? sep[i] / e : 1;
        px[i * 3] = px[i * 3 + 1] = px[i * 3 + 2] = (unsigned char)(255 * clampf((1 - s) / (1 - 0.3f), 0, 1) + 0.5f);
    }
    int ok = png_save(path, w, h, px);
    free(px);
    return ok;
}
