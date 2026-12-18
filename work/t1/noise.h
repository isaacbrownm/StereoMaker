// noise.h - gradient noise, fbm, and the Perlin noise exported for the Python side.
// Part of stracer.c (a unity build): included in order, never on its own.

// ------------------------------------------------------------------------------------------------------------------
// gradient noise (Perlin), optionally periodic in x so a pattern can join its own copies across a repeat
static int PERM[512];          // the permutation table, doubled so PERM[i + 1] needs no wrap

static void noise_init(uint32_t seed) {
    int p[256];
    for (int i = 0; i < 256; i++) p[i] = i;
    uint32_t s = seed * 747796405u + 2891336453u;
    for (int i = 255; i > 0; i--) {             // Fisher-Yates shuffle
        s = hash32(s);
        int j = s % (i + 1);
        int t = p[i];
        p[i] = p[j];
        p[j] = t;
    }
    for (int i = 0; i < 512; i++) PERM[i] = p[i & 255];
}

static inline float fade(float t) { return t * t * t * (t * (t * 6 - 15) + 10); }   // C2 interpolant 6t^5 - 15t^4 + 10t^3

static inline float grad(int h, float x, float y, float z) {     // dot with one of Perlin's 12 (+4 repeated) gradients
    h &= 15;
    float u = h < 8 ? x : y;
    float v = h < 4 ? y : (h == 12 || h == 14 ? x : z);
    return ((h & 1) ? -u : u) + ((h & 2) ? -v : v);
}

// trilinear blend of the eight corner values nXYZ with the faded weights (u, v, w)
static inline float trilerp(float u, float v, float w, float n000, float n100, float n010, float n110,
                            float n001, float n101, float n011, float n111) {
    return (1 - w) * ((1 - v) * ((1 - u) * n000 + u * n100) + v * ((1 - u) * n010 + u * n110)) +
           w * ((1 - v) * ((1 - u) * n001 + u * n101) + v * ((1 - u) * n011 + u * n111));
}

// classic Perlin noise; px > 0: periodic in x with period px (at most 256, the table's own period)
static float noise3p(float x, float y, float z, int px) {
    float fx = floorf(x), fy = floorf(y), fz = floorf(z);
    int X = (int)fx, Y = ((int)fy) & 255, Z = ((int)fz) & 255;
    x -= fx;
    y -= fy;
    z -= fz;
    int X0, X1;
    if (px > 0) {
        X0 = ((X % px) + px) % px;
        X1 = (X0 + 1) % px;
    } else {
        X0 = X & 255;
        X1 = (X + 1) & 255;
    }
    X0 &= 255;
    X1 &= 255;
    float u = fade(x), v = fade(y), w = fade(z);
    int A0 = PERM[X0] + Y, A1 = PERM[X1] + Y;
    int AA = PERM[A0 & 511] + Z, AB = PERM[(A0 + 1) & 511] + Z;
    int BA = PERM[A1 & 511] + Z, BB = PERM[(A1 + 1) & 511] + Z;
    return trilerp(u, v, w,
                   grad(PERM[AA & 511], x, y, z), grad(PERM[BA & 511], x - 1, y, z),
                   grad(PERM[AB & 511], x, y - 1, z), grad(PERM[BB & 511], x - 1, y - 1, z),
                   grad(PERM[(AA + 1) & 511], x, y, z - 1), grad(PERM[(BA + 1) & 511], x - 1, y, z - 1),
                   grad(PERM[(AB + 1) & 511], x, y - 1, z - 1), grad(PERM[(BB + 1) & 511], x - 1, y - 1, z - 1));
}

static inline float noise3(V3 p) { return noise3p(p.x, p.y, p.z, 0); }

// gradient noise on a hashed lattice instead of the table: periodic in x with any period px >= 1 (texture cells
// per repeat can exceed 256)
static inline uint32_t lattice_hash(int a, int b, int c) {
    return hash32((uint32_t)a * 0x8da6b343u ^ (uint32_t)b * 0xd8163841u ^ (uint32_t)c * 0xcb1ab31fu);
}

static inline float gradh(uint32_t h, float x, float y, float z) { return grad((int)(h & 15), x, y, z); }

static float noise3q(float x, float y, float z, int px) {
    float fx = floorf(x), fy = floorf(y), fz = floorf(z);
    int X = (int)fx, Y = (int)fy, Z = (int)fz;
    x -= fx;
    y -= fy;
    z -= fz;
    int X0 = ((X % px) + px) % px, X1 = (X0 + 1) % px;
    float u = fade(x), v = fade(y), w = fade(z);
    return trilerp(u, v, w,
                   gradh(lattice_hash(X0, Y, Z), x, y, z), gradh(lattice_hash(X1, Y, Z), x - 1, y, z),
                   gradh(lattice_hash(X0, Y + 1, Z), x, y - 1, z), gradh(lattice_hash(X1, Y + 1, Z), x - 1, y - 1, z),
                   gradh(lattice_hash(X0, Y, Z + 1), x, y, z - 1), gradh(lattice_hash(X1, Y, Z + 1), x - 1, y, z - 1),
                   gradh(lattice_hash(X0, Y + 1, Z + 1), x, y - 1, z - 1),
                   gradh(lattice_hash(X1, Y + 1, Z + 1), x - 1, y - 1, z - 1));
}

// ------------------------------------------------------------------------------------------------------------------
// fractal sums of octaves
static float fbm(V3 p, int oct) {     // lacunarity 2.03, not 2: the octaves' lattices never line up
    float s = 0, a = 0.5f;
    for (int i = 0; i < oct; i++) {
        s += a * noise3(p);
        p = mul(p, 2.03f);
        a *= 0.5f;
    }
    return s;
}

// periodic in x (period px, doubling with each octave), band-limited: an octave whose features fall under two pixels
// fades out (mn: the first octave's feature size in picture pixels).  Without it a cloud deck near the horizon
// carries octaves far finer than a pixel, which show as dark specks.
static float fbmp_bl(float x, float y, float z, int px, int oct, float mn) {
    float s = 0, a = 0.5f;
    for (int i = 0; i < oct; i++) {
        float w = (mn - 1.0f) / 1.5f;
        if (w <= 0) break;
        if (w > 1) w = 1;
        s += a * w * noise3p(x, y, z, px);
        x *= 2;
        y *= 2.03f;
        z *= 2.03f;
        px *= 2;
        a *= 0.5f;
        mn *= 0.5f;
    }
    return s;
}

// the same with every octave kept (a feature size no octave reaches gives each the full weight 1)
static float fbmp(float x, float y, float z, int px, int oct) {
    float s = 0, a = 0.5f;
    for (int i = 0; i < oct; i++) { s += a * noise3p(x, y, z, px); x *= 2; y *= 2.03f; z *= 2.03f; px *= 2; a *= 0.5f; }
    return s;
}

// ------------------------------------------------------------------------------------------------------------------
// texture noise: periodic in x when TX_PER_T > 0 (x is then the copy coordinate times the cell count), filtered by
// the footprint fw (the first octave's frequency times the pixel's size in texture units)
static int TX_PER_T;           // per thread: the texture's cells per repeat (0: not periodic)
#pragma omp threadprivate(TX_PER_T)

static inline float tnoise(V3 p, int per) { return per > 0 ? noise3q(p.x, p.y, p.z, per) : noise3(p); }

// an octave's weight: 1 while its features span four pixels or more, 0 from two pixels on (beyond Nyquist)
static inline float octave_weight(float f_fw) { return 1 - sstep(0.25f, 0.5f, f_fw); }

// ridged: the turbulence variant, |noise| per octave, with a filtered-out octave replaced by its mean (0.3)
static float fbm_tex(V3 p, int oct, float fw, int ridged) {
    float s = 0, a = 0.5f, f = 1;
    int per = TX_PER_T;
    for (int i = 0; i < oct; i++) {
        float w = octave_weight(f * fw);
        if (ridged) {
            s += a * (w * fabsf(tnoise(p, per)) + (1 - w) * 0.3f);
        } else {
            if (w <= 0) break;
            s += a * w * tnoise(p, per);
        }
        p = mul(p, 2.0f);
        a *= 0.5f;
        f *= 2.0f;
        per *= 2;
    }
    return s;
}

static float fbmt(V3 p, int oct, float fw) {
    float s = 0, a = 0.5f, f = 1; int per = TX_PER_T;
    for (int i = 0; i < oct; i++) {
        float w = 1 - sstep(0.25f, 0.5f, f * fw); if (w <= 0) break;
        s += a * w * tnoise(p, per); p = mul(p, 2.0f); a *= 0.5f; f *= 2.0f; per *= 2;
    }
    return s;
}
static float turbt(V3 p, int oct, float fw) {
    float s = 0, a = 0.5f, f = 1; int per = TX_PER_T;
    for (int i = 0; i < oct; i++) {
        float w = 1 - sstep(0.25f, 0.5f, f * fw);
        s += a * (w * fabsf(tnoise(p, per)) + (1 - w) * 0.3f); p = mul(p, 2.0f); a *= 0.5f; f *= 2.0f; per *= 2;
    }
    return s;
}

// ------------------------------------------------------------------------------------------------------------------
// GEO NOISE for the Python side (geo.perlin2 / perlin3): the same hash, gradients and fade as geo.py, so textures and
// terrain come out as before, about 30 times faster than numpy on big arrays.  Double precision, like geo.py.
static inline uint32_t geo_h32(int64_t i, int64_t j, int64_t k, long long seed) {
    uint32_t hs = (uint32_t)(((uint64_t)seed * 0x9E3779B9ull + 0x632BE5ABull) & 0xFFFFFFFFull);
    uint32_t h = ((uint32_t)i * 0x8DA6B343u) ^ ((uint32_t)j * 0xD8163841u) ^ ((uint32_t)k * 0xCB1AB31Fu) ^ hs;
    return hash32(h);
}

static inline double geo_fade(double t) { return t * t * t * (t * (t * 6 - 15) + 10); }

static inline int64_t geo_mod(int64_t a, int64_t p) {     // a mod p in [0, p)
    int64_t r = a % p;
    return r < 0 ? r + p : r;
}

static inline int64_t geo_wrap(int64_t i, int period) { return period > 0 ? geo_mod(i, period) : i; }   // 0: no wrap

static const double GEO_G3[16][3] = {
    {1, 1, 0}, {-1, 1, 0}, {1, -1, 0}, {-1, -1, 0}, {1, 0, 1}, {-1, 0, 1}, {1, 0, -1}, {-1, 0, -1},
    {0, 1, 1}, {0, -1, 1}, {0, 1, -1}, {0, -1, -1}, {1, 1, 0}, {-1, 1, 0}, {0, -1, 1}, {0, -1, -1}};

void st_perlin2(long n, const double *X, const double *Y, long long seed, int px, int py, double *out) {
    double G2[16][2];                         // 16 gradients evenly around the circle
    for (int i = 0; i < 16; i++) {
        G2[i][0] = cos(i * 3.14159265358979323846 / 8);
        G2[i][1] = sin(i * 3.14159265358979323846 / 8);
    }
    #pragma omp parallel for schedule(static)
    for (long q = 0; q < n; q++) {
        double x = X[q], y = Y[q], x0 = floor(x), y0 = floor(y);
        double fx = x - x0, fy = y - y0, ux = geo_fade(fx), uy = geo_fade(fy);
        int64_t ix0 = (int64_t)x0, iy0 = (int64_t)y0;
        double s = 0;
        for (int dx = 0; dx < 2; dx++) {
            int64_t ix = geo_wrap(ix0 + dx, px);
            double wx = dx ? ux : 1 - ux;
            for (int dy = 0; dy < 2; dy++) {
                int64_t iy = geo_wrap(iy0 + dy, py);
                double wy = dy ? uy : 1 - uy;
                const double *g = G2[geo_h32(ix, iy, 7, seed) & 15];
                s += wx * wy * ((fx - dx) * g[0] + (fy - dy) * g[1]);
            }
        }
        out[q] = s * 1.4;
    }
}

void st_perlin3(long n, const double *X, const double *Y, const double *Z, long long seed, int px, int py, int pz,
                double *out) {
    #pragma omp parallel for schedule(static)
    for (long q = 0; q < n; q++) {
        double x = X[q], y = Y[q], z = Z[q], x0 = floor(x), y0 = floor(y), z0 = floor(z);
        double fx = x - x0, fy = y - y0, fz = z - z0, ux = geo_fade(fx), uy = geo_fade(fy), uz = geo_fade(fz);
        int64_t ix0 = (int64_t)x0, iy0 = (int64_t)y0, iz0 = (int64_t)z0;
        double s = 0;
        for (int dx = 0; dx < 2; dx++) {
            int64_t ix = geo_wrap(ix0 + dx, px);
            double wx = dx ? ux : 1 - ux;
            for (int dy = 0; dy < 2; dy++) {
                int64_t iy = geo_wrap(iy0 + dy, py);
                double wy = dy ? uy : 1 - uy;
                for (int dz = 0; dz < 2; dz++) {
                    int64_t iz = geo_wrap(iz0 + dz, pz);
                    double wz = dz ? uz : 1 - uz;
                    const double *g = GEO_G3[geo_h32(ix, iy, iz, seed) & 15];
                    s += wx * wy * wz * ((fx - dx) * g[0] + (fy - dy) * g[1] + (fz - dz) * g[2]);
                }
            }
        }
        out[q] = s;
    }
}
