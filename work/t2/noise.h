// noise.h - gradient noise, fbm, and the Perlin noise exported for the Python side.  Part of stracer.c (a unity build): included in order, never on its own.

// ------------------------------------------------------------------------------------------------------------------
// gradient noise (Perlin), fbm, and a variant periodic in x (period px, integer)
static int PERM[512];
static void noise_init(uint32_t seed) {
    int p[256]; for (int i = 0; i < 256; i++) p[i] = i;
    uint32_t s = seed * 747796405u + 2891336453u;
    for (int i = 255; i > 0; i--) { s = hash32(s); int j = s % (i + 1); int t = p[i]; p[i] = p[j]; p[j] = t; }
    for (int i = 0; i < 512; i++) PERM[i] = p[i & 255];
}
static inline float fade(float t) { return t * t * t * (t * (t * 6 - 15) + 10); }
static inline float grad(int h, float x, float y, float z) {
    h &= 15; float u = h < 8 ? x : y, v = h < 4 ? y : (h == 12 || h == 14 ? x : z);
    return ((h & 1) ? -u : u) + ((h & 2) ? -v : v);
}
static float noise3p(float x, float y, float z, int px) {     // px > 0: periodic in x with period px
    float fx = floorf(x), fy = floorf(y), fz = floorf(z);
    int X = (int)fx, Y = ((int)fy) & 255, Z = ((int)fz) & 255;
    x -= fx; y -= fy; z -= fz;
    int X0, X1;
    if (px > 0) { X0 = ((X % px) + px) % px; X1 = (X0 + 1) % px; } else { X0 = X & 255; X1 = (X + 1) & 255; }
    X0 &= 255; X1 &= 255;
    float u = fade(x), v = fade(y), w = fade(z);
    int A0 = PERM[X0] + Y, A1 = PERM[X1] + Y;
    int AA = PERM[A0 & 511] + Z, AB = PERM[(A0 + 1) & 511] + Z, BA = PERM[A1 & 511] + Z, BB = PERM[(A1 + 1) & 511] + Z;
    float r =
        (1 - w) * ((1 - v) * ((1 - u) * grad(PERM[AA & 511], x, y, z) + u * grad(PERM[BA & 511], x - 1, y, z)) +
                   v * ((1 - u) * grad(PERM[AB & 511], x, y - 1, z) + u * grad(PERM[BB & 511], x - 1, y - 1, z))) +
        w * ((1 - v) * ((1 - u) * grad(PERM[(AA + 1) & 511], x, y, z - 1) + u * grad(PERM[(BA + 1) & 511], x - 1, y, z - 1)) +
             v * ((1 - u) * grad(PERM[(AB + 1) & 511], x, y - 1, z - 1) + u * grad(PERM[(BB + 1) & 511], x - 1, y - 1, z - 1)));
    return r;
}
static inline float noise3(V3 p) { return noise3p(p.x, p.y, p.z, 0); }
static float fbm(V3 p, int oct) { float s = 0, a = 0.5f; for (int i = 0; i < oct; i++) { s += a * noise3(p); p = mul(p, 2.03f); a *= 0.5f; } return s; }
static float turb(V3 p, int oct) { float s = 0, a = 0.5f; for (int i = 0; i < oct; i++) { s += a * fabsf(noise3(p)); p = mul(p, 2.01f); a *= 0.5f; } return s; }
static float fbm_aa(V3 p, int oct, float fw) {
    float s = 0, a = 0.5f, f = 1;
    for (int i = 0; i < oct; i++) {
        float w = 1 - sstep(0.25f, 0.5f, f * fw); if (w <= 0) break;
        s += a * w * noise3(p); p = mul(p, 2.03f); a *= 0.5f; f *= 2.03f;
    }
    return s;
}
static float turb_aa(V3 p, int oct, float fw) {
    float s = 0, a = 0.5f, f = 1;
    for (int i = 0; i < oct; i++) {
        float w = 1 - sstep(0.25f, 0.5f, f * fw);
        s += a * (w * fabsf(noise3(p)) + (1 - w) * 0.3f); p = mul(p, 2.01f); a *= 0.5f; f *= 2.01f;
    }
    return s;
}
static inline float gradh(uint32_t h, float x, float y, float z) { return grad((int)(h & 15), x, y, z); }
static float noise3q(float x, float y, float z, int px) {      // periodic in x with period px (any integer >= 1)
    float fx = floorf(x), fy = floorf(y), fz = floorf(z);
    int X = (int)fx, Y = (int)fy, Z = (int)fz;
    x -= fx; y -= fy; z -= fz;
    int X0 = ((X % px) + px) % px, X1 = (X0 + 1) % px;
    float u = fade(x), v = fade(y), w = fade(z);
    #define HH(a, b, c) hash32((uint32_t)(a) * 0x8da6b343u ^ (uint32_t)(b) * 0xd8163841u ^ (uint32_t)(c) * 0xcb1ab31fu)
    float n000 = gradh(HH(X0, Y, Z), x, y, z), n100 = gradh(HH(X1, Y, Z), x - 1, y, z);
    float n010 = gradh(HH(X0, Y + 1, Z), x, y - 1, z), n110 = gradh(HH(X1, Y + 1, Z), x - 1, y - 1, z);
    float n001 = gradh(HH(X0, Y, Z + 1), x, y, z - 1), n101 = gradh(HH(X1, Y, Z + 1), x - 1, y, z - 1);
    float n011 = gradh(HH(X0, Y + 1, Z + 1), x, y - 1, z - 1), n111 = gradh(HH(X1, Y + 1, Z + 1), x - 1, y - 1, z - 1);
    #undef HH
    return (1 - w) * ((1 - v) * ((1 - u) * n000 + u * n100) + v * ((1 - u) * n010 + u * n110)) +
           w * ((1 - v) * ((1 - u) * n001 + u * n101) + v * ((1 - u) * n011 + u * n111));
}
// texture noise: periodic in x when TX_PER > 0 (the x coordinate is then the copy coordinate times the cell count)
static int TX_PER_T;
#pragma omp threadprivate(TX_PER_T)
static inline float tnoise(V3 p, int per) { return per > 0 ? noise3q(p.x, p.y, p.z, per) : noise3(p); }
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
static float fbmp(float x, float y, float z, int px, int oct) {   // periodic in x
    float s = 0, a = 0.5f;
    for (int i = 0; i < oct; i++) { s += a * noise3p(x, y, z, px); x *= 2; y *= 2.03f; z *= 2.03f; px *= 2; a *= 0.5f; }
    return s;
}

// the same, band-limited: an octave whose features fall under two pixels fades out (mn: the first octave's feature in
// picture pixels).  A cloud deck near the horizon carried octaves far finer than a pixel: they showed as dark specks.
static float fbmp_bl(float x, float y, float z, int px, int oct, float mn) {
    float s = 0, a = 0.5f;
    for (int i = 0; i < oct; i++) {
        float w = (mn - 1.0f) / 1.5f; if (w <= 0) break; if (w > 1) w = 1;
        s += a * w * noise3p(x, y, z, px); x *= 2; y *= 2.03f; z *= 2.03f; px *= 2; a *= 0.5f; mn *= 0.5f;
    }
    return s;
}
// ------------------------------------------------------------------------------------------------------------------
// GEO NOISE for the Python side (geo.perlin2 / perlin3): the same hash, gradients and fade as geo.py, so textures and
// terrain come out as before, about 30 times faster than numpy on big arrays.
static inline uint32_t geo_h32(int64_t i, int64_t j, int64_t k, long long seed) {
    uint32_t h = ((uint32_t)i * 0x8DA6B343u) ^ ((uint32_t)j * 0xD8163841u) ^ ((uint32_t)k * 0xCB1AB31Fu) ^ (uint32_t)(((uint64_t)seed * 0x9E3779B9ull + 0x632BE5ABull) & 0xFFFFFFFFull);
    h ^= h >> 16; h *= 0x7FEB352Du; h ^= h >> 15; h *= 0x846CA68Bu; h ^= h >> 16; return h;
}
static inline double geo_fade(double t) { return t * t * t * (t * (t * 6 - 15) + 10); }
static inline int64_t geo_mod(int64_t a, int64_t p) { int64_t r = a % p; return r < 0 ? r + p : r; }
static const double GEO_G3[16][3] = {{1, 1, 0}, {-1, 1, 0}, {1, -1, 0}, {-1, -1, 0}, {1, 0, 1}, {-1, 0, 1}, {1, 0, -1}, {-1, 0, -1},
                                     {0, 1, 1}, {0, -1, 1}, {0, 1, -1}, {0, -1, -1}, {1, 1, 0}, {-1, 1, 0}, {0, -1, 1}, {0, -1, -1}};
void st_perlin2(long n, const double *X, const double *Y, long long seed, int px, int py, double *out) {
    double G2[16][2]; for (int i = 0; i < 16; i++) { G2[i][0] = cos(i * 3.14159265358979323846 / 8); G2[i][1] = sin(i * 3.14159265358979323846 / 8); }
    #pragma omp parallel for schedule(static)
    for (long q = 0; q < n; q++) {
        double x = X[q], y = Y[q], x0 = floor(x), y0 = floor(y), fx = x - x0, fy = y - y0, ux = geo_fade(fx), uy = geo_fade(fy);
        int64_t ix0 = (int64_t)x0, iy0 = (int64_t)y0; double s = 0;
        for (int dx = 0; dx < 2; dx++) {
            int64_t ix = px > 0 ? geo_mod(ix0 + dx, px) : ix0 + dx; double wx = dx ? ux : 1 - ux;
            for (int dy = 0; dy < 2; dy++) {
                int64_t iy = py > 0 ? geo_mod(iy0 + dy, py) : iy0 + dy; double wy = dy ? uy : 1 - uy;
                const double *g = G2[geo_h32(ix, iy, 7, seed) & 15];
                s += wx * wy * ((fx - dx) * g[0] + (fy - dy) * g[1]);
            }
        }
        out[q] = s * 1.4;
    }
}
void st_perlin3(long n, const double *X, const double *Y, const double *Z, long long seed, int px, int py, int pz, double *out) {
    #pragma omp parallel for schedule(static)
    for (long q = 0; q < n; q++) {
        double x = X[q], y = Y[q], z = Z[q], x0 = floor(x), y0 = floor(y), z0 = floor(z);
        double fx = x - x0, fy = y - y0, fz = z - z0, ux = geo_fade(fx), uy = geo_fade(fy), uz = geo_fade(fz);
        int64_t ix0 = (int64_t)x0, iy0 = (int64_t)y0, iz0 = (int64_t)z0; double s = 0;
        for (int dx = 0; dx < 2; dx++) {
            int64_t ix = px > 0 ? geo_mod(ix0 + dx, px) : ix0 + dx; double wx = dx ? ux : 1 - ux;
            for (int dy = 0; dy < 2; dy++) {
                int64_t iy = py > 0 ? geo_mod(iy0 + dy, py) : iy0 + dy; double wy = dy ? uy : 1 - uy;
                for (int dz = 0; dz < 2; dz++) {
                    int64_t iz = pz > 0 ? geo_mod(iz0 + dz, pz) : iz0 + dz; double wz = dz ? uz : 1 - uz;
                    const double *g = GEO_G3[geo_h32(ix, iy, iz, seed) & 15];
                    s += wx * wy * wz * ((fx - dx) * g[0] + (fy - dy) * g[1] + (fz - dz) * g[2]);
                }
            }
        }
        out[q] = s;
    }
}
