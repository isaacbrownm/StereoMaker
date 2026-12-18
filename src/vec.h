// vec.h - vectors, small maths, hashes and deterministic random numbers.

#define PI 3.14159265358979f

// ------------------------------------------------------------------------------------------------------------------
// vectors
typedef struct { float x, y, z; } V3;

static inline V3 V(float x, float y, float z) { V3 r = {x, y, z}; return r; }
static inline V3 add(V3 a, V3 b) { return V(a.x + b.x, a.y + b.y, a.z + b.z); }
static inline V3 sub(V3 a, V3 b) { return V(a.x - b.x, a.y - b.y, a.z - b.z); }
static inline V3 mul(V3 a, float s) { return V(a.x * s, a.y * s, a.z * s); }
static inline V3 vm(V3 a, V3 b) { return V(a.x * b.x, a.y * b.y, a.z * b.z); }      // component-wise product
static inline float dot(V3 a, V3 b) { return a.x * b.x + a.y * b.y + a.z * b.z; }
static inline V3 cross(V3 a, V3 b) { return V(a.y * b.z - a.z * b.y, a.z * b.x - a.x * b.z, a.x * b.y - a.y * b.x); }
static inline float len(V3 a) { return sqrtf(dot(a, a)); }
static inline V3 mix3(V3 a, V3 b, float t) { return add(a, mul(sub(b, a), t)); }
static inline V3 refl(V3 d, V3 n) { return sub(d, mul(n, 2.0f * dot(d, n))); }
static inline float lum(V3 c) { return 0.2126f * c.x + 0.7152f * c.y + 0.0722f * c.z; }

static inline V3 nrm(V3 a) {                // a zero vector normalises to +z rather than to NaN
    float l = len(a);
    return l > 1e-20f ? mul(a, 1.0f / l) : V(0, 0, 1);
}

// an orthonormal tangent frame (t, b) around the unit normal n, without branches near the poles
// (Duff et al. 2017, "Building an orthonormal basis, revisited")
static inline void basis(V3 n, V3 *t, V3 *b) {
    float s = n.z >= 0 ? 1.0f : -1.0f;
    float a = -1.0f / (s + n.z);
    float bb = n.x * n.y * a;
    *t = V(1 + s * n.x * n.x * a, s * bb, -s * n.x);
    *b = V(bb, s + n.y * n.y * a, -n.y);
}

// ------------------------------------------------------------------------------------------------------------------
// scalars
static inline float maxf(float a, float b) { return a > b ? a : b; }
static inline float minf(float a, float b) { return a < b ? a : b; }
static inline float clampf(float x, float a, float b) { return x < a ? a : (x > b ? b : x); }
static inline int clampi(int x, int lo, int hi) { return x < lo ? lo : (x > hi ? hi : x); }
static inline int wrapi(int x, int n) { return ((x % n) + n) % n; }         // x mod n, never negative

static inline float smooth01(float t) {     // smoothstep on [0, 1]
    t = clampf(t, 0, 1);
    return t * t * (3 - 2 * t);
}

static inline float sstep(float a, float b, float x) { return smooth01((x - a) / (b - a)); }   // smoothstep from a to b

// Schlick's Fresnel reflectance at cos(incidence) c
static inline float schlick(float f0, float c) { return f0 + (1 - f0) * powf(1 - c, 5); }

// ------------------------------------------------------------------------------------------------------------------
// hashes and random numbers: deterministic per sample (a sample and its copies must get identical light)
static inline uint32_t hash32(uint32_t x) {      // a 32-bit integer mixer (two multiply-xorshift rounds)
    x ^= x >> 16;
    x *= 0x7feb352dU;
    x ^= x >> 15;
    x *= 0x846ca68bU;
    x ^= x >> 16;
    return x;
}

static inline float hash_unit(uint32_t h) { return (h >> 8) * (1.0f / 16777216.0f); }     // [0, 1), 24 bits

// the key of lattice cell (x, y, z) for a spatial hash (Teschner et al. 2003)
static inline uint32_t cell_key(int x, int y, int z) {
    return (uint32_t)x * 73856093u ^ (uint32_t)y * 19349663u ^ (uint32_t)z * 83492791u;
}

typedef struct { uint32_t s; } Rng;

static inline float rnd(Rng *r) {
    r->s = hash32(r->s + 0x9e3779b9U);
    return hash_unit(r->s);
}

// R2 low-discrepancy pair (the plastic-number sequence), offset per shading point
static inline void r2(int i, float o1, float o2, float *u, float *v) {
    float a = o1 + i * 0.7548776662f;
    float b = o2 + i * 0.5698402910f;
    *u = a - floorf(a);
    *v = b - floorf(b);
}
