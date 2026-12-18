// rharness.c - the roundness test bed: a landscape of compact things from half a viewing distance to 250 (spheres,
// tessellated meshes as an imported model brings them, boxes, a sphere resting on a box, a torus, far mountains) on a
// ground that runs to the horizon.  Renders the colour, the separation and the modelled-depth probe for the meter.
// Usage: rharness <mode> <gamma> <W> <out.bin>
//   mode 0: true stereo (no compression)        mode 1: compression, smooth warp (spheres scaled about the eye)
//   mode 2: compression, every compact thing scaled about the eye (shape-preserving: KH)
//   mode 3: compression + st_round              mode 4: st_round without compression
//   mode 5: as 3, but the world handed over already compressed (st_warp, as a front-end brings it in)
// out.bin: W, H, E, D (4 floats), then rgb (W H 3), sep (W H), depth probe (W H 3), all float32.
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>

void st_camera(int, int, float, float, float, float);
int st_geometry(int, const float *, const float *, const int *, const int *, int, const float *, const int *,
                const int *, const unsigned char *, const float *);
int st_visible_geometry(int, const float *, int, const float *);
void st_materials(int, const float *);
void st_sun(const float *, float, const float *);
void st_sky(const float *);
void st_quality(int, int, int, int, float, float, float);
void st_gi(int, float);
void st_warp(float, float);
void st_warp_cw(float, float);
void st_cw_shapes(int, const float *);
int st_round(const float *);
void st_set_depthbuf(float *);
void st_render_aux(int, int, int, int, float *, float *, float *, long *);

enum { MS = 52, MAXT = 40000, MAXS = 64, MAXO = 64 };
static float TRI[MAXT * 9], TNM[MAXT * 9], TUV[MAXT * 6];
static int TMAT[MAXT], TOBJ[MAXT], NT;
static float SPH[MAXS * 4];
static int SMAT[MAXS], SOBJ[MAXS], NS;
static unsigned char PFL[MAXT + MAXS];
static int NOBJ;

static void tri(const float *a, const float *b, const float *c, const float *na, const float *nb, const float *nc,
                int mat, int obj, int flag) {
    float *t = TRI + NT * 9;
    memcpy(t, a, 12); memcpy(t + 3, b, 12); memcpy(t + 6, c, 12);
    memcpy(TNM + NT * 9, na, 12); memcpy(TNM + NT * 9 + 3, nb, 12); memcpy(TNM + NT * 9 + 6, nc, 12);
    float uv[6] = {a[0] * 0.02f, a[1] * 0.02f, b[0] * 0.02f, b[1] * 0.02f, c[0] * 0.02f, c[1] * 0.02f};
    memcpy(TUV + NT * 6, uv, sizeof uv);
    TMAT[NT] = mat; TOBJ[NT] = obj; PFL[NT] = (unsigned char)flag; NT++;
}
static void flat_tri(const float *a, const float *b, const float *c, int mat, int obj, int flag) {
    float e1[3], e2[3], n[3];
    for (int i = 0; i < 3; i++) { e1[i] = b[i] - a[i]; e2[i] = c[i] - a[i]; }
    n[0] = e1[1] * e2[2] - e1[2] * e2[1]; n[1] = e1[2] * e2[0] - e1[0] * e2[2]; n[2] = e1[0] * e2[1] - e1[1] * e2[0];
    float l = sqrtf(n[0] * n[0] + n[1] * n[1] + n[2] * n[2]);
    for (int i = 0; i < 3; i++) n[i] /= l;
    tri(a, b, c, n, n, n, mat, obj, flag);
}

// a box rotated by ang about the vertical through (cx, cz), standing on the ground (bottom at y = gy)
static void box(float cx, float gy, float cz, float hx, float hy, float hz, float ang, int mat) {
    int obj = NOBJ++;
    float c = cosf(ang), s = sinf(ang), v[8][3];
    for (int k = 0; k < 8; k++) {
        float x = (k & 1 ? hx : -hx), y = (k & 2 ? 0 : -2 * hy), z = (k & 4 ? hz : -hz);
        v[k][0] = cx + c * x + s * z; v[k][1] = gy + y; v[k][2] = cz - s * x + c * z;
    }
    int f[6][4] = {{0, 1, 3, 2}, {4, 6, 7, 5}, {0, 4, 5, 1}, {2, 3, 7, 6}, {0, 2, 6, 4}, {1, 5, 7, 3}};
    for (int i = 0; i < 6; i++) {
        flat_tri(v[f[i][0]], v[f[i][1]], v[f[i][2]], mat, obj, 1);
        flat_tri(v[f[i][0]], v[f[i][2]], v[f[i][3]], mat, obj, 1);
    }
}

// a tessellated sphere (an icosahedron subdivided n times, smooth normals): a mesh as an imported model has it
static void ico_tri(const float *a, const float *b, const float *c, int n, float *C, float r, int mat, int obj) {
    if (n == 0) {
        float A[3], B[3], Cc[3];
        for (int i = 0; i < 3; i++) { A[i] = C[i] + r * a[i]; B[i] = C[i] + r * b[i]; Cc[i] = C[i] + r * c[i]; }
        tri(A, B, Cc, a, b, c, mat, obj, 1);
        return;
    }
    float ab[3], bc[3], ca[3];
    for (int i = 0; i < 3; i++) { ab[i] = a[i] + b[i]; bc[i] = b[i] + c[i]; ca[i] = c[i] + a[i]; }
    float la = sqrtf(ab[0] * ab[0] + ab[1] * ab[1] + ab[2] * ab[2]);
    float lb = sqrtf(bc[0] * bc[0] + bc[1] * bc[1] + bc[2] * bc[2]);
    float lc = sqrtf(ca[0] * ca[0] + ca[1] * ca[1] + ca[2] * ca[2]);
    for (int i = 0; i < 3; i++) { ab[i] /= la; bc[i] /= lb; ca[i] /= lc; }
    ico_tri(a, ab, ca, n - 1, C, r, mat, obj); ico_tri(b, bc, ab, n - 1, C, r, mat, obj);
    ico_tri(c, ca, bc, n - 1, C, r, mat, obj); ico_tri(ab, bc, ca, n - 1, C, r, mat, obj);
}
static void icosphere(float x, float y, float z, float r, int mat) {
    int obj = NOBJ++;
    float t = (1 + sqrtf(5)) / 2, v[12][3] = {{-1, t, 0}, {1, t, 0}, {-1, -t, 0}, {1, -t, 0}, {0, -1, t}, {0, 1, t},
        {0, -1, -t}, {0, 1, -t}, {t, 0, -1}, {t, 0, 1}, {-t, 0, -1}, {-t, 0, 1}};
    for (int k = 0; k < 12; k++) { float l = sqrtf(1 + t * t); for (int i = 0; i < 3; i++) v[k][i] /= l; }
    int f[20][3] = {{0, 11, 5}, {0, 5, 1}, {0, 1, 7}, {0, 7, 10}, {0, 10, 11}, {1, 5, 9}, {5, 11, 4}, {11, 10, 2},
        {10, 7, 6}, {7, 1, 8}, {3, 9, 4}, {3, 4, 2}, {3, 2, 6}, {3, 6, 8}, {3, 8, 9}, {4, 9, 5}, {2, 4, 11}, {6, 2, 10},
        {8, 6, 7}, {9, 8, 1}};
    float C[3] = {x, y, z};
    for (int i = 0; i < 20; i++) ico_tri(v[f[i][0]], v[f[i][1]], v[f[i][2]], 3, C, r, mat, obj);
}

static void torus(float x, float y, float z, float R, float r, int mat) {
    int obj = NOBJ++, nu = 48, nv = 24;
    for (int i = 0; i < nu; i++) for (int j = 0; j < nv; j++) {
        float P[4][3], N[4][3];
        for (int k = 0; k < 4; k++) {
            float u = 2 * 3.14159265f * (i + (k & 1)) / nu, v = 2 * 3.14159265f * (j + (k >> 1)) / nv;
            float nx = cosf(u) * cosf(v), ny = sinf(v), nz = sinf(u) * cosf(v);
            // the ring stands upright, facing the viewer at 30 degrees
            float px = (R + r * cosf(v)) * cosf(u), py = r * sinf(v), pz = (R + r * cosf(v)) * sinf(u);
            float c = cosf(1.0f), s = sinf(1.0f);
            P[k][0] = x + px; P[k][1] = y + c * py - s * pz; P[k][2] = z + s * py + c * pz;
            N[k][0] = nx; N[k][1] = c * ny - s * nz; N[k][2] = s * ny + c * nz;
        }
        tri(P[0], P[1], P[3], N[0], N[1], N[3], mat, obj, 1);
        tri(P[0], P[3], P[2], N[0], N[3], N[2], mat, obj, 1);
    }
}

// a mountain: a jagged cone of triangles standing on the ground
static void mountain(float x, float gy, float z, float rad, float hgt, int mat) {
    int obj = NOBJ++, n = 40;
    float top[3] = {x, gy - hgt, z};
    for (int i = 0; i < n; i++) {
        float a0 = 2 * 3.14159265f * i / n, a1 = 2 * 3.14159265f * (i + 1) / n;
        float r0 = rad * (0.8f + 0.2f * sinf(5 * a0)), r1 = rad * (0.8f + 0.2f * sinf(5 * a1));
        float p0[3] = {x + r0 * cosf(a0), gy, z + r0 * sinf(a0)}, p1[3] = {x + r1 * cosf(a1), gy, z + r1 * sinf(a1)};
        float mid0[3] = {x + 0.5f * r0 * cosf(a0), gy - 0.55f * hgt * (1 + 0.15f * sinf(3 * a0)),
                         z + 0.5f * r0 * sinf(a0)};
        float mid1[3] = {x + 0.5f * r1 * cosf(a1), gy - 0.55f * hgt * (1 + 0.15f * sinf(3 * a1)),
                         z + 0.5f * r1 * sinf(a1)};
        flat_tri(p0, mid1, mid0, mat, obj, 1); flat_tri(p0, p1, mid1, mat, obj, 1);
        flat_tri(mid0, mid1, top, mat, obj, 1);
    }
}

static void sphere(float x, float y, float z, float r, int mat) {
    SPH[NS * 4] = x; SPH[NS * 4 + 1] = y; SPH[NS * 4 + 2] = z; SPH[NS * 4 + 3] = r;
    SMAT[NS] = mat; SOBJ[NS] = NOBJ++; NS++;
}

int main(int argc, char **argv) {
    int mode = argc > 1 ? atoi(argv[1]) : 3;
    float gam = argc > 2 ? (float)atof(argv[2]) : 0.45f;
    int W = argc > 3 ? atoi(argv[3]) : 640, H = W * 9 / 16;
    float E = W / 7.0f, D = 12 * E;
    st_camera(W, H, E, D, W / 2.0f, H * 0.35f);
    float eyeh = 0.6f * D;
    float A_ = E / D, YH_ = H * 0.35f;                                 // the ground lies this far below the eye

    // the ground, tessellated as an imported terrain is (rows geometric in depth), clipped to its repeat
    float gy = eyeh;
    NOBJ = 1;
    for (int i = 0; i < 72; i++) for (int j = 0; j < 8; j++) {
        float z0 = 0.15f * D * powf(1.18f, (float)i), z1 = z0 * 1.18f;
        float u0 = -1 + 0.25f * j, u1 = u0 + 0.25f, ex0 = A_ * (D + z0), ex1 = A_ * (D + z1);
        float a[3] = {u0 * ex0, gy, z0}, b[3] = {u1 * ex0, gy, z0};
        float c[3] = {u0 * ex1, gy, z1}, d[3] = {u1 * ex1, gy, z1};
        flat_tri(a, c, b, 0, 0, 17); flat_tri(b, c, d, 0, 0, 17);
    }

    // things at every distance, each in its own band of the picture and about the same size there (so the meter sees
    // every one whole; far things above the horizon, near ones below): (kind, depth in D, x in picture widths), the
    // band is the place in the list.  kind 0 sphere, 1 tessellated sphere, 2 box, 3 torus, 4 box with a sphere resting
    // on it, 5 mountain range (stands on the ground)
    float th[14][3] = {{0, 300, -0.3f}, {1, 180, 0.15f}, {0, 100, -0.1f}, {2, 60, 0.3f}, {1, 35, -0.2f}, {0, 20, 0},
                       {4, 12, 0.25f}, {0, 8, -0.35f}, {1, 5, 0.1f}, {3, 3.5f, -0.25f}, {0, 2.5f, 0.3f},
                       {2, 1.5f, -0.1f}, {1, 0.8f, 0.2f}, {0, 0.5f, -0.3f}};
    float band = 0.9f * H / 14, rp = 0.4f * band;
    for (int i = 0; i < 14; i++) {
        int kind = (int)th[i][0];
        float z = th[i][1] * D, k = (D + z) / D, yc = (0.04f * H + band * (i + 0.5f) - YH_) * k, x = th[i][2] * W * k;
        float r = rp * k;
        if (kind == 0) sphere(x, yc, z, r, 1 + i % 3);
        if (kind == 1) icosphere(x, yc, z, r, 2);
        if (kind == 2) box(x, yc + 0.7f * r, z, 0.7f * r, 0.7f * r, 0.7f * r, 0.6f, 3);
        if (kind == 3) torus(x, yc, z, 0.7f * r, 0.3f * r, 1);
        if (kind == 4) {
            box(x, yc + r, z, 0.6f * r, 0.5f * r, 0.6f * r, 0.6f, 3);
            sphere(x, yc - 0.45f * r, z, 0.55f * r, 1);
        }
    }
    { float z = 400 * D, k = (D + z) / D; mountain(-0.2f * W * k, gy, z, 0.25f * W * k, 0.06f * W * k, 3); }

    if (mode == 5) {                                        // compress the world the way a front-end does
        float ez = -D, dn = 1.4f * D;
        for (int p = 0; p < NT; p++) for (int q = 0; q < 3; q++) {
            float *P = TRI + p * 9 + q * 3, *N = TNM + p * 9 + q * 3, dd = P[2] - ez;
            float k = dn * powf(fmaxf(dd, 1e-3f) / dn, gam) / dd;
            float qx = P[0] / dd, qy = P[1] / dd, dq = qx * N[0] + qy * N[1] + N[2];
            N[2] -= (gam - 1) / gam * dq;                      // the normal through the warp (n2w)
            float nl = sqrtf(N[0] * N[0] + N[1] * N[1] + N[2] * N[2]);
            for (int a = 0; a < 3; a++) N[a] /= nl;
            P[0] *= k; P[1] *= k; P[2] = ez + dd * k;
        }
        for (int j = 0; j < NS; j++) {
            float *S = SPH + j * 4, dd = S[2] - ez, k = dn * powf(dd / dn, gam) / dd;
            S[0] *= k; S[1] *= k; S[2] = ez + dd * k; S[3] *= k;
        }
    }
    int nodes = st_geometry(NT, TRI, TNM, TMAT, TOBJ, NS, SPH, SMAT, SOBJ, PFL, TUV);

    // materials: textured stone everywhere, so the eyes have detail to match on every surface
    float mat[4 * MS]; memset(mat, 0, sizeof mat);
    float alb[4][3] = {{0.55f, 0.5f, 0.42f}, {0.8f, 0.35f, 0.2f}, {0.3f, 0.55f, 0.8f}, {0.6f, 0.62f, 0.55f}};
    for (int i = 0; i < 4; i++) {
        float *m = mat + i * MS;
        m[0] = alb[i][0]; m[1] = alb[i][1]; m[2] = alb[i][2]; m[3] = 0.7f; m[5] = 0.04f; m[7] = 1.5f;
        m[14] = 2; m[15] = i == 0 ? 30 : 6; m[16] = 0.3f; m[17] = 0.3f; m[18] = 0.28f; m[19] = 0.5f; m[26] = 1;
    }
    st_materials(4, mat);
    float sd[3] = {-0.4f, -0.7f, 0.6f}, sc[3] = {3, 2.8f, 2.5f};
    st_sun(sd, 0.0093f, sc);
    float sky[64]; memset(sky, 0, sizeof sky);
    sky[0] = 0.25f; sky[1] = 0.4f; sky[2] = 0.8f; sky[3] = 0.7f; sky[4] = 0.8f; sky[5] = 0.95f;
    sky[6] = 0.3f; sky[7] = 0.28f; sky[8] = 0.25f; sky[12] = 0.05f; sky[15] = 3; sky[16] = 4;
    st_sky(sky);
    st_quality(4, 4, 2, 1, 0.06f, 1e9f, 0.75f);
    st_gi(1, 6.0f);

    // the visible world
    float dn = 1.4f * D;                                    // the nearest thing keeps its place
    if (mode == 1 || mode == 2) {
        st_warp_cw(gam, dn);
        static float vt[MAXT * 9], vs[MAXS * 4], kh[MAXT + MAXS];
        float ez = -D;
        // per object: its centre depth (for the scale about the eye)
        static float oz[MAXO]; static int on[MAXO];
        memset(oz, 0, sizeof oz); memset(on, 0, sizeof on);
        for (int p = 0; p < NT; p++) for (int q = 0; q < 3; q++) {
            oz[TOBJ[p]] += TRI[p * 9 + q * 3 + 2] - ez;
            on[TOBJ[p]]++;
        }
        for (int j = 0; j < NS; j++) { oz[SOBJ[j]] += SPH[j * 4 + 2] - ez; on[SOBJ[j]]++; }
        for (int p = 0; p < NT; p++) {
            int o = TOBJ[p];
            float dc = oz[o] / on[o], kc = dn * powf(dc / dn, gam) / dc;
            int shape = mode == 2 && o != 0;
            kh[p] = shape ? kc : 0;
            for (int q = 0; q < 3; q++) {
                const float *P = TRI + p * 9 + q * 3;
                float dd = P[2] - ez, k = shape ? kc : dn * powf(fmaxf(dd, 1e-3f) / dn, gam) / dd;
                vt[p * 9 + q * 3] = P[0] * k; vt[p * 9 + q * 3 + 1] = P[1] * k; vt[p * 9 + q * 3 + 2] = ez + dd * k;
            }
        }
        for (int j = 0; j < NS; j++) {                       // a sphere can only be scaled about the eye
            float dc = SPH[j * 4 + 2] - ez, kc = dn * powf(dc / dn, gam) / dc;
            vs[j * 4] = SPH[j * 4] * kc; vs[j * 4 + 1] = SPH[j * 4 + 1] * kc; vs[j * 4 + 2] = ez + dc * kc;
            vs[j * 4 + 3] = SPH[j * 4 + 3] * kc;
            kh[NT + j] = kc;
        }
        st_visible_geometry(NT, vt, NS, vs);
        st_cw_shapes(NT + NS, kh);
    } else if (mode >= 3) {
        if (mode == 3) st_warp_cw(gam, dn);
        if (mode == 5) st_warp(gam, dn);
        float rp[16] = {1};
        nodes = st_round(rp);
    }

    size_t np = (size_t)W * H;
    float *rgb = calloc(np * 3, 4), *sep = calloc(np, 4), *dep = calloc(np * 3, 4);
    st_set_depthbuf(dep);
    long st[4];
    if (mode == 0) st_round(0);                              // true stereo: st_round (on by default) off
    st_render_aux(0, H, 2, 2, rgb, sep, 0, st);
    fprintf(stderr, "mode %d gamma %.2f W %d: %d triangles, %d spheres, %d objects, nodes %d, shaded %ld reused %ld\n",
            mode, gam, W, NT, NS, NOBJ, nodes, st[0], st[1]);
    FILE *f = fopen(argc > 4 ? argv[4] : "r.bin", "wb");
    float hdr[4] = {(float)W, (float)H, E, D};
    fwrite(hdr, 4, 4, f); fwrite(rgb, 4, np * 3, f); fwrite(sep, 4, np, f); fwrite(dep, 4, np * 3, f);
    fclose(f);
    return 0;
}
