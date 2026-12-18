// mharness.c - material and world scenes the basic harness misses: procedural textures, alpha and sheer cut-outs,
// drift, per-copy tints, depth warp, mirrors, glass shadows.  Usage: mharness <scene 0..10> <out.bin>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <stdint.h>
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
void st_lights(int, const float *);
void st_water(int, float, const float *);
void st_fog_params(const float *);
void st_fog_grid(int, int, int, float, float);
void st_volumes(int, const float *);
void st_dapple(const float *);
void st_env(int, int, const unsigned char *, float, float, int, float, float);
void st_perlin2(long, const double *, const double *, long long, int, int, double *);
void st_perlin3(long, const double *, const double *, const double *, long long, int, int, int, double *);
void st_probe(int, const float *, int, int, float, float, float, float, float, float *);
void st_caustics(int, float, float, int);
void st_implicits(int, const float *, int, const float *, const int *);
int st_texture_add(int, int, const unsigned char *);
void st_warp(float, float);
void st_warp_cw(float, float);
void st_round_auto(int);
void st_set_optics(int, float);
void st_set_percopy(int);
void st_aa(int);
void st_set_presence(int, const uint64_t *, const unsigned char *);
void st_set_tint(int, const float *);
void st_render_aux(int, int, int, int, float *, float *, float *, long *);
void st_denoise_twin(int, int, int, int, float *, const float *, const float *, int, float, float, float, float, float,
                     const float *, int, int);
int st_trace_ray(const float *, const float *, float, int, int, float *);
int st_texture_add2(int, int, const unsigned char *, int);
void st_tangents(const float *, const float *);
void st_set_drift(int, const int *, int, const float *);
void st_cw_shapes(int, const float *);
void st_optics_warp(int);

enum { W = 160, H = 96, MS = 52, MAXT = 64 };
static float TRI[MAXT * 9], TNM[MAXT * 9], TUV[MAXT * 6];
static int TMAT[MAXT], TOBJ[MAXT], NT;
static unsigned char PFL[MAXT + 8];

static void tri(const float *a, const float *b, const float *c, int mat, int obj, int flag) {
    float *t = TRI + NT * 9;
    memcpy(t, a, 12); memcpy(t + 3, b, 12); memcpy(t + 6, c, 12);
    float e1[3], e2[3], n[3];
    for (int i = 0; i < 3; i++) { e1[i] = b[i] - a[i]; e2[i] = c[i] - a[i]; }
    n[0] = e1[1] * e2[2] - e1[2] * e2[1]; n[1] = e1[2] * e2[0] - e1[0] * e2[2]; n[2] = e1[0] * e2[1] - e1[1] * e2[0];
    float l = sqrtf(n[0] * n[0] + n[1] * n[1] + n[2] * n[2]);
    for (int k = 0; k < 3; k++) for (int i = 0; i < 3; i++) TNM[NT * 9 + k * 3 + i] = n[i] / l;
    float uv[6] = {0, 0, 4, 0, 0, 4}; memcpy(TUV + NT * 6, uv, sizeof uv);
    TMAT[NT] = mat; TOBJ[NT] = obj; PFL[NT] = (unsigned char)flag; NT++;
}
// an axis-aligned box: 12 triangles, outward winding chosen so normals face out
static void box(float x0, float y0, float z0, float x1, float y1, float z1, int mat, int obj) {
    float v[8][3] = {{x0, y0, z0}, {x1, y0, z0}, {x1, y1, z0}, {x0, y1, z0}, {x0, y0, z1}, {x1, y0, z1}, {x1, y1, z1}, {x0, y1, z1}};
    int f[6][4] = {{0, 3, 2, 1}, {4, 5, 6, 7}, {0, 1, 5, 4}, {3, 7, 6, 2}, {0, 4, 7, 3}, {1, 2, 6, 5}};
    for (int i = 0; i < 6; i++) { tri(v[f[i][0]], v[f[i][1]], v[f[i][2]], mat, obj, 1); tri(v[f[i][0]], v[f[i][2]], v[f[i][3]], mat, obj, 1); }
}

int main(int argc, char **argv) {
    int scene = argc > 1 ? atoi(argv[1]) : 0;
    float E = W / 7.0f, D = 12 * E;
    st_camera(W, H, E, D, W / 2.0f, H * 0.35f);

    // the world: a ground plane (clipped to its repeat), a box, three spheres
    float g = 4000, gy = 40;
    float a[3] = {-g, gy, 50}, b[3] = {g, gy, 50}, c[3] = {-g, gy, g}, d[3] = {g, gy, g};
    tri(a, c, b, 0, 0, 17); tri(b, c, d, 0, 0, 17);
    box(-60, 0, 200, -20, gy, 260, 2, 2);
    if (scene >= 7) {
        int bf = scene == 7 ? 1 | 8 : (scene == 8 ? 1 | 32 : 1);
        for (int i = 2; i < 14; i++) PFL[i] = (unsigned char)bf;
        float q0[3] = {10, -20, 150}, q1[3] = {50, -20, 150}, q2[3] = {50, 30, 170}, q3[3] = {10, 30, 170};
        tri(q0, q1, q2, 5, 5, 1 | 8); tri(q0, q2, q3, 5, 5, 1 | 8);
        float p0[3] = {-50, -30, 120}, p1[3] = {-10, -30, 120}, p2[3] = {-10, 20, 140}, p3[3] = {-50, 20, 140};
        tri(p0, p1, p2, 6, 6, 1 | 8); tri(p0, p2, p3, 6, 6, 1 | 8);
    }
    float sph[12] = {0, 10, 300, 30, 45, 20, 240, 20, 20, 25, 180, 12};
    int smat[3] = {1, 3, 4}, sobj[3] = {1, 3, 4};
    PFL[NT] = 1; PFL[NT + 1] = 1; PFL[NT + 2] = 1;
    if (scene == 2) PFL[NT + 1] = 3;
    if (scene == 9 || scene == 8) PFL[NT + 1] = 2;                                  // the glass sphere refracts
    if (scene == 4) PFL[NT + 2] = 1 | 64;                             // the small sphere bounds an implicit fractal
    int nodes = st_geometry(NT, TRI, TNM, TMAT, TOBJ, 3, sph, smat, sobj, PFL, TUV);

    // materials: 0 ground (procedural stone), 1 red plastic, 2 box (textured), 3 glass or metal, 4 implicit / gold
    float mat[7 * MS]; memset(mat, 0, sizeof mat);
    for (int i = 0; i < 7; i++) { float *m = mat + i * MS; m[3] = 0.5f; m[5] = 0.04f; m[7] = 1.5f; }
    float *m0 = mat, *m1 = mat + MS, *m2 = mat + 2 * MS, *m3 = mat + 3 * MS, *m4 = mat + 4 * MS;
    m0[0] = 0.55f; m0[1] = 0.5f; m0[2] = 0.42f; m0[3] = 0.8f; m0[14] = 2; m0[15] = 30; m0[16] = 0.3f; m0[17] = 0.3f; m0[18] = 0.28f;
    m0[19] = 0.5f; m0[26] = 1; m0[37] = 0.4f; m0[38] = 6; m0[21] = 4; m0[22] = 0.3f; m0[23] = 0.2f; m0[24] = 0.35f; m0[25] = 0.1f;
    m1[0] = 0.8f; m1[1] = 0.2f; m1[2] = 0.1f; m1[3] = 0.3f;
    m2[0] = 0.7f; m2[1] = 0.7f; m2[2] = 0.7f; m2[31] = 1; m2[20] = 0.3f;
    m3[0] = 0.9f; m3[1] = 0.9f; m3[2] = 0.9f; m3[3] = 0.05f; m3[4] = 1; m3[5] = 0.9f;
    m4[0] = 0.9f; m4[1] = 0.7f; m4[2] = 0.3f; m4[3] = 0.25f; m4[4] = 1; m4[5] = 0.8f;
    if (scene == 2) {                                                  // glass with dispersion, thin film, glitter
        m3[6] = 1; m3[3] = 0; m3[4] = 0; m3[8] = 0.002f; m3[9] = 0.001f; m3[10] = 0.0005f; m3[45] = 0.04f;
        m1[42] = 400; m1[43] = 0.6f; m1[44] = 4; m1[46] = 0.2f;
        m4[11] = 2; m4[12] = 1.5f; m4[13] = 0.5f;
        m2[6] = 1; m2[3] = 0; m2[31] = 0; m2[8] = 0.001f;              // the box is glass too: caustics come from triangles
    }
    if (scene == 1) { m2[39] = 0.7f; m2[40] = 0.2f; }                   // the box is a rippled mirror
    if (scene == 5) { m1[47] = 0.4f; }                                 // sheer fabric (open share)
    float *m5 = mat + 5 * MS, *m6 = mat + 6 * MS;
    m5[0] = 0.9f; m5[1] = 0.85f; m5[2] = 0.8f; m6[0] = 0.5f; m6[1] = 0.6f; m6[2] = 0.7f;
    if (scene == 7) {
        m0[14] = 5; m0[27] = 4; m0[28] = 10; m0[30] = 0.08f; m0[15] = 20;
        m2[31] = 1; m2[36] = 0.5f; m2[32] = 2; m2[33] = 1; m2[34] = 3; m2[35] = 3; m2[11] = 0.2f; m2[12] = 0.2f; m2[13] = 0.2f;
        m2[21] = 8; m2[22] = 0.5f; m2[23] = 0.1f; m2[24] = 0.4f; m2[25] = 0.1f; m2[14] = 5; m2[28] = 10; m2[30] = 0.08f; m2[15] = 6; m2[19] = 0.6f; m2[37] = 0.5f; m2[27] = 3;
        m1[14] = 1; m1[15] = 10; m1[19] = 0.4f; m1[26] = 1.5f; m1[16] = 0.2f; m1[17] = 0.1f; m1[18] = 0.1f;
        m3[14] = 3; m3[4] = 0; m3[15] = 8; m3[16] = 0.4f; m3[17] = 0.3f; m3[18] = 0.2f; m3[19] = 0.3f;
        m4[14] = 4; m4[4] = 0; m4[15] = 5; m4[37] = 0.3f;
        m5[47] = 0.6f; m5[31] = 1; m6[48] = 1;
    }
    if (scene == 8) {
        m3[6] = 1; m3[3] = 0; m3[4] = 0; m3[16] = 0.5f; m3[17] = 0.8f; m3[18] = 0.6f;
        m2[14] = 2; m2[15] = 12; m5[47] = 0.5f; m5[31] = 1; m6[48] = 1; m6[31] = 1;
    }
    if (scene == 9) {
        m2[6] = 3; m2[39] = 0.8f; m2[40] = 0.3f; m2[16] = 0.9f; m2[17] = 0.8f; m2[18] = 0.7f;
        m3[6] = 1; m3[3] = 0; m3[4] = 0; m3[16] = 0.5f; m3[17] = 0.8f; m3[18] = 0.6f;
        m4[37] = 0.4f; m4[4] = 0; m0[27] = 3;
    }
    if (scene == 10) { m1[4] = 1; m1[3] = 0.1f; m0[37] = 0.5f; m0[27] = 4; m2[14] = 1; }
    st_materials(7, mat);

    unsigned char tex[16 * 16 * 4];
    for (int i = 0; i < 256; i++) { int on = ((i & 15) / 4 + (i / 64)) & 1; tex[i * 4] = on ? 220 : 40; tex[i * 4 + 1] = 120; tex[i * 4 + 2] = on ? 40 : 200; tex[i * 4 + 3] = 255; }
    if (scene >= 7) for (int i = 0; i < 256; i++) tex[i * 4 + 3] = (unsigned char)(((i & 15) * 17 + (i / 16) * 9) & 255);
    st_texture_add(16, 16, tex);
    if (scene >= 7) {
        unsigned char nm[16 * 16 * 4], mr[16 * 16 * 4];
        for (int i = 0; i < 256; i++) {
            nm[i * 4] = (unsigned char)(128 + 60 * sinf(i * 0.7f)); nm[i * 4 + 1] = (unsigned char)(128 + 50 * cosf(i * 0.3f));
            nm[i * 4 + 2] = 230; nm[i * 4 + 3] = 255;
            mr[i * 4] = 0; mr[i * 4 + 1] = (unsigned char)(i * 3); mr[i * 4 + 2] = (unsigned char)(255 - i); mr[i * 4 + 3] = 255;
        }
        st_texture_add2(16, 16, nm, 1); st_texture_add(16, 16, mr);
        float tan[MAXT * 9], sg[MAXT];
        for (int t = 0; t < NT; t++) {
            float *e = TRI + t * 9 + 3; float l = sqrtf(e[0] * e[0] + e[1] * e[1] + e[2] * e[2]) + 1e-9f;
            for (int k = 0; k < 3; k++) for (int i = 0; i < 3; i++) tan[t * 9 + k * 3 + i] = e[i] / l;
            sg[t] = (t & 1) ? -1 : 1;
        }
        st_tangents(tan, sg);
    }

    float sd[3] = {-0.4f, -0.7f, 0.6f}, sc[3] = {3, 2.8f, 2.5f};
    st_sun(sd, 0.0093f, sc);
    float sky[64]; memset(sky, 0, sizeof sky);
    sky[0] = 0.25f; sky[1] = 0.4f; sky[2] = 0.8f; sky[3] = 0.7f; sky[4] = 0.8f; sky[5] = 0.95f;
    sky[6] = 0.3f; sky[7] = 0.28f; sky[8] = 0.25f; sky[12] = 0.05f; sky[15] = 3; sky[16] = 4;
    if (scene == 1 || scene == 6) {                                    // clouds and a cloud deck
        sky[20] = 0.5f; sky[21] = 1; sky[22] = 2.5f; sky[23] = 0.3f; sky[25] = 1; sky[27] = 7; sky[28] = 2; sky[47] = scene == 1 ? 1 : 3;
        sky[48] = 1; sky[49] = 4; sky[61] = 1; sky[62] = 1;
    }
    st_sky(sky);
    st_quality(4, 4, 2, 1, 0.06f, 1e9f, 0.75f);
    st_gi(scene == 2 ? 2 : 1, 6.0f);

    if (scene == 1 || scene == 6 || scene == 7) {                                    // water with ripples and a floating layer
        float wp[48]; memset(wp, 0, sizeof wp);
        wp[0] = 0.08f; wp[1] = 0.05f; wp[2] = 30; wp[3] = 4; wp[4] = 1; wp[5] = 0.02f; wp[6] = 0.9f; wp[7] = 0.95f; wp[8] = 1;
        wp[9] = 0.05f; wp[10] = 0.08f; wp[11] = 0.07f; wp[12] = 0.5f; wp[13] = 0.3f; wp[14] = 0.02f;
        wp[17] = 0.3f; wp[18] = 6; wp[19] = 0.2f; wp[20] = 0.4f; wp[21] = 0.15f; wp[22] = scene == 1 ? 0 : (scene == 7 ? 1 : 2); wp[23] = 0.5f; wp[24] = 40;
        wp[25] = 3; wp[26] = 2; wp[27] = 2; wp[29] = 0.3f; wp[30] = 0.5f; wp[31] = 0.2f; wp[32] = 0.9f; wp[33] = 0.9f; wp[34] = 0.9f; wp[35] = 0.4f; wp[36] = 0.3f;
        st_water(1, 30, wp);
    }
    if (scene == 2) {                                                  // two sphere lights, caustics from the glass
        float l[16] = {-30, -10, 230, 4, 40, 30, 20, 400, 40, 0, 320, 3, 10, 20, 40, 300};
        st_lights(2, l);
        st_caustics(1, 2.5f, 150, 1);
    }
    if (scene == 3) {                                                  // height fog, a fog grid, volumes, dapple
        float fp[32]; memset(fp, 0, sizeof fp);
        fp[0] = 0.004f; fp[1] = 20; fp[2] = 0.0008f; fp[3] = 60; fp[4] = 3; fp[5] = 0.4f; fp[6] = 0.5f; fp[7] = 0.6f; fp[8] = 0.5f;
        fp[9] = 1; fp[10] = 0.9f; fp[11] = 0.2f; fp[14] = 80; fp[15] = 0.2f; fp[16] = 0.15f; fp[17] = 0.1f; fp[18] = 0.5f;
        fp[20] = 1; fp[21] = 2; fp[22] = 400; fp[23] = 1;
        st_fog_params(fp);
        float vp[48]; memset(vp, 0, sizeof vp);
        vp[0] = 0; vp[1] = 30; vp[2] = 20; vp[3] = 280; vp[4] = 40; vp[5] = 20; vp[6] = 30; vp[7] = 0.02f; vp[8] = 0.6f; vp[10] = 0.5f;
        vp[11] = 0.9f; vp[12] = 0.9f; vp[13] = 0.9f; vp[17] = 2; vp[19] = 10;
        float *v2 = vp + 24; v2[0] = 1; v2[1] = -40; v2[2] = 30; v2[3] = 350; v2[4] = 50; v2[5] = 10; v2[6] = 40; v2[7] = 0.01f;
        v2[9] = 3; v2[10] = 0.3f; v2[11] = 0.5f; v2[12] = 0.7f; v2[13] = 1; v2[14] = 0.5f; v2[15] = 0.2f; v2[16] = 0.6f; v2[19] = 15;
        st_volumes(2, vp);
        st_fog_grid(16, H / 2, 12, 0.5f, E * 0.9f);
        float dp[8] = {0.4f, 2, 0.15f, 0.6f, 3, 0.3f, 1, 0};
        st_dapple(dp);
        unsigned char env[16 * 8 * 4];                                 // a tiny HDRI panorama (RGBE)
        for (int i = 0; i < 16 * 8; i++) { env[i * 4] = 100 + i; env[i * 4 + 1] = 120; env[i * 4 + 2] = 200 - i; env[i * 4 + 3] = 128 + (i % 5 == 0); }
        st_env(16, 8, env, 0.3f, 1, 1, 0.25f, 3000);
    }
    if (scene == 4) {                                                  // an implicit Mandelbox carved with relief
        float obj[16] = {0, 0.8f, 0.15f, 1, 0.8f, 0.6f, 0.4f, 0.3f, 0.2f, 1.5f};
        float prog[3 * 16]; memset(prog, 0, sizeof prog);
        prog[0] = 40; prog[1] = 1; prog[3] = 0.1f; prog[7] = 0.1f; prog[11] = 0.1f;        // xform: scale 1/10 about centre
        prog[12] = 20; prog[13] = 25; prog[14] = 180; prog[15] = 0.1f;
        prog[16] = 60; prog[17] = 2; prog[19] = 0.03f; prog[20] = 0.4f; prog[21] = 2; prog[22] = 2;   // relief: cells
        prog[32] = 81; prog[35] = -1.8f; prog[36] = 0.25f; prog[37] = 1; prog[38] = 6;           // mandelbox
        int sphi[3] = {-1, -1, 0};
        st_implicits(1, obj, 3, prog, sphi);
    }
    if (scene == 5) {                                                  // depth warp in two worlds, presence and tints
        st_warp_cw(0.6f, 0);
        float vt[MAXT * 9];
        for (int i = 0; i < NT * 9; i += 3) { float k = 0.8f; vt[i] = TRI[i] * k; vt[i + 1] = TRI[i + 1]; vt[i + 2] = TRI[i + 2] * k; }
        st_visible_geometry(NT, vt, 0, 0);
        uint64_t pres[5] = {~0ull, ~0ull, 0x5555555555555555ull, ~0ull, ~0ull}; unsigned char vary[5] = {0, 0, 1, 0, 0};
        st_set_presence(5, pres, vary);
        static float tint[5 * 64 * 6];
        for (int i = 0; i < 5 * 64 * 6; i++) tint[i] = 0.8f + 0.2f * ((i * 7) % 5) / 4.0f;
        st_set_tint(5, tint);
    }
    if (scene == 6) { st_set_optics(1, 1); st_aa(2); }
    if (scene == 8) {
        uint64_t pres[7] = {~0ull, ~0ull, 0x3333333333333333ull, ~0ull, ~0ull, ~0ull, ~0ull};
        unsigned char vary[7] = {0, 0, 3, 0, 0, 0, 0};
        st_set_presence(7, pres, vary);
        static float tint[7 * 64 * 6];
        for (int i = 0; i < 7 * 64 * 6; i++) tint[i] = 0.7f + 0.3f * ((i * 7) % 5) / 4.0f;
        st_set_tint(7, tint);
        enum { DL = 8 + 160 * 9 };
        static float lut[2 * DL]; int md[7] = {0, -1, 1, -1, -1, -1, -1};
        for (int d = 0; d < 2; d++) {
            float *L = lut + d * DL;
            L[0] = 20; L[1] = 0.5f; L[2] = 0.9f; L[3] = 0.1f; L[4] = 20; L[5] = d ? 0 : 50; L[6] = d ? 0 : 1; L[7] = 0.1f;
            for (int i = 0; i < 160; i++) {
                float u = i / 159.0f, *o = L + 8 + i * 9;
                o[0] = 0.8f + 0.2f * u; o[1] = 0.9f; o[2] = 1 - 0.2f * u; o[3] = 1 + u; o[4] = 0.5f + 0.5f * u;
                o[5] = d ? 0.3f * u : -0.5f + u; o[6] = 0.95f; o[7] = 0.95f; o[8] = 1;
            }
        }
        st_set_drift(7, md, 2, lut);
    }
    if (scene == 9) { st_warp(0.6f, 0); st_set_optics(2, 1); }
    if (scene == 10) {
        st_warp_cw(0.7f, 0);
        float vt[MAXT * 9];
        for (int i = 0; i < NT * 9; i += 3) { float k = 0.85f; vt[i] = TRI[i] * k; vt[i + 1] = TRI[i + 1]; vt[i + 2] = TRI[i + 2] * k; }
        float vs[12]; for (int i = 0; i < 12; i++) vs[i] = sph[i] * (i % 4 == 3 ? 0.8f : (i % 4 == 2 ? 0.85f : 1));
        st_visible_geometry(NT, vt, 3, vs);
        float kh[5] = {0, 0.9f, 0, 0, 0}; st_cw_shapes(5, kh);
        st_set_optics(1, 1); st_optics_warp(1);
    }

    float *rgb = calloc(W * H * 3, 4), *sep = calloc(W * H, 4), *aux = calloc(W * H * 9, 4); long st[4];
#ifndef ROUND_DEFAULT
    st_round_auto(0);               // pinned as rendered before st_round was on by default (-DROUND_DEFAULT: left on)
#endif
    st_render_aux(0, H, 2, 2, rgb, sep, aux, st);
    if (scene == 6) st_denoise_twin(W, H, 0, H, rgb, sep, aux, 3, 4, 32, 1, W / 2.0f, 0.75f, 0, 0, 0);

    float ray[5], o[3] = {0, 0, -D}, dir[3] = {0.01f, 0.05f, 1};
    int hit = st_trace_ray(o, dir, 1e30f, 0, 0, ray);

    double tools[64 + 16] = {0};                                       // the Python-side tools: noise and the probe
    if (scene == 0) {
        double X[16], Y[16], Z[16];
        for (int i = 0; i < 16; i++) { X[i] = i * 0.37; Y[i] = i * 0.21 - 1; Z[i] = i * 0.13; }
        st_perlin2(16, X, Y, 7, 0, 0, tools); st_perlin3(16, X, Y, Z, 7, 4, 0, 0, tools + 16);
        float pr[4 * 4 * 2]; st_probe(2, TRI, 4, 4, 40, 30, D, 20, 10, pr);
        for (int i = 0; i < 32; i++) tools[32 + i] = pr[i];
    }
    double s = 0; int bad = 0;
    for (int i = 0; i < W * H * 3; i++) { s += rgb[i]; bad += !isfinite(rgb[i]); }
    fprintf(stderr, "scene %d nodes %d shaded %ld reused %ld miss %ld cached %ld mean %.6f nonfinite %d ray %d\n",
            scene, nodes, st[0], st[1], st[2], st[3], s / (W * H * 3), bad, hit);
    FILE *f = fopen(argc > 2 ? argv[2] : "out.bin", "wb");
    fwrite(rgb, 4, W * H * 3, f); fwrite(sep, 4, W * H, f); fwrite(aux, 4, W * H * 9, f); fwrite(ray, 4, 5, f); fwrite(tools, 8, 80, f);
    fclose(f);
    return 0;
}
