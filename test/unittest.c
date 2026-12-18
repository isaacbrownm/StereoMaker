// unittest.c - checks on single engine functions that the test renders only reach by chance.  It includes the whole
// unity build, so it sees the static functions.
// Build: gcc -O2 -march=native -fopenmp -I<src dir> test/unittest.c -o unittest -lm
#include "stracer.c"

static int failures;

static void check(int ok, const char *what) {
    printf("%-72s %s\n", what, ok ? "ok" : "FAILED");
    failures += !ok;
}

static int finite3(V3 v) { return isfinite(v.x) && isfinite(v.y) && isfinite(v.z); }

// bsdf_sample on a pure metal (no diffuse lobe: the glossy lobe's chance is 1) with the lobe dice u3 at exactly 1,
// which (ngi - 1 + rnd) / ngi rounds to for ngi = 512 bounce paths
static void metal_lobe_choice(void) {
    check((511 + 0.99999994f) / 512 == 1.0f, "the lobe dice can round to exactly 1 (512 bounce paths)");
    MatS m;
    memset(&m, 0, sizeof m);
    m.alb = V(0.9f, 0.7f, 0.3f);
    m.rough = 0.8f;
    m.metal = 1;
    m.f0 = 0.04f;
    V3 N = V(0, -1, 0), Vv = nrm(V(0.3f, -1, -0.2f)), L;
    int bad = 0;
    for (int i = 0; i < 64; i++) {
        V3 w = bsdf_sample(&m, N, N, Vv, 1, (i + 0.5f) / 64, 0.37f, 1.0f, &L);
        bad += !finite3(w);
    }
    check(bad == 0, "bsdf_sample on a pure metal at u3 = 1 gives a finite weight");
}

// the glossy lobe's sampler is unbiased: for a white metal its mean weight (f cos / pdf over the dice) equals the
// integral of brdf_eval over the hemisphere, taken independently with cosine-distributed directions
static void glossy_sampler_unbiased(void) {
    MatS m;
    memset(&m, 0, sizeof m);
    m.alb = V(1, 1, 1);
    m.metal = 1;
    V3 N = V(0, 0, 1), t, b, L;
    basis(N, &t, &b);
    float worst = 0;
    int n = 800;
    for (int ri = 0; ri < 4; ri++) for (int vi = 0; vi < 3; vi++) {
        m.rough = (float[]){0.4f, 0.6f, 0.8f, 1.0f}[ri];
        float th = (float[]){0, 60, 80}[vi] * PI / 180;
        V3 Vv = V(sinf(th), 0, cosf(th));
        double sampled = 0, integral = 0;
        for (int i = 0; i < n; i++) for (int j = 0; j < n; j++) {
            float u = (i + 0.5f) / n, v = (j + 0.5f) / n;
            sampled += bsdf_sample(&m, N, N, Vv, 1, u, v, 0, &L).x;
            L = add(circle_pt(t, b, sqrtf(u), 2 * PI * v), mul(N, sqrtf(1 - u)));
            integral += brdf_eval(&m, N, Vv, L).x * PI / L.z;                // f cos / (cos / pi)
        }
        worst = maxf(worst, fabsf((float)(sampled / integral) - 1));
    }
    printf("    (largest difference: %.2f%%)\n", worst * 100);
    check(worst < 0.01f, "the glossy sampler's mean weight matches the BRDF it samples (within 1%)");
}

// the floating layer's depth coordinate grows as one piece's size a step: dq/dzw = 1 / min(WAT_PIECE, A z) (round,
// and no wider than a repeat), but no more than two picture rows a piece allow (c / zw^2), from the camera to far off
static void pieces_round_near(void) {
    float worst = 0;
    for (int s = 0; s < 3; s++) {
        E = 640 / 7.0f;
        D = 12 * E;
        A = E / D;
        WY = (float[]){40, 300, 2000}[s];
        WP[WAT_PIECE] = (float[]){160, 80, 24}[s];
        double c = WY * D / 2;
        for (float z = 1.5f; z < 40 * D; z *= 1.1f) {                  // q over z .. 1.1 z against the slope's sum
            double step = wsurf_q(D + 1.1f * z) - wsurf_q(D + z), want = 0, dz = 0.1 * z / 64;
            for (int i = 0; i < 64; i++) {
                double zi = z + (i + 0.5) * dz, zw = D + zi;
                want += fmin(1 / fmin(WP[WAT_PIECE], A * zi), c / (zw * zw)) * dz;
            }
            worst = maxf(worst, fabsf((float)(step / want) - 1));
        }
    }
    printf("    (largest difference: %.2f%%)\n", worst * 100);
    check(worst < 0.01f, "floating pieces stay round near the camera, at least two rows tall (within 1%)");
}

int main(void) {
    metal_lobe_choice();
    glossy_sampler_unbiased();
    pieces_round_near();
    printf(failures ? "%d FAILED\n" : "all ok\n", failures);
    return failures != 0;
}
