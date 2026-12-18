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

int main(void) {
    metal_lobe_choice();
    printf(failures ? "%d FAILED\n" : "all ok\n", failures);
    return failures != 0;
}
