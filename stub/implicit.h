// STUB of the v28 implicit.h (the real one was not supplied): no implicit surfaces.  Build-only, for testing.
typedef struct { float tgam, colA[3], colB[3]; } ImpObj;
static ImpObj *IMPO; static int NIMP;
static inline int imp_of(int p) { (void)p; return -1; }
static inline int imp_morphs(int i) { (void)i; return 0; }
static inline V3 oct_dec(float u, float v) { (void)u; (void)v; return V(0, 0, 1); }
static inline float imp_trap(int k, V3 p, int copy) { (void)k; (void)p; (void)copy; return 0; }
static int impl_hit(void *user, int prim, const float o[3], const float d[3], float tmin, float tmax, int mode,
                    float *t, float *u, float *v) { return 0; }
