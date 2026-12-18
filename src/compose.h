// compose.h - THE SCENE LAYER: a scene described in metres and plain words, made into a stereogram that fuses.
//
// A scene (scenefile.h reads it from text) is a list of things placed around a viewer who stands at x = 0, z = 0 with
// the eyes at a given height, looking along +z (x to the right, y up, the ground at y = 0).  Everything a stereogram
// needs beyond that is decided here, so that whoever writes the scene, a person or a program, only says what is where:
//   * THE FIT.  The world is scaled so that the nearest thing in view sits at a comfortable separation (NEAR_SEP of
//     the repeat), and depth is compressed (st_warp_cw) so that the farthest thing still sits in front of the sky.
//     Every compact thing then keeps its own roundness (st_round, on by default).
//   * THE REPEAT.  A stereogram repeats the world across the picture: at each depth the picture shows the same strip
//     over and over, one repeat wide.  A compact thing wider than its repeat would run into its own copy, so it is
//     made smaller (and the report says so); a thing that is meant to run across the picture (the ground, a wall,
//     the hills) is cut to its repeat instead, so its copies join into one.
//   * GROUNDING.  A thing whose height is not given stands on the ground.
// Each decision that changes what the scene asked for is written to the report (check.h adds what the render shows).
// Units: metres and degrees in, engine units out (engine units are picture pixels at the picture plane).

#define NEAR_SEP 0.40f             // the nearest thing in view: its separation, as a share of the repeat E
#define FAR_SEP 0.93f              // the farthest thing's separation at most (the sky lies behind it, at 0.985)
#define FIT_WIDTH 0.9f             // a compact thing may fill this share of its repeat
#define MAX_THINGS 4096
#define FOV_MAX 45.0f             // the widest view the fit opens the camera to (degrees)

enum { K_BOX, K_SPHERE, K_CYLINDER, K_CONE, K_TORUS, K_ROCK, K_FRACTAL, K_MODEL, K_LAMP, K_PANEL };
enum { FIT_SHRINK, FIT_JOIN, FIT_KEEP };
static const char *FIT_NAMES[] = {"shrink", "join", "keep"};

// a thing of the scene: its name, what it is, and where its primitives are in the lists below
typedef struct {
    char name[48];
    int kind, fit, line;
    int t0, t1, s0, s1;            // its triangles [t0, t1) and spheres [s0, s1)
    V3 base;                       // the point it stands on (metres)
    float shrink;                  // the factor the fit made it smaller by (1: none)
    int outside;                   // the fit found it out of the frame (said then, not again by the check)
} Thing;

typedef struct { float p[9], n[9], uv[6]; int mat, thing; unsigned char fl; } MTri;     // metres, y up
typedef struct { V3 c; float r; int mat, thing, imp; unsigned char fl; } MSph;

// an implicit shape: its program (nodes below the transform, in unit space) and where it stands
typedef struct {
    float rot[9];                  // local -> world (metres frame)
    V3 c;                          // centre (metres)
    float scale;                   // metres per unit
    V3 ext;                        // its half-extent along each local axis (units)
    int first, n;                  // its nodes in SC_PROG (child indices are numbered within the program)
    float row[16];                 // the object row (st_implicits), less the program start
} MImp;

typedef struct { V3 p; float r, bright; V3 col; int thing; } MLamp;

typedef struct {
    int on, kind;                  // kind 0 mountains, 1 hills
    float dist, height;            // metres
    int mat;
    float snow;
} Terrain;

static struct {
    // what the scene asks for
    int w, h, quality;
    float eye_h, fov, horizon;
    int fov_set;                   // the scene chose the field of view
    const Mood *mood;
    float sun_az, sun_el, sun_k;   // the mood's sun, unless the scene moves it
    V3 sun_col;
    float clouds, stars, aurora, milky, mist, haze, exposure;
    int ground, ground_mat;
    int water;
    float water_y, lilies, ripples, shore;  // shore: how far the ground reaches when there is water (metres, 0: all)
    V3 water_col;
    Terrain terr[4];
    int nterr;
    // its things
    Thing *th;
    int nth;
    MTri *tri;
    int ntri, ctri;
    MSph *sph;
    int nsph, csph;
    MImp imp[64];
    int nimp, imp_full;                     // imp_full: curved shapes left out (said once)
    float prog[512 * IMPN];
    int nprog;
    MLamp lamp[64];
    int nlamp;
    MatSpec *mat;
    int nmat;
    // the images the models brought (RGBA8), uploaded with the materials
    unsigned char *img[64];
    int imgw[64], imgh[64], nimg;
    // the fit
    float s, Zn, gamma, dn, E, D, YH;
    // the report
    char *rep;
    size_t nrep, crep;
    int nwarn;
} SC;

// ------------------------------------------------------------------------------------------------------------------
// THE REPORT: one line per thing the layer changed or could not do, in words for whoever wrote the scene

static void say(const char *kind, const char *fmt, ...) {
    char line[512];
    va_list ap;
    va_start(ap, fmt);
    int n = snprintf(line, sizeof line, "%-8s ", kind);
    vsnprintf(line + n, sizeof line - n, fmt, ap);
    va_end(ap);
    size_t k = strlen(line);
    for (size_t i = 0; i < k; i++) if ((unsigned char)line[i] < 32 || line[i] == 127) line[i] = '?';  // junk input
    if (SC.nrep + k + 2 > SC.crep) {
        SC.crep = (SC.nrep + k + 2) * 2;
        SC.rep = realloc(SC.rep, SC.crep);
    }
    memcpy(SC.rep + SC.nrep, line, k);
    SC.nrep += k;
    SC.rep[SC.nrep++] = '\n';
    SC.rep[SC.nrep] = 0;
    if (!strcmp(kind, "error") || !strcmp(kind, "warning") || !strcmp(kind, "dropped") || !strcmp(kind, "skipped"))
        SC.nwarn++;
}

// ------------------------------------------------------------------------------------------------------------------
// THE SCENE BEING MADE

static void scene_reset(void) {
    free(SC.th);
    free(SC.tri);
    free(SC.sph);
    free(SC.mat);
    free(SC.rep);
    for (int i = 0; i < SC.nimg; i++) free(SC.img[i]);
    memset(&SC, 0, sizeof SC);
    SC.w = 1920;
    SC.h = 1080;
    SC.quality = Q_GOOD;
    SC.eye_h = 1.6f;
    SC.fov = 33;
    SC.horizon = 0.4f;
    SC.mood = mood_find("golden");
    SC.sun_az = SC.mood->sun_az;
    SC.sun_el = SC.mood->sun_el;
    SC.sun_k = 1;
    SC.clouds = SC.stars = SC.aurora = SC.milky = SC.mist = SC.haze = -1;     // -1: as the mood has it
    SC.exposure = 1;
    SC.ripples = 1;
    SC.water_col = V(0.03f, 0.06f, 0.07f);
}

// a material by preset name (with a colour, if has_col), shared with any other thing that asks for the same
static int scene_material(const char *preset, int has_col, V3 col, int image, int join) {
    const Preset *p = preset_find(preset);
    if (!p) return -1;
    MatSpec m;
    memset(&m, 0, sizeof m);
    m.p = *p;
    m.x = preset_extra(preset);
    m.has_col = has_col;
    m.col = col;
    m.image = image;
    m.join = join;
    for (int i = 0; i < SC.nmat; i++) if (!memcmp(&SC.mat[i], &m, sizeof m)) return i;
    SC.mat = realloc(SC.mat, sizeof(MatSpec) * (SC.nmat + 1));
    SC.mat[SC.nmat] = m;
    return SC.nmat++;
}

static int thing_begin(const char *name, int kind, int fit, int line) {
    if (SC.nth >= MAX_THINGS) return -1;
    SC.th = realloc(SC.th, sizeof(Thing) * (SC.nth + 1));
    Thing *t = &SC.th[SC.nth];
    memset(t, 0, sizeof *t);
    snprintf(t->name, sizeof t->name, "%s", name);
    t->kind = kind;
    t->fit = fit;
    t->line = line;
    t->t0 = t->t1 = SC.ntri;
    t->s0 = t->s1 = SC.nsph;
    t->shrink = 1;
    return SC.nth++;
}

static void thing_end(int id) {
    SC.th[id].t1 = SC.ntri;
    SC.th[id].s1 = SC.nsph;
}

static MTri *tri_new(void) {
    if (SC.ntri == SC.ctri) {
        SC.ctri = SC.ctri ? SC.ctri * 2 : 4096;
        SC.tri = realloc(SC.tri, sizeof(MTri) * SC.ctri);
    }
    return &SC.tri[SC.ntri++];
}

static MSph *sph_new(void) {
    if (SC.nsph == SC.csph) {
        SC.csph = SC.csph ? SC.csph * 2 : 64;
        SC.sph = realloc(SC.sph, sizeof(MSph) * SC.csph);
    }
    return &SC.sph[SC.nsph++];
}

// ------------------------------------------------------------------------------------------------------------------
// SHAPES, built around their own origin (the middle of their footprint, y up), then turned and set on their base

// rotation local -> world: turn about y (degrees, to the right), then tilt about x, then roll about z
static void rot_make(float turn, float tilt, float roll, float *R) {
    float a = turn * PI / 180, b = tilt * PI / 180, c = roll * PI / 180;
    float ca = cosf(a), sa = sinf(a), cb = cosf(b), sb = sinf(b), cc = cosf(c), sc = sinf(c);
    float Ry[9] = {ca, 0, sa, 0, 1, 0, -sa, 0, ca}, Rx[9] = {1, 0, 0, 0, cb, -sb, 0, sb, cb};
    float Rz[9] = {cc, -sc, 0, sc, cc, 0, 0, 0, 1}, T[9];
    for (int i = 0; i < 3; i++) for (int j = 0; j < 3; j++) {
        T[i * 3 + j] = 0;
        for (int k = 0; k < 3; k++) T[i * 3 + j] += Rx[i * 3 + k] * Rz[k * 3 + j];
    }
    for (int i = 0; i < 3; i++) for (int j = 0; j < 3; j++) {
        R[i * 3 + j] = 0;
        for (int k = 0; k < 3; k++) R[i * 3 + j] += Ry[i * 3 + k] * T[k * 3 + j];
    }
}

static inline V3 rot_apply(const float *R, V3 p) {
    return V(R[0] * p.x + R[1] * p.y + R[2] * p.z, R[3] * p.x + R[4] * p.y + R[5] * p.z,
             R[6] * p.x + R[7] * p.y + R[8] * p.z);
}

// a triangle in the shape's own frame (corners a b c counter-clockwise seen from outside, their normals)
static void shape_tri(V3 a, V3 b, V3 c, V3 na, V3 nb, V3 nc, const float *uv, int mat, int thing, int fl) {
    MTri *t = tri_new();
    V3 v[3] = {a, b, c}, n[3] = {na, nb, nc};
    for (int k = 0; k < 3; k++) {
        t->p[k * 3] = v[k].x;
        t->p[k * 3 + 1] = v[k].y;
        t->p[k * 3 + 2] = v[k].z;
        t->n[k * 3] = n[k].x;
        t->n[k * 3 + 1] = n[k].y;
        t->n[k * 3 + 2] = n[k].z;
    }
    static const float uv0[6] = {0, 0, 1, 0, 0, 1};
    memcpy(t->uv, uv ? uv : uv0, sizeof t->uv);
    t->mat = mat;
    t->thing = thing;
    t->fl = (unsigned char)fl;
}

static void shape_quad(V3 a, V3 b, V3 c, V3 d, int mat, int thing, int fl) {
    V3 n = nrm(cross(sub(b, a), sub(d, a)));
    float uv1[6] = {0, 0, 1, 0, 1, 1}, uv2[6] = {0, 0, 1, 1, 0, 1};
    shape_tri(a, b, c, n, n, n, uv1, mat, thing, fl);
    shape_tri(a, c, d, n, n, n, uv2, mat, thing, fl);
}

static void shape_box(V3 h, int mat, int thing, int fl) {
    V3 v[8] = {V(-h.x, -h.y, -h.z), V(h.x, -h.y, -h.z), V(h.x, h.y, -h.z), V(-h.x, h.y, -h.z),
               V(-h.x, -h.y, h.z),  V(h.x, -h.y, h.z),  V(h.x, h.y, h.z),  V(-h.x, h.y, h.z)};
    static const int f[6][4] = {{0, 3, 2, 1}, {4, 5, 6, 7}, {0, 4, 7, 3}, {1, 2, 6, 5}, {3, 7, 6, 2}, {0, 1, 5, 4}};
    for (int i = 0; i < 6; i++) shape_quad(v[f[i][0]], v[f[i][1]], v[f[i][2]], v[f[i][3]], mat, thing, fl);
}

// a cylinder (r1 = r2) or a cone (r2 = 0) along y, from -h/2 to h/2, smooth sides and flat caps
static void shape_lathe(float r1, float r2, float h, int mat, int thing, int fl) {
    enum { N = 48 };
    float y0 = -h / 2, y1 = h / 2, slope = (r1 - r2) / h;
    for (int i = 0; i < N; i++) {
        float a0 = 2 * PI * i / N, a1 = 2 * PI * (i + 1) / N;
        V3 d0 = V(sinf(a0), 0, cosf(a0)), d1 = V(sinf(a1), 0, cosf(a1));
        V3 n0 = nrm(V(d0.x, slope, d0.z)), n1 = nrm(V(d1.x, slope, d1.z));
        V3 b0 = V(d0.x * r1, y0, d0.z * r1), b1 = V(d1.x * r1, y0, d1.z * r1);
        V3 t0 = V(d0.x * r2, y1, d0.z * r2), t1 = V(d1.x * r2, y1, d1.z * r2);
        float u0 = (float)i / N, u1 = (float)(i + 1) / N;
        float uv1[6] = {u0, 0, u1, 0, u1, 1}, uv2[6] = {u0, 0, u1, 1, u0, 1};
        shape_tri(b0, b1, t1, n0, n1, n1, uv1, mat, thing, fl);
        if (r2 > 0) shape_tri(b0, t1, t0, n0, n1, n0, uv2, mat, thing, fl);
        V3 dn = V(0, -1, 0), up = V(0, 1, 0);
        shape_tri(V(0, y0, 0), b1, b0, dn, dn, dn, 0, mat, thing, fl);
        if (r2 > 0) shape_tri(V(0, y1, 0), t0, t1, up, up, up, 0, mat, thing, fl);
    }
}

// Turn the triangles [t0, ntri) of a shape and set it down: its footprint's middle at base (x, z), its lowest point
// at base.y.  Returns the height of its middle above its base, for spheres that come with it.
static void shape_place(int t0, const float *R, V3 base) {
    float ymin = 1e30f;
    for (int i = t0; i < SC.ntri; i++) {
        MTri *t = &SC.tri[i];
        for (int k = 0; k < 3; k++) {
            V3 p = rot_apply(R, V(t->p[k * 3], t->p[k * 3 + 1], t->p[k * 3 + 2]));
            V3 n = rot_apply(R, V(t->n[k * 3], t->n[k * 3 + 1], t->n[k * 3 + 2]));
            t->p[k * 3] = p.x;
            t->p[k * 3 + 1] = p.y;
            t->p[k * 3 + 2] = p.z;
            t->n[k * 3] = n.x;
            t->n[k * 3 + 1] = n.y;
            t->n[k * 3 + 2] = n.z;
            ymin = minf(ymin, p.y);
        }
    }
    for (int i = t0; i < SC.ntri; i++) for (int k = 0; k < 3; k++) {
        SC.tri[i].p[k * 3] += base.x;
        SC.tri[i].p[k * 3 + 1] += base.y - ymin;
        SC.tri[i].p[k * 3 + 2] += base.z;
    }
}

// An implicit shape: nodes made by the caller with prog_node (unit space), bounded by a sphere of radius rb (units)
// around its centre, scaled to metres, turned and set on its base.  ext: its half-extent along each local axis (units).
static int prog_node(int op, int ca, int cb, const float *q, int nq) {
    if (SC.nprog >= 512) return -1;
    float *n = SC.prog + SC.nprog * IMPN;
    memset(n, 0, sizeof(float) * IMPN);
    n[0] = (float)op;
    n[1] = (float)ca;
    n[2] = (float)cb;
    memcpy(n + 3, q, sizeof(float) * nq);
    return SC.nprog++;
}

static void shape_implicit(int first, float rb, V3 ext, float scale, const float *R, V3 base, int mat, int thing,
                           float kstep, V3 colA, V3 colB) {
    if (SC.nimp >= 64) {
        if (!SC.imp_full++)
            say("skipped", "\"%s\" (line %d) and every curved shape after it: a scene holds at most 64 (torus, rock, "
                "fractal)", SC.th[thing].name, SC.th[thing].line);
        return;
    }
    // its lowest point: the extent of the turned box along y
    float drop = (fabsf(R[3]) * ext.x + fabsf(R[4]) * ext.y + fabsf(R[5]) * ext.z) * scale;
    MImp *m = &SC.imp[SC.nimp];
    memcpy(m->rot, R, sizeof m->rot);
    m->c = V(base.x, base.y + drop, base.z);
    m->scale = scale;
    m->ext = ext;
    m->first = first;
    m->n = SC.nprog - first;
    memset(m->row, 0, sizeof m->row);
    m->row[1] = kstep;
    m->row[3] = colA.x;
    m->row[4] = colA.y;
    m->row[5] = colA.z;
    m->row[6] = colB.x;
    m->row[7] = colB.y;
    m->row[8] = colB.z;
    MSph *s = sph_new();
    s->c = m->c;
    s->r = rb * scale;
    s->mat = mat;
    s->thing = thing;
    s->imp = SC.nimp++;
    s->fl = ST_F_SHADOW;
}

// the shapes a scene can name; size: as the kind reads it (see scenefile.h)
static void shape_make(int kind, int sub, V3 size, float bumps, const float *R, V3 base, int mat, int thing) {
    int t0 = SC.ntri, fl = ST_F_SHADOW;
    if (SC.mat[mat].p.type == MT_GLASS) fl |= ST_F_GLASS;
    switch (kind) {
    case K_BOX: shape_box(mul(size, 0.5f), mat, thing, fl); break;
    case K_PANEL: shape_quad(V(-size.x / 2, 0, 0), V(size.x / 2, 0, 0), V(size.x / 2, size.y, 0),
                             V(-size.x / 2, size.y, 0), mat, thing, fl & ~ST_F_GLASS); break;
    case K_CYLINDER: shape_lathe(size.x, size.x, size.y, mat, thing, fl); break;
    case K_CONE: shape_lathe(size.x, 0, size.y, mat, thing, fl); break;
    case K_SPHERE: {
        MSph *s = sph_new();
        s->c = V(base.x, base.y + size.x, base.z);
        s->r = size.x;
        s->mat = mat;
        s->thing = thing;
        s->imp = -1;
        s->fl = (unsigned char)fl;
        return;
    }
    case K_TORUS: {                                       // ring radius size.x, tube radius size.y (metres)
        float q[2] = {1, size.y / size.x};
        int first = SC.nprog;
        prog_node(IM_TORUS, 0, 0, q, 2);
        shape_implicit(first, 1 + q[1], V(1 + q[1], q[1], 1 + q[1]), size.x, R, base, mat, thing, 0.9f,
                       V(1, 1, 1), V(0.85f, 0.85f, 0.85f));
        return;
    }
    case K_ROCK: {                                        // an ellipsoid of size (metres) carved with cobbles
        float sc = 0.5f * maxf(size.x, maxf(size.y, size.z));
        V3 e = mul(size, 0.5f / sc);
        int first = SC.nprog;
        float dq[8] = {0.06f * (0.3f + bumps), 0.22f, 2, 2, 0, 0, 0, 0.7f}, eq[3] = {e.x, e.y, e.z};
        prog_node(IM_DISP, 1, 0, dq, 8);
        prog_node(IM_ELLIPSOID, 0, 0, eq, 3);
        shape_implicit(first, maxf(e.x, maxf(e.y, e.z)) * 1.05f, e, sc, R, base, mat, thing, 0.8f,
                       V(1, 1, 1), V(0.6f, 0.58f, 0.55f));
        return;
    }
    case K_FRACTAL: {                                     // size.x: its width (metres)
        static const float half[5] = {1.15f, 6, 1, 1.3f, 1.5f}, bound[5] = {1.25f, 10.4f, 1.74f, 1.6f, 1.9f};
        static const int op[5] = {IM_MBULB, IM_MBOX, IM_MENGER, IM_JULIA, IM_KIFS};
        static const float par[5][5] = {{8, 8}, {2, 0.25f, 1, 12}, {4}, {-0.2f, 0.6f, 0.2f, 0, 10}, {2, 9}};
        int first = SC.nprog;
        prog_node(op[sub], 0, 0, par[sub], 5);
        float sc = 0.5f * size.x / half[sub];
        shape_implicit(first, bound[sub], V(half[sub], half[sub], half[sub]), sc, R, base, mat, thing, 0.65f,
                       V(1, 0.9f, 0.75f), V(0.75f, 0.32f, 0.38f));
        return;
    }
    default: return;
    }
    shape_place(t0, R, base);
}

// ------------------------------------------------------------------------------------------------------------------
// THE FIT

// the separation of an engine depth d (from the eye), seen through the global depth map
static float fit_sep(float d) {
    float v = SC.gamma < 1 ? SC.dn * powf(maxf(d, 1e-3f) / SC.dn, SC.gamma) : d;
    return SC.E * (1 - SC.D / v);
}

// the width the picture repeats over, sideways, at distance z (metres): what lies farther apart meets copies
static float repeat_width(float z) { return fit_sep(SC.s * z) * z / SC.D; }

// the box of a thing (metres)
static void thing_box(const Thing *t, V3 *mn, V3 *mx) {
    *mn = V(1e30f, 1e30f, 1e30f);
    *mx = V(-1e30f, -1e30f, -1e30f);
    for (int i = t->t0; i < t->t1; i++) for (int k = 0; k < 3; k++) {
        V3 p = V(SC.tri[i].p[k * 3], SC.tri[i].p[k * 3 + 1], SC.tri[i].p[k * 3 + 2]);
        *mn = V(minf(mn->x, p.x), minf(mn->y, p.y), minf(mn->z, p.z));
        *mx = V(maxf(mx->x, p.x), maxf(mx->y, p.y), maxf(mx->z, p.z));
    }
    for (int i = t->s0; i < t->s1; i++) {
        const MSph *s = &SC.sph[i];
        V3 h = V(s->r, s->r, s->r);
        if (s->imp >= 0) {                        // a curved shape: its own turned box, tighter than its bound
            const MImp *m = &SC.imp[s->imp];
            const float *R = m->rot;
            h = mul(V(fabsf(R[0]) * m->ext.x + fabsf(R[1]) * m->ext.y + fabsf(R[2]) * m->ext.z,
                      fabsf(R[3]) * m->ext.x + fabsf(R[4]) * m->ext.y + fabsf(R[5]) * m->ext.z,
                      fabsf(R[6]) * m->ext.x + fabsf(R[7]) * m->ext.y + fabsf(R[8]) * m->ext.z), m->scale);
        }
        *mn = V(minf(mn->x, s->c.x - h.x), minf(mn->y, s->c.y - h.y), minf(mn->z, s->c.z - h.z));
        *mx = V(maxf(mx->x, s->c.x + h.x), maxf(mx->y, s->c.y + h.y), maxf(mx->z, s->c.z + h.z));
    }
}

// make thing t k times smaller about its base
static void thing_scale(Thing *t, float k) {
    V3 b = t->base;
    for (int i = t->t0; i < t->t1; i++) for (int q = 0; q < 3; q++) {
        float *p = SC.tri[i].p + q * 3;
        p[0] = b.x + (p[0] - b.x) * k;
        p[1] = b.y + (p[1] - b.y) * k;
        p[2] = b.z + (p[2] - b.z) * k;
    }
    for (int i = t->s0; i < t->s1; i++) {
        MSph *s = &SC.sph[i];
        s->c = add(b, mul(sub(s->c, b), k));
        s->r *= k;
        if (s->imp >= 0) {
            MImp *m = &SC.imp[s->imp];
            m->c = add(b, mul(sub(m->c, b), k));
            m->scale *= k;
        }
    }
    for (int i = 0; i < SC.nlamp; i++) if (SC.lamp[i].thing == t - SC.th) {
        SC.lamp[i].p = add(b, mul(sub(SC.lamp[i].p, b), k));
        SC.lamp[i].r *= k;
    }
    t->shrink *= k;
}

// how far the ground (or the water) is where it leaves the picture at the bottom (metres), 0: none in view
static float ground_at_bottom(void) {
    float tb = (SC.h - SC.YH) / SC.D, z = 0;                  // the tangent from the horizon down to the last row
    if (SC.ground) z = SC.eye_h / tb;
    if (SC.water && SC.shore > 0 && z > SC.shore) z = 0;     // the ground ends before the bottom of the picture
    if (SC.water && SC.eye_h - SC.water_y > 0) {
        float zw = (SC.eye_h - SC.water_y) / tb;
        z = z > 0 ? minf(z, zw) : zw;
    }
    return z;
}

// the camera, the scale and the depth map for a field of view; returns the nearest distance in view (metres)
static void fit_camera(float fov) {
    SC.E = SC.w / 7.0f;
    SC.D = SC.w / (2 * tanf(fov * PI / 360));
    SC.YH = SC.h * SC.horizon;
    float zn = ground_at_bottom(), zfar = 0;
    for (int i = 0; i < SC.nth; i++) {
        const Thing *t = &SC.th[i];
        V3 mn, mx;
        thing_box(t, &mn, &mx);
        if (t->fit < 0 || mn.x > mx.x) continue;
        if (t->fit != FIT_JOIN && mn.z >= 0.05f) zn = zn > 0 ? minf(zn, mn.z) : mn.z;
        zfar = maxf(zfar, mx.z);
    }
    for (int i = 0; i < SC.nterr; i++) zfar = maxf(zfar, SC.terr[i].dist * 8);
    if (zn <= 0) zn = 5;                                       // an empty scene: any scale will do
    SC.Zn = zn;
    SC.s = SC.D / (zn * (1 - NEAR_SEP));
    // the global map: the nearest thing keeps its place, the farthest comes to FAR_SEP
    SC.dn = SC.s * zn;
    float dfar = SC.s * zfar, dmax = SC.D / (1 - FAR_SEP);
    SC.gamma = 1;
    if (dfar > dmax && dfar > SC.dn * 1.01f) SC.gamma = clampf(logf(dmax / SC.dn) / logf(dfar / SC.dn), 0.25f, 1);
}

// group: compact things that touch (a roof on its house, an orb on its post) are fitted as one
static int group_root(int *g, int i) {
    while (g[i] != i) i = g[i] = g[g[i]];
    return i;
}

static void fit_groups(int *g, V3 *gmn, V3 *gmx) {
    int n = SC.nth;
    V3 *mn = malloc(sizeof(V3) * (n + 1)), *mx = malloc(sizeof(V3) * (n + 1));
    for (int i = 0; i < n; i++) {
        g[i] = i;
        thing_box(&SC.th[i], &mn[i], &mx[i]);
    }
    for (int i = 0; i < n; i++) for (int j = i + 1; j < n; j++) {
        if (SC.th[i].fit != FIT_SHRINK || SC.th[j].fit != FIT_SHRINK) continue;
        float e = 0.02f + 0.02f * maxf(mx[i].y - mn[i].y, mx[j].y - mn[j].y);         // touching, within a little
        if (mn[i].x <= mx[j].x + e && mn[j].x <= mx[i].x + e && mn[i].y <= mx[j].y + e && mn[j].y <= mx[i].y + e &&
            mn[i].z <= mx[j].z + e && mn[j].z <= mx[i].z + e)
            g[group_root(g, i)] = group_root(g, j);
    }
    for (int i = 0; i < n; i++) {
        gmn[i] = V(1e30f, 1e30f, 1e30f);
        gmx[i] = V(-1e30f, -1e30f, -1e30f);
    }
    for (int i = 0; i < n; i++) {
        int r = group_root(g, i);
        if (mn[i].x > mx[i].x) continue;
        gmn[r] = V(minf(gmn[r].x, mn[i].x), minf(gmn[r].y, mn[i].y), minf(gmn[r].z, mn[i].z));
        gmx[r] = V(maxf(gmx[r].x, mx[i].x), maxf(gmx[r].y, mx[i].y), maxf(gmx[r].z, mx[i].z));
    }
    free(mn);
    free(mx);
}

// how much wider than the stereogram allows group r is (its picture width over the repeat at its near side)
static float group_excess(V3 mn, V3 mx) {
    float rep = repeat_width(maxf(mn.z, 0.05f));
    return rep > 0 ? (mx.x - mn.x) / (FIT_WIDTH * rep) : 0;
}

// report the repeat, and what lies outside the frame (once the camera and the sizes are final)
static void fit_frame(void) {
    say("note", "the picture repeats sideways every %.2f m at %.0f m and every %.1f m at %.0f m: arrange things in "
        "depth, each within that width of x = 0", repeat_width(SC.Zn), SC.Zn, repeat_width(4 * SC.Zn), 4 * SC.Zn);
    float tb = (SC.h - SC.YH) / SC.D, tt = SC.YH / SC.D, ts = 0.5f * SC.w / SC.D;  // the tangents to the edges
    for (int i = 0; i < SC.nth; i++) {
        Thing *t = &SC.th[i];
        V3 mn, mx;
        thing_box(t, &mn, &mx);
        if (t->fit < 0 || mn.x > mx.x || t->kind == K_LAMP) continue;
        float z0 = maxf(mn.z, 0.05f), z1 = maxf(mx.z, 0.05f);
        const char *side = (SC.eye_h - mx.y) / z0 > tb ? "below the bottom of" : (mn.y - SC.eye_h) / z1 > tt ?
                           "above the top of" : mn.x / z1 > ts ? "right of" : -mx.x / z1 > ts ? "left of" : 0;
        if (!side) continue;
        say("warning", "\"%s\" (line %d) is %s the picture: move it into view, or farther away", t->name, t->line,
            side);
        t->outside = 1;
    }
}

static void scene_fit(void) {
    SC.YH = SC.h * SC.horizon;
    // what is in view: drop what is behind the eyes or around them
    for (int i = 0; i < SC.nth; i++) {
        Thing *t = &SC.th[i];
        V3 mn, mx;
        thing_box(t, &mn, &mx);
        if (mn.x > mx.x) continue;
        if (mx.z < 0.05f) {
            say("dropped", "\"%s\" (line %d) is behind the viewer (z %.2f m): things must be in front, z > 0",
                t->name, t->line, mx.z);
            t->fit = -1;
            continue;
        }
        if (mn.z < 0 && mn.x < 0 && mx.x > 0 && mn.y < SC.eye_h && mx.y > SC.eye_h) {      // the eyes are inside it
            say("dropped", "\"%s\" (line %d) is around the viewer, who would see only its inside: things must be in "
                "front", t->name, t->line);
            t->fit = -1;
            continue;
        }
        if (mn.z < 0.05f) {                     // no fit can help it, and its near side would set the whole scale
            say("warning", "\"%s\" (line %d) reaches behind the viewer: its near part is cut away, and it is left at "
                "its size", t->name, t->line);
            if (t->fit == FIT_SHRINK) t->fit = FIT_KEEP;
        }
    }
    int n = SC.nth, *g = malloc(sizeof(int) * (n + 1));
    V3 *gmn = malloc(sizeof(V3) * (n + 1)), *gmx = malloc(sizeof(V3) * (n + 1));
    fit_groups(g, gmn, gmx);
    // the camera: a wider view makes everything smaller in the picture, so unless the scene sets it, the view widens
    // (up to FOV_MAX) until the widest group fits
    fit_camera(SC.fov);
    float worst = 0;
    for (int i = 0; i < n; i++)
        if (g[i] == i && SC.th[i].fit == FIT_SHRINK) worst = maxf(worst, group_excess(gmn[i], gmx[i]));
    if (!SC.fov_set && worst > 1) {
        float fov = minf(FOV_MAX, 360 / PI * atanf(tanf(SC.fov * PI / 360) * worst));
        say("fixed", "the view widened from %.0f to %.0f degrees, so that more of the scene fits the repeat (set "
            "camera fov= to choose it)", SC.fov, fov);
        SC.fov = fov;
        fit_camera(SC.fov);
    }
    // the repeat: groups still wider than theirs are made smaller, about the middle of their footprint
    for (int i = 0; i < n; i++) {
        if (g[i] != i || SC.th[i].fit != FIT_SHRINK) continue;
        float x = group_excess(gmn[i], gmx[i]);
        if (x <= 1) continue;
        float k = 1 / x, z = maxf(gmn[i].z, 0.05f), wmax = (gmx[i].x - gmn[i].x) * k;
        V3 b = V(0.5f * (gmn[i].x + gmx[i].x), gmn[i].y, 0.5f * (gmn[i].z + gmx[i].z));
        char names[200] = "";
        int nn = 0, members = 0, line = SC.th[i].line;
        for (int j = 0; j < n; j++) if (group_root(g, j) == i) {
            SC.th[j].base = b;
            thing_scale(&SC.th[j], k);
            if (nn < 150) nn += snprintf(names + nn, sizeof names - nn, "%s\"%s\"", members ? " with " : "",
                                         SC.th[j].name);
            members++;
            line = SC.th[j].line < line ? SC.th[j].line : line;
        }
        say("fixed", "%s (line %d) %s %.1fx too wide for a stereogram at %.1f m, where a thing can be at most %.2f m "
            "wide: shrunk to %.2g%% of %s size (to keep the size, put it about %.0f m away, or say fit=keep)", names,
            line, members > 1 ? "were" : "was", x, z, wmax, 100 * k, members > 1 ? "their" : "its", z * x);
    }
    free(g);
    free(gmn);
    free(gmx);
    fit_frame();
}

// ------------------------------------------------------------------------------------------------------------------
// FROM METRES TO THE ENGINE

static inline V3 to_engine(V3 p) { return V(SC.s * p.x, SC.s * (SC.eye_h - p.y), SC.s * p.z - SC.D); }
static inline V3 dir_to_engine(V3 n) { return V(n.x, -n.y, n.z); }

// A range's tallest rise in the picture (pixels).  Its crowns are a few to a repeat, so a rise much over half the
// repeat makes needles of them: it is held to RISE_MAX (mountains) or half that (hills) of E.
#define RISE_MAX 0.55f
static float terrain_rise(const Terrain *tr) {
    return minf(tr->height * SC.D / tr->dist, RISE_MAX * SC.E * (tr->kind ? 0.5f : 1));
}

// the engine's triangles as they are made: corners, normals and texture coordinates (9, 9, 6 floats), material, object
// and flags
typedef struct {
    float *tri, *nv, *uv;
    int *mat, *obj;
    unsigned char *fl;
    int n, cap;
} Mesh;

static void mesh_push(Mesh *m, const V3 p[3], const V3 nr[3], const float *uv, int mat, int obj, unsigned char fl) {
    static const float uv0[6] = {0, 0, 1, 0, 0, 1};
    if (m->n == m->cap) {
        m->cap = m->cap * 2 + 1024;
        m->tri = realloc(m->tri, sizeof(float) * 9 * m->cap);
        m->nv = realloc(m->nv, sizeof(float) * 9 * m->cap);
        m->uv = realloc(m->uv, sizeof(float) * 6 * m->cap);
        m->mat = realloc(m->mat, sizeof(int) * m->cap);
        m->obj = realloc(m->obj, sizeof(int) * m->cap);
        m->fl = realloc(m->fl, m->cap);
    }
    for (int k = 0; k < 3; k++) {
        memcpy(m->tri + (size_t)m->n * 9 + k * 3, &p[k], sizeof(float) * 3);
        memcpy(m->nv + (size_t)m->n * 9 + k * 3, &nr[k], sizeof(float) * 3);
    }
    memcpy(m->uv + (size_t)m->n * 6, uv ? uv : uv0, sizeof(float) * 6);
    m->mat[m->n] = mat;
    m->obj[m->n] = obj;
    m->fl[m->n] = fl;
    m->n++;
}

static void mesh_free(Mesh *m) {
    free(m->tri);
    free(m->nv);
    free(m->uv);
    free(m->mat);
    free(m->obj);
    free(m->fl);
}

// a range's depths from the eye (engine units): it rises from the ground at d0 and sinks back at d1
static void terrain_depths(const Terrain *tr, float *d0, float *d1) {
    *d0 = SC.s * tr->dist;
    *d1 = *d0 * (tr->kind ? 4 : 9);
}

// a band across the repeat at distance dist (metres): mountains (broad crowns, the farthest the tallest) or hills
// (soft), each row exactly one repeat wide and cut to it, the noise a whole number of cells per repeat, so its copies
// join into one range.  The normals are the grid's own, smooth across its facets.
static void terrain_build(const Terrain *tr, int obj, Mesh *out) {
    enum { NC = 192, NZ = 90, NLAY = 3 };
    static const float tl[NLAY] = {0.12f, 0.4f, 0.78f}, wl[NLAY] = {0.07f, 0.11f, 0.14f}, al[NLAY] = {0.3f, 0.55f, 1};
    static const int cells[2][NLAY] = {{5, 4, 2}, {5, 4, 3}};
    float d0, d1;
    terrain_depths(tr, &d0, &d1);
    float px_amp = terrain_rise(tr);                                // its tallest rise on the screen (pixels)
    float yg = SC.s * SC.eye_h;                                     // the ground, engine y
    double X[NC + 1], Y[NC + 1], N[NC + 1];
    float P[NLAY][NC + 1];
    for (int l = 0; l < NLAY; l++) {
        int c = cells[tr->kind][l];
        for (int i = 0; i <= NC; i++) {
            X[i] = (double)i / NC * c;
            Y[i] = 3.7 * l + 0.5 + 11 * (obj % 7);
        }
        st_perlin2(NC + 1, X, Y, 11 + l, c, 0, N);
        for (int i = 0; i <= NC; i++) {
            float r = clampf(0.5f + 0.75f * (float)N[i], 0, 1);
            P[l][i] = tr->kind ? r * r * (3 - 2 * r) : 0.15f + 0.85f * powf(r, 1.7f);    // hills round, peaks broad
        }
    }
    size_t nv = (size_t)(NC + 1) * (NZ + 1);
    double *F = malloc(sizeof(double) * nv * 3), *G = F + nv, *fine = G + nv;
    for (int j = 0; j <= NZ; j++) for (int i = 0; i <= NC; i++) {
        F[j * (NC + 1) + i] = (double)i / NC * 16;
        G[j * (NC + 1) + i] = (double)j / NZ * 12;
    }
    st_perlin2((long)nv, F, G, 17 + obj, 16, 0, fine);
    V3 *Vt = malloc(sizeof(V3) * nv), *Nt = calloc(nv, sizeof(V3));
    for (int j = 0; j <= NZ; j++) {
        float t = (float)j / NZ, d = d0 * powf(d1 / d0, t), z = d - SC.D;
        for (int i = 0; i <= NC; i++) {
            int k = j * (NC + 1) + i;
            float c = (float)i / NC - 0.5f, h = 0;
            for (int l = 0; l < NLAY; l++) {
                float u = (t - tl[l]) / wl[l];
                h = fmaxf(h, al[l] * px_amp * P[l][i] * expf(-u * u));
            }
            h *= 1 + 0.06f * (float)fine[k];
            float edge = sstep(0, 0.03f, t) * (1 - sstep(0.97f, 1, t));     // it rises from the ground and sinks back
            Vt[k] = V(c * A * z, yg - h * edge * d / SC.D, z);
        }
    }
    // each corner's normal: the sum of its quads' (area-weighted), turned up (engine y runs down)
    for (int j = 0; j < NZ; j++) for (int i = 0; i < NC; i++) {
        int k = j * (NC + 1) + i, q[4] = {k, k + 1, k + NC + 2, k + NC + 1};
        V3 nn = cross(sub(Vt[q[2]], Vt[q[0]]), sub(Vt[q[3]], Vt[q[1]]));
        if (nn.y > 0) nn = mul(nn, -1);
        for (int c = 0; c < 4; c++) Nt[q[c]] = add(Nt[q[c]], nn);
    }
    for (int j = 0; j < NZ; j++) for (int i = 0; i < NC; i++) {
        int k = j * (NC + 1) + i, q[4] = {k, k + 1, k + NC + 2, k + NC + 1};
        static const int f[2][3] = {{0, 2, 1}, {0, 3, 2}};
        for (int h = 0; h < 2; h++) {
            V3 p[3], nr[3];
            for (int c = 0; c < 3; c++) {
                p[c] = Vt[q[f[h][c]]];
                nr[c] = nrm(Nt[q[f[h][c]]]);
            }
            mesh_push(out, p, nr, 0, tr->mat, obj, ST_F_SHADOW | ST_F_CLIP);
        }
    }
    free(Vt);
    free(Nt);
    free(F);
}

// the ground: a flat band to the horizon, rows of geometric depth (so the depth map bends it smoothly), each one
// repeat wide and cut to it.  Behind the farthest range it ends, so no thin strip of far land shows above the crowns.
static void ground_build(int obj, Mesh *out) {
    enum { NZ = 120 };
    float d0 = SC.s * SC.Zn * 0.8f, d1 = SC.D * 4000, yg = SC.s * SC.eye_h;
    if (SC.nterr) d1 = 0;
    for (int i = 0; i < SC.nterr; i++) {
        float a, b;
        terrain_depths(&SC.terr[i], &a, &b);
        d1 = maxf(d1, b);
    }
    if (SC.water && SC.shore > 0) d1 = minf(d1, SC.s * SC.shore);       // the lake begins where the ground ends
    if (d1 <= d0) return;
    V3 up[3] = {V(0, -1, 0), V(0, -1, 0), V(0, -1, 0)};
    for (int j = 0; j < NZ; j++) {
        float za = d0 * powf(d1 / d0, (float)j / NZ) - SC.D, zb = d0 * powf(d1 / d0, (float)(j + 1) / NZ) - SC.D;
        V3 a = V(-0.75f * A * za, yg, za), b = V(0.75f * A * za, yg, za);
        V3 c = V(0.75f * A * zb, yg, zb), d = V(-0.75f * A * zb, yg, zb);
        V3 v[2][3] = {{a, c, b}, {a, d, c}};
        for (int h = 0; h < 2; h++) mesh_push(out, v[h], up, 0, SC.ground_mat, obj, ST_F_SHADOW | ST_F_CLIP);
    }
}

// the snow on mountains: a drift that lays a cover on the slopes from their shoulders up (scene.h, DRIFT FIELDS)
static void snow_drift(void) {
    int any = 0;
    for (int i = 0; i < SC.nterr; i++) any |= SC.terr[i].snow > 0;
    if (!any) {
        st_set_drift(0, 0, 0, 0);
        return;
    }
    enum { DL = DCONST + DNU * DCH };
    float *lut = calloc((size_t)SC.nterr * DL, sizeof(float));
    int *md = malloc(sizeof(int) * SC.nmat);
    for (int i = 0; i < SC.nmat; i++) md[i] = -1;
    for (int i = 0; i < SC.nterr; i++) {
        const Terrain *t = &SC.terr[i];
        float *s = lut + (size_t)i * DL;
        md[t->mat] = i;
        // the snow line on the shoulders of the middle ridge (its depth: 2.4 times the range's front), the cover
        // growing over a third of the ridge's height above it (y runs down: a positive rise covers the heights)
        float hw = terrain_rise(t) * 2.4f * SC.s * t->dist / SC.D, yg = SC.s * SC.eye_h;
        s[DK_SCALE] = 0.09f * SC.D;
        s[DK_TOPS] = 0.85f;
        s[DK_ROUGH] = 0.6f;
        s[DK_EDGE] = 0.5f;
        s[DK_ALT_Y] = yg - 0.3f * hw;
        s[DK_ALT_RISE] = 0.35f * hw;
        for (int u = 0; u < DNU; u++) {
            float *o = s + DCONST + u * DCH;
            o[DR_TINT] = o[DR_TINT + 1] = o[DR_TINT + 2] = 1;
            o[DR_GLOW] = o[DR_KEEP] = 1;
            o[DR_COVER] = t->snow - 0.6f;
            o[DR_COVER_COL] = 0.95f;
            o[DR_COVER_COL + 1] = 0.95f;
            o[DR_COVER_COL + 2] = 1.0f;
        }
    }
    st_set_drift(SC.nmat, md, SC.nterr, lut);
    free(lut);
    free(md);
}

static float pick(float asked, float mood) { return asked >= 0 ? asked : mood; }

// the sky, the sun, the light from every side, the lamps, the water and the air
static void scene_light(void) {
    const Mood *md = SC.mood;
    float k = SC.w / 1920.0f;
    V3 sd = sun_dir(SC.sun_az, SC.sun_el);
    V3 sc = mul(SC.sun_col.x + SC.sun_col.y + SC.sun_col.z > 0 ? SC.sun_col : md->sun, SC.sun_k);
    float sdv[3] = {sd.x, sd.y, sd.z}, scv[3] = {sc.x, sc.y, sc.z};
    st_sun(sdv, 0.0093f, scv);
    Mood m = *md;
    m.sun_az = SC.sun_az;
    m.sun_el = SC.sun_el;
    m.clouds = pick(SC.clouds, md->clouds);
    m.stars = pick(SC.stars, md->stars);
    m.aurora = pick(SC.aurora, md->aurora);
    m.milky = pick(SC.milky, md->milky);
    float sky[64];
    look_sky(&m, k, sky);
    st_sky(sky);
    st_cloud_aspect(0.45f);
    look_env(&m);

    // lamps: brightness 1 lights a surface a metre away about as the sun at dusk does; the light of a lamp with a
    // visible bulb belongs to it (the bulb casts no shadow on its own light)
    float L[64 * LIGHT_FLOATS];
    int lob[64];
    for (int i = 0; i < SC.nlamp; i++) {
        const MLamp *l = &SC.lamp[i];
        V3 p = to_engine(l->p);
        float c = l->bright * 1.5f * SC.s * SC.s, range = sqrtf(maxf(l->bright, 0.01f) * 1.5f / 0.004f);
        float *q = L + i * LIGHT_FLOATS;
        q[LIGHT_POS] = p.x;
        q[LIGHT_POS + 1] = p.y;
        q[LIGHT_POS + 2] = p.z;
        q[LIGHT_RADIUS] = maxf(l->r * SC.s, 0.5f);
        q[LIGHT_COL] = l->col.x * c;
        q[LIGHT_COL + 1] = l->col.y * c;
        q[LIGHT_COL + 2] = l->col.z * c;
        q[LIGHT_RANGE] = range * SC.s;
        lob[i] = l->thing >= 0 ? l->thing + 1 : -1;
    }
    st_lights(SC.nlamp, L);
    st_set_light_objects(SC.nlamp, lob);
    st_light_budget(0);
    st_light_budget2(1, 1, 1);

    // the water, its sizes as in the example (shares of D: the fit puts every scene's foreground at the same depth)
    float w[48];
    memset(w, 0, sizeof w);
    if (SC.water) {
        float D = SC.D, rp = SC.ripples;
        w[WAT_RIPPLE_Z] = 0.07f * rp;
        w[WAT_RIPPLE_X] = 0.04f * rp;
        w[WAT_WAVELEN] = 0.021f * D;
        w[WAT_CELLS] = 6;
        w[WAT_REFL] = 1;
        w[WAT_F0] = 0.02f;
        w[WAT_TINT] = 0.92f;
        w[WAT_TINT + 1] = 0.95f;
        w[WAT_TINT + 2] = 1.0f;
        w[WAT_BODY] = SC.water_col.x;
        w[WAT_BODY + 1] = SC.water_col.y;
        w[WAT_BODY + 2] = SC.water_col.z;
        w[WAT_WIND] = 0.55f;
        w[WAT_WIND_FREQ] = 0.35f;
        w[WAT_MICRO] = 0.02f * rp;
        w[WAT_GLINT_ROUGH] = 0.12f;
        w[WAT_GLOW] = 0.3f;
        w[WAT_COVER] = SC.lilies;
        w[WAT_PIECE] = 0.009f * D;
        w[WAT_PIECE_COL] = 0.16f;
        w[WAT_PIECE_COL + 1] = 0.32f;
        w[WAT_PIECE_COL + 2] = 0.1f;
        w[WAT_PIECE_TYPE] = PIECE_PADS;
        w[WAT_GATHER] = 0.9f;
        w[WAT_GATHER_REACH] = 0.079f * D;
        w[WAT_SEED] = 3;
        w[WAT_PIECE_MIN] = 2.5f * k;
        w[WAT_RING] = 0.0018f * D;
        w[WAT_BLUR] = 0.004f;
        w[WAT_PIECE_COL2] = 0.85f;
        w[WAT_PIECE_COL2 + 1] = 0.45f;
        w[WAT_PIECE_COL2 + 2] = 0.6f;
        w[WAT_RING_COL] = w[WAT_RING_COL + 1] = w[WAT_RING_COL + 2] = 0.85f;
        w[WAT_SHEEN] = 0.4f;
        w[WAT_PATCHY] = 0.5f;
        w[WAT_SKY_SURF] = 1;
    }
    st_water(SC.water, SC.s * (SC.eye_h - SC.water_y), w);

    // the air: mist low over the ground or water, haze far off (amounts 0..1, densities in shares of D)
    float mist = pick(SC.mist, md->mist), haze = pick(SC.haze, md->haze);
    if (mist > 0 || haze > 0) {
        float f[32], D = SC.D;
        memset(f, 0, sizeof f);
        f[FOG_MIST] = 0.46f * mist / D;
        f[FOG_MIST_H] = 0.012f * D;
        f[FOG_HAZE] = 0.016f * haze / D;
        f[FOG_HAZE_H] = 0.43f * D;
        f[FOG_LUMP_SIZE] = 0.036f * D;
        f[FOG_LUMP_CELLS] = 3;
        f[FOG_LUMP_LEVEL] = 0.4f;
        f[FOG_LUMP_FLOOR] = 0.35f;
        f[FOG_G] = 0.55f;
        f[FOG_SKY_LIGHT] = 0.5f;
        f[FOG_DENSITY] = 1;
        f[FOG_ALBEDO] = 0.9f;
        f[FOG_ISO] = 0.25f;
        // beyond the farthest land the haze fades out, so the sky meets the land in its own colour (a long level ray
        // through haze with nothing behind it ends on a band of the haze's own colour).  The fog lives in the
        // squeezed world the eyes see, so the land's depth is taken there.
        float dfar = 41 * D;
        for (int i = 0; i < SC.nterr; i++) {
            float a, b;
            terrain_depths(&SC.terr[i], &a, &b);
            dfar = i ? maxf(dfar, b) : b;
        }
        f[FOG_FADE_Z0] = vis_depth(dfar) - D;
        f[FOG_FADE_Z1] = vis_depth(3 * dfar) - D;
        f[FOG_GLOW] = md->glow.x * 0.4f;
        f[FOG_GLOW + 1] = md->glow.y * 0.4f;
        f[FOG_GLOW + 2] = md->glow.z * 0.4f;
        f[FOG_GLOW_G] = 0.6f;
        f[FOG_SELF_SHADOW] = 1;
        f[FOG_OCTAVES] = 2;
        f[FOG_SHADOW_LEN] = 0.18f * D;
        f[FOG_VOL_SHADOW] = 1;
        st_fog_params(f);
        st_volumes(0, 0);
        st_fog_grid(32, SC.h / 6, 24, 0.3f * SC.E, 0.995f * SC.E);
    } else {
        float f[32] = {0};
        st_fog_params(f);
        st_volumes(0, 0);
        st_fog_off();
    }
}

// the whole scene into the engine
static int scene_build(void) {
    scene_fit();
    st_camera(SC.w, SC.h, SC.E, SC.D, SC.w / 2.0f, SC.YH);
    Mesh geo = {0};
    // the things (object id: thing + 1; 0 is the land)
    for (int i = 0; i < SC.ntri; i++) {
        const MTri *t = &SC.tri[i];
        const Thing *th = &SC.th[t->thing];
        if (th->fit < 0) continue;
        V3 p[3], nr[3];
        for (int k = 0; k < 3; k++) {
            p[k] = to_engine(V(t->p[k * 3], t->p[k * 3 + 1], t->p[k * 3 + 2]));
            nr[k] = dir_to_engine(V(t->n[k * 3], t->n[k * 3 + 1], t->n[k * 3 + 2]));
        }
        mesh_push(&geo, p, nr, t->uv, t->mat, t->thing + 1, t->fl | (th->fit == FIT_JOIN ? ST_F_CLIP : 0));
    }
    if (SC.ground) ground_build(0, &geo);
    for (int i = 0; i < SC.nterr; i++) terrain_build(&SC.terr[i], 0, &geo);
    int n = geo.n;
    // spheres (some bound implicit shapes)
    int ns = 0;
    float *sph = malloc(sizeof(float) * 4 * (SC.nsph + 1));
    int *smat = malloc(sizeof(int) * (SC.nsph + 1)), *sobj = malloc(sizeof(int) * (SC.nsph + 1));
    int *simp = malloc(sizeof(int) * (SC.nsph + 1));
    unsigned char *flags = malloc((size_t)n + SC.nsph + 1);
    for (int i = 0; i < SC.nsph; i++) {
        const MSph *s = &SC.sph[i];
        if (SC.th[s->thing].fit < 0) continue;
        V3 c = to_engine(s->c);
        sph[ns * 4] = c.x;
        sph[ns * 4 + 1] = c.y;
        sph[ns * 4 + 2] = c.z;
        sph[ns * 4 + 3] = s->r * SC.s;
        smat[ns] = s->mat;
        sobj[ns] = s->thing + 1;
        simp[ns] = s->imp;
        flags[n + ns] = s->fl | (s->imp >= 0 ? ST_F_IMPL : 0);
        ns++;
    }
    if (n) memcpy(flags, geo.fl, n);                    // (geo.fl is 0 with no triangle)
    st_geometry(n, geo.tri, geo.nv, geo.mat, geo.obj, ns, sph, smat, sobj, flags, geo.uv);

    // the implicit shapes: each program behind a transform from the engine's frame to its own unit space
    float *prog = malloc(sizeof(float) * IMPN * (SC.nprog + SC.nimp + 1)), *rows = calloc(16 * (SC.nimp + 1), 4);
    int np = 0;
    for (int i = 0; i < SC.nimp; i++) {
        const MImp *m = &SC.imp[i];
        float *x = prog + np * IMPN, sc = m->scale * SC.s;
        memset(x, 0, sizeof(float) * IMPN);
        x[0] = IM_XFORM;
        x[1] = 1;
        // field point = R^T F (p - c) / scale, F the flip of y between the metres frame and the engine's
        for (int r = 0; r < 3; r++) for (int c = 0; c < 3; c++)
            x[3 + r * 3 + c] = m->rot[c * 3 + r] * (c == 1 ? -1 : 1) / sc;
        V3 ce = to_engine(m->c);
        x[12] = ce.x;
        x[13] = ce.y;
        x[14] = ce.z;
        x[15] = sc;
        memcpy(rows + i * 16, m->row, sizeof m->row);
        rows[i * 16] = (float)np;
        np++;
        for (int j = 0; j < m->n; j++) {                  // its nodes, their children one further along
            float *y = prog + np * IMPN;
            memcpy(y, SC.prog + (m->first + j) * IMPN, sizeof(float) * IMPN);
            if (y[0] >= IM_UNION && y[0] < IM_MBULB) {
                y[1] += 1;
                y[2] += 1;
            }
            np++;
        }
    }
    st_implicits(SC.nimp, rows, np, prog, simp);

    // what it is made of (a scene with nothing in it still gets one, so the engine is never left without)
    if (!SC.nmat) scene_material("stone", 0, V(0, 0, 0), 0, 0);
    st_textures_clear();
    for (int i = 0; i < SC.nimg; i++) st_texture_add(SC.imgw[i], SC.imgh[i], SC.img[i]);
    float *M = malloc(sizeof(float) * MS * (SC.nmat + 1));
    for (int i = 0; i < SC.nmat; i++) look_material(&SC.mat[i], SC.s, M + (size_t)i * MS);
    st_materials(SC.nmat, M);
    st_set_footprints(1);
    snow_drift();
    st_warp_cw(SC.gamma, SC.dn);                    // (before the air: the fog lives in the squeezed world)
    scene_light();

    // optics, caustics
    int glass = 0, sun_up = SC.sun_el > 0;
    for (int i = 0; i < SC.nmat; i++) glass |= SC.mat[i].p.type == MT_GLASS || SC.mat[i].p.rough <= 0.1f;
    st_set_optics(glass, 1);
    st_caustics(glass && sun_up, 2.5f, 150, 1);
    const Quality *q = &QUALITY[SC.quality];
    st_quality(q->ns_sun, q->ns_ao, q->ns_light, q->ns_gloss, 0.06f, 1e9f, 0.75f);
    st_gi(q->gi, 6.0f);
    st_aa(q->aa);
    mesh_free(&geo);
    free(sph);
    free(smat);
    free(sobj);
    free(simp);
    free(flags);
    free(prog);
    free(rows);
    free(M);
    return n + ns;
}

// ------------------------------------------------------------------------------------------------------------------
// THE RENDER

typedef struct { float *rgb, *sep, *aux, *dep; float exposure; } Image;

// The exposure that brings the scene's middle tones to a mood's key: the log-average brightness of what the picture
// shows (lamps and the sun's glint left out), only nudged (x0.5 .. x2), so a night stays a night.
static float auto_exposure(const float *rgb, int n) {
    double sum = 0;
    int k = 0;
    for (int i = 0; i < n; i += 7) {
        float l = 0.2126f * rgb[i * 3] + 0.7152f * rgb[i * 3 + 1] + 0.0722f * rgb[i * 3 + 2];
        if (!(l > 0) || l > 50) continue;
        sum += logf(l + 1e-4f);
        k++;
    }
    if (!k) return 1;
    float key = expf((float)(sum / k)), want = SC.mood->env > 0.5f ? 0.16f : 0.07f;
    return clampf(want / key, 0.5f, 2);
}

static void scene_render(Image *im) {
    int W = SC.w, H = SC.h;
    const Quality *q = &QUALITY[SC.quality];
    im->rgb = calloc((size_t)W * H * 3, sizeof(float));
    im->sep = calloc((size_t)W * H, sizeof(float));
    im->aux = calloc((size_t)W * H * 9, sizeof(float));
    im->dep = calloc((size_t)W * H * 3, sizeof(float));
    st_set_depthbuf(im->dep);
    long st[4];
    time_t t0 = time(0);
    int band = H > 270 ? H / 54 : H;
    for (int y = 0; y < H; y += band) {
        int y1 = y + band < H ? y + band : H;
        st_render_aux(y, y1, q->os, q->os, im->rgb, im->sep, im->aux, st);
        double el = difftime(time(0), t0);
        if (isatty(2)) fprintf(stderr, "\rrendering: rows %d / %d, %.0f s, about %.0f s left   ", y1, H, el,
                               el * (H - y1) / y1);
    }
    fprintf(stderr, "%srendered in %.0f s\n", isatty(2) ? "\n" : "", difftime(time(0), t0));
    st_set_depthbuf(0);
    st_denoise_twin(W, 0, H, im->rgb, im->sep, im->aux, q->denoise, 4, 32, W / 1920.0f, W / 2.0f, 0.75f);
    im->exposure = auto_exposure(im->rgb, W * H) * SC.exposure;
}

static void image_free(Image *im) {
    free(im->rgb);
    free(im->sep);
    free(im->aux);
    free(im->dep);
}
