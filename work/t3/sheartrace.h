// sheartrace.h - a ray tracing core for worlds that repeat under a shear (wall-eyed stereogram worlds).
//
// The world is a canonical scene (triangles and spheres) plus every copy of it under the shear
//        T^n : (X, Y, Z) -> (X + n a Z, Y, Z).
// A ray is traced against the copies it passes through: each copy is the canonical scene seen by the ray mapped
// back by T^-n, a linear map, so distances along the ray stay the same.  The canonical scene is held in a wide
// bounding volume hierarchy (8 children per node, tested together with SIMD), its triangles and spheres in blocks of 8.
//
// Single header.  #define SHEARTRACE_IMPLEMENTATION in one C file before including it.  Uses AVX2 + FMA when the
// compiler targets them (-march=native on x86) and plain C otherwise.
#ifndef SHEARTRACE_H
#define SHEARTRACE_H
#include <stdint.h>

#ifdef __cplusplus
extern "C" {
#endif

// primitive flags (the engine's): 1 casts shadows, 2 glass, 4 emitter, 8 alpha-tested, 16 clipped to the central repeat
enum { ST_F_SHADOW = 1, ST_F_GLASS = 2, ST_F_EMIT = 4, ST_F_ALPHA = 8, ST_F_CLIP = 16, ST_F_VARY = 32, ST_F_IMPL = 64 };
// v28 IMPLICIT SURFACES: a sphere flagged ST_F_IMPL is only the bound of an implicit (signed distance) surface.  Where a
// ray (mapped into the canonical scene: o + t d, d not unit length) crosses the bound, the tree asks this function for
// the surface's first hit in (tmin, tmax): return 1 with *t (and u, v: free for the engine, e.g. an encoded normal).
typedef int (*st_implicit_fn)(void *user, int prim, const float o[3], const float d[3], float tmin, float tmax, int mode,
                              float *t, float *u, float *v);
// v23: the copy being traversed (thread-local), for filters that let a primitive exist in some copies only (ST_F_VARY)
int st_current_copy(void);
// trace modes: closest hit of anything / does anything that casts a shadow block the ray / closest glass
enum { ST_CLOSEST = 0, ST_SHADOW = 1, ST_GLASS = 2 };

typedef struct { float t, u, v; int prim, copy; } st_hit;
// a hit with a flagged primitive (ST_F_ALPHA or ST_F_CLIP) is kept only if this returns 0.  o, d: the ray mapped
// into the canonical scene, so o + t d is the point on the canonical primitive.
typedef int (*st_filter_fn)(void *user, int prim, float t, float u, float v, const float o[3], const float d[3]);

typedef struct st_scene st_scene;

// tv: ntri x 9 floats (v0, v1 - v0, v2 - v0); sph: nsph x 4 (centre, radius); flags: ntri + nsph bytes (triangles first)
st_scene *st_build(int ntri, const float *tv, int nsph, const float *sph, const unsigned char *flags, int threads);
void st_free(st_scene *s);
// the world: shear per copy a (= E / D) and the slab [bmin, bmax] the canonical scene fills (y and z are used)
void st_set_world(st_scene *s, float a, const float bmin[3], const float bmax[3]);
void st_set_filter(st_scene *s, st_filter_fn f, void *user);
void st_set_implicit(st_scene *s, st_implicit_fn f, void *user);
float st_copy_extent(const st_scene *s);                       // how far the canonical scene reaches, in copies
void st_set_copy_extent(st_scene *s, float c);
int st_nodes(const st_scene *s);

// trace the canonical scene alone
int st_trace(const st_scene *s, const float o[3], const float d[3], float tmin, float tmax, int mode, st_hit *h);
// trace the whole sheared world (every copy the ray crosses, nearest first)
int st_world(const st_scene *s, const float o[3], const float d[3], float tmin, float tmax, int mode, st_hit *h);

#ifdef __cplusplus
}
#endif
#endif  // SHEARTRACE_H

// =====================================================================================================================
#ifdef SHEARTRACE_IMPLEMENTATION
#include <math.h>
#include <stdlib.h>
#include <string.h>
#include <stdio.h>
#if defined(ST_PLAIN_C)                 // force the plain C path (for testing)
#elif defined(__AVX2__) && defined(__FMA__)
#include <immintrin.h>
#define ST_SIMD 1                      // 8 wide
#elif defined(__SSE2__) || defined(__aarch64__)
#define ST_SIMD4 1                     // 4 wide, each 8-wide block as two halves
#if defined(__SSE2__)
#include <emmintrin.h>
typedef __m128 st_f4;
#define st4_ld(p) _mm_load_ps(p)
#define st4_1(x) _mm_set1_ps(x)
#define st4_add _mm_add_ps
#define st4_sub _mm_sub_ps
#define st4_mul _mm_mul_ps
#define st4_div _mm_div_ps
#define st4_min _mm_min_ps
#define st4_max _mm_max_ps
#define st4_st(p, v) _mm_storeu_ps(p, v)
static inline unsigned st4_le(st_f4 a, st_f4 b) { return (unsigned)_mm_movemask_ps(_mm_cmple_ps(a, b)); }
static inline unsigned st4_lt(st_f4 a, st_f4 b) { return (unsigned)_mm_movemask_ps(_mm_cmplt_ps(a, b)); }
static inline st_f4 st4_abs(st_f4 a) { return _mm_andnot_ps(_mm_set1_ps(-0.0f), a); }
static inline st_f4 st4_sign(st_f4 a) { return _mm_and_ps(_mm_set1_ps(-0.0f), a); }
static inline st_f4 st4_xor(st_f4 a, st_f4 b) { return _mm_xor_ps(a, b); }
#else
#include <arm_neon.h>
typedef float32x4_t st_f4;
#define st4_ld(p) vld1q_f32(p)
#define st4_1(x) vdupq_n_f32(x)
#define st4_add vaddq_f32
#define st4_sub vsubq_f32
#define st4_mul vmulq_f32
#define st4_div vdivq_f32
#define st4_min vminq_f32
#define st4_max vmaxq_f32
#define st4_st(p, v) vst1q_f32(p, v)
static inline unsigned st4_bitsu(uint32x4_t m) { const uint32x4_t w = {1, 2, 4, 8}; return vaddvq_u32(vandq_u32(m, w)); }
static inline unsigned st4_le(st_f4 a, st_f4 b) { return st4_bitsu(vcleq_f32(a, b)); }
static inline unsigned st4_lt(st_f4 a, st_f4 b) { return st4_bitsu(vcltq_f32(a, b)); }
static inline st_f4 st4_abs(st_f4 a) { return vabsq_f32(a); }
static inline st_f4 st4_sign(st_f4 a) { return vreinterpretq_f32_u32(vandq_u32(vreinterpretq_u32_f32(a), vdupq_n_u32(0x80000000u))); }
static inline st_f4 st4_xor(st_f4 a, st_f4 b) { return vreinterpretq_f32_u32(veorq_u32(vreinterpretq_u32_f32(a), vreinterpretq_u32_f32(b))); }
#endif
#endif
#ifdef _OPENMP
#include <omp.h>
#endif

#define ST_LEAF 0x80000000u
#ifdef ST_STATS
long st_stat[8];       // 0 world calls, 1 copies traced, 2 nodes visited, 3 leaves visited, 4 lanes tested
#define ST_COUNT(i, n) (st_stat[i] += (n))
#else
#define ST_COUNT(i, n) ((void)0)
#endif
static const float *st__tv, *st__sp;      // the inputs, while building
#define ST_EMPTY 0xFFFFFFFFu

typedef struct {                  // 8 children, boxes as structure of arrays
    float lx[8], hx[8], ly[8], hy[8], lz[8], hz[8];
    uint32_t child[8];            // inner node index, ST_LEAF | block index, or ST_EMPTY
    uint8_t m[4];                 // children holding: [0] anything, [1] shadow casters, [2] glass
    uint8_t pad[28];
} st_node;                        // 256 bytes

typedef struct {                  // 8 triangles
    float v0x[8], v0y[8], v0z[8], e1x[8], e1y[8], e1z[8], e2x[8], e2y[8], e2z[8];
    int32_t prim[8];
    uint8_t m[4];                 // lanes: [0] valid, [1] shadow casters, [2] glass, [3] to be filtered
    uint8_t pad[28];
} st_tblock;                      // 352 bytes

typedef struct {                  // 8 spheres
    float cx[8], cy[8], cz[8], r[8];
    int32_t prim[8];
    uint8_t m[4];
    uint8_t imp;                  // v28: lanes that bound an implicit surface
    uint8_t pad[27];
} st_sblock;                      // 192 bytes

typedef struct { st_node *nodes; int nnodes, cap; void *blk; int nblk, blkcap; uint32_t root; uint8_t has[4]; } st_tree;

struct st_scene {
    st_tree tri, sph;
    int ntri, nsph;
    unsigned char *flags;
    float a, cext, bmin[3], bmax[3];
    st_filter_fn filter; void *fuser;
    st_implicit_fn impl; void *iuser;
};

// ------------------------------------------------------------------------------------------------------------- build
typedef struct { float lo[4], hi[4]; } __attribute__((aligned(16))) st_box;      // 4 wide, so growing is 2 vector ops
static inline void stb_empty(st_box *b) { for (int k = 0; k < 4; k++) { b->lo[k] = 1e30f; b->hi[k] = -1e30f; } }
static inline void stb_grow(st_box *b, const st_box *c) {
    for (int k = 0; k < 4; k++) { b->lo[k] = fminf(b->lo[k], c->lo[k]); b->hi[k] = fmaxf(b->hi[k], c->hi[k]); }
}
static inline float stb_area(const st_box *b) {
    float dx = b->hi[0] - b->lo[0], dy = b->hi[1] - b->lo[1], dz = b->hi[2] - b->lo[2];
    if (dx < 0 || dy < 0 || dz < 0) return 0;
    return dx * dy + dy * dz + dz * dx;
}
typedef struct { st_box box; int left, right; int first, count; } st_b2;    // binary node: leaf when count > 0
// The builder sorts the primitive references themselves (box, with the primitive's number in lo[3]), so every pass
// reads memory in order; the centre of a reference's box stands in for its centroid.
typedef struct { st_b2 *n; int nn, cap; st_box *ref; } st_b2tree;
static inline int stb_id(const st_box *r) { int i; memcpy(&i, &r->lo[3], 4); return i; }

static int stb_newnodes2(st_b2tree *T) {          // two children at once
    int i;
    #pragma omp atomic capture
    { i = T->nn; T->nn += 2; }
    return i;
}
#define ST_BINS 32
#define ST_MAXLEAF 8       // primitives in a leaf: one SIMD block
#define ST_GRAN 4          // the SAH counts leaves in blocks of 4
#define ST_TCOST 0.3f      // cost of a node visit against a block test
// binned SAH over box centres; leaves of up to ST_MAXLEAF primitives (one SIMD block); cost counts blocks of 4
static inline void stb_growc(st_box *cb, const st_box *r) {     // bounds of the box centres (times 2)
    for (int k = 0; k < 4; k++) { float c = r->lo[k] + r->hi[k]; cb->lo[k] = fminf(cb->lo[k], c); cb->hi[k] = fmaxf(cb->hi[k], c); }
}
static void stb_bounds(const st_box *R, int first, int count, st_box *box, st_box *cb) {
    stb_empty(box); stb_empty(cb);
    for (int i = first; i < first + count; i++) { stb_grow(box, &R[i]); stb_growc(cb, &R[i]); }
}
// box, cb: the bounds of the references and of their centres (the parent finds them while partitioning)
static void stb_build_rec(st_b2tree *T, int ni, int first, int count, int depth, st_box box, st_box cb) {
    st_box *R = T->ref;
    box.lo[3] = box.hi[3] = 0;
    st_b2 nd; nd.box = box; nd.left = nd.right = -1; nd.first = first; nd.count = count;
    if (count <= 2 || depth > 64) { T->n[ni] = nd; return; }
    float best = 1e30f; int bax = -1, bsplit = -1;
    float sc[3], ext[3];
    for (int a = 0; a < 3; a++) { ext[a] = cb.hi[a] - cb.lo[a]; sc[a] = ext[a] > 1e-12f ? ST_BINS / ext[a] : 0; }
    int bc[3][ST_BINS]; st_box bb[3][ST_BINS];
    memset(bc, 0, sizeof(bc));
    for (int a = 0; a < 3; a++) for (int q = 0; q < ST_BINS; q++) stb_empty(&bb[a][q]);
    for (int i = first; i < first + count; i++) {               // one pass bins all three axes
        for (int a = 0; a < 3; a++) {
            int q = (int)((R[i].lo[a] + R[i].hi[a] - cb.lo[a]) * sc[a]); q = q < 0 ? 0 : (q >= ST_BINS ? ST_BINS - 1 : q);
            bc[a][q]++; stb_grow(&bb[a][q], &R[i]);
        }
    }
    for (int a = 0; a < 3; a++) {
        if (ext[a] <= 1e-12f) continue;
        float la[ST_BINS]; int lc[ST_BINS]; st_box acc; stb_empty(&acc); int c = 0;
        for (int q = 0; q < ST_BINS; q++) { c += bc[a][q]; stb_grow(&acc, &bb[a][q]); la[q] = stb_area(&acc); lc[q] = c; }
        stb_empty(&acc); c = 0;
        for (int q = ST_BINS - 1; q > 0; q--) {
            c += bc[a][q]; stb_grow(&acc, &bb[a][q]);
            if (!c || !lc[q - 1]) continue;
            float cost = la[q - 1] * (float)((lc[q - 1] + ST_GRAN - 1) / ST_GRAN) + stb_area(&acc) * (float)((c + ST_GRAN - 1) / ST_GRAN);
            if (cost < best) { best = cost; bax = a; bsplit = q - 1; }
        }
    }
    float leafcost = stb_area(&box) * (float)((count + ST_GRAN - 1) / ST_GRAN), trav = ST_TCOST * stb_area(&box);
    if (count <= ST_MAXLEAF && (bax < 0 || best + trav >= leafcost)) { T->n[ni] = nd; return; }
    int mid; st_box lb, lcb, rb, rcb; stb_empty(&lb); stb_empty(&lcb); stb_empty(&rb); stb_empty(&rcb);
    if (bax >= 0) {
        float s = sc[bax], lo = cb.lo[bax];
        int i = first, j = first + count - 1;
        while (i <= j) {                     // partition, and grow each side's bounds on the way
            int q = (int)((R[i].lo[bax] + R[i].hi[bax] - lo) * s); q = q < 0 ? 0 : (q >= ST_BINS ? ST_BINS - 1 : q);
            if (q <= bsplit) { stb_grow(&lb, &R[i]); stb_growc(&lcb, &R[i]); i++; }
            else { st_box t = R[i]; R[i] = R[j]; R[j] = t; stb_grow(&rb, &R[j]); stb_growc(&rcb, &R[j]); j--; }
        }
        mid = i;
        if (mid == first || mid == first + count) { mid = first + count / 2; stb_bounds(R, first, mid - first, &lb, &lcb); stb_bounds(R, mid, first + count - mid, &rb, &rcb); }
    } else {                                  // all centres coincide: split the list
        mid = first + count / 2; stb_bounds(R, first, mid - first, &lb, &lcb); stb_bounds(R, mid, first + count - mid, &rb, &rcb);
    }
    int l = stb_newnodes2(T), r = l + 1;
    nd.left = l; nd.right = r; nd.first = -1; nd.count = 0;
    T->n[ni] = nd;
    if (count > 20000) {
        #pragma omp task
        stb_build_rec(T, l, first, mid - first, depth + 1, lb, lcb);
        #pragma omp task
        stb_build_rec(T, r, mid, first + count - mid, depth + 1, rb, rcb);
        #pragma omp taskwait
    } else {
        stb_build_rec(T, l, first, mid - first, depth + 1, lb, lcb);
        stb_build_rec(T, r, mid, first + count - mid, depth + 1, rb, rcb);
    }
}

static int st_tree_newnode(st_tree *t) {
    if (t->nnodes == t->cap) {
        int nc = t->cap ? t->cap * 2 : 256;
        st_node *nn = (st_node *)aligned_alloc(64, sizeof(st_node) * (size_t)nc);
        if (t->nnodes) memcpy(nn, t->nodes, sizeof(st_node) * (size_t)t->nnodes);
        free(t->nodes); t->nodes = nn; t->cap = nc;
    }
    return t->nnodes++;
}
static int st_tree_newblock(st_tree *t, size_t bsz) {
    if (t->nblk == t->blkcap) {
        int nc = t->blkcap ? t->blkcap * 2 : 256;
        void *nb = aligned_alloc(64, bsz * (size_t)nc);
        if (t->nblk) memcpy(nb, t->blk, bsz * (size_t)t->nblk);
        free(t->blk); t->blk = nb; t->blkcap = nc;
    }
    return t->nblk++;
}
// a leaf of the binary tree becomes one block; returns its reference and the flags it holds
static uint32_t st_make_leaf(st_scene *S, st_tree *t, int sphere, const st_b2tree *B, const st_b2 *b, uint8_t *fl) {
    int bi = st_tree_newblock(t, sphere ? sizeof(st_sblock) : sizeof(st_tblock));
    uint8_t m0 = 0, m1 = 0, m2 = 0, m3 = 0, all = 0;
    if (!sphere) {
        st_tblock *k = (st_tblock *)t->blk + bi; memset(k, 0, sizeof(*k));
        for (int i = 0; i < 8; i++) k->prim[i] = -1;
        for (int i = 0; i < b->count; i++) {
            int p = stb_id(&B->ref[b->first + i]);
            const float *v = st__tv + (size_t)p * 9;
            k->v0x[i] = v[0]; k->v0y[i] = v[1]; k->v0z[i] = v[2]; k->e1x[i] = v[3]; k->e1y[i] = v[4]; k->e1z[i] = v[5];
            k->e2x[i] = v[6]; k->e2y[i] = v[7]; k->e2z[i] = v[8]; k->prim[i] = p;
            uint8_t f = S->flags[p]; all |= f;
            m0 |= 1 << i; if (f & ST_F_SHADOW) m1 |= 1 << i; if (f & ST_F_GLASS) m2 |= 1 << i; if (f & (ST_F_ALPHA | ST_F_CLIP | ST_F_VARY)) m3 |= 1 << i;
        }
        k->m[0] = m0; k->m[1] = m1; k->m[2] = m2; k->m[3] = m3;
    } else {
        st_sblock *k = (st_sblock *)t->blk + bi; memset(k, 0, sizeof(*k));
        for (int i = 0; i < 8; i++) k->prim[i] = -1;
        for (int i = 0; i < b->count; i++) {
            int p = stb_id(&B->ref[b->first + i]);
            const float *v = st__sp + (size_t)p * 4;
            k->cx[i] = v[0]; k->cy[i] = v[1]; k->cz[i] = v[2]; k->r[i] = v[3]; k->prim[i] = S->ntri + p;
            uint8_t f = S->flags[S->ntri + p]; all |= f;
            m0 |= 1 << i; if (f & ST_F_SHADOW) m1 |= 1 << i; if (f & ST_F_GLASS) m2 |= 1 << i; if (f & (ST_F_ALPHA | ST_F_CLIP | ST_F_VARY)) m3 |= 1 << i;
            if (f & ST_F_IMPL) k->imp |= 1 << i;
        }
        k->m[0] = m0; k->m[1] = m1; k->m[2] = m2; k->m[3] = m3;
    }
    *fl = all;
    return ST_LEAF | (uint32_t)bi;
}
// collapse the binary tree into 8-wide nodes: open the largest child until there are 8
static uint32_t st_collapse(st_scene *S, st_tree *t, int sphere, const st_b2tree *B, int bn, uint8_t *fl_out) {
    const st_b2 *b = &B->n[bn];
    if (b->count > 0) return st_make_leaf(S, t, sphere, B, b, fl_out);
    int ch[8], nch = 2; ch[0] = b->left; ch[1] = b->right;
    while (nch < 8) {
        int bi = -1; float ba = -1;
        for (int i = 0; i < nch; i++) { const st_b2 *c = &B->n[ch[i]]; if (c->count == 0) { float ar = stb_area(&c->box); if (ar > ba) { ba = ar; bi = i; } } }
        if (bi < 0) break;
        int x = ch[bi]; ch[bi] = B->n[x].left; ch[nch++] = B->n[x].right;
    }
    int ni = st_tree_newnode(t);
    uint32_t refs[8]; uint8_t fls[8]; st_box boxes[8];
    for (int i = 0; i < nch; i++) { refs[i] = st_collapse(S, t, sphere, B, ch[i], &fls[i]); boxes[i] = B->n[ch[i]].box; }
    st_node *n = &t->nodes[ni];        // (the array may have moved while the children were built)
    uint8_t all = 0, m0 = 0, m1 = 0, m2 = 0;
    for (int i = 0; i < 8; i++) {
        if (i < nch) {
            n->lx[i] = boxes[i].lo[0]; n->hx[i] = boxes[i].hi[0]; n->ly[i] = boxes[i].lo[1]; n->hy[i] = boxes[i].hi[1];
            n->lz[i] = boxes[i].lo[2]; n->hz[i] = boxes[i].hi[2]; n->child[i] = refs[i];
            all |= fls[i]; m0 |= 1 << i; if (fls[i] & ST_F_SHADOW) m1 |= 1 << i; if (fls[i] & ST_F_GLASS) m2 |= 1 << i;
        } else {
            n->lx[i] = n->ly[i] = n->lz[i] = 1e30f; n->hx[i] = n->hy[i] = n->hz[i] = -1e30f; n->child[i] = ST_EMPTY;
        }
    }
    n->m[0] = m0; n->m[1] = m1; n->m[2] = m2; n->m[3] = 0;
    *fl_out = all;
    return (uint32_t)ni;
}
static void st_build_tree(st_scene *S, st_tree *t, int sphere, int n, st_box *ref) {
    memset(t, 0, sizeof(*t)); t->root = ST_EMPTY;
    if (n <= 0) return;
    st_b2tree B; memset(&B, 0, sizeof(B));
    B.ref = ref; B.cap = 2 * n + 16; B.n = (st_b2 *)malloc(sizeof(st_b2) * (size_t)B.cap); B.nn = 1;
    int root = 0; st_box box0, cb0; stb_bounds(ref, 0, n, &box0, &cb0);
    #pragma omp parallel
    #pragma omp single
    stb_build_rec(&B, root, 0, n, 0, box0, cb0);
    uint8_t fl;
    {   // as many blocks as binary leaves, fewer 8-wide nodes: allocate once
        int nl = 0; for (int i = 0; i < B.nn; i++) nl += B.n[i].count > 0;
        size_t bsz = sphere ? sizeof(st_sblock) : sizeof(st_tblock);
        t->blkcap = nl + 1; t->blk = aligned_alloc(64, bsz * (size_t)t->blkcap);
        t->cap = nl / 2 + 16; t->nodes = (st_node *)aligned_alloc(64, sizeof(st_node) * (size_t)t->cap);
    }
    if (B.n[root].count > 0) {           // the whole scene is one leaf: give it a node
        int ni = st_tree_newnode(t);
        uint32_t r = st_make_leaf(S, t, sphere, &B, &B.n[root], &fl);
        st_node *nd = &t->nodes[ni];
        for (int i = 0; i < 8; i++) { nd->lx[i] = nd->ly[i] = nd->lz[i] = 1e30f; nd->hx[i] = nd->hy[i] = nd->hz[i] = -1e30f; nd->child[i] = ST_EMPTY; }
        const st_box *bx = &B.n[root].box;
        nd->lx[0] = bx->lo[0]; nd->hx[0] = bx->hi[0]; nd->ly[0] = bx->lo[1]; nd->hy[0] = bx->hi[1]; nd->lz[0] = bx->lo[2]; nd->hz[0] = bx->hi[2];
        nd->child[0] = r; nd->m[0] = 1; nd->m[1] = (fl & ST_F_SHADOW) ? 1 : 0; nd->m[2] = (fl & ST_F_GLASS) ? 1 : 0; nd->m[3] = 0;
        t->root = (uint32_t)ni;
    } else t->root = st_collapse(S, t, sphere, &B, root, &fl);
    free(B.n);
    t->has[0] = 1; t->has[1] = (fl & ST_F_SHADOW) != 0; t->has[2] = (fl & ST_F_GLASS) != 0; t->has[3] = 0;
}

st_scene *st_build(int ntri, const float *tv, int nsph, const float *sph, const unsigned char *flags, int threads) {
    st_scene *S = (st_scene *)calloc(1, sizeof(st_scene));
    S->ntri = ntri; S->nsph = nsph;
    S->flags = (unsigned char *)malloc((size_t)ntri + nsph + 1); memcpy(S->flags, flags, (size_t)ntri + nsph);
    (void)threads;
    st__tv = tv; st__sp = sph;
    st_box *ref = (st_box *)aligned_alloc(64, sizeof(st_box) * (size_t)(ntri + nsph + 1));
    #pragma omp parallel for schedule(static)
    for (int p = 0; p < ntri; p++) {
        const float *t = tv + (size_t)p * 9;
        for (int k = 0; k < 3; k++) {
            float a = t[k], b = t[k] + t[3 + k], c = t[k] + t[6 + k];
            ref[p].lo[k] = fminf(a, fminf(b, c)); ref[p].hi[k] = fmaxf(a, fmaxf(b, c));
        }
        memcpy(&ref[p].lo[3], &p, 4); ref[p].hi[3] = 0;
    }
    st_build_tree(S, &S->tri, 0, ntri, ref);
    for (int p = 0; p < nsph; p++) {
        for (int k = 0; k < 3; k++) { ref[p].lo[k] = sph[p * 4 + k] - sph[p * 4 + 3]; ref[p].hi[k] = sph[p * 4 + k] + sph[p * 4 + 3]; }
        memcpy(&ref[p].lo[3], &p, 4); ref[p].hi[3] = 0;
    }
    st_build_tree(S, &S->sph, 1, nsph, ref);
    free(ref);
    st__tv = st__sp = 0;
    // how far the canonical scene reaches, in copies, is set by st_set_world
    return S;
}
void st_free(st_scene *S) {
    if (!S) return;
    free(S->tri.nodes); free(S->tri.blk); free(S->sph.nodes); free(S->sph.blk); free(S->flags); free(S);
}
int st_nodes(const st_scene *S) { return S->tri.nnodes + S->sph.nnodes; }
void st_set_filter(st_scene *S, st_filter_fn f, void *user) { S->filter = f; S->fuser = user; }
void st_set_implicit(st_scene *S, st_implicit_fn f, void *user) { S->impl = f; S->iuser = user; }
float st_copy_extent(const st_scene *S) { return S->cext; }
void st_set_copy_extent(st_scene *S, float c) { S->cext = c; }

// how far (in copies) every primitive that isn't clipped to its repeat reaches: max |X| / (a Z) over its points
static float st_reach_tree(const st_scene *S, const st_tree *t, int sphere) {
    float ce = 0;
    for (int b = 0; b < t->nblk; b++) {
        if (!sphere) {
            const st_tblock *k = (const st_tblock *)t->blk + b;
            for (int i = 0; i < 8; i++) {
                if (!(k->m[0] >> i & 1) || (S->flags[k->prim[i]] & ST_F_CLIP)) continue;
                float px[3] = {k->v0x[i], k->v0x[i] + k->e1x[i], k->v0x[i] + k->e2x[i]};
                float pz[3] = {k->v0z[i], k->v0z[i] + k->e1z[i], k->v0z[i] + k->e2z[i]};
                for (int q = 0; q < 3; q++) { float c = fabsf(px[q] / (S->a * fmaxf(pz[q], 1.0f))); if (c > ce) ce = c; }
            }
        } else {
            const st_sblock *k = (const st_sblock *)t->blk + b;
            for (int i = 0; i < 8; i++) {
                if (!(k->m[0] >> i & 1) || (S->flags[k->prim[i]] & ST_F_CLIP)) continue;
                float zmin = fmaxf(k->cz[i] - k->r[i], 1.0f), zmax = fmaxf(k->cz[i] + k->r[i], 1.0f);
                float x0 = k->cx[i] - k->r[i], x1 = k->cx[i] + k->r[i];
                float c1 = fmaxf(fabsf(x0 / (S->a * zmin)), fabsf(x1 / (S->a * zmin)));
                float c2 = fmaxf(fabsf(x0 / (S->a * zmax)), fabsf(x1 / (S->a * zmax)));
                ce = fmaxf(ce, fmaxf(c1, c2));
            }
        }
    }
    return ce;
}
void st_set_world(st_scene *S, float a, const float bmin[3], const float bmax[3]) {
    S->a = a;
    for (int k = 0; k < 3; k++) { S->bmin[k] = bmin[k]; S->bmax[k] = bmax[k]; }
    float ce = 0.5f, c1 = st_reach_tree(S, &S->tri, 0), c2 = st_reach_tree(S, &S->sph, 1);
    ce = fmaxf(ce, fmaxf(c1, c2));
    S->cext = ce + 0.02f;
}

// ---------------------------------------------------------------------------------------------------------- traverse
typedef struct { float o[3], d[3], rd[3]; int nx, ny, nz; } st_ray;
static inline float st_inv(float x) { return fabsf(x) > 1e-25f ? 1.0f / x : (x >= 0 ? 1e25f : -1e25f); }
static inline void st_ray_init(st_ray *r, const float o[3], const float d[3]) {
    for (int k = 0; k < 3; k++) { r->o[k] = o[k]; r->d[k] = d[k]; r->rd[k] = st_inv(d[k]); }
    // offsets (in floats, within a node) of the near and far planes of each slab
    r->nx = r->rd[0] >= 0 ? 0 : 8; r->ny = r->rd[1] >= 0 ? 16 : 24; r->nz = r->rd[2] >= 0 ? 32 : 40;
}

// 8 triangles at once (Moller-Trumbore).  Returns a lane mask of hits in (tmin, tmax); t, u, v per lane.  The test is
// made on the unnormalised quantities (u det, v det, t det), so the division is paid only when a lane hits, and not
// at all for a shadow ray (need_tuv = 0) unless a hit has to be filtered.
// Watertight in practice: each edge test allows the rounding error of the sums it is made of (a few float ulps of the
// sum of the terms' sizes), so a ray through an edge two triangles share hits at least one of them instead of slipping
// between both (which showed as pinholes along mesh edges, worst for small triangles far from the eye).
#define ST_EDGE_TOL 2.4e-6f
static inline unsigned st_tri8(const st_tblock *k, const st_ray *r, float tmin, float tmax, unsigned lanes, float *T, float *U, float *Vv, int need_tuv) {
#ifdef ST_SIMD
    const __m256 dx = _mm256_set1_ps(r->d[0]), dy = _mm256_set1_ps(r->d[1]), dz = _mm256_set1_ps(r->d[2]);
    const __m256 e1x = _mm256_load_ps(k->e1x), e1y = _mm256_load_ps(k->e1y), e1z = _mm256_load_ps(k->e1z);
    const __m256 e2x = _mm256_load_ps(k->e2x), e2y = _mm256_load_ps(k->e2y), e2z = _mm256_load_ps(k->e2z);
    __m256 px = _mm256_fmsub_ps(dy, e2z, _mm256_mul_ps(dz, e2y));
    __m256 py = _mm256_fmsub_ps(dz, e2x, _mm256_mul_ps(dx, e2z));
    __m256 pz = _mm256_fmsub_ps(dx, e2y, _mm256_mul_ps(dy, e2x));
    __m256 det = _mm256_fmadd_ps(e1x, px, _mm256_fmadd_ps(e1y, py, _mm256_mul_ps(e1z, pz)));
    const __m256 sgnm = _mm256_set1_ps(-0.0f);
    __m256 sg = _mm256_and_ps(det, sgnm), ad = _mm256_andnot_ps(sgnm, det);
    __m256 tx = _mm256_sub_ps(_mm256_set1_ps(r->o[0]), _mm256_load_ps(k->v0x));
    __m256 ty = _mm256_sub_ps(_mm256_set1_ps(r->o[1]), _mm256_load_ps(k->v0y));
    __m256 tz = _mm256_sub_ps(_mm256_set1_ps(r->o[2]), _mm256_load_ps(k->v0z));
    __m256 u = _mm256_xor_ps(_mm256_fmadd_ps(tx, px, _mm256_fmadd_ps(ty, py, _mm256_mul_ps(tz, pz))), sg);
    __m256 qx = _mm256_fmsub_ps(ty, e1z, _mm256_mul_ps(tz, e1y));
    __m256 qy = _mm256_fmsub_ps(tz, e1x, _mm256_mul_ps(tx, e1z));
    __m256 qz = _mm256_fmsub_ps(tx, e1y, _mm256_mul_ps(ty, e1x));
    __m256 v = _mm256_xor_ps(_mm256_fmadd_ps(dx, qx, _mm256_fmadd_ps(dy, qy, _mm256_mul_ps(dz, qz))), sg);
    __m256 t = _mm256_xor_ps(_mm256_fmadd_ps(e2x, qx, _mm256_fmadd_ps(e2y, qy, _mm256_mul_ps(e2z, qz))), sg);
    const __m256 zero = _mm256_setzero_ps(), tol = _mm256_set1_ps(ST_EDGE_TOL);
    __m256 eu = _mm256_mul_ps(tol, _mm256_add_ps(_mm256_andnot_ps(sgnm, _mm256_mul_ps(tx, px)), _mm256_add_ps(_mm256_andnot_ps(sgnm, _mm256_mul_ps(ty, py)), _mm256_andnot_ps(sgnm, _mm256_mul_ps(tz, pz)))));
    __m256 ev = _mm256_mul_ps(tol, _mm256_add_ps(_mm256_andnot_ps(sgnm, _mm256_mul_ps(dx, qx)), _mm256_add_ps(_mm256_andnot_ps(sgnm, _mm256_mul_ps(dy, qy)), _mm256_andnot_ps(sgnm, _mm256_mul_ps(dz, qz)))));
    __m256 ok = _mm256_cmp_ps(ad, _mm256_set1_ps(1e-20f), _CMP_GE_OQ);
    ok = _mm256_and_ps(ok, _mm256_cmp_ps(_mm256_add_ps(u, eu), zero, _CMP_GE_OQ));
    ok = _mm256_and_ps(ok, _mm256_cmp_ps(_mm256_add_ps(v, ev), zero, _CMP_GE_OQ));
    ok = _mm256_and_ps(ok, _mm256_cmp_ps(_mm256_add_ps(u, v), _mm256_add_ps(ad, _mm256_add_ps(eu, ev)), _CMP_LE_OQ));
    ok = _mm256_and_ps(ok, _mm256_cmp_ps(t, _mm256_mul_ps(_mm256_set1_ps(tmin), ad), _CMP_GT_OQ));
    ok = _mm256_and_ps(ok, _mm256_cmp_ps(t, _mm256_mul_ps(_mm256_set1_ps(tmax), ad), _CMP_LT_OQ));
    unsigned m = (unsigned)_mm256_movemask_ps(ok) & lanes;
    if (m && (need_tuv || (k->m[3] & m))) {
        __m256 inv = _mm256_div_ps(_mm256_set1_ps(1.0f), ad);
        _mm256_storeu_ps(T, _mm256_mul_ps(t, inv)); _mm256_storeu_ps(U, _mm256_mul_ps(u, inv)); _mm256_storeu_ps(Vv, _mm256_mul_ps(v, inv));
    }
    return m;
#elif defined(ST_SIMD4)
    unsigned m = 0;
    const st_f4 dx = st4_1(r->d[0]), dy = st4_1(r->d[1]), dz = st4_1(r->d[2]), ox = st4_1(r->o[0]), oy = st4_1(r->o[1]), oz = st4_1(r->o[2]);
    const st_f4 zero = st4_1(0.0f), eps = st4_1(1e-20f), vtmin = st4_1(tmin), vtmax = st4_1(tmax);
    st_f4 sT[2], sU[2], sV[2], sA[2];
    for (int hh = 0; hh < 2; hh++) {
        if (!((lanes >> (4 * hh)) & 15)) { sA[hh] = st4_1(1.0f); sT[hh] = sU[hh] = sV[hh] = zero; continue; }
        int o4 = 4 * hh;
        st_f4 e1x = st4_ld(k->e1x + o4), e1y = st4_ld(k->e1y + o4), e1z = st4_ld(k->e1z + o4);
        st_f4 e2x = st4_ld(k->e2x + o4), e2y = st4_ld(k->e2y + o4), e2z = st4_ld(k->e2z + o4);
        st_f4 px = st4_sub(st4_mul(dy, e2z), st4_mul(dz, e2y)), py = st4_sub(st4_mul(dz, e2x), st4_mul(dx, e2z)), pz = st4_sub(st4_mul(dx, e2y), st4_mul(dy, e2x));
        st_f4 det = st4_add(st4_add(st4_mul(e1x, px), st4_mul(e1y, py)), st4_mul(e1z, pz));
        st_f4 sg = st4_sign(det), ad = st4_abs(det);
        st_f4 tx = st4_sub(ox, st4_ld(k->v0x + o4)), ty = st4_sub(oy, st4_ld(k->v0y + o4)), tz = st4_sub(oz, st4_ld(k->v0z + o4));
        st_f4 u = st4_xor(st4_add(st4_add(st4_mul(tx, px), st4_mul(ty, py)), st4_mul(tz, pz)), sg);
        st_f4 qx = st4_sub(st4_mul(ty, e1z), st4_mul(tz, e1y)), qy = st4_sub(st4_mul(tz, e1x), st4_mul(tx, e1z)), qz = st4_sub(st4_mul(tx, e1y), st4_mul(ty, e1x));
        st_f4 v = st4_xor(st4_add(st4_add(st4_mul(dx, qx), st4_mul(dy, qy)), st4_mul(dz, qz)), sg);
        st_f4 t = st4_xor(st4_add(st4_add(st4_mul(e2x, qx), st4_mul(e2y, qy)), st4_mul(e2z, qz)), sg);
        st_f4 tol = st4_1(ST_EDGE_TOL);
        st_f4 eu = st4_mul(tol, st4_add(st4_add(st4_abs(st4_mul(tx, px)), st4_abs(st4_mul(ty, py))), st4_abs(st4_mul(tz, pz))));
        st_f4 ev = st4_mul(tol, st4_add(st4_add(st4_abs(st4_mul(dx, qx)), st4_abs(st4_mul(dy, qy))), st4_abs(st4_mul(dz, qz))));
        unsigned ok = st4_le(eps, ad) & st4_le(zero, st4_add(u, eu)) & st4_le(zero, st4_add(v, ev)) & st4_le(st4_add(u, v), st4_add(ad, st4_add(eu, ev)))
                    & st4_lt(st4_mul(vtmin, ad), t) & st4_lt(t, st4_mul(vtmax, ad));
        m |= ok << o4; sT[hh] = t; sU[hh] = u; sV[hh] = v; sA[hh] = ad;
    }
    m &= lanes;
    if (m && (need_tuv || (k->m[3] & m))) {
        for (int hh = 0; hh < 2; hh++) {
            st_f4 inv = st4_div(st4_1(1.0f), sA[hh]);
            st4_st(T + 4 * hh, st4_mul(sT[hh], inv)); st4_st(U + 4 * hh, st4_mul(sU[hh], inv)); st4_st(Vv + 4 * hh, st4_mul(sV[hh], inv));
        }
    }
    return m;
#else
    unsigned m = 0; (void)need_tuv;
    for (int i = 0; i < 8; i++) {
        if (!(lanes >> i & 1)) continue;
        float e1[3] = {k->e1x[i], k->e1y[i], k->e1z[i]}, e2[3] = {k->e2x[i], k->e2y[i], k->e2z[i]};
        float p[3] = {r->d[1] * e2[2] - r->d[2] * e2[1], r->d[2] * e2[0] - r->d[0] * e2[2], r->d[0] * e2[1] - r->d[1] * e2[0]};
        float det = e1[0] * p[0] + e1[1] * p[1] + e1[2] * p[2];
        if (fabsf(det) < 1e-20f) continue;
        float inv = 1.0f / det, tv[3] = {r->o[0] - k->v0x[i], r->o[1] - k->v0y[i], r->o[2] - k->v0z[i]};
        float ai = fabsf(inv);
        float eu = ST_EDGE_TOL * (fabsf(tv[0] * p[0]) + fabsf(tv[1] * p[1]) + fabsf(tv[2] * p[2])) * ai;
        float u = (tv[0] * p[0] + tv[1] * p[1] + tv[2] * p[2]) * inv; if (u < -eu || u > 1 + eu) continue;
        float q[3] = {tv[1] * e1[2] - tv[2] * e1[1], tv[2] * e1[0] - tv[0] * e1[2], tv[0] * e1[1] - tv[1] * e1[0]};
        float ev = ST_EDGE_TOL * (fabsf(r->d[0] * q[0]) + fabsf(r->d[1] * q[1]) + fabsf(r->d[2] * q[2])) * ai;
        float v = (r->d[0] * q[0] + r->d[1] * q[1] + r->d[2] * q[2]) * inv; if (v < -ev || u + v > 1 + eu + ev) continue;
        float t = (e2[0] * q[0] + e2[1] * q[1] + e2[2] * q[2]) * inv; if (t <= tmin || t >= tmax) continue;
        T[i] = t; U[i] = u; Vv[i] = v; m |= 1u << i;
    }
    return m;
#endif
}
// 8 spheres at once: the nearer crossing in (tmin, tmax), else the farther one
static inline unsigned st_sph8(const st_sblock *k, const st_ray *r, float tmin, float tmax, unsigned lanes, float *T) {
    unsigned m = 0;
    float a = r->d[0] * r->d[0] + r->d[1] * r->d[1] + r->d[2] * r->d[2];
    for (int i = 0; i < 8; i++) {
        if (!(lanes >> i & 1)) continue;
        float oc[3] = {r->o[0] - k->cx[i], r->o[1] - k->cy[i], r->o[2] - k->cz[i]};
        float b = oc[0] * r->d[0] + oc[1] * r->d[1] + oc[2] * r->d[2], c = oc[0] * oc[0] + oc[1] * oc[1] + oc[2] * oc[2] - k->r[i] * k->r[i];
        float disc = b * b - a * c; if (disc < 0) continue;
        float sq = sqrtf(disc), t0 = (-b - sq) / a, t1 = (-b + sq) / a;
        if (t0 > tmin && t0 < tmax) { T[i] = t0; m |= 1u << i; }
        else if (t1 > tmin && t1 < tmax) { T[i] = t1; m |= 1u << i; }
    }
    return m;
}

// the closest hit in a tree, or (mode ST_SHADOW) any blocking hit.  h->t holds the bound on entry.
#define ST_INLINE static inline __attribute__((always_inline))
ST_INLINE int st_trace_tree(const st_scene *S, const st_tree *t, int sphere, const st_ray *r, float tmin, float *best,
                         const int mode, st_hit *h) {
    if (t->root == ST_EMPTY || !t->has[mode]) return 0;
    struct { uint32_t ref; float t; } stack[256];
    int sp = 0, found = 0;
    uint32_t ref = t->root;
#ifdef ST_SIMD
    const __m256 rdx = _mm256_set1_ps(r->rd[0]), rdy = _mm256_set1_ps(r->rd[1]), rdz = _mm256_set1_ps(r->rd[2]);
    const __m256 orx = _mm256_set1_ps(r->o[0] * r->rd[0]), ory = _mm256_set1_ps(r->o[1] * r->rd[1]), orz = _mm256_set1_ps(r->o[2] * r->rd[2]);
    const __m256 vtmin = _mm256_set1_ps(tmin);
#elif defined(ST_SIMD4)
    const st_f4 qrx = st4_1(r->rd[0]), qry = st4_1(r->rd[1]), qrz = st4_1(r->rd[2]);
    const st_f4 qox = st4_1(r->o[0]), qoy = st4_1(r->o[1]), qoz = st4_1(r->o[2]), qtmin = st4_1(tmin);
#endif
    const int fx = r->nx ^ 8, fy = r->ny ^ 8, fz = r->nz ^ 8;
    for (;;) {
        if (!(ref & ST_LEAF)) {
            const st_node *n = &t->nodes[ref]; ST_COUNT(2, 1);
            const float *base = (const float *)n;
            unsigned mask; float tn[8];
#ifdef ST_SIMD
            __m256 tnx = _mm256_fmsub_ps(_mm256_load_ps(base + r->nx), rdx, orx);
            __m256 tny = _mm256_fmsub_ps(_mm256_load_ps(base + r->ny), rdy, ory);
            __m256 tnz = _mm256_fmsub_ps(_mm256_load_ps(base + r->nz), rdz, orz);
            __m256 tfx = _mm256_fmsub_ps(_mm256_load_ps(base + fx), rdx, orx);
            __m256 tfy = _mm256_fmsub_ps(_mm256_load_ps(base + fy), rdy, ory);
            __m256 tfz = _mm256_fmsub_ps(_mm256_load_ps(base + fz), rdz, orz);
            __m256 vn = _mm256_max_ps(_mm256_max_ps(tnx, tny), _mm256_max_ps(tnz, vtmin));
            __m256 vf = _mm256_min_ps(_mm256_min_ps(tfx, tfy), _mm256_min_ps(tfz, _mm256_set1_ps(*best)));
            mask = (unsigned)_mm256_movemask_ps(_mm256_cmp_ps(vn, vf, _CMP_LE_OQ)) & n->m[mode];
            if (mode != ST_SHADOW && (mask & (mask - 1))) _mm256_storeu_ps(tn, vn);
#elif defined(ST_SIMD4)
            mask = 0;
            for (int hh = 0; hh < 2; hh++) {
                int o4 = 4 * hh;
                st_f4 tnx = st4_mul(st4_sub(st4_ld(base + r->nx + o4), qox), qrx), tfx = st4_mul(st4_sub(st4_ld(base + fx + o4), qox), qrx);
                st_f4 tny = st4_mul(st4_sub(st4_ld(base + r->ny + o4), qoy), qry), tfy = st4_mul(st4_sub(st4_ld(base + fy + o4), qoy), qry);
                st_f4 tnz = st4_mul(st4_sub(st4_ld(base + r->nz + o4), qoz), qrz), tfz = st4_mul(st4_sub(st4_ld(base + fz + o4), qoz), qrz);
                st_f4 vn = st4_max(st4_max(tnx, tny), st4_max(tnz, qtmin));
                st_f4 vf = st4_min(st4_min(tfx, tfy), st4_min(tfz, st4_1(*best)));
                mask |= st4_le(vn, vf) << o4;
                if (mode != ST_SHADOW) st4_st(tn + o4, vn);
            }
            mask &= n->m[mode];
#else
            mask = 0;
            for (int i = 0; i < 8; i++) {
                float a0 = (base[r->nx + i] - r->o[0]) * r->rd[0], a1 = (base[fx + i] - r->o[0]) * r->rd[0];
                float b0 = (base[r->ny + i] - r->o[1]) * r->rd[1], b1 = (base[fy + i] - r->o[1]) * r->rd[1];
                float c0 = (base[r->nz + i] - r->o[2]) * r->rd[2], c1 = (base[fz + i] - r->o[2]) * r->rd[2];
                float lo = fmaxf(fmaxf(a0, b0), fmaxf(c0, tmin)), hi = fminf(fminf(a1, b1), fminf(c1, *best));
                tn[i] = lo; if (lo <= hi) mask |= 1u << i;
            }
            mask &= n->m[mode];
#endif
            if (!mask) goto pop;
            int cnt = __builtin_popcount(mask);
            if (cnt == 1) { int i = __builtin_ctz(mask); ref = n->child[i]; continue; }
            if (mode == ST_SHADOW) {                // any blocker will do: no ordering, push all but one
                int i = __builtin_ctz(mask); mask &= mask - 1; ref = n->child[i];
                while (mask) { int j = __builtin_ctz(mask); mask &= mask - 1; stack[sp].ref = n->child[j]; stack[sp].t = -1e30f; sp++; }
                continue;
            }
            // nearest first: push the others farthest first
            uint32_t cr[8]; float ct[8]; int c = 0;
            while (mask) {
                int j = __builtin_ctz(mask); mask &= mask - 1;
                float tj = tn[j]; uint32_t rj = n->child[j]; int q = c++;
                while (q > 0 && ct[q - 1] < tj) { ct[q] = ct[q - 1]; cr[q] = cr[q - 1]; q--; }
                ct[q] = tj; cr[q] = rj;
            }
            for (int q = 0; q < c - 1; q++) { stack[sp].ref = cr[q]; stack[sp].t = ct[q]; sp++; }
            ref = cr[c - 1];
            continue;
        } else {
            unsigned bi = ref & ~ST_LEAF; ST_COUNT(3, 1);
            float T[8], U[8], Vv[8];
            if (!sphere) {
                const st_tblock *k = (const st_tblock *)t->blk + bi;
                unsigned m = st_tri8(k, r, tmin, *best, k->m[mode], T, U, Vv, mode != ST_SHADOW);
                if (m && mode == ST_SHADOW && !(k->m[3] & m)) {            // any unfiltered hit blocks the ray
                    int bl = __builtin_ctz(m); h->t = 0; h->u = h->v = 0; h->prim = k->prim[bl]; return 1;
                }
                while (m) {
                    int bl = __builtin_ctz(m);
                    for (unsigned mm = m & (m - 1); mm; mm &= mm - 1) { int j = __builtin_ctz(mm); if (T[j] < T[bl]) bl = j; }
                    if ((k->m[3] >> bl & 1) && S->filter && S->filter(S->fuser, k->prim[bl], T[bl], U[bl], Vv[bl], r->o, r->d)) { m &= ~(1u << bl); continue; }
                    *best = T[bl]; h->t = T[bl]; h->u = U[bl]; h->v = Vv[bl]; h->prim = k->prim[bl]; found = 1;
                    if (mode == ST_SHADOW) return 1;
                    break;
                }
            } else {
                const st_sblock *k = (const st_sblock *)t->blk + bi;
                unsigned mi = k->m[mode] & k->imp;
                if (mi && S->impl) {                    // v28: implicit surfaces inside their bounding spheres
                    while (mi) {
                        int i = __builtin_ctz(mi); mi &= mi - 1;
                        float ti, ui, vi;
                        if (!S->impl(S->iuser, k->prim[i], r->o, r->d, tmin, *best, mode, &ti, &ui, &vi)) continue;
                        if ((k->m[3] >> i & 1) && S->filter && S->filter(S->fuser, k->prim[i], ti, ui, vi, r->o, r->d)) continue;
                        *best = ti; h->t = ti; h->u = ui; h->v = vi; h->prim = k->prim[i]; found = 1;
                        if (mode == ST_SHADOW) return 1;
                    }
                }
                unsigned m = st_sph8(k, r, tmin, *best, k->m[mode] & ~k->imp, T);
                while (m) {
                    int bl = __builtin_ctz(m);
                    for (unsigned mm = m & (m - 1); mm; mm &= mm - 1) { int j = __builtin_ctz(mm); if (T[j] < T[bl]) bl = j; }
                    if ((k->m[3] >> bl & 1) && S->filter && S->filter(S->fuser, k->prim[bl], T[bl], 0, 0, r->o, r->d)) { m &= ~(1u << bl); continue; }
                    *best = T[bl]; h->t = T[bl]; h->u = 0; h->v = 0; h->prim = k->prim[bl]; found = 1;
                    if (mode == ST_SHADOW) return 1;
                    break;
                }
            }
        }
    pop:
        for (;;) {
            if (!sp) return found;
            sp--;
            if (stack[sp].t <= *best) { ref = stack[sp].ref; break; }
        }
    }
}

static __thread int st__copy;
int st_current_copy(void) { return st__copy; }
int st_trace(const st_scene *S, const float o[3], const float d[3], float tmin, float tmax, int mode, st_hit *h) {
    st_ray r; st_ray_init(&r, o, d); st__copy = 0;
    float best = tmax; int f = 0;
    if (S->tri.has[mode]) f |= st_trace_tree(S, &S->tri, 0, &r, tmin, &best, mode, h);
    if (f && mode == ST_SHADOW) return 1;
    if (S->sph.has[mode]) f |= st_trace_tree(S, &S->sph, 1, &r, tmin, &best, mode, h);
    return f;
}

// ------------------------------------------------------------------------------------------------------------- world
static inline float st_copyc(const st_scene *S, const float p[3]) { return p[0] / (S->a * p[2]); }
static inline int st_t_at_c(const st_scene *S, const float o[3], const float d[3], float k, float *t) {
    float den = d[0] - k * S->a * d[2];
    if (fabsf(den) < 1e-12f) return 0;
    *t = (k * S->a * o[2] - o[0]) / den; return 1;
}
static inline void st_ray_copy(st_ray *r, const float o[3], const float d[3], float sh_o, float sh_d, float rd1, float rd2) {
    r->o[0] = o[0] - sh_o; r->o[1] = o[1]; r->o[2] = o[2];
    r->d[0] = d[0] - sh_d; r->d[1] = d[1]; r->d[2] = d[2];
    r->rd[0] = st_inv(r->d[0]); r->rd[1] = rd1; r->rd[2] = rd2;
    r->nx = r->rd[0] >= 0 ? 0 : 8; r->ny = rd1 >= 0 ? 16 : 24; r->nz = rd2 >= 0 ? 32 : 40;
}
// Every copy the ray crosses, nearest first.  The copy coordinate c = X / (a Z) is monotonic along the ray where Z > 0,
// so the copies come in order of their number; each one's stretch of the ray is worked out only when it is reached.
ST_INLINE int st_world_m(const st_scene *S, const float o[3], const float d[3], float tmin, float best, const int mode, st_hit *h, int found) {
    float rd1 = st_inv(d[1]), rd2 = st_inv(d[2]);
    float t0 = tmin, t1 = best;
    if (fabsf(d[1]) > 1e-20f) { float a = (S->bmin[1] - o[1]) * rd1, b = (S->bmax[1] - o[1]) * rd1; t0 = fmaxf(t0, fminf(a, b)); t1 = fminf(t1, fmaxf(a, b)); }
    else if (o[1] < S->bmin[1] || o[1] > S->bmax[1]) return found;
    if (fabsf(d[2]) > 1e-20f) { float a = (S->bmin[2] - o[2]) * rd2, b = (S->bmax[2] - o[2]) * rd2; t0 = fmaxf(t0, fminf(a, b)); t1 = fminf(t1, fmaxf(a, b)); }
    else if (o[2] < S->bmin[2] || o[2] > S->bmax[2]) return found;
    if (t0 >= t1) return found;
    const float A = S->a, CE = S->cext;
    float za = o[2] + d[2] * t0, zb = o[2] + d[2] * t1;
    float ca = (o[0] + d[0] * t0) / (A * za), cb = (o[0] + d[0] * t1) / (A * zb);
    int up = ca <= cb; float cmin = up ? ca : cb, cmax = up ? cb : ca;
    int nlo = (int)floorf(cmin - CE), nhi = (int)ceilf(cmax + CE);
    if (nhi - nlo > 40) { if (up) nhi = nlo + 40; else nlo = nhi - 40; }       // the copies nearest the ray's start
    const float al = A * o[2], ga = A * d[2];          // t at copy coordinate c: (c al - o.x) / (d.x - c ga)
    if (mode == ST_SHADOW) {
        // a shadow ray usually crosses every copy (most are not blocked): work out all their stretches first, so the
        // divisions overlap each other, then trace them
        float TL[48], TH[48], RX[48]; int NN[48], cnt = 0;
        for (int k = 0, nk = nhi - nlo; k <= nk; k++) {
            int n = up ? nlo + k : nhi - k;
            float clo = fmaxf(cmin, n - CE), chi = fminf(cmax, n + CE);
            if (clo > chi) continue;
            float lo = t0, hi = t1, dl = d[0] - clo * ga, dh = d[0] - chi * ga;
            if (fabsf(dl) >= 1e-12f && fabsf(dh) >= 1e-12f) {
                float ta = (clo * al - o[0]) / dl, tb = (chi * al - o[0]) / dh;
                lo = fmaxf(t0, fminf(ta, tb)); hi = fminf(t1, fmaxf(ta, tb));
            }
            float mg = 2e-3f * (hi - lo) + 1e-3f * (fabsf(lo) + 1);
            TL[cnt] = fmaxf(t0, lo - mg); TH[cnt] = fminf(t1, hi + mg); RX[cnt] = st_inv(d[0] - (float)n * ga); NN[cnt] = n; cnt++;
        }
        for (int i = 0; i < cnt; i++) {
            if (TL[i] >= best) break;
            int n = NN[i]; st_ray r; st__copy = n;
            r.o[0] = o[0] - (float)n * al; r.o[1] = o[1]; r.o[2] = o[2];
            r.d[0] = d[0] - (float)n * ga; r.d[1] = d[1]; r.d[2] = d[2];
            r.rd[0] = RX[i]; r.rd[1] = rd1; r.rd[2] = rd2;
            r.nx = r.rd[0] >= 0 ? 0 : 8; r.ny = rd1 >= 0 ? 16 : 24; r.nz = rd2 >= 0 ? 32 : 40;
            float ts = fmaxf(tmin, TL[i]), b = fminf(best, TH[i]); st_hit hh;
            if (S->tri.has[mode] && st_trace_tree(S, &S->tri, 0, &r, ts, &b, mode, &hh)) { *h = hh; h->copy = n; return 1; }
            if (S->sph.has[mode] && st_trace_tree(S, &S->sph, 1, &r, ts, &b, mode, &hh)) { *h = hh; h->copy = n; return 1; }
        }
        return found;
    }
    for (int k = 0, nk = nhi - nlo; k <= nk; k++) {
        int n = up ? nlo + k : nhi - k;
        float clo = fmaxf(cmin, n - CE), chi = fminf(cmax, n + CE);
        if (clo > chi) continue;
        float lo = t0, hi = t1;
        float dl = d[0] - clo * ga, dh = d[0] - chi * ga;
        if (fabsf(dl) >= 1e-12f && fabsf(dh) >= 1e-12f) {
            float ta = (clo * al - o[0]) / dl, tb = (chi * al - o[0]) / dh;
            lo = fmaxf(t0, fminf(ta, tb)); hi = fminf(t1, fmaxf(ta, tb));
        }
        float mg = 2e-3f * (hi - lo) + 1e-3f * (fabsf(lo) + 1);
        float tl = fmaxf(t0, lo - mg), th = fminf(t1, hi + mg);
        if (tl >= best) break;
        ST_COUNT(1, 1);
        st_ray r; st__copy = n;
        r.o[0] = o[0] - (float)n * al; r.o[1] = o[1]; r.o[2] = o[2];
        r.d[0] = d[0] - (float)n * ga; r.d[1] = d[1]; r.d[2] = d[2];
        r.rd[0] = st_inv(r.d[0]); r.rd[1] = rd1; r.rd[2] = rd2;
        r.nx = r.rd[0] >= 0 ? 0 : 8; r.ny = rd1 >= 0 ? 16 : 24; r.nz = rd2 >= 0 ? 32 : 40;
        float ts = fmaxf(tmin, tl), b = fminf(best, th);
        st_hit hh; int f = 0;
        if (S->tri.has[mode]) {
            f = st_trace_tree(S, &S->tri, 0, &r, ts, &b, mode, &hh);
            if (f && mode == ST_SHADOW) { *h = hh; h->copy = n; return 1; }
        }
        if (S->sph.has[mode]) {
            int g = st_trace_tree(S, &S->sph, 1, &r, ts, &b, mode, &hh);
            if (g && mode == ST_SHADOW) { *h = hh; h->copy = n; return 1; }
            f |= g;
        }
        if (f) { best = b; *h = hh; h->copy = n; found = 1; }
    }
    ST_COUNT(0, 1);
    return found;
}
static int st_world_closest(const st_scene *S, const float o[3], const float d[3], float tmin, float best, st_hit *h, int found) { return st_world_m(S, o, d, tmin, best, ST_CLOSEST, h, found); }
static int st_world_shadow(const st_scene *S, const float o[3], const float d[3], float tmin, float best, st_hit *h, int found) { return st_world_m(S, o, d, tmin, best, ST_SHADOW, h, found); }
static int st_world_glass(const st_scene *S, const float o[3], const float d[3], float tmin, float best, st_hit *h, int found) { return st_world_m(S, o, d, tmin, best, ST_GLASS, h, found); }
static inline int st_world_from(const st_scene *S, const float o[3], const float d[3], float tmin, float best, int mode, st_hit *h, int found) {
    if (mode == ST_SHADOW) return st_world_shadow(S, o, d, tmin, best, h, found);
    if (mode == ST_GLASS) return st_world_glass(S, o, d, tmin, best, h, found);
    return st_world_closest(S, o, d, tmin, best, h, found);
}
int st_world(const st_scene *S, const float o[3], const float d[3], float tmin, float tmax, int mode, st_hit *h) {
    return st_world_from(S, o, d, tmin, tmax, mode, h, 0);
}
#endif  // SHEARTRACE_IMPLEMENTATION