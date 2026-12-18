// scene.h - the scene: every array and setting the renderer reads (one scene per process).  Part of stracer.c (a unity build): included in order, never on its own.

// ------------------------------------------------------------------------------------------------------------------
// the scene (one per process)
static int W, H; static float E, D, A, XC, YH;
static int NTRI, NSPH, NPRIM;
static float *TV;            // NTRI*9: v0, e1, e2
static float *TN;            // NTRI*9: vertex normals n0, n1, n2
static int *TM, *TO;         // material, object id
static float *SPH;           // NSPH*4
static int *SM, *SO;
static unsigned char *PF;    // per primitive: 1 casts shadow, 2 glass, 4 emitter, 8 alpha-tested, 16 clipped to its repeat
static float *TUV;           // NTRI*6: texture coordinates of the three corners
static float *TUVS;          // NTRI: texture units per world unit (for picking a mip level)
static float *TTAN;          // NTRI*9: tangents (along texture u) of the three corners, for normal maps (0: none)
static float *TTSG;          // NTRI: +-1, whether the texture's v runs along cross(normal, tangent) or against it
typedef struct { int w, h; unsigned char *px; } TexLev;           // RGBA8, sRGB colour (or linear data: normal maps)
typedef struct { int nlev, lin, aw, ah, aopaque; TexLev lev[16]; unsigned char *alpha; } Tex;   // alpha: level 1's alpha alone (cut-out tests)
static int NTEX; static Tex *TEXS;
static float SRGB2LIN[256];
static float BMIN[3], BMAX[3], CEXT;
#define MS 52
static int NMAT; static float *MAT;
static V3 SUN_D, SUN_C; static float SUN_COS, SUN_TAN;
static float SKYP[64];
static int NL; static float *LT;     // NL*8: x, y, z, radius, r, g, b, range
static int WATER; static float WY; static float WP[48];
static int NS_SUN = 8, NS_AO = 8, NS_LIGHT = 3, NS_GLOSS = 2;
static float BLEND = 0.06f, AO_RANGE = 1e9f, TOL = 0.75f;
static int GI_BOUNCES = 3; static float GI_CLAMP = 6.0f;      // path traced bounce light: bounces, brightest path kept

static st_scene *SCN;           // the canonical scene, for sheartrace
// v28 TWO WORLDS: the picture's light comes from the world as modelled (SCN), but what the eyes see, and so the depth
// of every surface in the stereogram, may come from a depth-edited copy of it (SCNV: the same primitives in the same
// order, moved along their eye rays - roundness.py).  Only the eye's own rays meet SCNV; a hit on primitive p at (u, v)
// is then lit, shadowed, reflected and textured as the same (p, u, v) of the modelled world.  The central repeat shows
// exactly the modelled picture; every repeat's depth (its separation) is the edited one.
static st_scene *SCNV;
static float *TVV;              // the visible triangles (v0, e1, e2), for the original point of a visible hit
static float *SPHV;             // the visible spheres (centre, radius), when they differ from the modelled ones (CW)
static int HAS_GLASS;

static inline float sepZ(float z) { return E * z / (D + z); }
static inline float copyc(V3 p) { return p.x / (A * p.z); }
static inline V3 shear(V3 p, float n) { return V(p.x + n * A * p.z, p.y, p.z); }
static int VOFF;                                       // the copy offset of the sample being shaded (its representative is in copy 0)
#pragma omp threadprivate(VOFF)
