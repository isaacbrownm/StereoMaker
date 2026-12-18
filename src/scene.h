// scene.h - the scene: every array and setting the renderer reads (one scene per process), and the named slots of
// the parameter arrays the Python side sends.

// the picture's size, the eye separation and viewing distance (picture pixels), A = E / D, centre column, horizon row
static int W, H; static float E, D, A, XC, YH;
static int NTRI, NSPH, NPRIM;
static float *TV;            // NTRI*9: v0, e1, e2
static float *TN;            // NTRI*9: vertex normals n0, n1, n2
static int *TM, *TO;         // material, object id
static float *SPH;           // NSPH*4: centre, radius
static int *SM, *SO;
static unsigned char *PF;    // per primitive: ST_F_ flags (sheartrace.h)
static float *TUV;           // NTRI*6: texture coordinates of the three corners
static float *TUVS;          // NTRI: texture units per world unit (for picking a mip level)
static float *TTAN;          // NTRI*9: tangents (along texture u) of the three corners, for normal maps (0: none)
static float *TTSG;          // NTRI: +-1, whether the texture's v runs along cross(normal, tangent) or against it
typedef struct { int w, h; unsigned char *px; } TexLev;           // RGBA8, sRGB colour (or linear data: normal maps)
typedef struct {
    int nlev, lin, aw, ah, aopaque;
    TexLev lev[16];
    unsigned char *alpha;    // level 1's alpha alone (aw x ah), for cut-out tests
} Tex;
static int NTEX; static Tex *TEXS;
static float SRGB2LIN[256];
static float BMIN[3], BMAX[3], CEXT;     // the world slab and how far the scene reaches in copies

// MAT: MS floats per material (Python sends all 52; 49-51 spare)
#define MS 52
static int NMAT; static float *MAT;
enum {
    MAT_ALB = 0,            // 0-2 albedo
    MAT_ROUGH = 3,
    MAT_METAL = 4,
    MAT_F0 = 5,             // specular F0
    MAT_TYPE = 6,           // MT_ below
    MAT_IOR = 7,            // index of refraction (glass)
    MAT_ABSORB = 8,         // 8-10 absorption inside glass, per world unit
    MAT_EMIS = 11,          // 11-13 emission
    MAT_TEX = 14,           // procedural texture: PT_ below
    MAT_TEX_SCALE = 15,     // texture scale (world units)
    MAT_COL2 = 16,          // 16-18 second colour (also a glass's shadow tint, a mirror's tint)
    MAT_BUMP = 19,
    MAT_TRANSL = 20,        // translucency
    MAT_WET = 21,           // wet band height above the water
    MAT_MOSS = 22,          // moss amount in the wet band
    MAT_MOSS_COL = 23,      // 23-25
    MAT_TEX_CONTRAST = 26,  // (0: 1)
    MAT_TEX_CELLS = 27,     // texture cells per repeat (> 0: the texture joins its copies)
    MAT_COURSE = 28,        // masonry: course height (world units)
    MAT_BLOCKS = 29,        // masonry: blocks per repeat (0: the texture's cells)
    MAT_JOINT = 30,         // masonry: joint width, as a share of the course
    MAT_IMG_COL = 31,       // colour image id + 1
    MAT_IMG_NORMAL = 32,    // normal map id + 1
    MAT_NORMAL_STR = 33,
    MAT_IMG_MR = 34,        // metal / roughness image id + 1
    MAT_IMG_EMIS = 35,      // emission image id + 1
    MAT_ALPHA_CUT = 36,     // (0: 0.5)
    MAT_DETAIL = 37,        // surface detail amount
    MAT_DETAIL_PX = 38,     // surface detail size (picture pixels; 0: 24)
    MAT_MIRROR_REFL = 39,   // mirror reflectance (0: 1)
    MAT_MIRROR_RIPPLE = 40, // mirror ripple amplitude
    MAT_OPTIC = 41,         // per-eye optics: 1 always traced per eye, -1 never
    MAT_FILM = 42,          // thin film thickness (nm)
    MAT_GLITTER = 43,
    MAT_FLAKE_PX = 44,      // glitter flake size (px at 8K; 0: 10)
    MAT_DISP = 45,          // dispersion (index spread red to blue)
    MAT_FLAKE_ROUGH = 46,   // (0: 0.2)
    MAT_SHEER = 47,         // sheer: its open share
    MAT_PHANTOM = 48,       // phantom: seen only in depth, shows what lies behind it at its own depth
};
enum { MT_STD = 0, MT_GLASS = 1, MT_EMIT = 2, MT_MIRROR = 3 };     // MAT_TYPE (MT_MIRROR: a horizontal mirror)
enum { PT_NONE = 0, PT_MARBLE = 1, PT_STONE = 2, PT_FIBROUS = 3, PT_PAPER = 4, PT_MASONRY = 5 };      // MAT_TEX
static V3 SUN_D, SUN_C; static float SUN_COS, SUN_TAN;

// SKYP: the procedural sky (st_sky).  Slots not named are unused.
static float SKYP[64];
enum {
    SKY_ZENITH = 0,         // 0-2 zenith colour
    SKY_HORIZON = 3,        // 3-5 horizon colour
    SKY_GROUND = 6,         // 6-8 colour below the horizon
    SKY_GLOW = 9,           // 9-11 sun glow colour (also the afterglow on cloud undersides)
    SKY_GLOW_WIDTH = 12,    // angular width of the glow around the sun (in 1 - cos)
    SKY_GLOW_STR = 13,      // strength of the glow around the sun
    SKY_GLOW_WIDE = 14,     // strength of the broad glow along the horizon toward the sun
    SKY_GRADIENT = 15,      // exponent of the zenith-to-horizon gradient
    SKY_GLOW_HUG = 16,      // how tightly the horizon glow hugs the horizon (falloff with elevation)
    SKY_SUN_DISC = 17,      // sun disc brightness (per unit of the sun's colour)
    SKY_CLOUD_COVER = 20,   // (0: no clouds)
    SKY_STRATUS_TOP = 21,   // stratus streaks (cloud type 0): the elevation they fade out by
    SKY_CLOUD_R = 22,       // layer height / cloud size (0: 2.5); stratus: how fast bands crowd toward the horizon
    SKY_CLOUD_SOFT = 23,    // cloud edge softness
    SKY_CLOUD_ALPHA = 25,   // cloud opacity
    SKY_CLOUD_SEED = 27,
    SKY_STRATUS_CELLS = 28, // stratus: cells per repeat (0: 2)
    SKY_STRATUS_LIGHT = 29, // stratus: how much the undersides catch the glow below
    SKY_CLOUD_LIT = 30,     // 30-32 lit cloud colour
    SKY_CLOUD_SHADE = 33,   // 33-35 cloud shade colour
    SKY_HORIZON_AWAY = 37,  // 37-39 horizon colour away from the sun (0: the plain horizon colour)
    SKY_STARS = 40,         // star brightness (0: none)
    SKY_STAR_CELLS = 41,    // star cells across a repeat
    SKY_STAR_CELL_EL = 42,  // star cell height (radians)
    SKY_STAR_SHARE = 43,    // share of the cells that hold a star
    SKY_STAR_SIZE = 44,     // star spot size (picture pixels, sigma)
    SKY_STAR_FADE0 = 45,    // 45, 46: elevations over which the stars fade in
    SKY_STAR_FADE1 = 46,
    SKY_CLOUD_TYPE = 47,    // lit cloud layer: 1 cumulus, 2 stratocumulus, 3 cirrus (0: stratus streaks)
    SKY_DECK_H = 48,        // cloud deck height in the pattern's units (sets ground distance = it / elevation; 0: 1)
    SKY_CLOUD_SIGMA = 49,   // cloud extinction (0: 4)
    SKY_MILKY = 50,         // Milky Way brightness
    SKY_MILKY_EL = 51,      // Milky Way elevation (radians)
    SKY_AURORA = 52,        // aurora brightness
    SKY_AURORA_LO = 53,     // 53-55 aurora colour at its foot
    SKY_AURORA_HI = 56,     // 56-58 aurora colour at its top
    SKY_AURORA_BASE = 59,   // aurora foot elevation (radians; 0: 0.03)
    SKY_AURORA_HEIGHT = 60, // aurora curtain height (radians; 0: 0.09)
    SKY_DECK_SEP = 61,      // cloud deck in depth: its separation at the picture's top, a share of E (0: off)
    SKY_DOME = 62,          // the clear sky between the deck's clouds lies on the deck too
    SKY_TOWER_H = 63,       // cloud columns: tower height, in deck heights (0: a flat deck)
};

// LT: NL sphere lights of LIGHT_FLOATS each (st_lights)
static int NL; static float *LT;
enum { LIGHT_POS = 0, LIGHT_RADIUS = 3, LIGHT_COL = 4, LIGHT_RANGE = 7, LIGHT_FLOATS = 8 };     // 0-2, 4-6: V3

// WP: the water (st_water).  0-16 the mirror and its ripples, 17-36 the floating layer, 37 sky on the surface.
static int WATER; static float WY; static float WP[48];
enum {
    WAT_RIPPLE_Z = 0,       // ripple tilt along the view
    WAT_RIPPLE_X = 1,       // ripple tilt across the view
    WAT_WAVELEN = 2,        // ripple wavelength (world units)
    WAT_CELLS = 3,          // ripple cells per repeat
    WAT_REFL = 4,           // reflectance (scales Fresnel)
    WAT_F0 = 5,             // Fresnel F0
    WAT_TINT = 6,           // 6-8 tint of the reflection
    WAT_BODY = 9,           // 9-11 body colour (under the surface)
    WAT_WIND = 12,          // wind patches: how much calm stretches lose their ripples
    WAT_WIND_FREQ = 13,     // wind patches: their frequency along the water (larger: smaller patches)
    WAT_MICRO = 14,         // micro ripples (a sixth of the wavelength): amplitude
    WAT_GLINT_ROUGH = 15,   // roughness of the glints of the sun and lamps on the ripples (0: no glints)
    WAT_GLOW = 16,          // the murky body glowing where it is lit
    WAT_COVER = 17,         // floating layer: coverage
    WAT_PIECE = 18,         // piece size (engine units)
    WAT_PIECE_COL = 19,     // 19-21
    WAT_PIECE_TYPE = 22,    // PIECE_ below
    WAT_GATHER = 23,        // gathering near shores
    WAT_GATHER_REACH = 24,
    WAT_SEED = 25,
    WAT_PIECE_MIN = 26,     // smallest piece (picture pixels)
    WAT_RING = 27,          // contact ring width (foam where something pierces the water)
    WAT_BLUR = 28,          // reflection blur (radians)
    WAT_PIECE_COL2 = 29,    // 29-31
    WAT_RING_COL = 32,      // 32-34
    WAT_SHEEN = 35,         // roughness of the pieces (0: 0.45)
    WAT_PATCHY = 36,        // patchiness of the coverage
    WAT_SKY_SURF = 37,      // clear sky seen in the rippled water is shown at the surface's depth
};
enum { PIECE_PADS = 0, PIECE_FOAM = 1, PIECE_LEAVES = 2, PIECE_FLECKS = 3 };     // WAT_PIECE_TYPE

// FOGP: the height fog and the medium's light (st_fog_params).  Slots not named are unused.
static float FOGP[32];
enum {
    FOG_MIST = 0,           // mist density at the water
    FOG_MIST_H = 1,         // mist scale height
    FOG_HAZE = 2,           // haze density
    FOG_LUMP_SIZE = 3,      // lump size in height and depth (world units)
    FOG_LUMP_CELLS = 4,     // lumps per repeat
    FOG_LUMP_LEVEL = 5,     // the noise level where lumps begin
    FOG_LUMP_FLOOR = 6,     // density between the lumps, as a share of theirs
    FOG_G = 7,              // phase anisotropy g
    FOG_SKY_LIGHT = 8,      // sky light scattered by the medium
    FOG_DENSITY = 9,        // density scale of the height fog in the medium
    FOG_ALBEDO = 10,        // scattering albedo
    FOG_ISO = 11,           // isotropic share of the phase function
    FOG_FADE_Z0 = 12,       // 12, 13: depths over which the air thins out into the sky (13 = 0: no fade)
    FOG_FADE_Z1 = 13,
    FOG_HAZE_H = 14,        // haze scale height (0: uniform haze)
    FOG_GLOW = 15,          // 15-17 a broad glow low in the sky toward the sun's azimuth
    FOG_GLOW_G = 18,        // its phase anisotropy
    FOG_TWIN = 19,          // fog along the line of sight to the twin in the central repeat (same fog in every repeat)
    FOG_SELF_SHADOW = 20,   // the medium shadows itself
    FOG_OCTAVES = 21,       // multiple scattering octaves
    FOG_SHADOW_LEN = 22,    // how far the medium's shadow rays march (engine units)
    FOG_VOL_SHADOW = 23,    // sunlight on surfaces passes through the shaped volumes
};

// VOLP: shaped volumes of medium (st_volumes), VS floats each.  Slot 18 is unused.
#define MAXVOL 64
#define VS 24
static int NVOL;
static float VOLP[MAXVOL * VS];
enum {
    VOL_SHAPE = 0,          // 0 ellipsoid, 1 box
    VOL_CENTRE = 1,         // 1-3
    VOL_HALF = 4,           // 4-6 half-size (engine units)
    VOL_SIGMA = 7,          // extinction per engine unit
    VOL_NOISE = 8,          // 0..1 (0 a smooth blob, 1 billowing)
    VOL_BAND = 9,           // > 0: a band across the whole repeat (shaped in height and depth), noise cells per repeat
    VOL_SOFT = 10,          // edge softness 0..1
    VOL_ALB = 11,           // 11-13 scattering colour (albedo)
    VOL_EMIS = 14,          // 14-16 emission (radiance per unit extinction)
    VOL_SEED = 17,
    VOL_FEATURE = 19,       // noise feature size (engine units)
};

// DAPPLE: a coarse pattern of shade in the sunlight (st_dapple, world.h).  Slot 7 is unused.
static float DAPPLE[8];
enum {
    DAP_DEPTH = 0,          // depth of the shade (0 off .. 1 black)
    DAP_CELLS = 1,          // patches per repeat
    DAP_SOFT = 2,           // edge softness
    DAP_LIT = 3,            // share of the world in light
    DAP_SEED = 4,
    DAP_SLANT = 5,          // x slant per unit of height
    DAP_ZSCALE = 6,         // depth scale
};

// PER-COPY WORLDS.  An object flagged ST_F_VARY exists only in the copies its presence mask holds (bit n + 32 for copy
// n, copies -32..31; copies beyond that take the nearest end).  So no two repeats need be alike: things come and go
// across the picture, a few between neighbouring repeats (which the eyes compare), many across the whole picture.
static int NOBJ_P;                  // objects with a presence mask
static uint64_t *OPRES;             // per object: its presence mask
static unsigned char *OVARY;        // per object: how it varies per copy (OV_ bits)
static float *OTINT;                // per object x 64 copies: albedo tint (3) and glow gain (3)
static int NOBJ_T;                  // objects in OTINT
static int *LOBJ;                   // per light: the object it belongs to (-1: none), so it comes and goes with it
static int NLOBJ;
static int PERCOPY;                 // 1: every copy is shaded in its own world (no light borrowed from the twin)
enum { OV_TINT = 2, OV_LUSTRE = 4 };    // OVARY: tinted per copy (OTINT), binocular lustre

// DRIFT FIELDS.  A material's look as a smooth function of where the shaded point shows across the picture (u = its
// picture column / W, from the copy it really is in), so the world can change across the picture - colour, glow, snow
// or blossom cover, leaves thinning out - while neighbouring repeats (which the eyes compare) stay nearly alike.
// Per drift: DCONST constants (DK_ below), then DNU samples over u in [-0.5, 1.5] of DCH channels (DR_ below).
static int NMD;                     // materials with a drift entry
static int *MDRIFT;                 // per material: its drift (-1: none)
static int NDR;
static float *DRL;                  // per drift: DCONST + DNU * DCH floats
enum { DNU = 160, DCH = 9, DCONST = 8 };
enum {
    DR_TINT = 0,                    // 0-2 albedo tint
    DR_GLOW = 3,                    // glow gain
    DR_KEEP = 4,                    // share of the faces kept (dissolve)
    DR_COVER = 5,                   // share covered
    DR_COVER_COL = 6,               // 6-8
};
enum {
    DK_SCALE = 0,                   // cover noise scale (engine units)
    DK_TOPS = 1,                    // cover on tops only (0..1)
    DK_ROUGH = 2,                   // cover roughness
    DK_EDGE = 3,                    // cover edge softness
    DK_ALT_Y = 4,                   // altitude: the height (engine Y, down) where it adds nothing
    DK_ALT_RISE = 5,                // and the rise that adds 1
    DK_RECOLOUR = 6,                // 1: the tint is a colour per unit of the surface's own luminance
    DK_LUSTRE = 7,                  // brighter by that share in even copies, darker in odd
};

// what an eye sample sees (Samp.kind, water.h)
enum {
    SK_SKY = 0,
    SK_SURF = 1,            // a surface
    SK_MIRROR = 2,          // a surface seen in the water or a mirror
    SK_MIRROR_SKY = 3,      // the sky seen in the water or a mirror
    SK_FLOAT = 4,           // a piece floating on the water
    SK_NONE = 255,          // nothing (behind a sample that is not sheer)
};

static int NS_SUN = 8, NS_AO = 8, NS_LIGHT = 3, NS_GLOSS = 2;     // samples per shading point (st_quality)
static float BLEND = 0.06f, AO_RANGE = 1e9f, TOL = 0.75f;
static int GI_BOUNCES = 3; static float GI_CLAMP = 6.0f;      // path traced bounce light: bounces, brightest path kept

// TWO WORLDS: the picture's light comes from the world as modelled (SCN), but what the eyes see, and so the depth of
// every surface in the stereogram, may come from a depth-edited copy of it (SCNV: the same primitives in the same
// order, moved along their eye rays - roundness.py).  Only the eye's own rays meet SCNV; a hit on primitive p at (u, v)
// is then lit, shadowed, reflected and textured as the same (p, u, v) of the modelled world.  The central repeat shows
// exactly the modelled picture; every repeat's depth (its separation) is the edited one.
static st_scene *SCN;
static st_scene *SCNV;
static float *TVV;              // the visible triangles (v0, e1, e2)
static float VIS_YTOP;          // nothing in either world reaches above this height
static float *SPHV;             // the visible spheres, when they differ from the modelled ones (CW)
static int HAS_GLASS;

// STEREO HOMOLOGIES (round.h): per primitive, the map from the modelled to the visible world that keeps every eye ray
// and is affine in separation, s' = s'_a + alpha (s - s_a).  In engine depth d (from the eye):
// 1 / d' = alpha / d + beta.
static float *RHA, *RHB;        // per primitive alpha and beta (RHA[p] = 0: not mapped by a homology)
static int NRH;                 // their length (NPRIM when set)
static int RH_SPH;              // some sphere is mapped: the visible world meets its spheres through rh_sph_hit

// st_round parameters (RD_ slots): the perceptual model of roundness and the limits that keep the picture easy to fuse
enum {
    RD_ON = 0,              // 1: build the visible world with a homology per compact thing
    RD_TARGET = 1,          // the perceived roundness aimed at (1: true shape)
    RD_C = 2,               // perceived distance: Dh = D0^(1 - c - a) D^a d^c (d the vergence distance), the exponents
    RD_A = 3,               //   c (vergence) and a (the screen's pull), Johnston 1991, Watt et al. 2005
    RD_D0 = 4,              // D0, the distance seen true (abathic), in viewing distances
    RD_GMAX = 5,            // the largest disparity gradient over most of a thing (its 90th percentile)
    RD_SMAX = 6,            // the largest separation, in eye spacings
    RD_GAP = 7,             // the share of the gap between two things in line that must stay open
    RD_COMPACT = 8,         // a thing is compact (gets its own homology) when its depth span / its nearest depth < this
    RD_MOVE = 9,            // how far a thing may move forward to keep its relief, in its own visible depths
    RD_NSLOT = 16
};
// st_round is on by default: a scene whose caller never chose gets it at its next render (round_auto, round.h)
static int RD_USER;             // the caller chose: st_round, or its own visible world (st_visible_geometry, KH)
static int RD_STALE = 1;        // what st_round by default builds on changed since it was built
static int RD_AUTO = 1;         // st_round by default on (st_round_auto)

static inline int prim_mat(int p) { return p < NTRI ? TM[p] : SM[p - NTRI]; }

// Every primitive's material must exist: an id past the last is drawn with material 0 (said once on stderr), and a
// scene given no materials is drawn in plain grey.  Checked where the materials are first read (a render, the photon
// map), since st_geometry and st_materials may come in either order.
static int MAT_CHECKED;
static void mats_check(void) {
    if (MAT_CHECKED) return;
    MAT_CHECKED = 1;
    if (!MAT || NMAT <= 0) {
        free(MAT);
        NMAT = 1;
        MAT = calloc(MS, sizeof(float));
        MAT[MAT_ALB] = MAT[MAT_ALB + 1] = MAT[MAT_ALB + 2] = 0.5f;
        MAT[MAT_ROUGH] = 0.8f;
        MAT[MAT_F0] = 0.04f;
        fprintf(stderr, "stracer: no materials were given: the scene is drawn in plain grey\n");
    }
    int bad = 0;
    for (int i = 0; i < NTRI; i++) if (TM[i] < 0 || TM[i] >= NMAT) TM[i] = 0, bad++;
    for (int i = 0; i < NSPH; i++) if (SM[i] < 0 || SM[i] >= NMAT) SM[i] = 0, bad++;
    if (bad) fprintf(stderr, "stracer: %d primitives name a material that is not there (there are %d): drawn with "
                     "material 0\n", bad, NMAT);
}
static inline int prim_obj(int p) { return p < NTRI ? TO[p] : SO[p - NTRI]; }
static inline V3 slot3(const float *p, int slot) { return V(p[slot], p[slot + 1], p[slot + 2]); }

// the shear T and the stereo geometry (see THE IDEA in stracer.c)
static inline float sepZ(float z) { return E * z / (D + z); }       // the separation of depth z
static inline float copyc(V3 p) { return p.x / (A * p.z); }        // copy coordinate: repeat n is [n - 1/2, n + 1/2)
static inline V3 shear(V3 p, float n) { return V(p.x + n * A * p.z, p.y, p.z); }      // T^n
static __thread int VOFF;       // the copy offset of the sample being shaded (its representative is in copy 0)
