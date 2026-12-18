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
static unsigned char *PF;    // per primitive: ST_F_ flags (sheartrace.h)
static float *TUV;           // NTRI*6: texture coordinates of the three corners
static float *TUVS;          // NTRI: texture units per world unit (for picking a mip level)
static float *TTAN;          // NTRI*9: tangents (along texture u) of the three corners, for normal maps (0: none)
static float *TTSG;          // NTRI: +-1, whether the texture's v runs along cross(normal, tangent) or against it
typedef struct { int w, h; unsigned char *px; } TexLev;           // RGBA8, sRGB colour (or linear data: normal maps)
typedef struct { int nlev, lin, aw, ah, aopaque; TexLev lev[16]; unsigned char *alpha; } Tex;   // alpha: level 1's alpha alone (cut-out tests)
static int NTEX; static Tex *TEXS;
static float SRGB2LIN[256];
static float BMIN[3], BMAX[3], CEXT;

// MAT: MS floats per material (Python sends all 52; 49-51 spare)
#define MS 52
static int NMAT; static float *MAT;
enum {
    MAT_ALB = 0,            // 0-2 albedo
    MAT_ROUGH = 3,          // roughness
    MAT_METAL = 4,          // metalness
    MAT_F0 = 5,             // specular F0
    MAT_TYPE = 6,           // MT_ below
    MAT_IOR = 7,            // index of refraction (glass)
    MAT_ABSORB = 8,         // 8-10 absorption inside glass, per world unit
    MAT_EMIS = 11,          // 11-13 emission
    MAT_TEX = 14,           // procedural texture: 0 none, 1 marble, 2 stone, 3 bark-ish, 4 paper, 5 ashlar masonry
    MAT_TEX_SCALE = 15,     // texture scale (world units)
    MAT_COL2 = 16,          // 16-18 second colour (also a glass's shadow tint, a mirror's tint)
    MAT_BUMP = 19,          // bump amount
    MAT_TRANSL = 20,        // translucency
    MAT_WET = 21,           // wet band height above the water
    MAT_MOSS = 22,          // moss amount in the wet band
    MAT_MOSS_COL = 23,      // 23-25 moss colour
    MAT_TEX_CONTRAST = 26,  // texture contrast (0: 1)
    MAT_TEX_CELLS = 27,     // texture cells per repeat (> 0: the texture joins its copies)
    MAT_COURSE = 28,        // masonry: course height (world units)
    MAT_BLOCKS = 29,        // masonry: blocks per repeat (0: the texture's cells)
    MAT_JOINT = 30,         // masonry: joint width, as a share of the course
    MAT_IMG_COL = 31,       // colour image id + 1
    MAT_IMG_NORMAL = 32,    // normal map id + 1
    MAT_NORMAL_STR = 33,    // normal map strength
    MAT_IMG_MR = 34,        // metal / roughness image id + 1
    MAT_IMG_EMIS = 35,      // emission image id + 1
    MAT_ALPHA_CUT = 36,     // alpha cut-off (0: 0.5)
    MAT_DETAIL = 37,        // surface detail amount
    MAT_DETAIL_PX = 38,     // surface detail size (picture pixels; 0: 24)
    MAT_MIRROR_REFL = 39,   // mirror reflectance (0: 1)
    MAT_MIRROR_RIPPLE = 40, // mirror ripple amplitude
    MAT_OPTIC = 41,         // per-eye optics: 1 always traced per eye, -1 never
    MAT_FILM = 42,          // thin film thickness (nm)
    MAT_GLITTER = 43,       // glitter amount
    MAT_FLAKE_PX = 44,      // glitter flake size (px at 8K; 0: 10)
    MAT_DISP = 45,          // dispersion (index spread red to blue)
    MAT_FLAKE_ROUGH = 46,   // flake roughness (0: 0.2)
    MAT_SHEER = 47,         // sheer: its open share
    MAT_PHANTOM = 48,       // phantom: seen only in depth, shows what lies behind it at its own depth
};
enum { MT_STD = 0, MT_GLASS = 1, MT_EMIT = 2, MT_MIRROR = 3 };     // MAT_TYPE values (MT_MIRROR: a horizontal mirror)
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
    SKY_CLOUD_COVER = 20,   // cloud coverage (0: no clouds)
    SKY_STRATUS_TOP = 21,   // stratus streaks (cloud type 0): the elevation they fade out by
    SKY_CLOUD_R = 22,       // layer height / cloud size (0: 2.5); stratus: how fast bands crowd toward the horizon
    SKY_CLOUD_SOFT = 23,    // cloud edge softness
    SKY_CLOUD_ALPHA = 25,   // cloud opacity
    SKY_CLOUD_SEED = 27,    // cloud pattern seed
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
static int NL; static float *LT;     // NL*8: x, y, z, radius, r, g, b, range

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
    WAT_PIECE_COL = 19,     // 19-21 piece colour
    WAT_PIECE_TYPE = 22,    // piece type: 0 pads, 1 foam lace, 2 leaves, 3 flecks
    WAT_GATHER = 23,        // gathering near shores
    WAT_GATHER_REACH = 24,  // its reach
    WAT_SEED = 25,          // seed
    WAT_PIECE_MIN = 26,     // smallest piece (picture pixels)
    WAT_RING = 27,          // contact ring width (foam where something pierces the water)
    WAT_BLUR = 28,          // reflection blur (radians)
    WAT_PIECE_COL2 = 29,    // 29-31 second piece colour
    WAT_RING_COL = 32,      // 32-34 contact ring colour
    WAT_SHEEN = 35,         // roughness of the pieces (0: 0.45)
    WAT_PATCHY = 36,        // patchiness of the coverage
    WAT_SKY_SURF = 37,      // clear sky seen in the rippled water is shown at the surface's depth
};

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
    VOL_CENTRE = 1,         // 1-3 centre
    VOL_HALF = 4,           // 4-6 half-size (engine units)
    VOL_SIGMA = 7,          // extinction per engine unit
    VOL_NOISE = 8,          // noise 0..1 (0 a smooth blob, 1 billowing)
    VOL_BAND = 9,           // > 0: a band across the whole repeat (shaped in height and depth), noise cells per repeat
    VOL_SOFT = 10,          // edge softness 0..1
    VOL_ALB = 11,           // 11-13 scattering colour (albedo)
    VOL_EMIS = 14,          // 14-16 emission (radiance per unit extinction)
    VOL_SEED = 17,          // seed
    VOL_FEATURE = 19,       // noise feature size (engine units)
};

// DAPPLE: a coarse pattern of shade in the sunlight (st_dapple; see DAPPLE in world.h).  Slot 7 is unused.
static float DAPPLE[8];
enum {
    DAP_DEPTH = 0,          // depth of the shade (0 off .. 1 black)
    DAP_CELLS = 1,          // patches per repeat
    DAP_SOFT = 2,           // edge softness
    DAP_LIT = 3,            // share of the world in light
    DAP_SEED = 4,           // seed
    DAP_SLANT = 5,          // x slant per unit of height
    DAP_ZSCALE = 6,         // depth scale
};

// what an eye sample sees (Samp.kind, water.h)
enum {
    SK_SKY = 0,             // the sky
    SK_SURF = 1,            // a surface
    SK_MIRROR = 2,          // a surface seen in the water or a mirror
    SK_MIRROR_SKY = 3,      // the sky seen in the water or a mirror
    SK_FLOAT = 4,           // a piece floating on the water
    SK_NONE = 255,          // nothing (behind a sample that is not sheer)
};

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

static inline int prim_mat(int p) { return p < NTRI ? TM[p] : SM[p - NTRI]; }     // a primitive's material
static inline int prim_obj(int p) { return p < NTRI ? TO[p] : SO[p - NTRI]; }     // and its object
static inline V3 slot3(const float *p, int slot) { return V(p[slot], p[slot + 1], p[slot + 2]); }   // a 3-float slot

static inline float sepZ(float z) { return E * z / (D + z); }
static inline float copyc(V3 p) { return p.x / (A * p.z); }
static inline V3 shear(V3 p, float n) { return V(p.x + n * A * p.z, p.y, p.z); }
static int VOFF;                                       // the copy offset of the sample being shaded (its representative is in copy 0)
#pragma omp threadprivate(VOFF)
