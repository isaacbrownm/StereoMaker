// look.h - THE LOOK, IN WORDS: named materials, colours, lighting moods and quality levels for the scene layer
// (compose.h).  Each name stands for a set of the engine's slots chosen once, here, so a scene says "brick" or "dusk"
// instead of fifty numbers.  Sizes are in metres; compose.h turns them into engine units when the scene's scale is
// known.  Every opaque material carries some surface detail: the eyes fuse a stereogram by matching texture, and a
// plain face gives them nothing to match.

// ------------------------------------------------------------------------------------------------------------------
// COLOURS

typedef struct { const char *name; float r, g, b; } NamedColour;
static const NamedColour COLOURS[] = {
    {"white", 0.9f, 0.9f, 0.88f},   {"black", 0.03f, 0.03f, 0.03f}, {"grey", 0.45f, 0.45f, 0.45f},
    {"gray", 0.45f, 0.45f, 0.45f},  {"red", 0.75f, 0.08f, 0.06f},   {"crimson", 0.55f, 0.03f, 0.08f},
    {"orange", 0.9f, 0.38f, 0.06f}, {"amber", 1.0f, 0.55f, 0.12f},  {"yellow", 0.92f, 0.78f, 0.12f},
    {"gold", 1.0f, 0.78f, 0.42f},   {"lime", 0.45f, 0.8f, 0.12f},   {"green", 0.15f, 0.5f, 0.12f},
    {"olive", 0.35f, 0.38f, 0.12f}, {"teal", 0.05f, 0.45f, 0.45f},  {"cyan", 0.15f, 0.7f, 0.8f},
    {"sky", 0.45f, 0.65f, 0.9f},    {"blue", 0.08f, 0.2f, 0.7f},    {"navy", 0.03f, 0.06f, 0.3f},
    {"purple", 0.4f, 0.12f, 0.6f},  {"violet", 0.55f, 0.3f, 0.85f}, {"pink", 0.95f, 0.5f, 0.6f},
    {"magenta", 0.8f, 0.1f, 0.6f},  {"brown", 0.4f, 0.24f, 0.12f},  {"tan", 0.75f, 0.6f, 0.42f},
    {"cream", 0.95f, 0.9f, 0.75f},  {"ivory", 0.95f, 0.93f, 0.85f}, {"silver", 0.92f, 0.92f, 0.92f},
    {"copper", 0.95f, 0.6f, 0.45f}, {"bronze", 0.8f, 0.55f, 0.3f},  {"warm", 1.0f, 0.62f, 0.3f},
    {"cool", 0.6f, 0.75f, 1.0f},    {"candle", 1.0f, 0.5f, 0.16f},  {"moon", 0.75f, 0.82f, 1.0f},
};

// a colour by name, "#rrggbb", or "r,g,b" (0..1); returns 0 if it is none of these
static int colour_parse(const char *s, V3 *c) {
    for (size_t i = 0; i < sizeof COLOURS / sizeof COLOURS[0]; i++) {
        if (!strcmp(s, COLOURS[i].name)) {
            *c = V(COLOURS[i].r, COLOURS[i].g, COLOURS[i].b);
            return 1;
        }
    }
    unsigned r, g, b;
    if (s[0] == '#' && strlen(s) == 7 && sscanf(s + 1, "%2x%2x%2x", &r, &g, &b) == 3) {
        srgb_table_init();
        *c = V(SRGB2LIN[r], SRGB2LIN[g], SRGB2LIN[b]);       // a hex colour is sRGB, as on the web
        return 1;
    }
    float x, y, z;
    char end;
    if (sscanf(s, "%f,%f,%f%c", &x, &y, &z, &end) == 3) {
        *c = V(clampf(x, 0, 1), clampf(y, 0, 1), clampf(z, 0, 1));
        return 1;
    }
    return 0;
}

// ------------------------------------------------------------------------------------------------------------------
// MATERIALS

typedef struct {
    const char *name;
    int type;                      // MT_
    float r, g, b;                 // albedo (the emission colour for a glow)
    float rough, metal, f0;
    int tex;                       // PT_
    float tex_m;                   // texture scale (metres)
    float r2, g2, b2;              // second colour
    float bump, detail;
} Preset;

static const Preset PRESETS[] = {
    // name     type      albedo                 rough metal f0     texture     scale  second colour       bump det
    {"matte",   MT_STD,   0.8f, 0.78f, 0.74f,    0.9f, 0, 0.04f,   PT_PAPER,   0.3f,  0, 0, 0,             0, 0.35f},
    {"plaster", MT_STD,   0.85f, 0.82f, 0.76f,   0.9f, 0, 0.04f,   PT_PAPER,   0.2f,  0, 0, 0,             0.2f, 0.4f},
    {"stone",   MT_STD,   0.55f, 0.53f, 0.5f,    0.85f, 0, 0.04f,  PT_STONE,   0.6f,  0.36f, 0.34f, 0.32f, 0.3f, 0.4f},
    {"rock",    MT_STD,   0.42f, 0.4f, 0.37f,    0.9f, 0, 0.04f,   PT_STONE,   1.2f,  0.26f, 0.25f, 0.24f, 0.4f, 0.45f},
    {"marble",  MT_STD,   0.9f, 0.88f, 0.85f,    0.25f, 0, 0.05f,  PT_MARBLE,  0.5f,  0.5f, 0.5f, 0.56f,   0, 0.15f},
    {"brick",   MT_STD,   0.55f, 0.24f, 0.16f,   0.85f, 0, 0.04f,  PT_STONE,   0.12f, 0.35f, 0.15f, 0.1f,  0.4f, 0.4f},
    {"wood",    MT_STD,   0.45f, 0.28f, 0.15f,   0.6f, 0, 0.04f,   PT_FIBROUS, 0.15f, 0.26f, 0.15f, 0.07f, 0.1f, 0.3f},
    {"bark",    MT_STD,   0.3f, 0.22f, 0.15f,    0.95f, 0, 0.03f,  PT_FIBROUS, 0.08f, 0.15f, 0.1f, 0.07f,  0.6f, 0.5f},
    {"paper",   MT_STD,   1.0f, 0.95f, 0.85f,    0.9f, 0, 0.04f,   PT_PAPER,   0.1f,  0, 0, 0,             0, 0.25f},
    {"plastic", MT_STD,   0.8f, 0.12f, 0.1f,     0.3f, 0, 0.045f,  PT_NONE,    0,     0, 0, 0,             0, 0.25f},
    {"ceramic", MT_STD,   0.92f, 0.92f, 0.9f,    0.12f, 0, 0.05f,  PT_NONE,    0,     0, 0, 0,             0, 0.2f},
    {"lacquer", MT_STD,   0.5f, 0.08f, 0.05f,    0.25f, 0, 0.05f,  PT_FIBROUS, 0.3f,  0.4f, 0.05f, 0.03f,  0, 0.25f},
    {"rubber",  MT_STD,   0.08f, 0.08f, 0.08f,   0.7f, 0, 0.04f,   PT_NONE,    0,     0, 0, 0,             0, 0.35f},
    {"cloth",   MT_STD,   0.5f, 0.12f, 0.15f,    1.0f, 0, 0.03f,   PT_FIBROUS, 0.02f, 0.35f, 0.08f, 0.1f,  0.2f, 0.4f},
    {"grass",   MT_STD,   0.2f, 0.34f, 0.09f,    0.95f, 0, 0.03f,  PT_STONE,   0.5f,  0.32f, 0.42f, 0.12f, 0.5f, 0.6f},
    {"leaves",  MT_STD,   0.14f, 0.3f, 0.07f,    0.8f, 0, 0.04f,   PT_STONE,   0.2f,  0.28f, 0.4f, 0.1f,   0.5f, 0.6f},
    {"moss",    MT_STD,   0.16f, 0.28f, 0.06f,   1.0f, 0, 0.03f,   PT_STONE,   0.15f, 0.25f, 0.35f, 0.1f,  0.5f, 0.6f},
    {"sand",    MT_STD,   0.8f, 0.7f, 0.5f,      0.95f, 0, 0.03f,  PT_STONE,   0.3f,  0.68f, 0.58f, 0.4f,  0.3f, 0.6f},
    {"dirt",    MT_STD,   0.35f, 0.26f, 0.18f,   0.95f, 0, 0.03f,  PT_STONE,   0.4f,  0.24f, 0.17f, 0.11f, 0.4f, 0.6f},
    {"snow",    MT_STD,   0.92f, 0.94f, 0.98f,   0.7f, 0, 0.03f,   PT_STONE,   1.0f,  0.8f, 0.84f, 0.92f,  0.2f, 0.4f},
    {"ice",     MT_STD,   0.7f, 0.85f, 0.95f,    0.15f, 0, 0.03f,  PT_MARBLE,  0.8f,  0.5f, 0.7f, 0.85f,   0, 0.15f},
    {"metal",   MT_STD,   0.62f, 0.62f, 0.64f,   0.35f, 1, 0.9f,   PT_NONE,    0,     0, 0, 0,             0, 0.2f},
    {"gold",    MT_STD,   1.0f, 0.78f, 0.42f,    0.28f, 1, 0.9f,   PT_NONE,    0,     0, 0, 0,             0, 0.15f},
    {"silver",  MT_STD,   0.95f, 0.95f, 0.93f,   0.2f, 1, 0.9f,    PT_NONE,    0,     0, 0, 0,             0, 0.15f},
    {"copper",  MT_STD,   0.95f, 0.6f, 0.45f,    0.3f, 1, 0.9f,    PT_NONE,    0,     0, 0, 0,             0, 0.2f},
    {"bronze",  MT_STD,   0.8f, 0.55f, 0.3f,     0.4f, 1, 0.9f,    PT_NONE,    0,     0, 0, 0,             0, 0.25f},
    {"chrome",  MT_STD,   0.9f, 0.9f, 0.92f,     0.05f, 1, 0.95f,  PT_NONE,    0,     0, 0, 0,             0, 0},
    {"glass",   MT_GLASS, 1, 1, 1,               0, 0, 0.04f,      PT_NONE,    0,     0.75f, 0.9f, 0.85f,  0, 0},
    {"crystal", MT_GLASS, 1, 1, 1,               0, 0, 0.04f,      PT_NONE,    0,     0.7f, 0.9f, 0.95f,   0, 0},
    {"glow",    MT_EMIT,  1.0f, 0.62f, 0.3f,     0.9f, 0, 0.04f,   PT_NONE,    0,     0, 0, 0,             0, 0},
    {"neon",    MT_EMIT,  0.3f, 0.8f, 1.0f,      0.9f, 0, 0.04f,   PT_NONE,    0,     0, 0, 0,             0, 0},
    {"lantern", MT_EMIT,  1.0f, 0.86f, 0.62f,    0.9f, 0, 0.04f,   PT_PAPER,   0.1f,  0, 0, 0,             0, 0},
    {"veil",    MT_STD,   0.85f, 0.75f, 0.9f,    0.6f, 0, 0.04f,   PT_NONE,    0,     0, 0, 0,             0, 0},
    {"glitter", MT_STD,   0.05f, 0.06f, 0.1f,    0.25f, 0, 0.04f,  PT_NONE,    0,     0, 0, 0,             0, 0},
    {"pearl",   MT_STD,   0.9f, 0.88f, 0.86f,    0.2f, 0, 0.06f,   PT_NONE,    0,     0, 0, 0,             0, 0.1f},
    {"phantom", MT_STD,   0.5f, 0.5f, 0.5f,      0.9f, 0, 0.04f,   PT_NONE,    0,     0, 0, 0,             0, 0},
};
enum { NPRESETS = sizeof PRESETS / sizeof PRESETS[0] };

static const Preset *preset_find(const char *name) {
    for (int i = 0; i < NPRESETS; i++) if (!strcmp(PRESETS[i].name, name)) return &PRESETS[i];
    return 0;
}

// what some presets have beyond their row (the rest have none of it)
typedef struct { const char *name; float transl, ior, disp, film, glitter, sheer, glow; } Extra;
static const Extra EXTRAS[] = {
    // name      transl ior    disp   film glitter sheer glow
    {"paper",   0.7f, 0, 0, 0, 0, 0, 0},       {"lantern", 0.7f, 0, 0, 0, 0, 0, 1.8f},
    {"leaves",  0.3f, 0, 0, 0, 0, 0, 0},       {"grass",   0.3f, 0, 0, 0, 0, 0, 0},
    {"glass",   0, 1.5f, 0, 0, 0, 0, 0},       {"crystal", 0, 1.55f, 0.03f, 0, 0, 0, 0},
    {"glow",    0, 0, 0, 0, 0, 0, 1.5f},       {"neon",    0, 0, 0, 0, 0, 0, 3.0f},
    {"veil",    0.6f, 0, 0, 0, 0, 0.55f, 0},   {"glitter", 0, 0, 0, 0, 0.7f, 0, 0},
    {"pearl",   0, 0, 0, 380, 0, 0, 0},
};

static Extra preset_extra(const char *name) {
    Extra x = {name, 0, 0, 0, 0, 0, 0, 0};
    for (size_t i = 0; i < sizeof EXTRAS / sizeof EXTRAS[0]; i++) if (!strcmp(EXTRAS[i].name, name)) x = EXTRAS[i];
    return x;
}

// One material as a scene asks for it: a preset, perhaps recoloured, rougher or glowing.  Kept in metres until the
// scene's scale is known (look_material).
typedef struct {
    Preset p;
    Extra x;
    int has_col;                   // the colour was given (it replaces the albedo; a glow's emission)
    V3 col;
    int image;                     // colour image (texture id + 1; 0: none)
    int join;                      // its texture joins the copies of a thing that runs across the repeat
} MatSpec;

// the engine's slots for one material, at s engine units per metre
static void look_material(const MatSpec *ms, float s, float *m) {
    const Preset *p = &ms->p;
    const Extra *x = &ms->x;
    memset(m, 0, sizeof(float) * MS);
    V3 a = ms->has_col ? ms->col : V(p->r, p->g, p->b);
    m[MAT_TYPE] = (float)p->type;
    m[MAT_ROUGH] = p->rough;
    m[MAT_METAL] = p->metal;
    m[MAT_F0] = p->f0;
    if (p->type == MT_EMIT) {
        V3 e = mul(a, x->glow > 0 ? x->glow : 1.5f);
        m[MAT_EMIS] = e.x;
        m[MAT_EMIS + 1] = e.y;
        m[MAT_EMIS + 2] = e.z;
        a = V(1, 1, 1);
    }
    m[MAT_ALB] = a.x;
    m[MAT_ALB + 1] = a.y;
    m[MAT_ALB + 2] = a.z;
    m[MAT_TEX] = (float)p->tex;
    m[MAT_TEX_SCALE] = p->tex_m * s;
    // the second colour follows a new colour (a red stone keeps its veining, in red)
    V3 c2 = V(p->r2, p->g2, p->b2);
    if (ms->has_col) c2 = vm(c2, V(a.x / maxf(p->r, 1e-3f), a.y / maxf(p->g, 1e-3f), a.z / maxf(p->b, 1e-3f)));
    m[MAT_COL2] = c2.x;
    m[MAT_COL2 + 1] = c2.y;
    m[MAT_COL2 + 2] = c2.z;
    m[MAT_BUMP] = p->bump;
    m[MAT_DETAIL] = p->detail;
    m[MAT_TRANSL] = x->transl;
    m[MAT_FILM] = x->film;
    m[MAT_GLITTER] = x->glitter;
    m[MAT_SHEER] = x->sheer;
    if (x->glitter > 0) m[MAT_FLAKE_PX] = 8;
    if (p->type == MT_GLASS) {
        m[MAT_IOR] = x->ior;
        m[MAT_DISP] = x->disp;
        m[MAT_OPTIC] = 1;
        // its colour is what it lets through: a faint tint through a metre of clear glass, a deep one if coloured
        V3 t = ms->has_col ? ms->col : V(p->r2, p->g2, p->b2);
        float k = (ms->has_col ? 6.0f : 0.15f) / s;
        m[MAT_ABSORB] = (1 - t.x) * k;
        m[MAT_ABSORB + 1] = (1 - t.y) * k;
        m[MAT_ABSORB + 2] = (1 - t.z) * k;
        m[MAT_ALB] = m[MAT_ALB + 1] = m[MAT_ALB + 2] = 1;
    }
    if (!strcmp(p->name, "phantom")) m[MAT_PHANTOM] = 1;
    if (ms->image) m[MAT_IMG_COL] = (float)ms->image;
    if (ms->join) m[MAT_TEX_CELLS] = 6;
}

// ------------------------------------------------------------------------------------------------------------------
// MOODS: the sun, the sky, the light from every side and the air, as one choice

typedef struct {
    const char *name;
    float sun_az, sun_el;          // degrees: azimuth 0 behind the viewer, 90 from the right, 180 in the picture
    V3 sun;                        // sun colour (irradiance)
    V3 zenith, horizon, away, ground, glow;
    float glow_str, clouds;        // sun glow, cloud cover
    int cloud_type;                // SKY_CLOUD_TYPE
    V3 cloud_lit, cloud_shade;
    float stars, milky, aurora;
    float mist, haze;              // 0..1 amounts
    float env;                     // light from every side (the HDRI's strength)
} Mood;

static const Mood MOODS[] = {
    {"day", 35, 50, {3.2f, 3.0f, 2.7f}, {0.1f, 0.24f, 0.62f}, {0.55f, 0.66f, 0.82f}, {0.5f, 0.62f, 0.82f},
     {0.3f, 0.3f, 0.28f}, {0.6f, 0.55f, 0.45f}, 0.2f, 0.35f, 1, {1.1f, 1.08f, 1.05f}, {0.45f, 0.5f, 0.6f},
     0, 0, 0, 0.05f, 0.25f, 0.9f},
    {"golden", -40, 12, {3.0f, 1.9f, 1.0f}, {0.12f, 0.22f, 0.5f}, {0.85f, 0.6f, 0.38f}, {0.55f, 0.6f, 0.75f},
     {0.2f, 0.18f, 0.15f}, {0.7f, 0.4f, 0.15f}, 0.4f, 0.3f, 3, {1.0f, 0.7f, 0.45f}, {0.3f, 0.3f, 0.45f},
     0, 0, 0, 0.15f, 0.35f, 0.8f},
    {"sunset", 160, 3, {3.2f, 1.45f, 0.62f}, {0.03f, 0.06f, 0.18f}, {0.9f, 0.4f, 0.15f}, {0.3f, 0.22f, 0.35f},
     {0.06f, 0.05f, 0.06f}, {0.6f, 0.22f, 0.06f}, 0.6f, 0.35f, 3, {1.0f, 0.45f, 0.25f}, {0.08f, 0.06f, 0.15f},
     0.4f, 0, 0, 0.3f, 0.4f, 0.6f},
    {"dusk", -59, 6, {3.0f, 1.55f, 0.75f}, {0.01f, 0.026f, 0.1f}, {0.6f, 0.25f, 0.12f}, {0.6f, 0.3f, 0.36f},
     {0.04f, 0.05f, 0.08f}, {0.5f, 0.18f, 0.05f}, 0.6f, 0.34f, 3, {1.0f, 0.42f, 0.3f}, {0.05f, 0.05f, 0.13f},
     1.2f, 0.25f, 0, 0.3f, 0.3f, 0.6f},
    {"night", -30, 30, {0.22f, 0.27f, 0.4f}, {0.004f, 0.008f, 0.025f}, {0.03f, 0.04f, 0.08f},
     {0.02f, 0.03f, 0.06f}, {0.01f, 0.01f, 0.015f}, {0.05f, 0.06f, 0.1f}, 0.1f, 0.15f, 3, {0.3f, 0.33f, 0.45f},
     {0.02f, 0.02f, 0.04f}, 1.6f, 0.45f, 0, 0.2f, 0.15f, 0.25f},
    {"mist", 20, 35, {1.1f, 1.1f, 1.15f}, {0.35f, 0.38f, 0.45f}, {0.62f, 0.64f, 0.68f}, {0.58f, 0.6f, 0.65f},
     {0.25f, 0.25f, 0.25f}, {0.3f, 0.3f, 0.3f}, 0.1f, 0.85f, 2, {0.85f, 0.85f, 0.88f}, {0.45f, 0.47f, 0.52f},
     0, 0, 0, 0.8f, 0.8f, 1.2f},
};
enum { NMOODS = sizeof MOODS / sizeof MOODS[0] };

static const Mood *mood_find(const char *name) {
    for (int i = 0; i < NMOODS; i++) if (!strcmp(MOODS[i].name, name)) return &MOODS[i];
    return 0;
}

// the direction toward the sun (engine axes: x right, y down, z away from the viewer)
static V3 sun_dir(float az_deg, float el_deg) {
    float az = az_deg * PI / 180, el = el_deg * PI / 180;
    return V(sinf(az) * cosf(el), -sinf(el), -cosf(az) * cosf(el));
}

// the procedural sky of a mood; k: picture width / 1920 (star size is in picture pixels)
static void look_sky(const Mood *md, float k, float *s) {
    memset(s, 0, sizeof(float) * 64);
    V3 c[5] = {md->zenith, md->horizon, md->ground, md->glow, md->away};
    int slot[5] = {SKY_ZENITH, SKY_HORIZON, SKY_GROUND, SKY_GLOW, SKY_HORIZON_AWAY};
    for (int i = 0; i < 5; i++) {
        s[slot[i]] = c[i].x;
        s[slot[i] + 1] = c[i].y;
        s[slot[i] + 2] = c[i].z;
    }
    s[SKY_GLOW_WIDTH] = 0.012f;
    s[SKY_GLOW_STR] = md->glow_str;
    s[SKY_GLOW_WIDE] = md->glow_str;
    s[SKY_GRADIENT] = 20;
    s[SKY_GLOW_HUG] = 30;
    s[SKY_SUN_DISC] = md->sun_el > 0 ? 0.6f : 0;
    s[SKY_CLOUD_COVER] = md->clouds;
    s[SKY_CLOUD_R] = 2.5f;
    s[SKY_CLOUD_SOFT] = 0.5f;
    s[SKY_CLOUD_ALPHA] = 0.85f;
    s[SKY_CLOUD_SEED] = 4;
    s[SKY_CLOUD_TYPE] = (float)md->cloud_type;
    s[SKY_DECK_H] = 1;
    s[SKY_CLOUD_SIGMA] = 4;
    V3 cl[2] = {md->cloud_lit, md->cloud_shade};
    for (int i = 0; i < 2; i++) for (int a = 0; a < 3; a++)
        s[(i ? SKY_CLOUD_SHADE : SKY_CLOUD_LIT) + a] = (&cl[i].x)[a];
    s[SKY_DECK_SEP] = 0.985f;
    s[SKY_DOME] = 1;
    s[SKY_STARS] = md->stars;
    s[SKY_STAR_CELLS] = 40;
    s[SKY_STAR_CELL_EL] = 0.006f;
    s[SKY_STAR_SHARE] = 0.5f;
    s[SKY_STAR_SIZE] = 0.7f * k;
    s[SKY_STAR_FADE0] = 0.045f;
    s[SKY_STAR_FADE1] = 0.11f;
    s[SKY_MILKY] = md->milky;
    s[SKY_MILKY_EL] = 0.1f;
    s[SKY_AURORA] = md->aurora;
    float lo[3] = {0.1f, 0.9f, 0.55f}, hi[3] = {0.5f, 0.25f, 0.8f};
    for (int a = 0; a < 3; a++) {
        s[SKY_AURORA_LO + a] = lo[a];
        s[SKY_AURORA_HI + a] = hi[a];
    }
    s[SKY_AURORA_BASE] = 0.06f;
    s[SKY_AURORA_HEIGHT] = 0.07f;
}

// RGBE: a colour as three mantissas sharing one exponent (the HDRI format)
static void rgbe_put(unsigned char *p, V3 c) {
    float mx = maxf(c.x, maxf(c.y, c.z));
    if (mx < 1e-9f) {
        p[0] = p[1] = p[2] = p[3] = 0;
        return;
    }
    int ex;
    float f = frexpf(mx, &ex) * 256 / mx;
    p[0] = (unsigned char)(c.x * f);
    p[1] = (unsigned char)(c.y * f);
    p[2] = (unsigned char)(c.z * f);
    p[3] = (unsigned char)(ex + 128);
}

// the light from every side: a small panorama of the mood's sky (warm toward the sun, the mood's away colour
// opposite, its zenith overhead, its ground below), shown nowhere, lighting everything (st_env)
static void look_env(const Mood *md) {
    enum { EW = 128, EH = 64 };
    static unsigned char env[EW * EH * 4];
    float az_sun = md->sun_az * PI / 180;
    for (int y = 0; y < EH; y++) for (int x = 0; x < EW; x++) {
        float el = (0.5f - (y + 0.5f) / EH) * PI, az = ((x + 0.5f) / EW - 0.5f) * 2 * PI;
        float toward = 0.5f + 0.5f * cosf(az - az_sun), up = el > 0 ? sqrtf(sinf(el)) : 0;
        V3 hz = mix3(md->away, md->horizon, toward);
        V3 c = el < 0 ? md->ground : mix3(hz, md->zenith, up);
        rgbe_put(env + (y * EW + x) * 4, c);
    }
    st_env(EW, EH, env, 0, md->env, 0, 0.25f, 0);
}

// ------------------------------------------------------------------------------------------------------------------
// QUALITY

enum { Q_DRAFT, Q_GOOD, Q_BEST };
static const char *QUALITY_NAMES[] = {"draft", "good", "best"};

typedef struct { int os, ns_sun, ns_ao, ns_light, ns_gloss, gi, aa, denoise; } Quality;
static const Quality QUALITY[] = {
    {1, 2, 2, 1, 1, 1, 0, 2},          // draft: a quick look to check a scene (seconds)
    {1, 4, 4, 2, 2, 2, 2, 3},          // good
    {2, 6, 6, 3, 3, 2, 2, 3},          // best: what the example renders with
};
