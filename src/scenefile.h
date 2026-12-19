// scenefile.h - A SCENE AS TEXT: one thing per line, in metres and plain words, read into the scene layer.
//
//     # a lake at dusk
//     picture 1920 1080
//     mood dusk
//     ground grass
//     water level=-0.3 shore=14 lilies=0.3
//     mountains distance=600 height=120 snow=0.6
//     sphere name=orb at=0.1,0.35,7 radius=0.15 material=marble
//     lamp at=-0.2,0.25,9 color=candle brightness=0.3
//     box name=hut at=0,11 size=0.5,0.4,0.5 material=wood turn=20
//     rock at=0.2,-0.3,25 size=1.5,1,1.2
//     model file=duck.glb at=0.1,5 size=0.2
//
// The first word says what the line is; the rest are key=value pairs (or, for a few, plain values).  Lengths may
// carry a unit (30cm, 2m, 1.5km; metres if none).  at=x,z stands a thing on the ground; at=x,y,z sets the height of
// its base.  x is to the right, z away from the viewer (who stands at x = 0, z = 0), y up.  Every thing takes name=,
// material=, color=, turn= (degrees to the right), tilt=, roll= and fit=shrink|join|keep.  A line that cannot be
// read is reported with its number and skipped, so one mistake never costs the whole picture.  The picture repeats
// sideways, every few tenths of a metre near the viewer (the report gives the widths), so a scene is arranged in
// depth, near x = 0.  docs/scenes.md lists every word.

#define MAX_ARGS 24

typedef struct {
    int line, n;
    char *key[MAX_ARGS], *val[MAX_ARGS];      // key 0: a plain value
    int used[MAX_ARGS];
    const char *asked[48];                    // the keys its reader looked for: what a misspelt key is matched to
    int nasked;
} Line;

// the edit distance between two short words (for "did you mean")
static int word_distance(const char *a, const char *b) {
    int la = (int)strlen(a), lb = (int)strlen(b), d[33][33];
    if (la > 32 || lb > 32) return 99;
    for (int i = 0; i <= la; i++) d[i][0] = i;
    for (int j = 0; j <= lb; j++) d[0][j] = j;
    for (int i = 1; i <= la; i++) for (int j = 1; j <= lb; j++) {
        int c = d[i - 1][j - 1] + (a[i - 1] != b[j - 1]);
        d[i][j] = c < d[i - 1][j] + 1 ? (c < d[i][j - 1] + 1 ? c : d[i][j - 1] + 1)
                                      : (d[i - 1][j] + 1 < d[i][j - 1] + 1 ? d[i - 1][j] + 1 : d[i][j - 1] + 1);
    }
    return d[la][lb];
}

// the nearest of a list of words, or "" if none is near
static const char *nearest_word(const char *w, const char *const *list, int n, int stride) {
    const char *best = "";
    int bd = 3;
    for (int i = 0; i < n; i++) {
        const char *c = *(const char *const *)((const char *)list + (size_t)i * stride);
        int d = word_distance(w, c);
        if (d < bd) {
            bd = d;
            best = c;
        }
    }
    return best;
}

static void line_error(const Line *L, const char *fmt, ...) {
    char msg[400];
    va_list ap;
    va_start(ap, fmt);
    vsnprintf(msg, sizeof msg, fmt, ap);
    va_end(ap);
    say("error", "line %d: %s", L->line, msg);
}

// the value of key k (0 if absent); marks it read
static const char *arg(Line *L, const char *k) {
    int seen = 0;
    for (int i = 0; i < L->nasked && !seen; i++) seen = !strcmp(L->asked[i], k);
    if (!seen && L->nasked < (int)(sizeof L->asked / sizeof L->asked[0])) L->asked[L->nasked++] = k;
    for (int i = 0; i < L->n; i++) if (L->key[i] && !strcmp(L->key[i], k)) {
        L->used[i] = 1;
        return L->val[i];
    }
    return 0;
}

// the i-th plain value (0 if absent)
static const char *plain(Line *L, int i) {
    for (int j = 0; j < L->n; j++) if (!L->key[j] && i-- == 0) {
        L->used[j] = 1;
        return L->val[j];
    }
    return 0;
}

// a number, with a unit of length or angle if it has one; 0 if it is not a number
static int read_num(const char *s, float *v) {
    char *end;
    float x = strtof(s, &end);
    if (end == s) return 0;
    if (!strcmp(end, "cm")) x *= 0.01f;
    else if (!strcmp(end, "mm")) x *= 0.001f;
    else if (!strcmp(end, "km")) x *= 1000;
    else if (*end && strcmp(end, "m") && strcmp(end, "deg") && strcmp(end, "%")) return 0;
    if (!strcmp(end, "%")) x *= 0.01f;
    if (!isfinite(x)) return 0;
    *v = x;
    return 1;
}

// up to n numbers separated by commas; returns how many were read, -1 if one is not a number
static int read_nums(const char *s, float *v, int n) {
    char buf[128];
    snprintf(buf, sizeof buf, "%s", s);
    int k = 0;
    for (char *p = strtok(buf, ","); p; p = strtok(0, ",")) {
        if (k == n || !read_num(p, &v[k])) return -1;
        k++;
    }
    return k;
}

// key k as a number in [lo, hi] (def if absent; reported and clamped if out of range)
static float num(Line *L, const char *k, float def, float lo, float hi) {
    const char *s = arg(L, k);
    float v;
    if (!s) return def;
    if (!read_num(s, &v)) {
        line_error(L, "%s=%s is not a number", k, s);
        return def;
    }
    if (v < lo || v > hi) {
        line_error(L, "%s=%s is outside %g .. %g: using %g", k, s, lo, hi, clampf(v, lo, hi));
        v = clampf(v, lo, hi);
    }
    return v;
}

static int colour(Line *L, const char *k, V3 *c) {
    const char *s = arg(L, k);
    if (!s && !strcmp(k, "color")) s = arg(L, "colour");
    if (!s) return 0;
    if (colour_parse(s, c)) return 1;
    const char *near = nearest_word(s, &COLOURS[0].name, sizeof COLOURS / sizeof COLOURS[0], sizeof COLOURS[0]);
    line_error(L, "unknown colour '%s'%s%s%s (a name, #rrggbb, or r,g,b from 0 to 1)", s,
               *near ? " (did you mean " : "", near, *near ? "?)" : "");
    return 0;
}

static int yes(Line *L, const char *k, int def) {
    const char *s = arg(L, k);
    if (!s) return def;
    return !strcmp(s, "yes") || !strcmp(s, "on") || !strcmp(s, "true") || !strcmp(s, "1");
}

// the material of a thing: material= (a preset, else def) with color=, and an image (texture id + 1; 0: none)
static int material(Line *L, const char *def, int join, int image) {
    const char *m = arg(L, "material");
    if (!m) m = def;
    V3 c;
    int has = colour(L, "color", &c);
    int id = scene_material(m, has, c, image, join);
    if (id < 0) {
        const char *near = nearest_word(m, &PRESETS[0].name, NPRESETS, sizeof PRESETS[0]);
        line_error(L, "unknown material '%s'%s%s%s: using %s", m, *near ? " (did you mean " : "", near,
                   *near ? "?)" : "", def);
        id = scene_material(def, has, c, image, join);
        if (id < 0) id = scene_material("matte", has, c, image, join);
    }
    return id;
}

// where a thing stands: at=x,z (on the ground) or at=x,y,z
static V3 place(Line *L) {
    const char *s = arg(L, "at");
    float v[3];
    if (!s) {
        line_error(L, "it needs at=x,z (on the ground) or at=x,y,z: put at 0,10");
        return V(0, 0, 10);
    }
    int n = read_nums(s, v, 3);
    if (n == 2) return V(v[0], 0, v[1]);
    if (n == 3) return V(v[0], v[1], v[2]);
    line_error(L, "at=%s: it takes two numbers (x,z) or three (x,y,z): put at 0,10", s);
    return V(0, 0, 10);
}

// a size: one number (every side) or three (width, height, depth)
static V3 size3(Line *L, const char *k, V3 def) {
    const char *s = arg(L, k);
    float v[3];
    if (!s) return def;
    int n = read_nums(s, v, 3);
    if (n == 1) return V(v[0], v[0], v[0]);
    if (n == 3 && v[0] > 0 && v[1] > 0 && v[2] > 0) return V(v[0], v[1], v[2]);
    line_error(L, "%s=%s: give one size or three (width,height,depth), all above 0", k, s);
    return def;
}

// a line left out whole: its keys are not reported one by one
static void line_skip(Line *L) {
    for (int i = 0; i < L->n; i++) L->used[i] = 1;
}

// what every shape and model takes: name=, fit=, at=, turn=, tilt=, roll=.  Returns the new thing (-1: none).
static int thing_open(Line *L, int kind, const char *name, float *R) {
    const char *nm = arg(L, "name"), *fs = arg(L, "fit");
    int fit = FIT_SHRINK;
    if (fs) {
        fit = -1;
        for (int i = 0; i < 3; i++) if (!strcmp(fs, FIT_NAMES[i])) fit = i;
        if (fit < 0) {
            line_error(L, "fit=%s: it is shrink, join or keep", fs);
            fit = FIT_SHRINK;
        }
    }
    V3 base = place(L);
    rot_make(num(L, "turn", 0, -360, 360), num(L, "tilt", 0, -360, 360), num(L, "roll", 0, -360, 360), R);
    int id = thing_begin(nm ? nm : name, kind, fit, L->line);
    if (id < 0) {
        line_error(L, "more than %d things: the rest are left out", MAX_THINGS);
        line_skip(L);
        return -1;
    }
    SC.th[id].base = base;
    return id;
}

static const char *FRACTALS[] = {"bulb", "box", "menger", "julia", "kifs"};

// one shape
static void read_thing(Line *L, int kind, const char *word) {
    float R[9];
    int id = thing_open(L, kind, word, R);
    if (id < 0) return;
    V3 base = SC.th[id].base;
    int join = SC.th[id].fit == FIT_JOIN;
    V3 size = V(1, 1, 1);
    int sub = 0;
    float bumps = 0;
    const char *def = "stone";
    switch (kind) {
    case K_BOX: size = size3(L, "size", V(1, 1, 1)); break;
    case K_PANEL:
        size = V(num(L, "width", 1, 0.01f, 1e4f), num(L, "height", 1, 0.01f, 1e4f), 0);
        def = "paper";
        break;
    case K_SPHERE: size.x = num(L, "radius", 0.5f, 0.001f, 1e4f); break;
    case K_CYLINDER: case K_CONE:
        size = V(num(L, "radius", 0.5f, 0.001f, 1e4f), num(L, "height", 1, 0.001f, 1e4f), 0);
        break;
    case K_TORUS:
        size = V(num(L, "radius", 1, 0.001f, 1e4f), num(L, "tube", 0.25f, 0.001f, 1e4f), 0);
        if (size.y >= size.x) {
            line_error(L, "tube=%g is not thinner than radius=%g: made %g", size.y, size.x, 0.5f * size.x);
            size.y = 0.5f * size.x;
        }
        break;
    case K_ROCK:
        size = size3(L, "size", V(1, 0.7f, 0.9f));
        bumps = num(L, "bumps", 0.5f, 0, 1);
        def = "rock";
        break;
    case K_FRACTAL: {
        size.x = num(L, "size", 1, 0.01f, 1e4f);
        const char *k = arg(L, "kind");
        if (k) {
            sub = -1;
            for (int i = 0; i < 5; i++) if (!strcmp(k, FRACTALS[i])) sub = i;
            if (sub < 0) {
                line_error(L, "kind=%s: it is bulb, box, menger, julia or kifs", k);
                sub = 0;
            }
        }
        def = "gold";
        break;
    }
    default: break;
    }
    int image = 0;
    const char *img = kind == K_PANEL ? arg(L, "image") : 0;      // a panel may carry a picture
    if (img && !(image = load_image(img)))
        line_error(L, "cannot read the image '%s' (a PNG file, found from the scene's folder)", img);
    int mat = material(L, def, join, image);
    shape_make(kind, sub, size, bumps, R, base, mat, id);
    thing_end(id);
}

static void read_model(Line *L) {
    const char *file = arg(L, "file");
    if (!file) {
        line_error(L, "a model needs file=name.glb (or .gltf, .obj)");
        line_skip(L);
        return;
    }
    char name[64];                                // its name, unless given: the file's, without folder or ending
    const char *slash = strrchr(file, '/');
    snprintf(name, sizeof name, "%s", slash ? slash + 1 : file);
    char *dot = strrchr(name, '.');
    if (dot && dot != name) *dot = 0;
    float R[9];
    int id = thing_open(L, K_MODEL, name, R);
    if (id < 0) return;
    float size = num(L, "size", 0, 0, 1e5f), scale = num(L, "scale", 0, 0, 1e5f);
    // material= or color= replaces what the model brings
    int over = arg(L, "material") || arg(L, "color") || arg(L, "colour") ? material(L, "plastic", 0, 0) : -1;
    char err[300] = "";
    if (!import_model(file, id, size, scale, R, SC.th[id].base, over, err)) line_error(L, "%s", err);
    else if (*err) say("note", "line %d: %s", L->line, err);
    thing_end(id);
}

static void read_lamp(Line *L) {
    const char *nm = arg(L, "name");
    V3 p = place(L);
    V3 col = V(1.0f, 0.62f, 0.3f);
    colour(L, "color", &col);
    float r = num(L, "radius", 0.05f, 0.001f, 100);
    if (p.y == 0) p.y = r;                        // a lamp with no height sits on the ground
    if (SC.nlamp >= 64) {
        line_error(L, "more than 64 lamps: the rest are left out");
        line_skip(L);
        return;
    }
    MLamp *l = &SC.lamp[SC.nlamp++];
    l->p = p;
    l->r = r;
    l->bright = num(L, "brightness", 1, 0, 1e4f);
    l->col = col;
    l->thing = -1;
    if (yes(L, "bulb", 1)) {                      // a glowing bulb that the light belongs to
        int id = thing_begin(nm ? nm : "lamp", K_LAMP, FIT_SHRINK, L->line);
        if (id < 0) return;
        SC.th[id].base = V(p.x, p.y - r, p.z);
        int mat = scene_material("glow", 1, col, 0, 0);
        MSph *s = sph_new();
        s->c = p;
        s->r = r;
        s->mat = mat;
        s->thing = id;
        s->imp = -1;
        s->fl = 0;                                // the bulb casts no shadow on its own light
        thing_end(id);
        l->thing = id;
    }
}

static void read_terrain(Line *L, int kind) {
    if (SC.nterr >= 4) {
        line_error(L, "at most four ranges of mountains or hills");
        line_skip(L);
        return;
    }
    Terrain *t = &SC.terr[SC.nterr++];
    t->on = 1;
    t->kind = kind;
    t->dist = num(L, "distance", kind ? 150 : 600, 5, 1e5f);
    t->height = num(L, "height", kind ? 0.12f * t->dist : 0.2f * t->dist, 0.1f, 1e5f);
    t->snow = num(L, "snow", 0, 0, 1);
    t->mat = material(L, kind ? "grass" : "rock", 1, 0);
}

static const char *WORDS[] = {"picture", "camera", "mood", "sun", "sky", "air", "exposure", "quality", "ground",
                              "water", "mountains", "hills", "box", "sphere", "cylinder", "cone", "torus", "rock",
                              "fractal", "panel", "model", "lamp"};
enum { NWORDS = sizeof WORDS / sizeof WORDS[0] };

static void read_line(Line *L, const char *w) {
    float v;
    if (!strcmp(w, "picture")) {
        const char *a = plain(L, 0), *b = plain(L, 1);
        int k8 = a && !strcasecmp(a, "8k");        // picture 8k: 7680 x 4320
        SC.w = (int)num(L, "width", k8 ? 7680 : a && read_num(a, &v) ? v : SC.w, 64, 16384);
        SC.h = (int)num(L, "height", k8 && !b ? 4320 : b && read_num(b, &v) ? v : SC.h, 64, 16384);
    } else if (!strcmp(w, "camera")) {
        SC.eye_h = num(L, "height", SC.eye_h, 0.01f, 1e4f);
        SC.fov_set |= arg(L, "fov") != 0;
        SC.fov = num(L, "fov", SC.fov, 10, 90);
        SC.horizon = num(L, "horizon", SC.horizon, 0.1f, 0.9f);
    } else if (!strcmp(w, "mood")) {
        const char *m = plain(L, 0);
        const Mood *md = m ? mood_find(m) : 0;
        if (!md) {
            const char *near = m ? nearest_word(m, &MOODS[0].name, NMOODS, sizeof MOODS[0]) : "";
            line_error(L, "unknown mood '%s'%s%s%s (day, golden, sunset, dusk, night, mist)", m ? m : "",
                       *near ? " (did you mean " : "", near, *near ? "?)" : "");
            return;
        }
        SC.mood = md;
        SC.sun_az = md->sun_az;
        SC.sun_el = md->sun_el;
    } else if (!strcmp(w, "sun")) {
        SC.sun_az = num(L, "azimuth", SC.sun_az, -360, 360);
        SC.sun_el = num(L, "elevation", SC.sun_el, -10, 90);
        SC.sun_k = num(L, "strength", 1, 0, 100);
        colour(L, "color", &SC.sun_col);
    } else if (!strcmp(w, "sky")) {
        SC.clouds = num(L, "clouds", -1, 0, 1);
        SC.stars = num(L, "stars", -1, 0, 3);
        SC.milky = num(L, "milky", -1, 0, 1);
        SC.aurora = num(L, "aurora", -1, 0, 1);
    } else if (!strcmp(w, "air")) {
        SC.mist = num(L, "mist", -1, 0, 1);
        SC.haze = num(L, "haze", -1, 0, 1);
    } else if (!strcmp(w, "exposure")) {
        const char *a = plain(L, 0);
        SC.exposure = a && read_num(a, &v) ? clampf(v, 0.05f, 20) : num(L, "value", 1, 0.05f, 20);
    } else if (!strcmp(w, "quality")) {
        const char *q = plain(L, 0);
        int k = -1;
        for (int i = 0; q && i < 3; i++) if (!strcmp(q, QUALITY_NAMES[i])) k = i;
        if (k < 0) line_error(L, "quality is draft, good or best");
        else SC.quality = k;
    } else if (!strcmp(w, "ground")) {
        const char *m = plain(L, 0);
        if (m && !strcmp(m, "none")) {
            SC.ground = 0;
            return;
        }
        SC.ground = 1;
        SC.ground_mat = material(L, m ? m : "grass", 1, 0);         // "ground sand": the plain word is the material
    } else if (!strcmp(w, "water")) {
        SC.water = 1;
        SC.water_y = num(L, "level", 0, -1e3f, 1e3f);
        SC.lilies = num(L, "lilies", 0, 0, 1);
        SC.ripples = num(L, "ripples", 1, 0, 3);
        SC.shore = num(L, "shore", 0, 0, 1e5f);
        colour(L, "color", &SC.water_col);
        if (SC.water_y >= SC.eye_h) line_error(L, "the water is above the eyes: put it below camera height");
    } else if (!strcmp(w, "mountains") || !strcmp(w, "hills")) read_terrain(L, w[0] == 'h');
    else if (!strcmp(w, "model")) read_model(L);
    else if (!strcmp(w, "lamp")) read_lamp(L);
    else {
        static const char *kw[] = {"box", "sphere", "cylinder", "cone", "torus", "rock", "fractal", "panel"};
        static const int kk[] = {K_BOX, K_SPHERE, K_CYLINDER, K_CONE, K_TORUS, K_ROCK, K_FRACTAL, K_PANEL};
        for (int i = 0; i < 8; i++) if (!strcmp(w, kw[i])) {
            read_thing(L, kk[i], w);
            return;
        }
        const char *near = nearest_word(w, WORDS, NWORDS, sizeof WORDS[0]);
        line_error(L, "'%s' is not a word a scene knows%s%s%s", w, *near ? " (did you mean " : "", near,
                   *near ? "?)" : "");
        line_skip(L);
    }
}

// Read a scene from text.  Returns the number of lines with errors (each one reported).
static int scene_parse(char *text) {
    int nerr = 0, lineno = 0;
    for (char *s = text, *next; s && *s; s = next) {
        next = strchr(s, '\n');
        if (next) *next++ = 0;
        lineno++;
        for (char *c = s; *c; c++)              // a comment starts a word: color=#88aaff is a colour
            if (*c == '#' && (c == s || c[-1] == ' ' || c[-1] == '\t')) {
                *c = 0;
                break;
            }
        Line L;
        memset(&L, 0, sizeof L);
        L.line = lineno;
        char *word = 0;
        for (char *t = strtok(s, " \t\r"); t; t = strtok(0, " \t\r")) {
            // lower case, all but the names of files and things
            char *eq = strchr(t, '='), *stop = 0;
            if (eq && (!strncasecmp(t, "file=", 5) || !strncasecmp(t, "image=", 6) || !strncasecmp(t, "name=", 5)))
                stop = eq;
            for (char *c = t; *c && c != stop; c++) if (*c >= 'A' && *c <= 'Z') *c += 32;
            if (!word) {
                word = t;
                continue;
            }
            if (L.n == MAX_ARGS) break;
            if (eq) {
                *eq = 0;
                L.key[L.n] = t;
                L.val[L.n] = eq + 1;
            } else L.val[L.n] = t;
            L.n++;
        }
        if (!word) continue;
        int before = SC.nwarn;
        read_line(&L, word);
        for (int i = 0; i < L.n; i++) if (!L.used[i]) {
            const char *near = L.key[i] ? nearest_word(L.key[i], L.asked, L.nasked, sizeof L.asked[0]) : "";
            if (L.key[i]) line_error(&L, "%s does not take %s= (left out)%s%s%s", word, L.key[i],
                                     *near ? " (did you mean " : "", near, *near ? "=?)" : "");
            else line_error(&L, "%s does not take the value '%s' (left out)", word, L.val[i]);
        }
        nerr += SC.nwarn > before;
        if (nerr == 40 && next && *next) {
            say("error", "the rest (after line %d) is left out: too many lines could not be read (is it a scene "
                "file?)", lineno);
            break;
        }
    }
    return nerr;
}

// ------------------------------------------------------------------------------------------------------------------
// API: render the scene file `path` into the PNG `out`, with its depth beside it (name_depth.png) and the report
// (name_report.txt).  w, h > 0: a size other than the scene's (w > 0 alone: that width, at the scene's shape);
// quality >= 0: draft (0), good (1) or best (2) instead of the scene's.  Prints the report; returns the number of
// things it reports as wrong (0: none).
int st_scene_render(const char *path, const char *out, int w, int h, int quality) {
    scene_reset();
    long n;
    char dir[1024];
    snprintf(dir, sizeof dir, "%s", path);
    char *slash = strrchr(dir, '/');
    if (slash) *slash = 0;
    else snprintf(dir, sizeof dir, ".");
    SCENE_DIR = "";
    char *text = (char *)file_read(path, &n);
    SCENE_DIR = dir;
    if (!text) {
        fprintf(stderr, "cannot open the scene file %s\n", path);
        return 1;
    }
    if (memchr(text, 0, (size_t)n)) say("error", "%s is not a text file, so nothing in it was read", path);
    else scene_parse(text);
    free(text);
    if (SC.ground && SC.water && SC.shore <= 0)
        say("warning", "the ground %s the water: give water shore= (how far the ground reaches), or say ground none",
            SC.water_y <= 0 ? "hides" : "is under");
    if (w > 0 && h <= 0) h = (int)lroundf((float)SC.h * w / SC.w);   // a width alone keeps the scene's shape
    if (w > 0) SC.w = w;
    if (h > 0) SC.h = h;
    int big = SC.w > SC.h ? SC.w : SC.h;
    if (big > 16384) {                              // the largest picture the engine makes, as for `picture`
        int w0 = SC.w, h0 = SC.h;
        SC.w = (int)((double)SC.w * 16384 / big);
        SC.h = (int)((double)SC.h * 16384 / big);
        say("fixed", "%d x %d is larger than 16384 pixels on a side: made %d x %d", w0, h0, SC.w, SC.h);
    }
    if (SC.w < 64) SC.w = 64;
    if (SC.h < 64) SC.h = 64;
    if (quality >= 0 && quality <= Q_BEST) SC.quality = quality;
    int prims = scene_build();
    fprintf(stderr, "%s: %d x %d, %d things, %d primitives, %s quality\n", path, SC.w, SC.h, SC.nth, prims,
            QUALITY_NAMES[SC.quality]);
    Image im;
    scene_render(&im);
    scene_check(&im);
    char name[1024];
    snprintf(name, sizeof name, "%s", out);
    char *dot = strrchr(name, '.');
    if (dot && !strcmp(dot, ".png")) *dot = 0;
    char depth[1100], rep[1100];
    snprintf(depth, sizeof depth, "%s_depth.png", name);
    snprintf(rep, sizeof rep, "%s_report.txt", name);
    if (!st_write_png(out, SC.w, SC.h, im.rgb, im.exposure)) say("error", "cannot write %s", out);
    if (!depth_png(depth, SC.w, SC.h, im.sep, SC.E)) say("error", "cannot write %s", depth);
    image_free(&im);
    FILE *f = strcmp(rep, path) ? fopen(rep, "w") : 0;           // (never over the scene itself)
    if (f) {
        fputs(SC.rep ? SC.rep : "", f);
        fclose(f);
    }
    fputs(SC.rep ? SC.rep : "", stdout);
    return SC.nwarn;
}
