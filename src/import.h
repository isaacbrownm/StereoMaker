// import.h - MODELS AND PICTURES FROM FILES: glTF (.gltf, .glb), OBJ (with its .mtl) and PNG, into the scene layer.
//
// A model comes in as its own triangles, materials and colour images, set down like any other thing: sized (size=:
// its largest side in metres; scale=: metres per model unit; else as it is, glTF's unit being the metre), turned,
// and stood with its footprint's middle on at=.  glTF and OBJ face +z toward the viewer with y up; the scene's z
// runs away from the viewer, so a model's front faces the eyes.  Every material keeps the surface detail of the
// presets (look.h) so that even a model of plain colour gives the eyes something to fuse.  What a file holds that
// the engine cannot use (JPEG images, lines and points, animation) is left out and said in the report.

// ------------------------------------------------------------------------------------------------------------------
// FILES

static const char *SCENE_DIR = ".";           // the scene file's folder: the files it names are found from there

static unsigned char *file_read(const char *name, long *n) {
    char path[1024];
    if (name[0] == '/' || !*SCENE_DIR || !strcmp(SCENE_DIR, ".")) snprintf(path, sizeof path, "%s", name);
    else snprintf(path, sizeof path, "%s/%s", SCENE_DIR, name);
    FILE *f = fopen(path, "rb");
    if (!f) return 0;
    fseek(f, 0, SEEK_END);
    long k = ftell(f);
    fseek(f, 0, SEEK_SET);
    unsigned char *b = k >= 0 ? malloc((size_t)k + 1) : 0;
    if (!b || fread(b, 1, (size_t)k, f) != (size_t)k) {
        free(b);
        fclose(f);
        return 0;
    }
    fclose(f);
    b[k] = 0;
    *n = k;
    return b;
}

// a file named by another file: relative to that file's folder
static void path_beside(const char *file, const char *name, char *out, size_t n) {
    const char *slash = strrchr(file, '/');
    if (!slash || name[0] == '/') snprintf(out, n, "%s", name);
    else snprintf(out, n, "%.*s/%s", (int)(slash - file), file, name);
}

// ------------------------------------------------------------------------------------------------------------------
// IMAGES (png.h decodes them)

// an image for the scene from PNG bytes; returns its texture id + 1, 0 if it cannot be read
static int image_add(const unsigned char *b, long n) {
    int w, h;
    if (SC.nimg >= 64) return 0;
    unsigned char *px = png_decode(b, n, &w, &h);
    if (!px) return 0;
    SC.img[SC.nimg] = px;
    SC.imgw[SC.nimg] = w;
    SC.imgh[SC.nimg] = h;
    return ++SC.nimg;
}

static int load_image(const char *name) {
    long n;
    unsigned char *b = file_read(name, &n);
    int t = b ? image_add(b, n) : 0;
    free(b);
    return t;
}

// ------------------------------------------------------------------------------------------------------------------
// A MODEL BEING READ: its triangles in its own frame, then set down

typedef struct {
    int t0, nmat0;                 // its first triangle, the scene's materials before it
    int over;                      // a material that replaces its own (-1: none)
    int nojpeg, nolines;           // what was left out
} Model;

// a triangle of the model (its frame: y up, +z toward the viewer); n: 0 for the face normal
static void model_tri(const Model *M, int thing, const float *p, const float *n, const float *uv, int mat) {
    V3 a = V(p[0], p[1], -p[2]), b = V(p[3], p[4], -p[5]), c = V(p[6], p[7], -p[8]);
    V3 f = cross(sub(c, a), sub(b, a));                    // (its winding turns with the flip of z)
    if (dot(f, f) < 1e-30f) return;
    f = nrm(f);
    V3 na = f, nb = f, nc = f;
    if (n) {
        na = nrm(V(n[0], n[1], -n[2]));
        nb = nrm(V(n[3], n[4], -n[5]));
        nc = nrm(V(n[6], n[7], -n[8]));
        if (!(dot(na, na) > 0.5f)) na = f;                 // a zero or broken normal
        if (!(dot(nb, nb) > 0.5f)) nb = f;
        if (!(dot(nc, nc) > 0.5f)) nc = f;
    }
    int m = M->over >= 0 ? M->over : mat;
    int fl = ST_F_SHADOW | (SC.mat[m].p.type == MT_GLASS ? ST_F_GLASS : 0);
    shape_tri(a, b, c, na, nb, nc, uv, m, thing, fl);
}

// a material of the model: plastic, as the file colours it
static int model_material(V3 col, float rough, float metal, V3 emis, float transmit, int image) {
    int id = scene_material(transmit > 0.5f ? "glass" : metal > 0.5f ? "metal" : "plastic", 1, col, image, 0);
    if (id < 0) return 0;
    MatSpec m = SC.mat[id];
    if (transmit <= 0.5f) {
        m.p.rough = clampf(rough, 0.05f, 1);
        m.p.metal = metal > 0.5f ? 1 : 0;
    }
    if (emis.x + emis.y + emis.z > 0.05f) {           // a glowing material: its own glow colour
        m.p.type = MT_EMIT;
        m.has_col = 1;
        m.col = emis;
        m.x.glow = 1.5f;
    }
    for (int i = 0; i < SC.nmat; i++) if (!memcmp(&SC.mat[i], &m, sizeof m)) return i;
    SC.mat = realloc(SC.mat, sizeof(MatSpec) * (SC.nmat + 1));
    SC.mat[SC.nmat] = m;
    return SC.nmat++;
}

// size, turn and set down the model's triangles [M->t0, ntri)
static int model_place(const Model *M, float size, float scale, const float *R, V3 base, char *err) {
    if (SC.ntri == M->t0) {
        snprintf(err, 300, "the model has no triangles");
        return 0;
    }
    V3 mn = V(1e30f, 1e30f, 1e30f), mx = V(-1e30f, -1e30f, -1e30f);
    for (int i = M->t0; i < SC.ntri; i++) for (int k = 0; k < 3; k++) {
        const float *p = SC.tri[i].p + k * 3;
        mn = V(minf(mn.x, p[0]), minf(mn.y, p[1]), minf(mn.z, p[2]));
        mx = V(maxf(mx.x, p[0]), maxf(mx.y, p[1]), maxf(mx.z, p[2]));
    }
    float big = maxf(mx.x - mn.x, maxf(mx.y - mn.y, mx.z - mn.z));
    float k = size > 0 ? size / maxf(big, 1e-9f) : scale > 0 ? scale : 1;
    V3 c = V(0.5f * (mn.x + mx.x), mn.y, 0.5f * (mn.z + mx.z));
    for (int i = M->t0; i < SC.ntri; i++) for (int q = 0; q < 3; q++) {
        float *p = SC.tri[i].p + q * 3;
        p[0] = (p[0] - c.x) * k;
        p[1] = (p[1] - c.y) * k;
        p[2] = (p[2] - c.z) * k;
    }
    shape_place(M->t0, R, base);
    int n = 0;
    n += snprintf(err + n, 300 - n, "%d triangles, %.2f m tall", SC.ntri - M->t0, (mx.y - mn.y) * k);
    if (M->nojpeg) n += snprintf(err + n, 300 - n, "; %d JPEG image(s) left out (PNG only): plain values stand "
                                 "in for them", M->nojpeg);
    if (M->nolines) snprintf(err + n, 300 - n, "; lines and points left out");
    return 1;
}

// ------------------------------------------------------------------------------------------------------------------
// OBJ

static int obj_index(const char *s, int n, int *out) {
    int i = atoi(s);
    *out = i > 0 ? i - 1 : n + i;
    return *out >= 0 && *out < n;
}

typedef struct { char name[64]; V3 kd; float ns; char map[1024]; } ObjMat;

static int obj_mtl(const char *objpath, const char *lib, ObjMat **mats, int *nm) {
    char path[1024];
    path_beside(objpath, lib, path, sizeof path);
    long n;
    char *t = (char *)file_read(path, &n);
    if (!t) return 0;
    ObjMat *m = 0;
    for (char *s = strtok(t, "\n"); s; s = strtok(0, "\n")) {
        while (*s == ' ' || *s == '\t') s++;
        char a[256] = "";
        if (!strncmp(s, "newmtl", 6) && sscanf(s + 6, "%63s", a) == 1) {
            *mats = realloc(*mats, sizeof(ObjMat) * (*nm + 1));
            m = &(*mats)[(*nm)++];
            memset(m, 0, sizeof *m);
            snprintf(m->name, sizeof m->name, "%.63s", a);
            m->kd = V(0.7f, 0.7f, 0.7f);
            m->ns = 50;
        } else if (m && !strncmp(s, "Kd", 2)) sscanf(s + 2, "%f %f %f", &m->kd.x, &m->kd.y, &m->kd.z);
        else if (m && !strncmp(s, "Ns", 2)) sscanf(s + 2, "%f", &m->ns);
        else if (m && !strncmp(s, "map_Kd", 6) && sscanf(s + 6, "%255s", a) == 1) {
            char full[1024];
            path_beside(lib, a, full, sizeof full);
            snprintf(m->map, sizeof m->map, "%s", full);
        }
    }
    free(t);
    return 1;
}

static int import_obj(const char *file, int thing, Model *M, char *err) {
    long n;
    char *t = (char *)file_read(file, &n);
    if (!t) {
        snprintf(err, 300, "cannot open the model '%s' (found from the scene's folder)", file);
        return 0;
    }
    int nv = 0, nt = 0, nn = 0, cv = 1024, ct = 1024, cn = 1024, mat = model_material(V(0.7f, 0.7f, 0.7f), 0.5f, 0,
                                                                                         V(0, 0, 0), 0, 0);
    float *v = malloc(sizeof(float) * 3 * cv), *vt = malloc(sizeof(float) * 2 * ct);
    float *vn = malloc(sizeof(float) * 3 * cn);
    ObjMat *mats = 0;
    int nm = 0;
    for (char *s = t, *next; s && *s; s = next) {
        next = strchr(s, '\n');
        if (next) *next++ = 0;
        while (*s == ' ' || *s == '\t') s++;
        if (s[0] == 'v' && s[1] == ' ') {
            if (nv == cv) v = realloc(v, sizeof(float) * 3 * (cv *= 2));
            if (sscanf(s + 2, "%f %f %f", v + nv * 3, v + nv * 3 + 1, v + nv * 3 + 2) == 3) nv++;
        } else if (s[0] == 'v' && s[1] == 't') {
            if (nt == ct) vt = realloc(vt, sizeof(float) * 2 * (ct *= 2));
            if (sscanf(s + 2, "%f %f", vt + nt * 2, vt + nt * 2 + 1) == 2) nt++;
        } else if (s[0] == 'v' && s[1] == 'n') {
            if (nn == cn) vn = realloc(vn, sizeof(float) * 3 * (cn *= 2));
            if (sscanf(s + 2, "%f %f %f", vn + nn * 3, vn + nn * 3 + 1, vn + nn * 3 + 2) == 3) nn++;
        } else if (!strncmp(s, "mtllib", 6)) {
            char lib[256], path[1024];
            if (sscanf(s + 6, "%255s", lib) == 1) {
                path_beside(file, lib, path, sizeof path);
                obj_mtl(file, lib, &mats, &nm);
            }
        } else if (!strncmp(s, "usemtl", 6)) {
            char a[64];
            if (sscanf(s + 6, "%63s", a) == 1) for (int i = 0; i < nm; i++) if (!strcmp(mats[i].name, a)) {
                int img = mats[i].map[0] ? load_image(mats[i].map) : 0, lost = mats[i].map[0] && !img;
                M->nojpeg += lost;                  // (a mid tone stands in for the image, as for glTF)
                V3 kd = lost ? mul(mats[i].kd, 0.55f) : mats[i].kd;
                mat = model_material(kd, sqrtf(2 / (mats[i].ns + 2)), 0, V(0, 0, 0), 0, img);
            }
        } else if (s[0] == 'f' && s[1] == ' ') {
            int vi[64], ti[64], ni[64], k = 0, okt = 1, okn = 1;
            for (char *w = strtok(s + 2, " \t\r"); w && k < 64; w = strtok(0, " \t\r")) {
                char *a = strchr(w, '/'), *b = a ? strchr(a + 1, '/') : 0;
                if (!obj_index(w, nv, &vi[k])) break;
                okt &= a && a[1] != '/' && a[1] && obj_index(a + 1, nt, &ti[k]);
                okn &= b && b[1] && obj_index(b + 1, nn, &ni[k]);
                k++;
            }
            if (k < 3) M->nolines += k > 0;
            for (int j = 1; j + 1 < k; j++) {              // a fan of the polygon
                int c[3] = {0, j, j + 1};
                float p[9], q[9], u[6];
                for (int e = 0; e < 3; e++) {
                    memcpy(p + e * 3, v + vi[c[e]] * 3, sizeof(float) * 3);
                    if (okn) memcpy(q + e * 3, vn + ni[c[e]] * 3, sizeof(float) * 3);
                    if (okt) memcpy(u + e * 2, vt + ti[c[e]] * 2, sizeof(float) * 2);
                }
                model_tri(M, thing, p, okn ? q : 0, okt ? u : 0, mat);
            }
        } else if ((s[0] == 'l' || s[0] == 'p') && s[1] == ' ') M->nolines++;
    }
    free(t);
    free(v);
    free(vt);
    free(vn);
    free(mats);
    return 1;
}

// ------------------------------------------------------------------------------------------------------------------
// JSON, as much as glTF needs: a flat list of tokens, each knowing where its subtree ends

enum { J_OBJ, J_ARR, J_STR, J_NUM, J_LIT };
typedef struct { int type, start, end, size, next; } Jt;
typedef struct { const char *s; long n, p; Jt *t; int nt, ct; } Json;

static int json_value(Json *J);

static void json_ws(Json *J) {
    while (J->p < J->n && (J->s[J->p] == ' ' || J->s[J->p] == '\n' || J->s[J->p] == '\r' || J->s[J->p] == '\t')) J->p++;
}

static int json_tok(Json *J, int type) {
    if (J->nt == J->ct) J->t = realloc(J->t, sizeof(Jt) * (J->ct = J->ct ? J->ct * 2 : 1024));
    Jt *t = &J->t[J->nt];
    t->type = type;
    t->start = (int)J->p;
    t->size = 0;
    return J->nt++;
}

static int json_value(Json *J) {
    json_ws(J);
    if (J->p >= J->n) return -1;
    char c = J->s[J->p];
    int k;
    if (c == '{' || c == '[') {
        k = json_tok(J, c == '{' ? J_OBJ : J_ARR);
        J->p++;
        for (;;) {
            json_ws(J);
            if (J->p >= J->n) return -1;
            if (J->s[J->p] == (c == '{' ? '}' : ']')) {
                J->p++;
                break;
            }
            if (J->t[k].size && J->s[J->p++] != ',') return -1;
            if (c == '{') {
                if (json_value(J) < 0) return -1;              // the key
                json_ws(J);
                if (J->p >= J->n || J->s[J->p++] != ':') return -1;
            }
            if (json_value(J) < 0) return -1;
            J->t[k].size++;
        }
    } else if (c == '"') {
        k = json_tok(J, J_STR);
        J->t[k].start = (int)++J->p;
        while (J->p < J->n && J->s[J->p] != '"') J->p += J->s[J->p] == '\\' ? 2 : 1;
        if (J->p >= J->n) return -1;
        J->t[k].end = (int)J->p++;
        J->t[k].next = J->nt;
        return k;
    } else {
        k = json_tok(J, (c == '-' || (c >= '0' && c <= '9')) ? J_NUM : J_LIT);
        while (J->p < J->n && !strchr(",]} \n\r\t", J->s[J->p])) J->p++;
    }
    J->t[k].end = (int)J->p;
    J->t[k].next = J->nt;
    return k;
}

// member key of object o (-1: none); element i of array a
static int jget(const Json *J, int o, const char *key) {
    if (o < 0 || J->t[o].type != J_OBJ) return -1;
    int k = o + 1;
    for (int i = 0; i < J->t[o].size; i++) {
        const Jt *t = &J->t[k];
        int v = t->next;
        if ((int)strlen(key) == t->end - t->start && !memcmp(J->s + t->start, key, t->end - t->start)) return v;
        k = J->t[v].next;
    }
    return -1;
}

static int jat(const Json *J, int a, int i) {
    if (a < 0 || J->t[a].type != J_ARR || i < 0 || i >= J->t[a].size) return -1;
    int k = a + 1;
    while (i--) k = J->t[k].next;
    return k;
}

static double jnum(const Json *J, int t, double def) {
    return t >= 0 && J->t[t].type == J_NUM ? atof(J->s + J->t[t].start) : def;
}

// the first three numbers of array t (def where one is missing)
static V3 jvec3(const Json *J, int t, double def) {
    return V((float)jnum(J, jat(J, t, 0), def), (float)jnum(J, jat(J, t, 1), def), (float)jnum(J, jat(J, t, 2), def));
}

static int jint(const Json *J, int o, const char *key, int def) { return (int)jnum(J, jget(J, o, key), def); }

static int jstr(const Json *J, int t, char *out, int n) {
    if (t < 0 || J->t[t].type != J_STR) return 0;
    snprintf(out, n, "%.*s", J->t[t].end - J->t[t].start, J->s + J->t[t].start);
    return 1;
}

// ------------------------------------------------------------------------------------------------------------------
// glTF

static unsigned char *base64_decode(const char *s, long *n) {
    long len = (long)strlen(s), k = 0;
    unsigned char *o = malloc(len * 3 / 4 + 3);
    unsigned v = 0;
    int bits = 0;
    for (long i = 0; i < len; i++) {
        const char *c = strchr("ABCDEFGHIJKLMNOPQRSTUVWXYZabcdefghijklmnopqrstuvwxyz0123456789+/", s[i]);
        if (!c || !s[i]) continue;
        v = v << 6 | (unsigned)(c - "ABCDEFGHIJKLMNOPQRSTUVWXYZabcdefghijklmnopqrstuvwxyz0123456789+/");
        bits += 6;
        if (bits >= 8) {
            bits -= 8;
            o[k++] = (unsigned char)(v >> bits);
        }
    }
    *n = k;
    return o;
}

typedef struct {
    Json J;
    const char *file;
    unsigned char *buf[16];        // its buffers
    long blen[16];
    int nbuf;
    int *mat;                      // per glTF material, the scene's
    Model *M;
    int thing;
} Gltf;

// the bytes of a uri (a file beside the model, or data: base64)
static unsigned char *gltf_uri(const Gltf *G, const char *uri, long *n) {
    if (!strncmp(uri, "data:", 5)) {
        const char *c = strstr(uri, ";base64,");
        return c ? base64_decode(c + 8, n) : 0;
    }
    char path[1024];
    path_beside(G->file, uri, path, sizeof path);
    return file_read(path, n);
}

// accessor a: count, components, and a float of element i, component c (normalized integers to 0..1)
static int gltf_acc(const Gltf *G, int a, int *count, int *comps, const unsigned char **base, int *stride, int *ctype) {
    const Json *J = &G->J;
    int acc = jat(J, jget(J, 0, "accessors"), a);
    if (acc < 0) return 0;
    int bv = jat(J, jget(J, 0, "bufferViews"), jint(J, acc, "bufferView", -1));
    char type[16] = "";
    jstr(J, jget(J, acc, "type"), type, sizeof type);
    static const char *TYPES[] = {"SCALAR", "VEC2", "VEC3", "VEC4"};
    *comps = 0;
    for (int i = 0; i < 4; i++) if (!strcmp(type, TYPES[i])) *comps = i + 1;
    *count = jint(J, acc, "count", 0);
    *ctype = jint(J, acc, "componentType", 5126);
    int csize = *ctype == 5126 || *ctype == 5125 ? 4 : *ctype == 5123 || *ctype == 5122 ? 2 : 1;
    if (bv < 0 || !*comps || jget(J, acc, "sparse") >= 0) return 0;
    int b = jint(J, bv, "buffer", 0);
    if (b < 0 || b >= G->nbuf || !G->buf[b]) return 0;
    long off = (long)jint(J, bv, "byteOffset", 0) + jint(J, acc, "byteOffset", 0);
    *stride = jint(J, bv, "byteStride", 0);
    if (!*stride) *stride = *comps * csize;
    if (*count <= 0 || off + (long)(*count - 1) * *stride + *comps * csize > G->blen[b]) return 0;
    *base = G->buf[b] + off;
    return 1;
}

static float acc_f(const unsigned char *p, int ctype, int c) {
    switch (ctype) {
    case 5126: { float f; memcpy(&f, p + c * 4, 4); return f; }
    case 5125: { uint32_t u; memcpy(&u, p + c * 4, 4); return (float)u; }
    case 5123: { uint16_t u; memcpy(&u, p + c * 2, 2); return u / 65535.0f; }
    case 5122: { int16_t u; memcpy(&u, p + c * 2, 2); return maxf(u / 32767.0f, -1); }
    case 5121: return p[c] / 255.0f;
    default: return maxf((signed char)p[c] / 127.0f, -1);
    }
}

static uint32_t acc_index(const unsigned char *p, int ctype) {
    if (ctype == 5125) { uint32_t u; memcpy(&u, p, 4); return u; }
    if (ctype == 5123) { uint16_t u; memcpy(&u, p, 2); return u; }
    return p[0];
}

// the bytes of the image that texture tex shows (a PNG in a buffer view or a file; *n: their length), or 0
static unsigned char *gltf_texture(Gltf *G, int tex, long *n) {
    const Json *J = &G->J;
    int src = jint(J, jat(J, jget(J, 0, "textures"), tex), "source", -1), img = jat(J, jget(J, 0, "images"), src);
    char uri[4096] = "";
    *n = 0;
    if (img < 0) return 0;
    if (jstr(J, jget(J, img, "uri"), uri, sizeof uri)) return gltf_uri(G, uri, n);
    int bv = jat(J, jget(J, 0, "bufferViews"), jint(J, img, "bufferView", -1));
    if (bv < 0) return 0;
    int bi = jint(J, bv, "buffer", 0);
    long off = jint(J, bv, "byteOffset", 0), len = jint(J, bv, "byteLength", 0);
    if (bi < 0 || bi >= G->nbuf || !G->buf[bi] || off < 0 || len <= 0 || off + len > G->blen[bi]) return 0;
    unsigned char *b = malloc((size_t)len);
    memcpy(b, G->buf[bi] + off, (size_t)len);
    *n = len;
    return b;
}

// the mean of a texture's red, green and blue (0..1): 1 if it can be read, else 0 (a JPEG)
static int gltf_texture_mean(Gltf *G, int tex, V3 *mean) {
    long n;
    unsigned char *b = gltf_texture(G, tex, &n);
    int w, h;
    unsigned char *px = b ? png_decode(b, n, &w, &h) : 0;
    free(b);
    if (!px) return 0;
    double s[3] = {0, 0, 0};
    for (long i = 0; i < (long)w * h; i++) for (int c = 0; c < 3; c++) s[c] += px[i * 4 + c];
    free(px);
    double k = 1.0 / (255.0 * w * h);
    *mean = V((float)(s[0] * k), (float)(s[1] * k), (float)(s[2] * k));
    return 1;
}

// The scene's material for glTF material m.  The colour image is used as it is; the metal and roughness image and
// the glow image only through their means (a model of plain colour reads as one material).  An image that cannot be
// read (a JPEG) leaves a mid tone in place of the colour, a surface that is not metal, and no glow, and is counted
// for the report.
static int gltf_material(Gltf *G, int m) {
    const Json *J = &G->J;
    int mats = jget(J, 0, "materials");
    if (m < 0 || m >= (mats >= 0 ? J->t[mats].size : 0))
        return model_material(V(0.7f, 0.7f, 0.7f), 0.5f, 0, V(0, 0, 0), 0, 0);
    if (G->mat[m] >= 0) return G->mat[m];
    int o = jat(J, mats, m), pbr = jget(J, o, "pbrMetallicRoughness"), bcf = jget(J, pbr, "baseColorFactor");
    V3 col = V(1, 1, 1), em = V(0, 0, 0), mean;
    if (bcf >= 0) col = jvec3(J, bcf, 1);
    int ef = jget(J, o, "emissiveFactor");
    if (ef >= 0) em = jvec3(J, ef, 0);
    float rough = (float)jnum(J, jget(J, pbr, "roughnessFactor"), 1);
    float metal = (float)jnum(J, jget(J, pbr, "metallicFactor"), 1);
    int trx = jget(J, jget(J, o, "extensions"), "KHR_materials_transmission");
    float tr = (float)jnum(J, jget(J, trx, "transmissionFactor"), 0);
    int image = 0, tex = jint(J, jget(J, pbr, "baseColorTexture"), "index", -1);
    if (tex >= 0) {
        long n;
        unsigned char *b = gltf_texture(G, tex, &n);
        image = b ? image_add(b, n) : 0;
        free(b);
        if (!image) {
            col = mul(col, 0.55f);
            G->M->nojpeg++;
        }
    }
    tex = jint(J, jget(J, pbr, "metallicRoughnessTexture"), "index", -1);
    if (tex >= 0) {
        if (gltf_texture_mean(G, tex, &mean)) {
            rough *= mean.y;
            metal *= mean.z;
        } else {
            metal = 0;
            G->M->nojpeg++;
        }
    }
    tex = jint(J, jget(J, o, "emissiveTexture"), "index", -1);
    if (tex >= 0) {
        if (gltf_texture_mean(G, tex, &mean)) em = vm(em, mean);
        else {
            em = V(0, 0, 0);
            G->M->nojpeg++;
        }
    }
    G->mat[m] = model_material(col, rough, metal, em, tr, image);
    return G->mat[m];
}

// a node's matrix (column-major, as glTF writes it)
static void gltf_local(const Json *J, int node, float *m) {
    int mt = jget(J, node, "matrix");
    if (mt >= 0) {
        for (int i = 0; i < 16; i++) m[i] = (float)jnum(J, jat(J, mt, i), i % 5 == 0);
        return;
    }
    int t = jget(J, node, "translation"), r = jget(J, node, "rotation"), s = jget(J, node, "scale");
    float T[3], Q[4], S[3];
    for (int i = 0; i < 3; i++) T[i] = (float)jnum(J, jat(J, t, i), 0);
    for (int i = 0; i < 3; i++) S[i] = (float)jnum(J, jat(J, s, i), 1);
    for (int i = 0; i < 4; i++) Q[i] = (float)jnum(J, jat(J, r, i), i == 3);
    float x = Q[0], y = Q[1], z = Q[2], w = Q[3];
    float R[9] = {1 - 2 * (y * y + z * z), 2 * (x * y + z * w), 2 * (x * z - y * w),
                  2 * (x * y - z * w), 1 - 2 * (x * x + z * z), 2 * (y * z + x * w),
                  2 * (x * z + y * w), 2 * (y * z - x * w), 1 - 2 * (x * x + y * y)};   // columns
    memset(m, 0, sizeof(float) * 16);
    for (int c = 0; c < 3; c++) for (int r2 = 0; r2 < 3; r2++) m[c * 4 + r2] = R[c * 3 + r2] * S[c];
    m[12] = T[0];
    m[13] = T[1];
    m[14] = T[2];
    m[15] = 1;
}

static void mat4_mul(const float *a, const float *b, float *o) {
    for (int c = 0; c < 4; c++) for (int r = 0; r < 4; r++) {
        o[c * 4 + r] = 0;
        for (int k = 0; k < 4; k++) o[c * 4 + r] += a[k * 4 + r] * b[c * 4 + k];
    }
}

static void gltf_mesh(Gltf *G, int mesh, const float *m) {
    const Json *J = &G->J;
    int prims = jget(J, jat(J, jget(J, 0, "meshes"), mesh), "primitives");
    // normals turn with the inverse transpose (its cofactors: the determinant's sign is the winding's)
    float N[9] = {m[5] * m[10] - m[6] * m[9], m[6] * m[8] - m[4] * m[10], m[4] * m[9] - m[5] * m[8],
                  m[2] * m[9] - m[1] * m[10], m[0] * m[10] - m[2] * m[8], m[1] * m[8] - m[0] * m[9],
                  m[1] * m[6] - m[2] * m[5], m[2] * m[4] - m[0] * m[6], m[0] * m[5] - m[1] * m[4]};
    float det = m[0] * N[0] + m[4] * N[1] + m[8] * N[2];
    for (int p = 0; prims >= 0 && p < J->t[prims].size; p++) {
        int pr = jat(J, prims, p), attr = jget(J, pr, "attributes");
        if (jint(J, pr, "mode", 4) != 4) {
            G->M->nolines++;
            continue;
        }
        int nv, cp, sp, ctp, nn = 0, cn, sn, ctn, nt = 0, ct, st, ctt;
        const unsigned char *bp, *bn = 0, *bt = 0;
        if (!gltf_acc(G, jint(J, attr, "POSITION", -1), &nv, &cp, &bp, &sp, &ctp) || cp != 3) continue;
        if (!gltf_acc(G, jint(J, attr, "NORMAL", -1), &nn, &cn, &bn, &sn, &ctn) || nn != nv || cn != 3) bn = 0;
        if (!gltf_acc(G, jint(J, attr, "TEXCOORD_0", -1), &nt, &ct, &bt, &st, &ctt) || nt != nv || ct != 2) bt = 0;
        int ni = 0, ci, si, cti;
        const unsigned char *bi = 0;
        int has_idx = jget(J, pr, "indices") >= 0;
        if (has_idx && !gltf_acc(G, jint(J, pr, "indices", -1), &ni, &ci, &bi, &si, &cti)) continue;
        int ntri = (has_idx ? ni : nv) / 3, mat = gltf_material(G, jint(J, pr, "material", -1));
        for (int t = 0; t < ntri; t++) {
            float P[9], Nn[9], U[6];
            for (int e = 0; e < 3; e++) {
                uint32_t v = has_idx ? acc_index(bi + (size_t)(t * 3 + e) * si, cti) : (uint32_t)(t * 3 + e);
                if (v >= (uint32_t)nv) v = 0;
                float x = acc_f(bp + (size_t)v * sp, ctp, 0), y = acc_f(bp + (size_t)v * sp, ctp, 1);
                float z = acc_f(bp + (size_t)v * sp, ctp, 2);
                for (int r = 0; r < 3; r++) P[e * 3 + r] = m[r] * x + m[4 + r] * y + m[8 + r] * z + m[12 + r];
                if (bn) {
                    float a = acc_f(bn + (size_t)v * sn, ctn, 0), b = acc_f(bn + (size_t)v * sn, ctn, 1);
                    float c = acc_f(bn + (size_t)v * sn, ctn, 2);
                    for (int r = 0; r < 3; r++) Nn[e * 3 + r] = N[r * 3] * a + N[r * 3 + 1] * b + N[r * 3 + 2] * c;
                }
                if (bt) {
                    U[e * 2] = acc_f(bt + (size_t)v * st, ctt, 0);
                    U[e * 2 + 1] = 1 - acc_f(bt + (size_t)v * st, ctt, 1);      // glTF's v runs down the image
                }
            }
            if (det < 0) {                              // a mirrored node: keep the faces turned out
                float s3[3];
                memcpy(s3, P + 3, 12); memcpy(P + 3, P + 6, 12); memcpy(P + 6, s3, 12);
                memcpy(s3, Nn + 3, 12); memcpy(Nn + 3, Nn + 6, 12); memcpy(Nn + 6, s3, 12);
                float s2[2];
                memcpy(s2, U + 2, 8); memcpy(U + 2, U + 4, 8); memcpy(U + 4, s2, 8);
            }
            model_tri(G->M, G->thing, P, bn ? Nn : 0, bt ? U : 0, mat);
        }
    }
}

static void gltf_node(Gltf *G, int node, const float *parent, int depth) {
    const Json *J = &G->J;
    int o = jat(J, jget(J, 0, "nodes"), node);
    if (o < 0 || depth > 64) return;
    float l[16], m[16];
    gltf_local(J, o, l);
    mat4_mul(parent, l, m);
    int mesh = jint(J, o, "mesh", -1);
    if (mesh >= 0) gltf_mesh(G, mesh, m);
    int kids = jget(J, o, "children");
    for (int i = 0; kids >= 0 && i < J->t[kids].size; i++)
        gltf_node(G, (int)jnum(J, jat(J, kids, i), -1), m, depth + 1);
}

static int import_gltf(const char *file, int thing, Model *M, char *err) {
    long n;
    unsigned char *b = file_read(file, &n);
    if (!b) {
        snprintf(err, 300, "cannot open the model '%s' (found from the scene's folder)", file);
        return 0;
    }
    Gltf G;
    memset(&G, 0, sizeof G);
    G.file = file;
    G.M = M;
    G.thing = thing;
    const char *json = (const char *)b;
    long jn = n;
    if (n >= 20 && !memcmp(b, "glTF", 4)) {              // binary: a JSON chunk, then a BIN chunk
        uint32_t l0, l1;
        memcpy(&l0, b + 12, 4);
        json = (const char *)b + 20;
        jn = l0;
        if (20 + (long)l0 > n) jn = 0;
        if (20 + (long)l0 + 8 <= n) {
            memcpy(&l1, b + 20 + l0, 4);
            if (20 + (long)l0 + 8 + (long)l1 <= n) {
                G.buf[0] = malloc(l1);
                memcpy(G.buf[0], b + 20 + l0 + 8, l1);
                G.blen[0] = l1;
            }
        }
    }
    G.J.s = json;
    G.J.n = jn;
    if (jn <= 0 || json_value(&G.J) != 0) {
        snprintf(err, 300, "'%s' is not a glTF file that can be read", file);
        free(b);
        free(G.J.t);
        free(G.buf[0]);
        return 0;
    }
    const Json *J = &G.J;
    int bufs = jget(J, 0, "buffers");
    G.nbuf = bufs >= 0 ? (J->t[bufs].size < 16 ? J->t[bufs].size : 16) : 0;
    for (int i = 0; i < G.nbuf; i++) {
        char uri[4096];
        if (jstr(J, jget(J, jat(J, bufs, i), "uri"), uri, sizeof uri)) G.buf[i] = gltf_uri(&G, uri, &G.blen[i]);
    }
    int mats = jget(J, 0, "materials"), nm = mats >= 0 ? J->t[mats].size : 0;
    G.mat = malloc(sizeof(int) * (nm + 1));
    for (int i = 0; i < nm; i++) G.mat[i] = -1;
    float I[16] = {1, 0, 0, 0, 0, 1, 0, 0, 0, 0, 1, 0, 0, 0, 0, 1};
    int scenes = jget(J, 0, "scenes"), sc = jat(J, scenes, jint(J, 0, "scene", 0)), roots = jget(J, sc, "nodes");
    if (roots >= 0) for (int i = 0; i < J->t[roots].size; i++) gltf_node(&G, (int)jnum(J, jat(J, roots, i), -1), I, 0);
    else for (int i = 0, ms = jget(J, 0, "meshes"); ms >= 0 && i < J->t[ms].size; i++) gltf_mesh(&G, i, I);
    for (int i = 0; i < 16; i++) free(G.buf[i]);
    free(G.mat);
    free(G.J.t);
    free(b);
    return 1;
}

// A model from a file into thing `thing`: size (largest side, metres) or scale (metres per unit), turned by R, its
// footprint's middle set on base.  over >= 0: one material for all of it.  err: why it failed, or a note.
static int import_model(const char *file, int thing, float size, float scale, const float *R, V3 base, int over,
                        char *err) {
    Model M;
    memset(&M, 0, sizeof M);
    M.t0 = SC.ntri;
    M.nmat0 = SC.nmat;
    M.over = over;
    const char *ext = strrchr(file, '.');
    int ok;
    if (ext && (!strcmp(ext, ".obj") || !strcmp(ext, ".OBJ"))) ok = import_obj(file, thing, &M, err);
    else if (ext && (!strcmp(ext, ".gltf") || !strcmp(ext, ".glb") || !strcmp(ext, ".GLB")))
        ok = import_gltf(file, thing, &M, err);
    else {
        snprintf(err, 300, "'%s': a model is a .glb, .gltf or .obj file", file);
        return 0;
    }
    return ok && model_place(&M, size, scale, R, base, err);
}
