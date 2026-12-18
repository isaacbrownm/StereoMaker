#!/usr/bin/env python3
"""rimport.py - roundness on imported models: glTF / OBJ files as a front-end brings them in, through the ctypes API.

Every model stands on a ground that runs to the horizon, from near to far, each one object as an importer makes it
(its meshes and nodes merged).  A 'grove' of one model repeated at several depths is one object too: a thing must be
found as a connected part, not as an object id.  Renders the colour, the separation and the modelled-depth probe in
rharness's format, for roundmeter.py and fusesim.py.

Usage: rimport.py <libstracer.so> <mode> <gamma> <W> <out.bin> <models dir> [water]
  water: a shallow lake over the ground, every model standing in it
  mode 0: true stereo (no compression)
  mode 1: compression, the global map alone (every thing scaled as the smooth warp does)
  mode 2: compression + st_round
  mode 3: nothing set: st_round as it is on by default (no compression)
"""
import ctypes as C
import os
import sys

import numpy as np
import trimesh

MS = 52                                     # floats per material (st_materials)

# (file, depth in viewing distances, picture x in picture widths, picture height in picture heights)
MODELS = [('Duck.glb', 0.9, -0.28, 0.16), ('teapot.obj', 1.6, 0.22, 0.13), ('ToyCar.glb', 3.0, -0.1, 0.10),
          ('stanford-bunny.obj', 6.0, 0.3, 0.10), ('Lantern.glb', 12.0, -0.33, 0.12), ('Avocado.glb', 25.0, 0.05, 0.09),
          ('armadillo.obj', 60.0, -0.2, 0.10), ('Duck.glb', 150.0, 0.25, 0.09)]
GROVE = ('stanford-bunny.obj', [(4.0, -0.42), (9.0, 0.42), (20.0, -0.05), (45.0, 0.38)], 0.07)


def load_mesh(path):
    """vertices (n, 3) and faces (m, 3) of a whole file, in the engine's axes (y down), base at y = 0, height 1"""
    sc = trimesh.load(path, force='scene')
    mesh = sc.to_geometry() if hasattr(sc, 'to_geometry') else sc.dump(concatenate=True)
    v = np.asarray(mesh.vertices, np.float64).copy()
    f = np.asarray(mesh.faces, np.int64)
    v[:, 1] = -v[:, 1]                                       # y up -> y down; the mirror turns the winding
    f = f[:, ::-1].copy()
    lo, hi = v.min(0), v.max(0)
    v = (v - [(lo[0] + hi[0]) / 2, hi[1], (lo[2] + hi[2]) / 2]) / (hi[1] - lo[1])
    return v, f


def vertex_normals(v, f):
    fn = np.cross(v[f[:, 1]] - v[f[:, 0]], v[f[:, 2]] - v[f[:, 0]])
    vn = np.zeros_like(v)
    for k in range(3):
        np.add.at(vn, f[:, k], fn)
    return vn / np.maximum(np.linalg.norm(vn, axis=1, keepdims=True), 1e-12)


class Scene:
    def __init__(self):
        self.tri, self.nrm, self.uv, self.mat, self.obj, self.flag = [], [], [], [], [], []

    def add(self, v, f, n, mat, obj, flag, uvk):
        t = v[f].reshape(-1, 9)
        self.tri.append(t)
        self.nrm.append(n[f].reshape(-1, 9))
        self.uv.append((v[f][:, :, :2] * uvk).reshape(-1, 6))
        self.mat.append(np.full(len(f), mat))
        self.obj.append(np.full(len(f), obj))
        self.flag.append(np.full(len(f), flag))

    def arrays(self):
        cat = np.concatenate
        return (cat(self.tri).astype(np.float32), cat(self.nrm).astype(np.float32), cat(self.uv).astype(np.float32),
                cat(self.mat).astype(np.int32), cat(self.obj).astype(np.int32), cat(self.flag).astype(np.uint8))


def build(W, H, E, D, mdir):
    s = Scene()
    gy = 0.6 * D                                             # the ground lies this far below the eye
    a = E / D
    # the ground, tessellated as an imported terrain is (rows geometric in depth), clipped to its repeat
    for i in range(72):
        z0 = 0.15 * D * 1.18 ** i
        z1 = z0 * 1.18
        for j in range(8):
            u0 = -1 + 0.25 * j
            u1 = u0 + 0.25
            ex0, ex1 = a * (D + z0), a * (D + z1)
            v = np.array([[u0 * ex0, gy, z0], [u1 * ex0, gy, z0], [u0 * ex1, gy, z1], [u1 * ex1, gy, z1]])
            f = np.array([[0, 2, 1], [1, 2, 3]])
            n = np.tile([0.0, -1.0, 0.0], (4, 1))
            s.add(v, f, n, 0, 0, 17, 0.02)
    cache = {}

    def place(name, dd, xp, hp, mat, obj):
        if name not in cache:
            v, f = load_mesh(os.path.join(mdir, name))
            cache[name] = (v, f, vertex_normals(v, f))
        v, f, n = cache[name]
        d = dd * D                                           # engine depth of the model's centre
        size = hp * H * d / D                                # its height in world units: hp of the picture
        p = v * size + [xp * W * d / D, gy, d - D]
        s.add(p, f, n, mat, obj, 1, 0.02 * D / d)            # texture detail: the same in the picture at any depth
    for k, (name, dd, xp, hp) in enumerate(MODELS):
        place(name, dd, xp, hp, 1 + k % 3, 1 + k)
    gname, spots, ghp = GROVE
    for dd, xp in spots:                                     # one object: the importer merged the grove
        place(gname, dd, xp, ghp, 3, 1 + len(MODELS))
    return s


def main():
    lib = C.CDLL(sys.argv[1])
    mode, gam, W, out, mdir = int(sys.argv[2]), float(sys.argv[3]), int(sys.argv[4]), sys.argv[5], sys.argv[6]
    water = len(sys.argv) > 7 and sys.argv[7] == 'water'
    H = W * 9 // 16
    E = W / 7.0
    D = 12 * E
    F = C.c_float
    fp = lambda a: a.ctypes.data_as(C.POINTER(C.c_float))
    ip = lambda a: a.ctypes.data_as(C.POINTER(C.c_int))
    lib.st_camera(W, H, F(E), F(D), F(W / 2.0), F(H * 0.35))
    tri, nrm, uv, mat, obj, flag = build(W, H, E, D, mdir).arrays()
    nt = len(mat)
    sph = np.zeros(4, np.float32)
    si = np.zeros(1, np.int32)
    flags = np.ascontiguousarray(flag)
    lib.st_geometry(nt, fp(tri), fp(nrm), ip(mat), ip(obj), 0, fp(sph), ip(si), ip(si),
                    flags.ctypes.data_as(C.POINTER(C.c_ubyte)), fp(uv))
    # textured stone everywhere, so the eyes have detail to match on every surface
    m = np.zeros(4 * MS, np.float32)
    alb = [(0.55, 0.5, 0.42), (0.8, 0.35, 0.2), (0.3, 0.55, 0.8), (0.6, 0.62, 0.55)]
    for i in range(4):
        q = m[i * MS:(i + 1) * MS]
        q[0:3] = alb[i]
        q[3], q[5], q[7] = 0.7, 0.04, 1.5
        q[14], q[15], q[16], q[17], q[18], q[19], q[26] = 2, 30 if i == 0 else 6, 0.3, 0.3, 0.28, 0.5, 1
    lib.st_materials(4, fp(m))
    sd, sc = np.array([-0.4, -0.7, 0.6], np.float32), np.array([3, 2.8, 2.5], np.float32)
    lib.st_sun(fp(sd), F(0.0093), fp(sc))
    sky = np.zeros(64, np.float32)
    sky[[0, 1, 2, 3, 4, 5, 6, 7, 8, 12, 15, 16]] = [0.25, 0.4, 0.8, 0.7, 0.8, 0.95, 0.3, 0.28, 0.25, 0.05, 3, 4]
    lib.st_sky(fp(sky))
    lib.st_quality(4, 4, 2, 1, F(0.06), F(1e9), F(0.75))
    lib.st_gi(1, F(6.0))
    if water:                                                # a shallow lake: every model stands in it
        wp = np.zeros(48, np.float32)
        wp[0:15] = [0.08, 0.05, 30, 4, 1, 0.02, 0.9, 0.95, 1, 0.05, 0.08, 0.07, 0.5, 0.3, 0.02]
        wp[17:27] = [0.3, 6, 0.2, 0.4, 0.15, 2, 0.5, 40, 3, 2]
        wp[27], wp[29:37] = 2, [0.3, 0.5, 0.2, 0.9, 0.9, 0.9, 0.4, 0.3]
        lib.st_water(1, F(0.6 * D - 0.05 * H), fp(wp))
    lib.st_round.restype = C.c_int
    if mode == 3:
        pass                                                 # st_round by default, at the render
    elif mode >= 1:
        lib.st_warp_cw(F(gam), F(1.4 * D))                   # the nearest model keeps its place
        rp = np.zeros(16, np.float32)
        rp[0] = 1
        if mode == 1:
            rp[8] = 1e-9                                     # every thing extended: the global map alone
        lib.st_round(fp(rp))
    else:
        lib.st_round(None)                                   # true stereo: st_round is on by default
    n = W * H
    rgb, sepb, dep = np.zeros(n * 3, np.float32), np.zeros(n, np.float32), np.zeros(n * 3, np.float32)
    lib.st_set_depthbuf(fp(dep))
    st = (C.c_long * 4)()
    lib.st_render_aux(0, H, 2, 2, fp(rgb), fp(sepb), None, st)
    print('mode %d gamma %.2f W %d: %d triangles, %d objects' % (mode, gam, W, nt, obj.max() + 1), file=sys.stderr)
    with open(out, 'wb') as fo:
        np.array([W, H, E, D], np.float32).tofile(fo)
        rgb.tofile(fo)
        sepb.tofile(fo)
        dep.tofile(fo)


if __name__ == '__main__':
    main()
