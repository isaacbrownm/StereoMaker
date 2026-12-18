#!/usr/bin/env python3
"""roundmeter.py - how round things LOOK in a stereogram rendered by rharness (or any render with st_set_depthbuf).

Perceived roundness of a surface patch: the depth-to-width ratio the viewer sees, over the true one.  The brain reads
a disparity gradient G = grad(s) (separation, picture px per px) as a log-depth slope G * Dh / E per radian, where Dh
is the distance it believes the patch is at; the true log-depth slope per radian is D * grad(ln d).  So
        rho = (grad s . grad L) * Dh(s) / (E * D * |grad L|^2),      L = ln(modelled depth D + z)
Dh from the separation's vergence distance dv = D E / (E - s):  Dh = D0^(1 - c - a) D^a dv^c   (Johnston 1991,
Ranson et al. 2025, Watt et al. 2005; c = 0.3, a = 0.15, D0 = 1.33 D: 80 cm seen from 60 cm).
Only pixels inside one object, away from its silhouette (all neighbours on it), with a true slope that carries shape
(|grad L| D above 0.05 per radian), count; each is weighted by |grad L|^2 (its share of the shape signal).

Usage: roundmeter.py out.bin [more.bin ...]   prints per object and overall statistics.
"""
import sys
import numpy as np

C_EXP, A_EXP, D0 = 0.3, 0.15, 1.33


def load(path):
    raw = np.fromfile(path, dtype=np.float32)
    W, H, E, D = raw[:4]
    W, H = int(W), int(H)
    n = W * H
    o = 4
    rgb = raw[o:o + 3 * n].reshape(H, W, 3); o += 3 * n
    sep = raw[o:o + n].reshape(H, W); o += n
    dep = raw[o:o + 3 * n].reshape(H, W, 3)
    return dict(W=W, H=H, E=float(E), D=float(D), rgb=rgb, sep=sep, L=dep[..., 0], share=dep[..., 1], obj=dep[..., 2])


def perceived(s, E, D):
    dv = D * E / np.maximum(E - s, 1e-3)
    return (D0 * D) ** (1 - C_EXP - A_EXP) * D ** A_EXP * dv ** C_EXP


def measure(r, ground=0):
    E, D, s, L, obj = r['E'], r['D'], r['sep'].astype(np.float64), r['L'].astype(np.float64), r['obj']
    ok = (r['share'] > 0.999) & (obj >= 0)
    inner = ok.copy()
    for dy, dx in ((0, 1), (0, -1), (1, 0), (-1, 0), (1, 1), (-1, -1), (1, -1), (-1, 1)):
        sh = np.roll(np.roll(obj, dy, 0), dx, 1)
        okn = np.roll(np.roll(ok, dy, 0), dx, 1)
        inner &= okn & (sh == obj)
    inner[0, :] = inner[-1, :] = inner[:, 0] = inner[:, -1] = False
    sx = 0.5 * (np.roll(s, -1, 1) - np.roll(s, 1, 1)); sy = 0.5 * (np.roll(s, -1, 0) - np.roll(s, 1, 0))
    lx = 0.5 * (np.roll(L, -1, 1) - np.roll(L, 1, 1)); ly = 0.5 * (np.roll(L, -1, 0) - np.roll(L, 1, 0))
    gl2 = lx * lx + ly * ly
    slope = np.sqrt(gl2) * D                         # true log-depth slope per radian
    use = inner & (slope > 0.05)
    rho = np.where(use, (sx * lx + sy * ly) * perceived(s, E, D) / (E * D * np.maximum(gl2, 1e-30)), np.nan)
    G = np.hypot(sx, sy)
    res = {}
    for o in np.unique(obj[use]).astype(int):
        m = use & (obj == o)
        w = gl2[m]
        v = rho[m]
        idx = np.argsort(v)
        cw = np.cumsum(w[idx]) / w.sum()
        med = v[idx][np.searchsorted(cw, 0.5)]
        gin = G[inner & (obj == o)]
        sv = s[inner & (obj == o)]
        res[o] = dict(rho=float(med), n=int(m.sum()), g90=float(np.percentile(gin, 90)),
                      gfrac=float((gin > 0.5).mean()), relief_px=float(sv.max() - sv.min()),
                      relief_arcmin=float((sv.max() - sv.min()) / D * 180 / np.pi * 60), s=float(np.median(sv) / E))
    return res


def summary(res, ground=0):
    objs = [o for o in res if o != ground]
    rho = np.array([res[o]['rho'] for o in objs])
    err = np.abs(np.log(np.maximum(rho, 1e-6)))
    return dict(n=len(objs), rho_med=float(np.median(rho)), rho_min=float(rho.min()), rho_max=float(rho.max()),
                rho_gmean=float(np.exp(np.mean(np.log(np.maximum(rho, 1e-6))))),
                err_med=float(np.median(err)), err_mean=float(err.mean()), err_max=float(err.max()),
                g90_max=float(max(res[o]['g90'] for o in objs)),
                gfrac_max=float(max(res[o]['gfrac'] for o in objs)),
                ground_rho=res.get(ground, {}).get('rho', float('nan')))


if __name__ == '__main__':
    for path in sys.argv[1:]:
        r = load(path)
        res = measure(r)
        print('== %s  (W %d, E %.1f, D %.0f)' % (path, r['W'], r['E'], r['D']))
        print('  obj    s/E    rho     g90   >0.5   relief(px)  relief(arcmin)   pixels')
        for o in sorted(res):
            q = res[o]
            print('  %3d  %5.3f  %6.3f  %6.3f  %5.3f  %8.2f  %8.2f  %8d' % (o, q['s'], q['rho'], q['g90'], q['gfrac'],
                                                                          q['relief_px'], q['relief_arcmin'], q['n']))
        sm = summary(res)
        print('  things %(n)d: rho median %(rho_med).3f (min %(rho_min).3f, max %(rho_max).3f,'
              ' geo-mean %(rho_gmean).3f);'
              ' |ln rho| median %(err_med).3f mean %(err_mean).3f max %(err_max).3f; gradient p90 max %(g90_max).3f,'
              ' share > 0.5 max %(gfrac_max).3f; ground rho %(ground_rho).3f' % sm)
