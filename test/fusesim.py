#!/usr/bin/env python3
"""fusesim.py - what a pair of eyes can actually take from the picture: decode the stereogram by matching.

For every pixel, the separation is found as the shift that best matches a small window of the picture with the window
one repeat to the right (normalised cross-correlation over all shifts in [smin, smax], refined to a fraction of a
pixel by a parabola through the peak).  This is the correspondence the visual system has to solve to fuse.
Reported per object:
  * decoded vs intended separation (median absolute error, px) and the match confidence (peak NCC);
  * AMBIGUITY: how close the best rival shift (more than 2 px away) comes to the peak (1 - rival / peak; small means
    the eyes can lock at the wrong depth);
  * roundness from the DECODED separations: a least-squares slope b = ds/dL over the object (L = ln modelled depth),
    rho = b Dh(s) / (E D) - the same model as roundmeter.py, but from what the picture really carries.

Usage: fusesim.py out.bin [more.bin ...]
"""
import sys
import numpy as np
from scipy.ndimage import uniform_filter

sys.path.insert(0, __file__.rsplit('/', 1)[0])
import roundmeter as rm


def decode(r, win=7, smin=0.2, smax=1.0):
    g = r['rgb'].astype(np.float64)
    g = g / (1 + g)
    img = g @ np.array([0.3, 0.55, 0.15])
    H, W = img.shape
    E = r['E']
    shifts = np.arange(int(smin * E), int(smax * E) + 2)
    mu = uniform_filter(img, win)
    var = uniform_filter(img * img, win) - mu * mu
    score = np.full((len(shifts), H, W), -1.0)
    for k, d in enumerate(shifts):
        sh = np.roll(img, -d, 1)
        mus = np.roll(mu, -d, 1)
        vs = np.roll(var, -d, 1)
        cov = uniform_filter(img * sh, win) - mu * mus
        ncc = cov / np.sqrt(np.maximum(var * vs, 1e-12))
        ncc[:, W - d:] = -1
        score[k] = ncc
    # the eyes lock on the nearest repeat that matches well, not on a multiple of it: the smallest shift whose score
    # is a local peak within 0.05 of the best
    top = score.max(0)
    peak = (score >= np.roll(score, 1, 0)) & (score >= np.roll(score, -1, 0)) & (score >= top[None] - 0.05)
    best = np.argmax(peak, 0)
    yy, xx = np.mgrid[0:H, 0:W]
    pk = score[best, yy, xx]
    lo = score[np.maximum(best - 1, 0), yy, xx]
    hi = score[np.minimum(best + 1, len(shifts) - 1), yy, xx]
    den = lo - 2 * pk + hi
    frac = np.where(den < -1e-9, 0.5 * (lo - hi) / np.where(den < -1e-9, den, -1), 0)
    dec = shifts[best] + np.clip(frac, -0.5, 0.5)
    k = np.arange(len(shifts))[:, None, None]
    rival = np.where(np.abs(k - best[None]) > 2, score, -1).max(0)
    return dec, pk, rival


def per_object(r, dec, pk, rival):
    E, D = r['E'], r['D']
    obj, L, s = r['obj'], r['L'].astype(np.float64), r['sep'].astype(np.float64)
    ok = (r['share'] > 0.999) & (obj >= 0)
    inner = ok.copy()
    for dy in range(-4, 5):
        for dx in range(-4, 5):
            inner &= np.roll(np.roll(ok, dy, 0), dx, 1) & (np.roll(np.roll(obj, dy, 0), dx, 1) == obj)
    out = {}
    for o in np.unique(obj[inner]).astype(int):
        m = inner & (obj == o)
        if m.sum() < 50:
            continue
        err = np.abs(dec[m] - s[m])
        Lm = L[m] - L[m].mean()
        good = err < 3                                  # outliers (false matches) do not enter the slope
        res = dict(err=float(np.median(err)), bad=float((err > 3).mean()), ncc=float(np.median(pk[m])),
                   amb=float(np.median(1 - np.maximum(rival[m], 0) / np.maximum(pk[m], 1e-6))), n=int(m.sum()))
        for key, v in (('rho_int', s[m]), ('rho_dec', dec[m])):
            x, y = Lm[good], v[good]
            if len(x) > 20 and np.var(x) > 0:
                b = np.sum((x - x.mean()) * (y - y.mean())) / np.sum((x - x.mean()) ** 2)
                res[key] = float(b * rm.perceived(np.median(s[m]), E, D) / (E * D))
            else:
                res[key] = float('nan')
        out[o] = res
    return out


if __name__ == '__main__':
    for path in sys.argv[1:]:
        r = rm.load(path)
        dec, pk, rival = decode(r)
        res = per_object(r, dec, pk, rival)
        print('== %s' % path)
        print('  obj  |err| px  >3px   NCC    ambig   rho(intended)  rho(decoded)   pixels')
        for o in sorted(res):
            q = res[o]
            row = (o, q['err'], q['bad'], q['ncc'], q['amb'], q['rho_int'], q['rho_dec'], q['n'])
            print('  %3d  %7.3f  %5.3f  %5.3f  %6.3f   %8.3f      %8.3f   %7d' % row)
        th = [o for o in res if o != 0]
        rd = np.array([res[o]['rho_dec'] for o in th])
        e = np.abs(np.log(np.clip(rd, 1e-3, None)))
        print('  things %d: decoded rho median %.3f, |ln rho| median %.3f mean %.3f; match error median %.3f px, '
              'false-match share mean %.3f, ambiguity median %.3f' % (len(th), np.median(rd), np.median(e), e.mean(),
                                                                       np.median([res[o]['err'] for o in th]),
                                                                       np.mean([res[o]['bad'] for o in th]),
                                                                       np.median([res[o]['amb'] for o in th])))
