# -*- coding: utf-8 -*-
"""Spin-handedness test (Direction item 5; approved by the user on 8 December 2026 at about 10^6 Legacy Survey images, with the
inquiry's own mirror-symmetric classifier): the classifier.

A spiral's arms wind either as an S or as a Z on the sky.  The score here is the log-spiral power asymmetry of the image:
  1. The image (one band, background removed, centred on the galaxy, odd size so the centre is a pixel) is sampled on a polar grid
     around the centre, radii log-spaced between r_in and r_out (fractions of the cutout half-width), angles uniform on [0, 2 pi).
  2. A(m, p) = sum over the grid of I(r, theta) exp(-i (m theta + p ln r)) for m = 1..4 and pitch numbers p on a symmetric grid
     (Kalnajs 1975; Considere & Athanassoula 1988).  A trailing arm of one sense puts power at p > 0, the other at p < 0.
  3. raw(I) = sum_m sum_p sign(p) |A(m, p)|^2 / sum_m sum_p |A(m, p)|^2, in [-1, 1].
  4. score(I) = (raw(I) - raw(flip(I))) / 2, flip = the array reversed left to right about its central column.
Step 4 makes the classifier exactly antisymmetric: score(flip(I)) = -score(I) for every image, to floating-point rounding, whatever
the polar grid's own small asymmetries.  So the classifier cannot prefer either handedness: for any set of images it calls as many
Z in the set as S in the set's mirror images.  A call is Z if score >= +tau, S if score <= -tau, none otherwise (tau symmetric).
Which sign is Z is fixed by the synthetic spirals in selftest(), drawn with a known sense.

Run from the repository root:  .venv/bin/python -I entries/236-spin-handedness/spin_classifier.py selftest
"""
import json, sys
import numpy as np

M = (1, 2, 3, 4)
P = np.arange(-12.0, 12.01, 0.5); P = P[P != 0.0]
NR, NT = 48, 128
R_IN, R_OUT = 0.12, 0.9


def _bilinear(img, x, y):
    n0, n1 = img.shape
    x0 = np.clip(np.floor(x).astype(int), 0, n1 - 2); y0 = np.clip(np.floor(y).astype(int), 0, n0 - 2)
    fx, fy = np.clip(x - x0, 0, 1), np.clip(y - y0, 0, 1)
    return (img[y0, x0] * (1 - fx) * (1 - fy) + img[y0, x0 + 1] * fx * (1 - fy) + img[y0 + 1, x0] * (1 - fx) * fy + img[y0 + 1, x0 + 1] * fx * fy)


_GRID = {}


def _grid(n):
    if n not in _GRID:
        h = (n - 1) / 2.0
        lr = np.linspace(np.log(R_IN * h), np.log(R_OUT * h), NR); r = np.exp(lr)
        th = np.arange(NT) * 2 * np.pi / NT
        R, T = np.meshgrid(r, th, indexing='ij')
        x, y = h + R * np.cos(T), h + R * np.sin(T)
        # kernels: exp(-i (m theta + p ln r)), weighted by r^2 dln r dtheta (area element) through the intensity itself (I r^2)
        Em = np.exp(-1j * np.outer(M, th))                       # (m, theta)
        Ep = np.exp(-1j * np.outer(P, lr))                       # (p, r)
        _GRID[n] = (x, y, r, Em, Ep)
    return _GRID[n]


def raw(img):
    n = img.shape[0]; x, y, r, Em, Ep = _grid(n)
    I = _bilinear(img, x, y) * (r[:, None] ** 2)                 # (r, theta); r^2 so each log-ring weighs by area
    I = I - I.mean(axis=1, keepdims=True) * 0                    # m >= 1 only, so the ring mean drops out by itself
    F = Ep @ I @ Em.T                                            # (p, m)
    pw = np.abs(F) ** 2
    tot = pw.sum()
    return float((np.sign(P)[:, None] * pw).sum() / tot) if tot > 0 else 0.0


def score(img):
    img = np.asarray(img, dtype=float)
    assert img.ndim == 2 and img.shape[0] == img.shape[1] and img.shape[0] % 2 == 1, 'square, odd-sized image'
    return 0.5 * (raw(img) - raw(img[:, ::-1]))


def synthetic_spiral(n=127, sense=+1, m=2, pitch_deg=15.0, incl=0.0, pa=0.0, noise=0.0, rng=None, seed=0):
    """an exponential disc with m log-spiral arms; sense +1 or -1 sets the winding; incl and pa project it; noise relative to peak"""
    rng = rng or np.random.default_rng(seed)
    h = (n - 1) / 2.0; yy, xx = np.mgrid[0:n, 0:n] - h
    c, s = np.cos(pa), np.sin(pa); xr, yr = c * xx + s * yy, -s * xx + c * yy
    yr = yr / max(np.cos(incl), 0.15)
    r = np.hypot(xr, yr) + 1e-9; th = np.arctan2(yr, xr)
    k = 1.0 / np.tan(np.radians(pitch_deg))
    arms = 0.5 * (1 + np.cos(m * (th - sense * k * np.log(r / (0.1 * h)))))
    img = np.exp(-r / (0.25 * h)) * (0.4 + 0.6 * arms ** 2) + 2.0 * np.exp(-r / (0.04 * h))
    if noise:
        img = img + rng.normal(0, noise * img.max(), img.shape)
    return img


def selftest():
    rng = np.random.default_rng(20261236)
    out = {'antisymmetry': [], 'sense_plus': [], 'sense_minus': []}
    for i in range(200):
        img = rng.normal(0, 1, (127, 127)) + synthetic_spiral(sense=rng.choice([-1, 1]), m=int(rng.integers(1, 5)),
                                                                pitch_deg=float(rng.uniform(8, 35)), incl=float(rng.uniform(0, 1.2)),
                                                                pa=float(rng.uniform(0, np.pi)))
        out['antisymmetry'].append(abs(score(img) + score(img[:, ::-1])))
    for sense, key in ((+1, 'sense_plus'), (-1, 'sense_minus')):
        for i in range(100):
            img = synthetic_spiral(sense=sense, m=int(rng.integers(1, 4)), pitch_deg=float(rng.uniform(8, 35)), incl=float(rng.uniform(0, 1.1)),
                                   pa=float(rng.uniform(0, np.pi)), noise=0.05, rng=rng)
            out[key].append(score(img))
    res = {'max_antisymmetry_error': float(max(out['antisymmetry'])),
           'sense_plus': {'median': float(np.median(out['sense_plus'])), 'share_positive': float(np.mean(np.array(out['sense_plus']) > 0))},
           'sense_minus': {'median': float(np.median(out['sense_minus'])), 'share_positive': float(np.mean(np.array(out['sense_minus']) > 0))}}
    print(json.dumps(res, indent=1))
    return res


if __name__ == '__main__':
    if sys.argv[1:] == ['selftest']:
        selftest()
