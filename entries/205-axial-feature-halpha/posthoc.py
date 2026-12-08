"""Entry 205, after the frozen result (post hoc; the frozen rule returned 'not tested').
The frozen split pooled the Halpha median over the four quadrants, and the northern window is far brighter in Halpha, so
'bright' became 'north'.  Here: (1) the split made within each quadrant x row; (2) per quadrant a robust fit
RM = a + k sqrt(I) (Huber, bootstrap over sources), and the feature's contrast in the intercepts a (the rotation Halpha does
not trace, under that model) and in the Halpha-carried part; each north and south alone.  Writes posthoc.json.
Run from the repository root:  .venv/bin/python -I entries/205-axial-feature-halpha/posthoc.py
"""
import json, os, sys
import numpy as np
import healpy as hp
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
import halpha_feature as hf                             # noqa: E402
rng = np.random.default_rng(20261206)
l360, b, rm, e = hf.load()
I = hp.read_map(hf.MAP, nest=True)[hp.ang2pix(512, l360, b, lonlat=True, nest=True)]
lr = (l360 + 180.0) % 360.0 - 180.0
w = hf.window(lr, b)
lr, b, rm, I = lr[w], b[w], rm[w], I[w]
quad = (lr >= 0).astype(int) * 2 + (b >= 0).astype(int)
row = ((np.abs(b) - hf.CFG['b_lo']) // hf.CFG['row']).astype(int)
x = np.sqrt(np.clip(I, 0, None))


def huber(xx, yy, c=1.345, it=50):
    X = np.c_[np.ones(len(xx)), xx]; beta = np.linalg.lstsq(X, yy, rcond=None)[0]
    for _ in range(it):
        r = yy - X @ beta; s = 1.4826 * np.median(np.abs(r - np.median(r))) or 1.0
        u = np.abs(r) / (c * s); wt = np.where(u <= 1, 1.0, 1.0 / u)
        nb = np.linalg.lstsq(X * np.sqrt(wt)[:, None], yy * np.sqrt(wt), rcond=None)[0]
        if np.allclose(nb, beta, atol=1e-6):
            break
        beta = nb
    return beta


def within_split(idx):
    br = np.zeros(len(idx), bool)
    q, r, v = quad[idx], row[idx], I[idx]
    for k in range(4):
        for rr in range(6):
            m = (q == k) & (r == rr)
            if m.sum():
                br[m] = v[m] >= np.median(v[m])
    out = {}
    for name, sel in (('faint', ~br), ('bright', br)):
        med = [np.median(rm[idx][sel & (q == k)]) for k in range(4)]
        out[name] = dict(F=(med[3] - med[1] + med[2] - med[0]) / 4, north=(med[3] - med[1]) / 2, south=(med[2] - med[0]) / 2,
                         median_I=[float(np.median(v[sel & (q == k)])) for k in range(4)])
    return out


def fits(idx):
    a, k = np.zeros(4), np.zeros(4)
    for qq in range(4):
        m = quad[idx] == qq
        a[qq], k[qq] = huber(x[idx][m], rm[idx][m])
    xm = np.array([np.median(x[idx][quad[idx] == qq]) for qq in range(4)])
    carried = k * xm
    comb = lambda v: dict(F=(v[3] - v[1] + v[2] - v[0]) / 4, north=(v[3] - v[1]) / 2, south=(v[2] - v[0]) / 2)
    return dict(intercept=comb(a), halpha_part=comb(carried), a=a.tolist(), k=k.tolist(), median_sqrtI=xm.tolist())


allidx = np.arange(len(rm))
res = dict(n=int(len(rm)), split_within=within_split(allidx), fit=fits(allidx))
bs = []
for _ in range(500):
    idx = np.concatenate([np.nonzero(quad == qq)[0][rng.integers(0, (quad == qq).sum(), (quad == qq).sum())] for qq in range(4)])
    s, f = within_split(idx), fits(idx)
    bs.append([s['faint']['F'], s['faint']['north'], s['faint']['south'], s['bright']['F'], s['bright']['north'], s['bright']['south'],
               f['intercept']['F'], f['intercept']['north'], f['intercept']['south'], f['halpha_part']['F'], f['halpha_part']['north'], f['halpha_part']['south']])
sd = np.array(bs).std(0, ddof=1)
names = ['faint_F', 'faint_north', 'faint_south', 'bright_F', 'bright_north', 'bright_south',
         'intercept_F', 'intercept_north', 'intercept_south', 'halpha_F', 'halpha_north', 'halpha_south']
res['bootstrap_sd'] = dict(zip(names, [float(v) for v in sd]))
json.dump(res, open(os.path.join(HERE, 'posthoc.json'), 'w'), indent=1, default=float)
r = lambda v: round(float(v), 1)
print('within split', {h: {k: (r(v) if not isinstance(v, list) else [r(u) for u in v]) for k, v in d.items()} for h, d in res['split_within'].items()})
print('fit', {k: ({kk: r(vv) for kk, vv in v.items()} if isinstance(v, dict) else [r(u) for u in v]) for k, v in res['fit'].items()})
print('sd', {k: r(v) for k, v in res['bootstrap_sd'].items()})
