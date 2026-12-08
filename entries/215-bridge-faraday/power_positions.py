# -*- coding: utf-8 -*-
"""Entry 215 planning (positions only; no rotation measure is used): how many SPICE-RACS sight lines cross the bridges between
physical pairs of eRASS1 clusters, and how many cross the same geometry between projected (unrelated) pairs?
Pairs: eRASS1 clusters with PCONT < 0.5 and z >= 0.03 (Bulbul et al. 2024); projected separation 3-15 Mpc (proper, at the mean
redshift); physical if |dz| <= 0.005 (1 + z), projected if |dz| >= 0.05.  Bridge: sight lines at |b| >= 20 deg within 1 Mpc of
the segment joining the two centres, between them, and beyond 2 theta500 of every kept cluster.  The expected error of the
variance statistic is scaled from Entry 176's 2-4 R500 range (n = 5,223, null sd 4.65 rad^2/m^4).
Run from the repository root:  .venv/bin/python -I entries/215-bridge-faraday/power_positions.py
"""
import json, math, os, sys
import numpy as np
from scipy.spatial import cKDTree
HERE = os.path.dirname(os.path.abspath(__file__)); ROOT = os.path.abspath(os.path.join(HERE, '..', '..'))
sys.path.insert(0, os.path.join(ROOT, 'entries', '176-cluster-faraday-profile'))
import cluster_rm as C
from astropy.io import fits

D2R = math.pi / 180


def unitv(l, b):
    l, b = np.radians(l), np.radians(b)
    return np.stack([np.cos(b) * np.cos(l), np.cos(b) * np.sin(l), np.sin(b)], -1)


with fits.open(os.path.join(ROOT, 'data', 'erass1-clusters', 'erass1cl_primary_v3.2.fits'), memmap=True) as h:
    d = h[1].data
    ra, dec, z = (np.asarray(d[k], float) for k in ('RA', 'DEC', 'BEST_Z'))
    pc, r500, m500 = (np.asarray(d[k], float) for k in ('PCONT', 'R500', 'M500'))
    ztype = np.asarray(d['BEST_Z_TYPE']).astype(str)
ok = np.isfinite(ra) & np.isfinite(z) & np.isfinite(r500) & (pc < 0.5) & (z >= 0.03) & (r500 > 0)
ra, dec, z, r500, m500, ztype = ra[ok], dec[ok], z[ok], r500[ok], m500[ok], ztype[ok]
DA = C.ang_diam_Mpc(z)
th = r500 / 1000.0 / DA / D2R
l, b = C.galactic(ra, dec)
V = unitv(l, b)
print('clusters', len(z), 'z types', {t: int((ztype == t).sum()) for t in set(ztype)})
tree = cKDTree(V)
pairs = {'physical': [], 'projected': []}
for i in range(len(z)):
    # candidates within 15 Mpc at the nearer distance (generous angle)
    rad = 15.0 / DA[i] / D2R * 1.5
    for j in tree.query_ball_point(V[i], 2 * math.sin(min(rad, 60) * D2R / 2)):
        if j <= i:
            continue
        zm = 0.5 * (z[i] + z[j]); dam = C.ang_diam_Mpc(zm)[0]
        ang = 2 * math.asin(min(1, np.linalg.norm(V[i] - V[j]) / 2))
        s = ang * dam
        if not (3.0 <= s <= 15.0):
            continue
        dz = abs(z[i] - z[j])
        if dz <= 0.005 * (1 + zm):
            pairs['physical'].append((i, j, zm, s, dam))
        elif dz >= 0.05:
            pairs['projected'].append((i, j, zm, s, dam))
print({k: len(v) for k, v in pairs.items()})
src = C.load_spice()[1]
sl, sb = src['l'], src['b']
hi = np.abs(sb) >= 20
SV = unitv(sl, sb)
stree = cKDTree(SV[hi]); sidx = np.where(hi)[0]
# exclusion: within 2 theta500 of any kept cluster
excl = np.zeros(len(sl), bool)
for k, L in enumerate(stree.query_ball_point(V, 2 * np.sin(np.minimum(2 * th, 60) * D2R / 2))):
    excl[sidx[L]] = True
out = {}
for key, P in pairs.items():
    inbr = np.zeros(len(sl), bool); per = []
    for (i, j, zm, s, dam) in P:
        a, c = V[i], V[j]
        mid = (a + c); mid /= np.linalg.norm(mid)
        half = 2 * math.asin(min(1, np.linalg.norm(a - c) / 2)) / 2 + 1.0 / dam
        L = np.asarray(stree.query_ball_point(mid, 2 * math.sin(half / 2)), int)
        if len(L) == 0:
            per.append(0); continue
        P3 = SV[sidx[L]]
        n = np.cross(a, c); n /= np.linalg.norm(n)
        dperp = np.abs(np.arcsin(np.clip(P3 @ n, -1, 1))) * dam          # Mpc from the great circle
        # along-segment position: between the two centres
        proj = P3 - np.outer(P3 @ n, n); proj /= np.linalg.norm(proj, axis=1)[:, None]
        tot = math.acos(np.clip(a @ c, -1, 1))
        ta = np.arccos(np.clip(proj @ a, -1, 1)); tc = np.arccos(np.clip(proj @ c, -1, 1))
        between = np.abs(ta + tc - tot) < 1e-6
        sel = (dperp <= 1.0) & between & ~excl[sidx[L]]
        inbr[sidx[L][sel]] = True; per.append(int(sel.sum()))
    N = int(inbr.sum())
    sig = 4.65 * math.sqrt(5223 / max(N, 1))
    zs = np.array([p[2] for p in P]); ss = np.array([p[3] for p in P])
    out[key] = dict(pairs=len(P), sight_lines=N, sigma_V_expected=sig, bound95_expected=1.645 * sig, z_median=float(np.median(zs)) if len(zs) else None,
                    sep_median=float(np.median(ss)) if len(ss) else None, pairs_with_any=int(np.sum(np.array(per) > 0)),
                    low_z_lt_0p1=dict(pairs=int(np.sum(zs < 0.1)), sight_lines=int(sum(p for p, zz in zip(per, zs) if zz < 0.1))))
    print(key, json.dumps(out[key]))
json.dump(out, open(os.path.join(HERE, 'power_positions.json'), 'w'), indent=1)
