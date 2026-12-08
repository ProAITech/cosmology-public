# -*- coding: utf-8 -*-
"""Workbench Entry 218, before the rule: positions only.  Tahani et al. (2018) ON points (VizieR J/A+A/614/A100 tables 1, 4, 6:
Orion A, California, Perseus; Point, RAJ2000, DEJ2000 only) and the SPICE-RACS DR2 sight lines around each cloud that are off the
cloud (SFD E(B-V) < 0.35 and more than 0.5 deg from every ON point) within 6 deg of the ON centroid.  No rotation measure is read.
Run from the repository root:  .venv/bin/python -I entries/218-mcblos-gradient/positions.py
"""
import json, os, sys, urllib.request
import numpy as np
import healpy as hp
from scipy.spatial import cKDTree
HERE = os.path.dirname(os.path.abspath(__file__)); ROOT = os.path.abspath(os.path.join(HERE, '..', '..'))
sys.path.insert(0, os.path.join(ROOT, 'entries', '217-perseus-vla'))
import positions as PO                                                     # noqa: E402
TABLES = dict(orionA='table1', california='table4', perseus='table6')
URL = 'https://vizier.cfa.harvard.edu/viz-bin/asu-tsv?-source=J/A+A/614/A100/{t}&-out=Point,RAJ2000,DEJ2000&-out.max=unlimited'


def on_positions(t):
    raw = urllib.request.urlopen(URL.format(t=t), timeout=120).read().decode('utf-8', 'replace')
    rows = [r.split('\t') for r in raw.splitlines() if r and not r.startswith('#')]
    hdr = [h.strip() for h in rows[0]]; out = []
    for r in rows[2:]:
        try:
            out.append((float(r[hdr.index('RAJ2000')]), float(r[hdr.index('DEJ2000')])))
        except (ValueError, IndexError):
            pass
    return np.array(out)


def main():
    sys.path.insert(0, os.path.join(ROOT, 'entries', '176-cluster-faraday-profile'))
    import cluster_rm as CR
    src = CR.load_spice()[1]
    m = hp.read_map(os.path.join(ROOT, 'data', 'sfd-ebv', 'lambda_sfd_ebv.fits'))
    sv = hp.ang2vec(src['ra'], src['dec'], lonlat=True); stree = cKDTree(sv)
    res = {}
    for name, t in TABLES.items():
        P = on_positions(t); l, b = PO.gal(P[:, 0], P[:, 1])
        v = hp.ang2vec(P[:, 0], P[:, 1], lonlat=True); c = v.mean(0); c /= np.linalg.norm(c)
        cra, cdec = hp.vec2ang(c, lonlat=True)
        near = np.array(stree.query_ball_point(c, 2 * np.sin(np.radians(6.0) / 2)), int)
        dmin = cKDTree(v).query(sv[near])[0]; far = 2 * np.degrees(np.arcsin(dmin / 2)) > 0.5
        ebv = hp.get_interp_val(m, src['l'][near], src['b'][near], lonlat=True)
        off = far & (ebv < 0.35)
        # principal axis of the ON points (positions only)
        cl, cb = PO.gal(cra, cdec); x, y = PO.gnomonic(l, b, cl[0], cb[0])
        X = np.stack([x, y], 1) - [x.mean(), y.mean()]; w, U = np.linalg.eigh(X.T @ X); ax = U[:, 1]
        d = X @ np.array([-ax[1], ax[0]])
        res[name] = dict(n_on=int(len(P)), centroid_radec=[float(cra[0]), float(cdec[0])], centroid_lb=[float(cl[0]), float(cb[0])],
                         spice_within_6deg=int(len(near)), spice_off=int(off.sum()), axis_xy=ax.round(4).tolist(),
                         extent_along=float(np.ptp(X @ ax)), d_range=[float(d.min()), float(d.max())],
                         n_on_each_side=[int((d > 0).sum()), int((d < 0).sum())])
        print(name, json.dumps(res[name]))
    json.dump(res, open(os.path.join(HERE, 'positions.json'), 'w'), indent=1)


if __name__ == '__main__':
    main()
