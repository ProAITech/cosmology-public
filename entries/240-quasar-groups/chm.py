# -*- coding: utf-8 -*-
"""Entry 240: rebuild the large quasar groups of Clowes et al. (2012, 2013) from SDSS DR7QSO with their method (positions only).
Catalogue: data/sdss-dr7qso/dr7qso.tsv (VizieR VII/260/dr7qso, Schneider et al. 2010; columns _RAJ2000, _DEJ2000, SDSS, z, imag, utf).
Method as published: i <= 19.1, 1.0 <= z <= 1.8, comoving coordinates for Omega_m = 0.27, Omega_L = 0.73, h = 0.70, single linkage
(convex hull of members) at 100 Mpc; groups of at least MMIN members.  Run from the repository root:
  .venv/bin/python -I entries/240-quasar-groups/chm.py [variant]     -> entries/240-quasar-groups/groups_<variant>.json
"""
import json, os, sys
import numpy as np
from scipy.integrate import quad
from scipy.interpolate import interp1d
from scipy.spatial import cKDTree
from scipy.sparse import coo_matrix
from scipy.sparse.csgraph import connected_components, minimum_spanning_tree
HERE = os.path.dirname(os.path.abspath(__file__)); ROOT = os.path.abspath(os.path.join(HERE, '..', '..'))
OM, H0, LINK, MMIN = 0.27, 70.0, 100.0, 20
_zg = np.linspace(0, 3, 3001)
_Dc = np.array([2997.92458 / (H0 / 100) * quad(lambda x: 1 / np.sqrt(OM * (1 + x) ** 3 + 1 - OM), 0, z)[0] for z in _zg])
Dc = interp1d(_zg, _Dc)            # Mpc


def xyz(ra, dec, z):
    r = Dc(z); a, d = np.radians(ra), np.radians(dec)
    return np.stack([r * np.cos(d) * np.cos(a), r * np.cos(d) * np.sin(a), r * np.sin(d)], -1)


def load(variant='all'):
    rows = []
    for l in open(os.path.join(ROOT, 'data', 'sdss-dr7qso', 'dr7qso.tsv'), encoding='utf-8'):
        if l.startswith('#') or not l.strip() or not l[0].isdigit():
            continue
        p = l.rstrip('\n').split('\t')
        try:
            rows.append((float(p[0]), float(p[1]), p[2].strip(), float(p[3]), float(p[4]) if p[4].strip() else 99.0, int(p[5])))
        except ValueError:
            continue
    ra = np.array([r[0] for r in rows]); dec = np.array([r[1] for r in rows]); z = np.array([r[3] for r in rows])
    i = np.array([r[4] for r in rows]); utf = np.array([r[5] for r in rows]); name = np.array([r[2] for r in rows])
    m = (i <= 19.1) & (z >= 1.0) & (z <= 1.8)
    if variant == 'uniform':
        m &= utf == 1
    return dict(ra=ra[m], dec=dec[m], z=z[m], name=name[m])


def groups(Q):
    X = xyz(Q['ra'], Q['dec'], Q['z']); t = cKDTree(X)
    pr = t.query_pairs(LINK, output_type='ndarray'); n = len(X)
    A = coo_matrix((np.ones(len(pr)), (pr[:, 0], pr[:, 1])), shape=(n, n))
    nc, lab = connected_components(A, directed=False)
    out = []
    for g in np.nonzero(np.bincount(lab) >= MMIN)[0]:
        idx = np.nonzero(lab == g)[0]; P = X[idx]
        D = np.sqrt(((P[:, None, :] - P[None, :, :]) ** 2).sum(-1))
        mst = minimum_spanning_tree(D).toarray(); edges = mst[mst > 0]
        out.append(dict(n=int(len(idx)), ra=float(np.degrees(np.arctan2(np.sin(np.radians(Q['ra'][idx])).mean(), np.cos(np.radians(Q['ra'][idx])).mean())) % 360),
                        dec=float(Q['dec'][idx].mean()), z=float(Q['z'][idx].mean()), mean_link=float(edges.mean()),
                        members=[int(k) for k in idx]))
    return sorted(out, key=lambda g: -g['n']), dict(quasars=int(n))


if __name__ == '__main__':
    v = sys.argv[1] if len(sys.argv) > 1 else 'all'
    Q = load(v); G, info = groups(Q)
    print(v, info, 'groups >=', MMIN, ':', len(G))
    for g in G[:12]:
        print(g['n'], round(g['ra'], 1), round(g['dec'], 1), round(g['z'], 3), round(g['mean_link'], 1))
    json.dump(dict(variant=v, info=info, groups=[{k: g[k] for k in g} for g in G],
                   names={str(k): Q['name'][k] for g in G for k in g['members']}), open(os.path.join(HERE, f'groups_{v}.json'), 'w'))
