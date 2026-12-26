# -*- coding: utf-8 -*-
"""Entry 240, post hoc (after the frozen result; not part of the rule): does the answer depend on the padding of the hull?
The same test with no padding (the bare convex hull of the members) and with twice the padding, 100 placements per group;
and the Huge-LQG split into the half of its members nearer and farther in redshift.  Same data, removal and null as lqg_desi.py.
Run from the repository root:  .venv/bin/python -I entries/240-quasar-groups/posthoc.py   (writes posthoc.json)
"""
import json, os, sys
import numpy as np
from scipy.spatial import cKDTree, ConvexHull
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
import lqg_desi as L  # noqa: E402

rng = np.random.default_rng(L.CFG['seed']); G, Q, X, (rra, rdec, rz, rw), tr, mdesi, E_ran = L.setup(rng)
dra, ddec, dz, dw = L.read('dat')
dist, _ = cKDTree(L.unitv(Q['ra'], Q['dec'])).query(L.unitv(dra, ddec))
keep = dist > 2 * np.sin(np.radians(2.0 / 3600) / 2); dra, ddec, dz, dw = dra[keep], ddec[keep], dz[keep], dw[keep]
alpha = dw.sum() / rw.sum(); td = cKDTree(L.to_xyz(dra, ddec, dz))
nS = L.sdss_density(X); _, mdr7 = L.masks(rra, rdec); tq = cKDTree(X)
out = {}
for name, fac in (('bare_hull', 0.0), ('double_padding', 2.0)):
    G2 = []
    for g in G:
        if not L.used(g):
            continue
        h = dict(g); h['r'] = g['r'] * fac if fac else 1e-6
        h['P'] = L.mc_points(h, rng, L.CFG['nmc']); h['V'] = L.volume(h, rng)
        cd = L.cov(h['P'], mdr7); h['E_sdss'] = h['V'] * float(np.mean(nS(np.linalg.norm(h['P'], axis=1)) * cd))
        cand = np.asarray(tq.query_ball_point(h['C'], h['R']), int); h['m_in'] = int(L.inside(X[cand], h['A'], h['c'], h['r']).sum())
        h['Ran'] = L.count_in(tr, rw, h['A'], h['c'], h['r'], h['C'], h['R']); h['cov_desi'] = float(L.cov(h['P'], mdesi).mean())
        if h['cov_desi'] >= L.CFG['cov_desi']:
            G2.append(h)
    res = L.analyse(G2, td, dw, alpha, tr, rw, mdesi, np.random.default_rng(7), 100, verbose=False)
    out[name] = dict(stack={k: res['stack'][k] for k in ('groups', 'Delta', 'null_mean', 'null_sd', 't', 'delta_sdss', 'rho', 'rho_upper95')},
                     HugeLQG={k: res['key']['HugeLQG'].get(k) for k in ('Delta', 'null_mean', 'null_sd', 't', 'delta_sdss', 'rho', 'rho_upper95')})
    print(name, json.dumps(out[name]), flush=True)
json.dump(out, open(os.path.join(HERE, 'posthoc.json'), 'w'), indent=1)
