# -*- coding: utf-8 -*-
"""Entry 230, after the frozen result (no order; t_opp = +1.65, t_all = +0.52): where do the pairs' small positive leans come
from?  Leave-one-cluster-out, by pair type (SPICE-SPICE, mixed, POSSUM-POSSUM), and by separation (2-5', 5-10', >= 10'), each
against the same 500 rotated lists restricted the same way.  Reads the cache and the sight lines of cluster_currents.py.
Run from the repository root:  .venv/bin/python -I entries/230-cluster-currents/posthoc.py
"""
import json, os, sys
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
import cluster_currents as cc


def sub(P, m):
    return dict(i=P['i'][m], j=P['j'][m], dth=P['dth'][m], ins_all=P['ins'])


def t_of(d, real, rot, mreal, mrot, key):
    R = cc.stat(d, **sub(real, mreal))[key]
    v = np.array([cc.stat(d, **sub(r, mr))[key] for r, mr in zip(rot, mrot)]); v = v[np.isfinite(v)]
    return dict(Z=float(R), null_mean=float(v.mean()), null_sd=float(v.std(ddof=1)), t=float((R - v.mean()) / v.std(ddof=1)), n=int((mreal & (real['dth'] >= cc.CFG['opp_deg'] if key == 'opp' else mreal)).sum()))


def main():
    D = cc.sightlines(True); cl, _ = cc.clusters()
    real, rot = cc.rotations(D, cl, cc.CFG['nrot'], cc.CFG['seed'])
    d = D['d']; cat = D['cat']; out = {}
    allr = [np.ones(len(r['i']), bool) for r in rot]
    # by pair type
    ty = lambda P: cat[P['i']] + cat[P['j']]
    out['type'] = {name: {k: t_of(d, real, rot, ty(real) == t, [ty(r) == t for r in rot], k) for k in ('opp', 'all')}
                   for t, name in enumerate(('spice-spice', 'mixed', 'possum-possum'))}
    # by separation
    out['separation'] = {f'{a}-{b}': {k: t_of(d, real, rot, (real['sep'] >= a) & (real['sep'] < b), [(r['sep'] >= a) & (r['sep'] < b) for r in rot], k)
                                      for k in ('opp', 'all')} for a, b in ((2, 5), (5, 10), (10, 1e9))}
    # leave one cluster out (the rotated lists unchanged)
    loo = []
    for k in np.unique(real['k']):
        m = real['k'] != k
        loo.append([int(k), int((~m).sum()), t_of(d, real, rot, m, allr, 'opp')['t'], t_of(d, real, rot, m, allr, 'all')['t']])
    loo = np.array(loo)
    out['leave_one_out'] = dict(t_opp_range=[float(loo[:, 2].min()), float(loo[:, 2].max())], t_all_range=[float(loo[:, 3].min()), float(loo[:, 3].max())],
                                largest_clusters=[dict(cluster=int(r[0]), pairs=int(r[1]), t_opp_without=float(r[2]), t_all_without=float(r[3]))
                                                  for r in loo[np.argsort(-loo[:, 1])][:5]])
    json.dump(out, open(os.path.join(HERE, 'posthoc.json'), 'w'), indent=1)
    print(json.dumps(out, indent=1))


if __name__ == '__main__':
    main()
