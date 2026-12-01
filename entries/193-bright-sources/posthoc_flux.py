"""Entry 193, after the frozen result (post hoc; changes nothing in section 193 or 176).

Entry 193 found that the RM scatter of field sources rises with Stokes I flux above about 0.1 Jy (V near 62 rad^2/m^4 below
0.1 Jy, 78 at 0.1-0.2, 102 at 0.2-0.3, 135 at 0.3-1, 195 above 1 Jy), and that sources inside 0.5 R500 of eRASS1 clusters are
brighter than those around rotated clusters (median 0.10 against 0.05 Jy), while at 0.5-1 R500 the flux mix matches the field.
Could part of Entry 176's cluster excess be that flux dependence?  Two answers, each with Entry 176's statistic, seed and 500
rotations: (1) sources fainter than 0.1 Jy only, where the field scatter does not depend on flux; (2) flux-stratified: the excess
in four flux bins (< 0.04, 0.04-0.1, 0.1-0.3, >= 0.3 Jy), each against its own rotations, combined with inverse-variance weights.
Ranges: x < 0.5, 0.5-1, A (x < 1), B (1-2).  Writes posthoc_flux.json.
Run from the repository root:  .venv/bin/python -I entries/193-bright-sources/posthoc_flux.py
"""
import json, os, sys
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import bright as br  # noqa: E402
c = br.c
src, F, PI, info = br.load()
k, D = br.sample_idx(src)
S = dict(l=src['l'][k], b=src['b'][k], d=D, e=src['e'][k])
Fk = F[k]
cl, _ = c.load_clusters()
edges = [[0.0, 0.5], [0.5, 1.0], [0.0, 1.0], [1.0, 2.0]]
names = ['x<0.5', '0.5-1', 'A x<1', 'B 1-2']
def run(sel, label):
    r, _, _ = c.profile_test({q: v[sel] for q, v in S.items()}, cl, edges, c.CFG['nrot'], c.CFG['seed'], log=lambda s: None, label=label)
    return {n: dict(n=x['n'], excess=x['excess_variance'], sd=x['null_sd'], t=x['t']) for n, x in zip(names, r)}
out = dict(all=run(np.ones(len(k), bool), 'all'), fainter_than_0p1Jy=run(Fk < 0.1, 'F<0.1'))
bins = [(0, 0.04), (0.04, 0.1), (0.1, 0.3), (0.3, 1e9)]
per = {('%g-%g Jy' % b).replace('1e+09', 'up'): run((Fk >= b[0]) & (Fk < b[1]), str(b)) for b in bins}
out['by_flux_bin'] = per
comb = {}
for n in names:
    ex = np.array([per[p][n]['excess'] for p in per]); sd = np.array([per[p][n]['sd'] for p in per])
    ok = np.isfinite(ex) & np.isfinite(sd) & (sd > 0)
    w = 1 / sd[ok] ** 2
    m = float((w * ex[ok]).sum() / w.sum()); s = float(1 / np.sqrt(w.sum()))
    comb[n] = dict(excess=m, sd=s, t=m / s)
out['flux_stratified'] = comb
json.dump(out, open(os.path.join(HERE, 'posthoc_flux.json'), 'w'), indent=1, default=float)
for key in ('all', 'fainter_than_0p1Jy', 'flux_stratified'):
    print(key, {n: '%d %+.1f +- %.1f (t %+.2f)' % (v.get('n', -1), v['excess'], v['sd'], v['t']) for n, v in out[key].items()})
for p, v in per.items():
    print(p, {n: '%d %+.1f +- %.1f' % (x['n'], x['excess'], x['sd']) for n, x in v.items()})
