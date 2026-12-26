"""Workbench Entry 251, after the frozen result.
1. Counterpart split, corrected: the frozen code flagged a counterpart by ID_NAME != '-', but the catalogue writes '--', so every
   source counted as identified. Here a counterpart means a finite ID_RA (read in row chunks from the VAC, in cache order).
2. The rotation null keeps 0.88-0.90 of the field expectation everywhere. Is that depletion by the other clusters these sources
   lie behind (any redshift)? Ratio against x_any, the smallest theta/theta500 among all Wen-Han clusters with M500 >= 1e14, and a
   rotation null (50 turns) restricted to sources beyond 2 R500 of every such cluster.
3. A, B against the rotation null.
Writes posthoc.json and prints a log. Run from the repository root."""
import json, os, sys
import numpy as np
from astropy.io import fits
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
import lofar_noz as N   # noqa: E402
c, L = N.c, N.L
R = json.load(open(os.path.join(HERE, 'results.json')))
V = N.vac(); ok = (V['pk'] >= N.CFG['peak_min']) & ~np.isfinite(V['z']) & V['cov']
idx = np.nonzero(ok)[0]; del V
d = fits.open(L.P.VAC, memmap=True)[1].data; hasid = np.zeros(len(idx), bool)
for i in range(0, len(d), 250000):
    sel = (idx >= i) & (idx < i + 250000)
    if sel.any():
        hasid[sel] = np.isfinite(np.asarray(d[i:i + 250000]['ID_RA'], float)[idx[sel] - i])
del d
P = N.prepare(); S = P['S']; pol = L.polarized(S); cell = S['cell']
assert len(hasid) == len(pol)
out = dict(with_counterpart=int(hasid.sum()), without=int((~hasid).sum()),
           share_field_with=float(pol[P['field'] & hasid].mean()), share_field_without=float(pol[P['field'] & ~hasid].mean()))
M = N.masks(P)
for lab, sel in (('with_counterpart', hasid), ('without_counterpart', ~hasid)):
    p, nf = N.field_shares(pol, cell, P['field'] & sel)
    out[lab + '_split'] = {k: N.expect(pol, cell, m & sel, p, nf) for k, m in M.items()}
    print(lab, {k: (v['polarized'], round(v['expected'], 1), round(v['ratio'], 2), round(v['t'], 2)) for k, v in out[lab + '_split'].items()}, flush=True)
# 2. ratio against x_any
xany, wany = N.scaled(P['vec'], P['allcl'], xmax=4.0)
zany = P['allcl']['z'][np.maximum(wany, 0)]
p, nf = N.field_shares(pol, cell, P['field'])
out['x_any'] = {}
for lab, (a, b) in (('A', (0, 1)), ('B', (1, 2)), ('C', (2, 4))):
    for zl, zs in (('all', np.ones(len(pol), bool)), ('z_le_0p4', zany <= 0.4), ('z_gt_0p4', zany > 0.4)):
        r = N.expect(pol, cell, P['keep'] & (xany >= a) & (xany < b) & zs, p, nf)
        out['x_any'][f'{lab}_{zl}'] = r
    print('x_any', lab, {zl: (out['x_any'][f'{lab}_{zl}']['polarized'], round(out['x_any'][f'{lab}_{zl}']['expected'], 1),
                              round(out['x_any'][f'{lab}_{zl}']['ratio'], 2), round(out['x_any'][f'{lab}_{zl}']['t'], 2)) for zl in ('all', 'z_le_0p4', 'z_gt_0p4')}, flush=True)
# rotation null restricted to sources beyond 2 R500 of every massive cluster
far = xany >= 2.0
g = np.random.default_rng(N.CFG['seed'] + 1); rot = []
for i in range(50):
    xr, _ = N.scaled(P['vec'], P['cl'], shift=float(g.uniform(20, 340)))
    rr = {k: N.expect(pol, cell, m & far, p, nf) for k, m in N.masks(P, xr).items()}
    rot.append({k: rr[k]['ratio'] for k in rr})
out['rotation_null_far'] = {k: dict(mean_ratio=float(np.nanmean([r[k] for r in rot])), sd_ratio=float(np.nanstd([r[k] for r in rot]))) for k in ('A', 'B', 'C', 'AB')}
print('rotation null, sources beyond 2 R500 of every cluster', json.dumps(out['rotation_null_far']), flush=True)
# 3. against the frozen rotation null
rn = R['reported_only']['rotation_null']
out['against_rotation'] = {k: dict(ratio=R['ranges'][k]['ratio'], null_mean=rn[k]['mean_ratio'], null_sd=rn[k]['sd_ratio'],
                                   z=float((R['ranges'][k]['ratio'] - rn[k]['mean_ratio']) / rn[k]['sd_ratio']),
                                   frac_as_low=rn[k]['frac_t_le_obs']) for k in ('A', 'B', 'C', 'AB')}
print('against rotation', json.dumps(out['against_rotation']))
json.dump(out, open(os.path.join(HERE, 'posthoc.json'), 'w'), indent=1)
