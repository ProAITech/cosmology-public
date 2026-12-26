# -*- coding: utf-8 -*-
"""Entry 246, post hoc (after the frozen result): how large are DR4's errors for these bright Cepheids, measured against their
clusters?  For the 15 Cepheid-cluster pairs: chi2 of (Cepheid - bias) - cluster with formal errors, with and without the largest
outlier; the error scale s that brings chi2 to its degrees of freedom; and the same for DR3 (Lindegren 2021 recipe).
Reads results.json and sample.json; writes posthoc.json.  Run from the repository root:
  .venv/bin/python -I entries/246-cluster-cepheids-dr4/posthoc.py"""
import json, os
import numpy as np
from scipy.optimize import brentq
HERE = os.path.dirname(os.path.abspath(__file__))
R = json.load(open(os.path.join(HERE, 'results.json'))); S = json.load(open(os.path.join(HERE, 'sample.json')))['clusters']


def pairs(release):
    out = []
    for c in sorted(R['clusters']):
        v = R['clusters'][c]; ac = S[c]['ac']
        if release == 4:
            cp = v['cep']
            if not cp or cp['bias'] is None:
                continue
            stat = 0.0                                                     # DR4 member stat error is under 2 uas; ac dominates
            out.append((c, (cp['plx'] - cp['bias']) - v['dr4'], cp['err'], np.hypot(stat, ac)))
        else:
            r = S[c]['cep_dr3']
            if not r or r['parallax'] is None:
                continue
            out.append((c, (r['parallax'] - r['zp_l21']) - S[c]['plx_dr3'], r['parallax_error'], np.hypot(S[c]['stat_dr3'], ac)))
    return out


def stats(P, drop=()):
    P = [p for p in P if p[0] not in drop]
    d = np.array([p[1] for p in P]); ec = np.array([p[2] for p in P]); el = np.array([p[3] for p in P])

    def chi2(s):
        w = 1 / ((s * ec) ** 2 + el ** 2); mu = (w * d).sum() / w.sum(); return float((w * (d - mu) ** 2).sum())
    dof = len(d) - 1; c1 = chi2(1.0)
    s = brentq(lambda s: chi2(s) - dof, 0.05, 20) if c1 > dof else None
    w = 1 / (ec ** 2 + el ** 2); mu = (w * d).sum() / w.sum()
    return dict(n=len(d), mean_uas=float(mu * 1e3), err_uas=float(np.sqrt(1 / w.sum()) * 1e3), chi2_formal=c1, dof=dof,
                cepheid_error_scale_for_chi2_eq_dof=s, worst=max(P, key=lambda p: abs(p[1]) / np.hypot(p[2], p[3]))[0],
                worst_z=float(max(abs(p[1]) / np.hypot(p[2], p[3]) for p in P)))


out = dict(dr4=stats(pairs(4)), dr4_without_V340_Nor=stats(pairs(4), drop=('V340-NOR',)), dr3=stats(pairs(3)),
           dr3_without_V340_Nor=stats(pairs(3), drop=('V340-NOR',)),
           note='Entry 243 inferred, after its result, DR4 errors 1.75-2.15 times formal for its field Cepheids from the PL fit')
json.dump(out, open(os.path.join(HERE, 'posthoc.json'), 'w'), indent=1); print(json.dumps(out, indent=1))
