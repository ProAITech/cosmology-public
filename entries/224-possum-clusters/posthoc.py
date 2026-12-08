# -*- coding: utf-8 -*-
"""Workbench Entry 224, after the frozen result.
1. The shuffle null pools every sight line, including those inside R500 whose scatter is raised, so B and C read low.  Here B and
   C are retested with the pool limited to sight lines at x >= 1 (1,000 shuffles).
2. 0.5-1 R500 against Entry 176's profile there (+79.7 +/- 11.9 at median M500 2.54e14), scaled by its mass relation (exponent
   0.86) to the median mass of the clusters holding POSSUM's sight lines in that range.
3. Inside 0.5 R500: how many clusters carry the sight lines, and V with the clusters holding the most sight lines left out in turn
   (top 1, 3, 5), and leaving out each cluster in turn (the range of V).
Run from the repository root:  .venv/bin/python -I entries/224-possum-clusters/posthoc.py
"""
import json, os, sys
import numpy as np
from scipy.spatial import cKDTree
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
import possum_clusters as P
c, bg = P.c, P.bg


def shuffle_t(d, e, sel, pool, cells, nperm, rng):
    V = c.V_of(d[sel], e[sel]); null = np.empty(nperm); idx_sel = np.nonzero(sel)[0]
    for k in range(nperm):
        idx = np.arange(len(d))
        for u in np.unique(cells[pool]):
            g = np.nonzero(pool & (cells == u))[0]; idx[g] = g[rng.permutation(len(g))]
        null[k] = c.V_of(d[idx[idx_sel]], e[idx[idx_sel]])
    return dict(n=int(sel.sum()), V=float(V), null_mean=float(null.mean()), null_sd=float(null.std()), t=float((V - null.mean()) / null.std()))


def main():
    T = P.read_table(True); S = P.merge(T, True); new = P.new_flag(S)
    l, b = c.galactic(S['ra'], S['dec']); cl, _ = bg.all_clusters()
    d = P.prepare(S, 'peakRM'); ok = new & np.isfinite(d)
    D = dict(l=l[ok], b=b[ok], d=d[ok], e=S['e'][ok])
    x, which = c.scaled_distance(cKDTree(c.gal_unit(D['l'], D['b'])), len(D['d']), cl)
    n = len(D['d']); es = np.sort(D['e']); t1, t2 = es[n // 3], es[2 * n // 3]
    ab = np.abs(D['b']); band = (ab >= 35).astype(int) + (ab >= 50) + (ab >= 65)
    cells = band * 3 + np.where(D['e'] < t1, 0, np.where(D['e'] < t2, 1, 2))
    rng = np.random.default_rng(22401)
    out = {}
    pool = x >= 1
    out['B_pool_x_ge_1'] = shuffle_t(D['d'], D['e'], (x >= 1) & (x < 2), pool, cells, 1000, rng)
    out['C_pool_x_ge_1'] = shuffle_t(D['d'], D['e'], (x >= 2) & (x < 4), pool, cells, 1000, rng)
    out['A_pool_x_ge_1'] = shuffle_t(D['d'], D['e'], x < 1, pool | (x < 1), cells, 1000, rng)
    out['A2_0p5_1_pool_x_ge_1'] = shuffle_t(D['d'], D['e'], (x >= 0.5) & (x < 1), pool | ((x >= 0.5) & (x < 1)), cells, 1000, rng)
    out['A1_0_0p5_pool_x_ge_1'] = shuffle_t(D['d'], D['e'], x < 0.5, pool | (x < 0.5), cells, 1000, rng)
    m2 = (x >= 0.5) & (x < 1); mm = float(np.median(cl['m500'][which[m2]]))
    pred = 79.7 * (mm / 25.4) ** 0.86; pred_sd = 11.9 * (mm / 25.4) ** 0.86
    ex = out['A2_0p5_1_pool_x_ge_1']['V'] - out['A2_0p5_1_pool_x_ge_1']['null_mean']
    out['half_0p5_1_vs_176'] = dict(median_m500_1e13=mm, excess=ex, sd=out['A2_0p5_1_pool_x_ge_1']['null_sd'], entry176_scaled=pred,
                                    entry176_scaled_sd=pred_sd, ratio=ex / pred)
    m1 = x < 0.5; ids, cnt = np.unique(which[m1], return_counts=True); order = np.argsort(-cnt)
    inner = dict(sightlines=int(m1.sum()), clusters=int(len(ids)), top_counts=[int(v) for v in cnt[order][:8]],
                 top_m500_1e13=[float(cl['m500'][i]) for i in ids[order][:8]], top_z=[float(cl['z'][i]) for i in ids[order][:8]])
    for k in (1, 3, 5):
        drop = np.isin(which, ids[order][:k]) & m1
        inner[f'V_without_top{k}'] = c.V_of(D['d'][m1 & ~drop], D['e'][m1 & ~drop]); inner[f'n_without_top{k}'] = int((m1 & ~drop).sum())
    loo = [c.V_of(D['d'][m1 & (which != i)], D['e'][m1 & (which != i)]) for i in ids]
    inner['V_all'] = c.V_of(D['d'][m1], D['e'][m1]); inner['V_leave_one_cluster_range'] = [float(min(loo)), float(max(loo))]
    inner['abs_dRM_quantiles'] = [float(q) for q in np.quantile(np.abs(D['d'][m1] - np.median(D['d'][m1])), [0.5, 0.75, 0.9])]
    out['inner'] = inner
    json.dump(out, open(os.path.join(HERE, 'posthoc.json'), 'w'), indent=1)
    print(json.dumps(out, indent=1))


if __name__ == '__main__':
    main()
