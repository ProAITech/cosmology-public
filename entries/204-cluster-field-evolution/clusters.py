"""Entry 204: loading the Wen & Han (2024) clusters, and a positions-only count (no rotation measure is used).
Data: data/wen-han-2024/table2_dec_lt50.tsv, Wen & Han (2024, ApJS 272, 39), VizieR J/ApJS/272/39/table2, columns RAJ2000,
      DEJ2000, zCl, f_zCl, r500 (Mpc), lam500, M500 (1e14 Msun), Gamma, rows with DEJ2000 < 50, fetched 7 December 2026 from
      https://vizier.cfa.harvard.edu/viz-bin/asu-tsv?-source=J/ApJS/272/39/table2&-out=RAJ2000,DEJ2000,zCl,f_zCl,r500,lam500,M500,Gamma&-out.max=unlimited&DEJ2000=%3C50
      (74,792,021 bytes, sha256 01e198221845ec1c6303fc69da13e7da78fd34a9e5c1cf7a6533faa5da80e0d7; 1,463,968 clusters).
Run from the repository root:  .venv/bin/python -I entries/204-cluster-field-evolution/clusters.py   (the count)
"""
import json, os, sys
import numpy as np
from scipy.spatial import cKDTree
HERE = os.path.dirname(os.path.abspath(__file__)); ROOT = os.path.abspath(os.path.join(HERE, '..', '..'))
sys.path.insert(0, os.path.join(ROOT, 'entries', '176-cluster-faraday-profile'))
import cluster_rm as c                                   # noqa: E402
TAB = os.path.join(ROOT, 'data', 'wen-han-2024', 'table2_dec_lt50.tsv')


def load(bmin=20.0):
    rows = []
    with open(TAB, encoding='utf-8') as f:
        lines = [l.rstrip('\n') for l in f if l.strip() and not l.startswith('#')]
    H = [h.strip() for h in lines[0].split('\t')]
    ix = {k: H.index(k) for k in ('RAJ2000', 'DEJ2000', 'zCl', 'f_zCl', 'r500', 'lam500', 'M500', 'Gamma')}
    n = len(lines) - 3
    A = np.full((n, 8), np.nan)
    for i, l in enumerate(lines[3:]):
        v = l.split('\t')
        for j, k in enumerate(('RAJ2000', 'DEJ2000', 'zCl', 'f_zCl', 'r500', 'lam500', 'M500', 'Gamma')):
            s = v[ix[k]].strip() if ix[k] < len(v) else ''
            if s:
                A[i, j] = float(s)
    ra, dec, z, fz, r500, lam, m500, gam = A.T
    l, b = c.galactic(ra, dec)
    ok = np.isfinite(z) & np.isfinite(r500) & (r500 > 0) & np.isfinite(m500) & (np.abs(b) >= bmin)
    th = r500[ok] / c.ang_diam_Mpc(z[ok]) / c.D2R
    return dict(l=l[ok], b=b[ok], th=th, z=z[ok], m500=m500[ok] * 10.0, lam=lam[ok], gamma=gam[ok], spec=fz[ok] == 1), dict(rows=int(n), kept=int(ok.sum()))


if __name__ == '__main__':
    cl, info = load()
    _, src, _ = c.load_spice()
    S, _ = c.sample(src, c.CFG['fg_radius'], c.CFG['min_neigh'])
    tree = cKDTree(c.gal_unit(S['l'], S['b']))
    out = dict(info=info, sources=int(len(S['l'])))
    for lo, hi in ((0.05, 0.3), (0.3, 0.5), (0.5, 0.7), (0.7, 1.0), (1.0, 1.6)):
        m = (cl['z'] >= lo) & (cl['z'] < hi)
        sub = {k: v[m] for k, v in cl.items()}
        x, _ = c.scaled_distance(tree, len(S['l']), sub)
        out['z%.2f-%.2f' % (lo, hi)] = dict(clusters=int(m.sum()), spec_frac=float(sub['spec'].mean()), m500_median_1e14=float(np.median(sub['m500']) / 10),
                                           theta500_arcmin_median=float(np.median(sub['th']) * 60),
                                           sight_lines_x_lt1=int((x < 1).sum()), x_lt_0p5=int((x < 0.5).sum()), x_1_2=int(((x >= 1) & (x < 2)).sum()))
        print(lo, hi, out['z%.2f-%.2f' % (lo, hi)], flush=True)
    json.dump(out, open(os.path.join(HERE, 'count.json'), 'w'), indent=1)
