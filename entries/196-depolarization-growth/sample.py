"""Entry 196: the union of Entry 174 (10,449 quasar sight lines) matched by position to the NVSS RM catalogue (Taylor et al. 2009).

Builds the union exactly as entries/174-quaia-replication/explore_union.py does, then matches each sight line's SPICE-RACS
source position to the nearest NVSS RM-catalogue source.  'count' reads positions only from the NVSS file and prints how many
sight lines have a counterpart within 15, 20, 30 and 45 arcsec.
Data: data/nvss-rm-taylor2009/catalog.tsv (VizieR J/ApJ/702/1230/catalog, 3,832,460 bytes, fetched 7 December 2026;
      file sha256 43251bd5..., data rows only 3cd7f1e8...), plus the files Entry 174 reads (see its quaia_growth.py header).
Run from the repository root:  .venv/bin/python -I entries/196-depolarization-growth/sample.py count
"""
import os, sys, json
import numpy as np
from scipy.spatial import cKDTree
HERE = os.path.dirname(os.path.abspath(__file__)); ROOT = os.path.abspath(os.path.join(HERE, '..', '..'))
sys.path.insert(0, os.path.join(ROOT, 'entries', '174-quaia-replication'))
import quaia_growth as q
NVSS = os.path.join(ROOT, 'data', 'nvss-rm-taylor2009', 'catalog.tsv')


def union():
    rows, src, _ = q.load_spice()
    quaia, _ = q.load_quaia(); mq = q.load_milliquas(); desi = q.load_desi()
    tree = cKDTree(q.unit(src['ra'], src['dec']))
    used = np.zeros(len(src['rm']), bool)
    m_mq = q.match(mq, rows); used[m_mq['src']] = True
    m_de = q.match(desi, rows); used[m_de['src']] = True
    S, _ = q.build(q.match(quaia, rows), src, quaia, q.CFG['fg_radius'], q.CFG['min_neigh'], tree, exclude=used)
    isQ = mq['cls'] == 'Q'
    mq_Q = {k: v[isQ] for k, v in mq.items()}
    M, _ = q.build(q.match(mq_Q, rows), src, mq_Q, q.CFG['fg_radius'], q.CFG['min_neigh'], tree)
    Dd, _ = q.build(m_de, src, desi, q.CFG['fg_radius'], q.CFG['min_neigh'], tree)
    donly = ~np.isin(Dd['src'], M['src'])
    keys = ('z', 'd', 'e', 'b', 'l', 'src')
    U = {k: np.r_[M[k], Dd[k][donly], S[k]] for k in keys}
    U['sample'] = np.r_[np.zeros(len(M['z']), int), np.ones(int(donly.sum()), int), np.full(len(S['z']), 2)]
    return U, src, rows


def nvss_positions():
    ra, dec = [], []
    with open(NVSS, encoding='utf-8') as f:
        lines = [l.rstrip('\n') for l in f if l.strip() and not l.startswith('#')]
    H = [h.strip() for h in lines[0].split('\t')]
    ir, idd = H.index('RAJ2000'), H.index('DEJ2000')
    for l in lines[3:]:
        v = l.split('\t')
        h, m, s = (float(x) for x in v[ir].split()); d = v[idd].strip(); sg = -1 if d.startswith('-') else 1
        dd, dm, ds = (abs(float(x)) for x in d.replace('+', '').replace('-', '').split())
        ra.append(15 * (h + m / 60 + s / 3600)); dec.append(sg * (dd + dm / 60 + ds / 3600))
    return np.array(ra), np.array(dec)


if __name__ == '__main__':
    U, src, rows = union()
    nra, nde = nvss_positions()
    t = cKDTree(q.unit(nra, nde))
    d, j = t.query(q.unit(src['ra'][U['src']], src['dec'][U['src']]))
    sep = 2 * np.arcsin(d / 2) * 180 / np.pi * 3600
    out = dict(union=int(len(U['z'])), nvss=int(len(nra)), within={r: int((sep < r).sum()) for r in (15, 20, 30, 45)},
               dec_lt_49=int((src['dec'][U['src']] < 49).sum()), nvss_dec_min=float(nde.min()))
    print(json.dumps(out))
