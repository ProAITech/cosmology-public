"""Power note (7 December 2026; positions only, no rotation measure is read, no rule frozen): could the POSSUM pilot rotation
measures replicate the Faraday growth with redshift (Entries 171-174) on new sight lines?  How many POSSUM sources match quasars
with redshifts (Milliquas v8, Quaia, DESI DR1) within 10", and how many are new sight lines (no SPICE-RACS DR2 component within
10")?  Repeated measurements of one source (fields overlap) are merged within 3".
Data: data/possum-anderson2024/table.tsv, Anderson et al. (2024, MNRAS 533, 4068), VizieR J/MNRAS/533/4068/table, fetched
      7 December 2026 from https://vizier.cfa.harvard.edu/viz-bin/asu-tsv?-source=J/MNRAS/533/4068/table&-out.all&-out.max=unlimited
      (8,971,923 bytes, sha256 a96342767235a59a7966ecdc71fade54b2884c50514cea457fa6f0f07edb679b; 22,817 rows, 35 fields);
      quasar catalogues and SPICE-RACS as entries/174-quaia-replication/quaia_growth.py.
Result: 20,538 sources, 3,863 also in SPICE-RACS; 790 with a redshift, 508 new sight lines (median z 1.24; 200 above z 1.5).
  Entry 174's 3,749 new sight lines gave t = +1.87, so 508 would give about +0.7: no test was frozen.
Run from the repository root:  .venv/bin/python -I code/possum_growth_power.py   (writes code/possum_growth_power.json)
"""
import json, os, sys
import numpy as np
from scipy.spatial import cKDTree
HERE = os.path.dirname(os.path.abspath(__file__)); ROOT = os.path.abspath(os.path.join(HERE, '..'))
sys.path.insert(0, os.path.join(ROOT, 'entries', '174-quaia-replication'))
import quaia_growth as q                                  # noqa: E402
TAB = os.path.join(ROOT, 'data', 'possum-anderson2024', 'table.tsv')


def positions():
    lines = [l.rstrip('\n') for l in open(TAB, encoding='utf-8') if l.strip() and not l.startswith('#')]
    H = [h.strip() for h in lines[0].split('\t')]
    ia, idd, isb = H.index('RAJ2000'), H.index('DEJ2000'), H.index('SBID')
    ra = np.array([float(l.split('\t')[ia]) for l in lines[3:]]); dec = np.array([float(l.split('\t')[idd]) for l in lines[3:]])
    sb = np.array([int(l.split('\t')[isb]) for l in lines[3:]])
    return ra, dec, sb


def merge(ra, dec, r_arcsec=3.0):
    v = q.unit(ra, dec); tr = cKDTree(v)
    pairs = tr.query_pairs(q.chord(r_arcsec / 3600.0), output_type='ndarray')
    parent = np.arange(len(ra))
    def find(i):
        while parent[i] != i:
            parent[i] = parent[parent[i]]; i = parent[i]
        return i
    for a, b in pairs:
        ra_, rb = find(a), find(b)
        if ra_ != rb: parent[rb] = ra_
    root = np.array([find(i) for i in range(len(ra))])
    u, inv = np.unique(root, return_inverse=True)
    return inv, len(u)


if __name__ == '__main__':
    ra, dec, sb = positions()
    inv, nsrc = merge(ra, dec)
    sra = np.bincount(inv, weights=ra) / np.bincount(inv); sdec = np.bincount(inv, weights=dec) / np.bincount(inv)
    out = dict(rows=int(len(ra)), fields=int(len(np.unique(sb))), sources=int(nsrc))
    l, b = q.galactic(sra, sdec)
    out['b_abs_ge_20'] = int((np.abs(b) >= 20).sum())
    rows, src, _ = q.load_spice()
    tr_sp = cKDTree(q.unit(rows['row_ra'], rows['row_dec']))
    d, _ = tr_sp.query(q.unit(sra, sdec), k=1, distance_upper_bound=q.chord(10 / 3600))
    in_spice = np.isfinite(d)
    out['in_spice_racs_within_10arcsec'] = int(in_spice.sum())
    tr = cKDTree(q.unit(sra, sdec))
    cats = dict(milliquas=q.load_milliquas(), quaia=q.load_quaia()[0], desi=q.load_desi())
    anyz = np.full(nsrc, np.nan)
    for name, Q in cats.items():
        dd, j = tr.query(q.unit(Q['ra'], Q['dec']), k=1, distance_upper_bound=q.chord(10 / 3600))
        hit = np.isfinite(dd)
        srcs = np.unique(j[hit])
        out['match_' + name] = int(len(srcs))
        z = np.full(nsrc, np.nan); z[j[hit]] = Q['z'][hit]
        anyz = np.where(np.isfinite(anyz), anyz, z)
    has = np.isfinite(anyz)
    new = has & ~in_spice & (np.abs(b) >= 20)
    out.update(with_redshift=int(has.sum()), new_sight_lines_b20=int(new.sum()),
               new_z_median=float(np.median(anyz[new])), new_z_gt_1p5=int((anyz[new] > 1.5).sum()),
               new_z_lt_0p7=int((anyz[new] < 0.7).sum()), dec_range=[float(sdec.min()), float(sdec.max())])
    json.dump(out, open(os.path.join(HERE, 'possum_growth_power.json'), 'w'), indent=1)
    print(json.dumps(out))
