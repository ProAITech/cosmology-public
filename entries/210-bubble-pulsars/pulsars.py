"""Entry 210, before any rule: pulsars with rotation measures in Entry 197's region, positions and distances only.
Reads data/atnf-psrcat/psrcat_tar/psrcat.db (ATNF Pulsar Catalogue v2.9.0; see Entry 198's log note).  Counts pulsars with an
RM at |l| < 60, 15 <= |b| < 60 (and in the inner |l| < 25), their distances (DIST_A if measured, else DIST_DM, YMW16), and
how many SPICE-RACS sources lie within 1.5 deg of each (positions only; no rotation measure is read here).
Run from the repository root:  .venv/bin/python -I entries/210-bubble-pulsars/pulsars.py
"""
import json, os, sys
import numpy as np
from scipy.spatial import cKDTree
HERE = os.path.dirname(os.path.abspath(__file__)); ROOT = os.path.abspath(os.path.join(HERE, '..', '..'))
DB = os.path.join(ROOT, 'data', 'atnf-psrcat', 'psrcat_tar', 'psrcat.db')
MG = np.array([[-0.0548755604, -0.8734370902, -0.4838350155], [0.4941094279, -0.4448296300, 0.7469822445], [-0.8676661490, -0.1980763734, 0.4559837762]])


def sexa(s, hours):
    sg = -1 if s.strip().startswith('-') else 1
    p = [float(x) for x in s.replace('+', '').replace('-', '').split(':')] + [0, 0]
    v = p[0] + p[1] / 60 + p[2] / 3600
    return sg * v * (15 if hours else 1)


def read():
    P, cur = [], {}
    for line in open(DB, encoding='utf-8', errors='replace'):
        if line.startswith('@'):
            if cur: P.append(cur)
            cur = {}; continue
        if line.startswith('#') or not line.strip():
            continue
        f = line.split()
        if f[0] in ('PSRJ', 'RAJ', 'DECJ', 'RM', 'DIST_DM', 'DIST_A', 'DM', 'ASSOC', 'TYPE') and f[0] not in cur:
            cur[f[0]] = f[1]
            if f[0] == 'RM' and len(f) > 2:
                cur['RM_ERR_DIGITS'] = f[2]
    if cur: P.append(cur)
    return P


def gal(ra, dec):
    r, d = np.radians(ra), np.radians(dec)
    v = np.stack([np.cos(d) * np.cos(r), np.cos(d) * np.sin(r), np.sin(d)], -1) @ MG.T
    return np.degrees(np.arctan2(v[:, 1], v[:, 0])) % 360, np.degrees(np.arcsin(np.clip(v[:, 2], -1, 1)))


if __name__ == '__main__':
    P = read()
    rows = []
    for p in P:
        if 'RM' not in p or 'RAJ' not in p or 'DECJ' not in p:
            continue
        try:
            ra, dec = sexa(p['RAJ'], True), sexa(p['DECJ'], False)
            d = float(p['DIST_A']) if 'DIST_A' in p and p['DIST_A'] != '*' else (float(p['DIST_DM']) if 'DIST_DM' in p and p['DIST_DM'] != '*' else np.nan)
        except ValueError:
            continue
        rows.append((ra, dec, d, 'GC(' in p.get('ASSOC', '') or 'GC:' in p.get('ASSOC', '')))
    A = np.array([r[:3] for r in rows]); gc = np.array([r[3] for r in rows])
    l, b = gal(A[:, 0], A[:, 1]); lc = (l + 180) % 360 - 180; d = A[:, 2]
    reg = (np.abs(lc) < 60) & (np.abs(b) >= 15) & (np.abs(b) < 60)
    inner = reg & (np.abs(lc) < 25)
    sys.path.insert(0, os.path.join(ROOT, 'entries', '197-bubble-current'))
    import bubble_current as bc
    src = bc.sources()
    v = lambda ll, bb: np.stack([np.cos(np.radians(bb)) * np.cos(np.radians(ll)), np.cos(np.radians(bb)) * np.sin(np.radians(ll)), np.sin(np.radians(bb))], -1)
    tree = cKDTree(v(src['l'] % 360, src['b']))
    nn = np.array([len(L) for L in tree.query_ball_point(v(l[reg], b[reg]), 2 * np.sin(np.radians(1.5) / 2))])
    out = dict(pulsars_with_rm=int(len(rows)), in_region=int(reg.sum()), in_inner=int(inner.sum()), in_globular_clusters_region=int((reg & gc).sum()),
               distance_quantiles_region_kpc=[float(q) for q in np.nanquantile(d[reg], [0.1, 0.25, 0.5, 0.75, 0.9])],
               distance_over_2kpc_region=int((reg & (d > 2)).sum()), distance_over_4kpc_region=int((reg & (d > 4)).sum()),
               spice_within_1p5deg_median=float(np.median(nn)), with_10_or_more=int((nn >= 10).sum()))
    print(json.dumps(out, indent=1))
    json.dump(out, open(os.path.join(HERE, 'pulsars.json'), 'w'), indent=1)
