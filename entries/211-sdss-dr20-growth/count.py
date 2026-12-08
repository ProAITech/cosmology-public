"""Entry 211, before any rule: how many SPICE-RACS sight lines do SDSS-V DR20 quasars add?  Positions and redshifts only.

No rotation measure is read: SPICE-RACS components are used for their positions, neighbour counts and source ids only.
Counts DR20 quasars (spAll, specprimary = 1, class QSO, zwarning = 0) within 10" of a usable SPICE-RACS component, after
leaving out every source that already carries a Milliquas v8 object (Entry 171), a DESI DR1 quasar (Entry 173) or a Quaia
quasar (Entry 174), with |b| >= 20 deg and at least 10 other sources within 3 deg, as Entry 174's sample.  Also the redshift
distribution of those new sight lines, and how DR20 redshifts compare with Milliquas on sources both have.

Data: data/sdss-dr20-qso/dr20_qso_dec_lt50.csv (see README.md: SDSS DR20 CasJobs/SkyServer query of spAll, 7 December 2026);
      SPICE-RACS DR2, Milliquas v8, DESI DR1 and Quaia as Entry 174 (entries/174-quaia-replication/quaia_growth.py).
Run from the repository root:  .venv/bin/python -I entries/211-sdss-dr20-growth/count.py
"""
import csv, json, os, sys
import numpy as np
from scipy.spatial import cKDTree
HERE = os.path.dirname(os.path.abspath(__file__)); ROOT = os.path.abspath(os.path.join(HERE, '..', '..'))
sys.path.insert(0, os.path.join(ROOT, 'entries', '174-quaia-replication'))
import quaia_growth as q174                              # noqa: E402
DR20 = os.path.join(ROOT, 'data', 'sdss-dr20-qso', 'dr20_qso_dec_lt50.csv')


def load_dr20():
    ra, dec, z, ze, mjd, prog = [], [], [], [], [], []
    with open(DR20, encoding='utf-8') as f:
        pass                                              # header is the first line
        for r in csv.DictReader(f):
            a = r['racat'] or r['fiber_ra']; d = r['deccat'] or r['fiber_dec']
            try:
                a, d, zz = float(a), float(d), float(r['z'])
            except ValueError:
                continue
            if not (np.isfinite(a) and np.isfinite(d) and zz > 0):
                continue
            ra.append(a); dec.append(d); z.append(zz); ze.append(float(r['z_err'] or 'nan')); mjd.append(int(r['mjd'])); prog.append(r['programname'])
    return dict(ra=np.array(ra), dec=np.array(dec), z=np.array(z), zerr=np.array(ze), mjd=np.array(mjd), prog=np.array(prog))


if __name__ == '__main__':
    rows, src, info = q174.load_spice()
    src = {k: v for k, v in src.items() if k != 'rm'}       # positions, errors and ids only from here on
    tree = cKDTree(q174.unit(src['ra'], src['dec']))
    nsrc = len(src['ra'])
    used = np.zeros(nsrc, bool)
    mq = q174.load_milliquas(); used[q174.match(mq, rows)['src']] = True; n_mq = int(used.sum())
    desi = q174.load_desi(); used[q174.match(desi, rows)['src']] = True; n_de = int(used.sum())
    quaia, _ = q174.load_quaia(); used[q174.match(quaia, rows)['src']] = True; n_qu = int(used.sum())
    dr = load_dr20()
    m = q174.match(dr, rows)
    idx, qi = m['src'], m['q']
    new = ~used[idx]
    lat = np.abs(src['b'][idx]) >= q174.CFG['bcut']
    v = q174.unit(src['ra'][idx], src['dec'][idx])
    nn = np.array([len(L) - 1 for L in tree.query_ball_point(v, q174.chord(q174.CFG['fg_radius']))])
    ok = new & lat & (nn >= q174.CFG['min_neigh'])
    zk = dr['z'][qi[ok]]
    # DR20 against Milliquas on sources both have (all latitudes)
    mM = q174.match(mq, rows); zm = dict(zip(mM['src'].tolist(), mq['z'][mM['q']].tolist()))
    both = np.array([s in zm for s in idx.tolist()])
    dz = (dr['z'][qi[both]] - np.array([zm[s] for s in idx[both].tolist()])) / (1 + dr['z'][qi[both]])
    out = dict(dr20_quasars=int(len(dr['z'])), dr20_within_10arcsec_sources=int(len(idx)),
               sources_used_before=dict(milliquas=n_mq, plus_desi=n_de, plus_quaia=n_qu),
               on_unused_sources=int(new.sum()), new_and_latitude=int((new & lat).sum()), new_sight_lines=int(ok.sum()),
               new_after_jun2023=int((ok & (dr['mjd'][qi] >= 60126)).sum()),
               new_dec_below_minus10=int((ok & (src['dec'][idx] < -10)).sum()),
               new_z_quantiles=[float(x) for x in np.quantile(zk, [0.1, 0.25, 0.5, 0.75, 0.9])] if ok.any() else None,
               new_by_program={p: int(c) for p, c in zip(*np.unique(dr['prog'][qi[ok]], return_counts=True))},
               new_e_median=float(np.median(src['e'][idx[ok]])) if ok.any() else None,
               dr20_vs_milliquas=dict(n=int(both.sum()), share_dz_lt_0p01=float((np.abs(dz) < 0.01).mean()),
                                      share_dz_gt_0p1=float((np.abs(dz) > 0.1).mean())),
               expected_t_if_union_rate=float(3.54 * np.sqrt(ok.sum() / 10449)))
    print(json.dumps(out, indent=1))
    json.dump(out, open(os.path.join(HERE, 'count.json'), 'w'), indent=1)
