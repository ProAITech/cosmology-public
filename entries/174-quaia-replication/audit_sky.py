# -*- coding: utf-8 -*-
"""The Faraday growth on the union (Entries 171-174, 10,449 sight lines), a check on data already seen (7 December 2026).
The growth tests shuffle redshifts within RM-error cells only, so position is free.  The union mixes catalogues with different
footprints and redshift ranges (Milliquas, DESI north of about Dec -20, Quaia), and Entry 190 found extra scatter in northern
SPICE-RACS sources.  If higher-redshift quasars sit where the foreground residual is rougher, part of the slope is sky.
  1. median z by declination band and by catalogue;
  2. Entry 188's variance slope s_V (8 equal-count z bins) against shuffles of z (a) within RM-error terciles, as before,
     (b) within error tercile x declination band (< -30, -30 to 0, 0 to +20, >= +20) x |b| band (20-35, 35-50, >= 50) cells,
     (c) as (b) and within catalogue;
  3. faint stand-ins: each quasar's z given to the nearest other SPICE-RACS source with no quasar redshift (within 1 deg); a slope
     there is the sky's part.
Run from the repository root:  .venv/bin/python -I entries/174-quaia-replication/audit_sky.py
"""
import json, os, sys
import numpy as np
from scipy.spatial import cKDTree
HERE = os.path.dirname(os.path.abspath(__file__)); ROOT = os.path.abspath(os.path.join(HERE, '..', '..'))
sys.path.insert(0, os.path.join(ROOT, 'entries', '196-depolarization-growth'))
import sample as SM          # noqa: E402
import depol_growth as DG    # noqa: E402
q = SM.q


def band(v, edges):
    return np.searchsorted(edges, v, side='right')


def shuffle_test(z, d, e, cells, rng, nshuf=1000, nbins=8):
    s0 = DG.vslope(z, d, e, nbins)
    groups = [np.nonzero(cells == g)[0] for g in np.unique(cells)]
    null = np.empty(nshuf)
    for s in range(nshuf):
        zz = z.copy()
        for g in groups:
            zz[g] = z[g][rng.permutation(len(g))]
        null[s] = DG.vslope(zz, d, e, nbins)
    mu, sd = float(null.mean()), float(null.std(ddof=1))
    return dict(s_V=s0, null_mean=mu, null_sd=sd, excess=s0 - mu, t=(s0 - mu) / sd, n=int(len(z)))


def main():
    rng = np.random.default_rng(1741)
    U, src, rows = SM.union()
    dec = src['dec'][U['src']]; z, d, e, b = U['z'], U['d'], U['e'], U['b']
    out = dict(n=int(len(z)))
    db = band(dec, [-30, 0, 20]); bb = band(np.abs(b), [35, 50])
    et = np.searchsorted(np.quantile(e, [1 / 3, 2 / 3]), e, side='right')
    out['median_z_by_dec_band'] = [dict(n=int((db == k).sum()), z=float(np.median(z[db == k])), e=float(np.median(e[db == k])),
                                        V=float((1.4826 * np.median(np.abs(d[db == k] - np.median(d[db == k])))) ** 2 - np.mean(e[db == k] ** 2)))
                                   for k in range(4)]
    out['median_z_by_sample'] = [dict(n=int((U['sample'] == k).sum()), z=float(np.median(z[U['sample'] == k])),
                                      dec=float(np.median(dec[U['sample'] == k]))) for k in range(3)]
    out['a_error_cells'] = shuffle_test(z, d, e, et, rng)
    out['b_error_dec_lat_cells'] = shuffle_test(z, d, e, et * 12 + db * 3 + bb, rng)
    out['c_plus_catalogue'] = shuffle_test(z, d, e, (et * 12 + db * 3 + bb) * 3 + U['sample'], rng)
    # within each declination band, the slope against shuffles within error cells
    out['by_dec_band'] = [shuffle_test(z[db == k], d[db == k], e[db == k], et[db == k], rng, 300) for k in range(4)]
    # stand-ins: the nearest high-latitude SPICE-RACS source not in the union (within 1 deg), with its own 3-deg-median dRM and error,
    # carrying the quasar's z; a slope there is the sky's (and the catalogue's) part, not the quasars'
    cand = np.nonzero((np.abs(src['b']) >= 20) & ~np.isin(np.arange(len(src['rm'])), U['src']))[0]
    tree = cKDTree(q.unit(src['ra'], src['dec']))
    med, nn = q.foreground(src, cand, q.CFG['fg_radius'], q.CFG['min_neigh'], tree)
    ok = np.isfinite(med); cand, med = cand[ok], med[ok]
    tc = cKDTree(q.unit(src['ra'][cand], src['dec'][cand]))
    dd, jj = tc.query(q.unit(src['ra'][U['src']], src['dec'][U['src']]), k=1)
    near = np.degrees(2 * np.arcsin(np.clip(dd / 2, 0, 1))) < 1.0
    js = cand[jj[near]]
    ds, es = src['rm'][js] - med[jj[near]], src['e'][js]
    ets = np.searchsorted(np.quantile(es, [1 / 3, 2 / 3]), es, side='right')
    out['standins'] = shuffle_test(z[near], ds, es, ets, rng)
    out['standins']['median_sep_deg'] = float(np.median(np.degrees(2 * np.arcsin(np.clip(dd[near] / 2, 0, 1)))))
    json.dump(out, open(os.path.join(HERE, 'audit_sky.json'), 'w'), indent=1)
    print(json.dumps(out, indent=1))


if __name__ == '__main__':
    main()
