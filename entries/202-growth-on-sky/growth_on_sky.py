"""Workbench Entry 202: is the Faraday growth on the sky? SPICE-RACS against POSSUM on the same sources.

The rotation-measure scatter of quasars at 0.9 GHz grows with redshift on SPICE-RACS DR2 (Entries 171-174; 60.6 rad^2/m^4 of
variance per unit log10(1+z) on the union of 10,449 sight lines, Entry 196).  Every test so far used the one catalogue.  If the
growth were made by the SPICE-RACS catalogue itself (its calibration, RM synthesis, component fitting or merging, acting
differently on the sources that high-redshift quasars happen to be), an independent measurement of the same sources would not
share it.  POSSUM's public pilot catalogue (Anderson et al. 2024) measures some of the same sources in the same band, at about
twenty times the depth, with its own observations and pipeline.  For a source in both, the Galactic foreground and anything else
on the sky cancels in D = RM(SPICE-RACS) - RM(POSSUM); what is left is the two measurements' errors and their systematics.
On the sky:  D's scatter does not change with redshift.  A SPICE-RACS artefact:  D's scatter grows as the union's does.

Sample: the union's sight lines (Entry 196's sample.py) with a POSSUM source within 10" of any of the source's SPICE-RACS
components; POSSUM rows merged within 3" (fields overlap) by inverse-variance weighted mean of peakRM.  D = the union source's
merged SPICE-RACS RM minus the matched POSSUM RM; e_D^2 = e_S^2 + e_P^2.
Statistic: s_V(D), Entry 188's variance slope (8 equal-count z bins; V = (1.4826 MAD)^2 - <e_D^2>; OLS on mean log10(1+z)).
Null: 1,000 shuffles of z within e_D terciles.  Artefact share a = (s_V(D) - null mean) / 60.6; one-sided 95% bounds with 1.645 sd.
Decision: a_up95 < 0.5, on the sky (at most half an artefact); a_lo95 > 0.5, mostly a SPICE-RACS effect; otherwise unresolved.
Reported: the same statistic on these sources' SPICE-RACS residuals and on POSSUM's foreground-corrected RMs; D with 4 bins.
Data: data/possum-anderson2024/table.tsv (see code/possum_growth_power.py for source, size and checksum); the union as
      entries/196-depolarization-growth/sample.py.
Run from the repository root:
  .venv/bin/python -I entries/202-growth-on-sky/growth_on_sky.py synthetic   # no POSSUM RM or error is read
  .venv/bin/python -I entries/202-growth-on-sky/growth_on_sky.py run
"""
import json, os, sys, time
import numpy as np
from scipy.spatial import cKDTree
HERE = os.path.dirname(os.path.abspath(__file__)); ROOT = os.path.abspath(os.path.join(HERE, '..', '..'))
sys.path.insert(0, os.path.join(ROOT, 'entries', '196-depolarization-growth')); sys.path.insert(0, os.path.join(ROOT, 'code'))
import sample as smp                                   # noqa: E402
import depol_growth as dg                              # noqa: E402
import possum_growth_power as pg                       # noqa: E402
q = smp.q
CFG = dict(nbins=8, nshuf=1000, seed=20261202, G=60.6, match_arcsec=10.0, merge_arcsec=3.0, share_cut=0.5, min_n=150,
           syn_eP=1.1, syn_extra=2.4, nsyn=20, nsyn_shuf=200)


def possum_rm():
    """Merged POSSUM sources: position, weighted peakRM, its error, and foreground-corrected peakRMc (weighted)."""
    lines = [l.rstrip('\n') for l in open(pg.TAB, encoding='utf-8') if l.strip() and not l.startswith('#')]
    H = [h.strip() for h in lines[0].split('\t')]
    col = lambda name, f=float: np.array([f(l.split('\t')[H.index(name)]) for l in lines[3:]])
    ra, dec = col('RAJ2000'), col('DEJ2000')
    rm, erm, rmc = col('peakRM'), col('e_peakRM'), col('peakRMc')
    inv, n = pg.merge(ra, dec, CFG['merge_arcsec'])
    w = 1 / erm ** 2; sw = np.bincount(inv, weights=w)
    return dict(ra=np.bincount(inv, weights=ra) / np.bincount(inv), dec=np.bincount(inv, weights=dec) / np.bincount(inv),
                rm=np.bincount(inv, weights=w * rm) / sw, e=1 / np.sqrt(sw), rmc=np.bincount(inv, weights=w * rmc) / sw)


def possum_positions():
    ra, dec, _ = pg.positions()
    inv, n = pg.merge(ra, dec, CFG['merge_arcsec'])
    return dict(ra=np.bincount(inv, weights=ra) / np.bincount(inv), dec=np.bincount(inv, weights=dec) / np.bincount(inv))


def common(U, src, rows, P):
    """For each union sight line, the POSSUM source nearest to any of its components within 10" (or -1)."""
    tr = cKDTree(q.unit(P['ra'], P['dec']))
    d, j = tr.query(q.unit(rows['row_ra'], rows['row_dec']), k=1, distance_upper_bound=q.chord(CFG['match_arcsec'] / 3600))
    best_d = np.full(len(src['rm']), np.inf); best_j = np.full(len(src['rm']), -1)
    for r in np.nonzero(np.isfinite(d))[0]:
        s = rows['row_src'][r]
        if d[r] < best_d[s]:
            best_d[s], best_j[s] = d[r], j[r]
    pj = best_j[U['src']]
    return pj, best_d[U['src']]


def shuffle_test(z, D, e, nshuf, rng, G):
    nb = CFG['nbins']
    s0 = dg.vslope(z, D, e, nb)
    et = np.searchsorted(np.quantile(e, [1 / 3, 2 / 3]), e, side='right')
    null = np.empty(nshuf)
    for k in range(nshuf):
        zz = z.copy()
        for c in range(3):
            m = np.nonzero(et == c)[0]; zz[m] = z[m][rng.permutation(len(m))]
        null[k] = dg.vslope(zz, D, e, nb)
    mu, sd = float(null.mean()), float(null.std())
    a = (s0 - mu) / G
    return dict(n=int(len(z)), s_V=float(s0), null_mean=mu, null_sd=sd, t=float((s0 - mu) / sd), a=float(a),
                a_lo95=float(a - 1.645 * sd / G), a_up95=float(a + 1.645 * sd / G))


def decide(T):
    if T['n'] < CFG['min_n']:
        return 'not tested'
    if T['a_up95'] < CFG['share_cut']:
        return 'the growth is on the sky: at most half of it can be a SPICE-RACS artefact'
    if T['a_lo95'] > CFG['share_cut']:
        return 'the growth is mostly a SPICE-RACS catalogue effect'
    return 'unresolved'


def main(mode):
    t0 = time.time()
    rng = np.random.default_rng(CFG['seed'])
    U, src, rows = smp.union()
    P = possum_positions() if mode == 'synthetic' else possum_rm()
    pj, pd = common(U, src, rows, P)
    m = pj >= 0
    z = U['z'][m]; eS = src['e'][U['src'][m]]
    out = dict(config=CFG, n_union=int(len(m)), n_common=int(m.sum()), z_median=float(np.median(z)),
               sep_arcsec_median=float(np.median(2 * np.arcsin(pd[m] / 2) * 180 / np.pi * 3600)),
               samples=np.bincount(U['sample'][m], minlength=3).tolist())
    if mode == 'synthetic':
        # D = noise from e_S, an assumed POSSUM error (1.1, the catalogue's median) and extra scatter (2.4, the repeat scatter
        # Entry 61 found between overlapping POSSUM fields), plus a share a of the union's growth as a SPICE-RACS artefact.
        cases = {}
        xz = np.log10(1 + z); x0 = xz.min()
        for a in (0.0, 0.5, 1.0):
            runs = []
            for _ in range(CFG['nsyn']):
                e = np.sqrt(eS ** 2 + CFG['syn_eP'] ** 2)
                base = np.sqrt(e ** 2 + CFG['syn_extra'] ** 2)
                t = rng.standard_t(4, len(z)); t = t / (1.4826 * np.median(np.abs(t)))
                D = t * np.sqrt(base ** 2 + a * CFG['G'] * (xz - x0))
                T = shuffle_test(z, D, e, CFG['nsyn_shuf'], rng, CFG['G'])
                runs.append(dict(a=T['a'], a_lo95=T['a_lo95'], a_up95=T['a_up95'], t=T['t'], null_sd=T['null_sd'], decision=decide(T)))
            cases['a=%.1f' % a] = runs
            from collections import Counter
            print(a, dict(Counter(r['decision'] for r in runs)), 'a_est', [round(r['a'], 2) for r in runs][:10], flush=True)
        out['synthetic'] = cases
    else:
        pjm = pj[m]
        D = src['rm'][U['src'][m]] - P['rm'][pjm]
        e = np.sqrt(eS ** 2 + P['e'][pjm] ** 2)
        T = shuffle_test(z, D, e, CFG['nshuf'], rng, CFG['G'])
        out['primary'] = T; out['decision'] = decide(T)
        nb = CFG['nbins']; o = np.argsort(z); groups = np.array_split(o, nb)
        out['D_by_zbin'] = [dict(z=float(np.median(z[g])), median=float(np.median(D[g])), sigma_mad=float(1.4826 * np.median(np.abs(D[g] - np.median(D[g])))),
                                 e_rms=float(np.sqrt(np.mean(e[g] ** 2)))) for g in groups]
        rep = {}
        # the same sight lines' SPICE-RACS residuals (the union's d) and POSSUM's foreground-corrected RMs
        rep['spice_residual_same_sources'] = shuffle_test(z, U['d'][m], eS, 300, rng, CFG['G'])
        rep['possum_rmc_same_sources'] = shuffle_test(z, P['rmc'][pjm], P['e'][pjm], 300, rng, CFG['G'])
        nb0 = CFG['nbins']; CFG['nbins'] = 4
        rep['D_four_bins'] = shuffle_test(z, D, e, 300, rng, CFG['G'])
        CFG['nbins'] = nb0
        out['reported'] = rep
    out['seconds'] = round(time.time() - t0)
    json.dump(out, open(os.path.join(HERE, {'synthetic': 'synthetic.json', 'run': 'results.json'}[mode]), 'w'), indent=1, default=float)
    print(json.dumps({k: v for k, v in out.items() if k != 'synthetic'}, default=float)[:2500])


if __name__ == '__main__':
    main(sys.argv[1] if len(sys.argv) > 1 else 'synthetic')
