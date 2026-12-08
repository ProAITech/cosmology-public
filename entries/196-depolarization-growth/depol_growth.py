"""Workbench Entry 196: does the growth of Faraday rotation with redshift sit in sources that are depolarized?

The rotation-measure scatter of quasars at 0.9 GHz grows with redshift (Entries 171-174: on the union of 10,449 sight lines,
62.8 rad^2/m^4 of variance per unit log10(1+z), Entry 188).  Its cause is open; Entry 188 left rotation near the sources or
small dense screens.  A screen that varies across a source on scales smaller than the beam (clouds, turbulent gas near the
source) both scatters the mean RM between sources and depolarizes each source: across the 0.8-1.1 GHz band (lambda^4 from
0.006 to 0.020 m^4) and between 1.4 and 0.9 GHz.  A screen coherent across each source (a smooth intervening or near-source
field) changes the RM without depolarizing.  Entry 177 found the growth absent from RM differences between components 30"
or more apart, which favours coherent screens; this asks the depolarization directly.

Primary: SPICE-RACS sigma_add (additional Q/U scatter beyond a Faraday-thin model, within the band) of each source's most
strongly polarized component.  Reported: the 1.4/0.9 GHz depolarization ratio DP = fracpol(0.9 GHz) / m(1.4 GHz) for the
sight lines with an NVSS RM-catalogue counterpart within 20".

Data: as entries/196-depolarization-growth/sample.py (the union of Entry 174; Entry 171's row cache and its extra.npz
      columns, which are row-aligned with it), and data/nvss-rm-taylor2009/catalog.tsv (VizieR J/ApJ/702/1230/catalog,
      3,832,460 bytes, fetched 7 December 2026; data rows sha256 3cd7f1e8...).
Run from the repository root:
  .venv/bin/python -I entries/196-depolarization-growth/depol_growth.py synthetic   # synthetic RMs; no real RM is read
  .venv/bin/python -I entries/196-depolarization-growth/depol_growth.py run         # the frozen test
"""
import json, os, sys, time
import numpy as np
from scipy.spatial import cKDTree
HERE = os.path.dirname(os.path.abspath(__file__)); ROOT = os.path.abspath(os.path.join(HERE, '..', '..'))
sys.path.insert(0, HERE)
import sample as smp                                   # noqa: E402
q = smp.q
EXTRA = os.path.join(ROOT, 'entries', '171-spice-faraday-redshift', 'work', 'extra.npz')
CFG = dict(nbins=8, nshuf=1000, seed=20261196, G=62.8, G_err=20.6, nvss_arcsec=20.0, share_cut=0.5, min_n=200)


def per_source_extras(src, rows_src):
    """For each source: sigma_add and fracpol of its row with the largest polint; total Stokes I and polint summed."""
    X = np.load(EXTRA)
    pol = np.nan_to_num(X['polint'], nan=-1.0)
    order = np.lexsort((-pol, rows_src))                 # rows grouped by source, brightest polarized first
    firstrow = np.full(rows_src.max() + 1, -1)
    s_sorted = rows_src[order]
    firstrow[s_sorted[::-1]] = order[::-1]
    sa = X['sigma_add'][firstrow]; fp = X['fracpol'][firstrow]
    I = np.bincount(rows_src, weights=np.nan_to_num(X['total_I_flux']))
    P = np.bincount(rows_src, weights=np.nan_to_num(X['polint']))
    return dict(sigma_add=sa, fracpol=fp, I_sum=I, P_sum=P)


def nvss_table():
    out = {k: [] for k in ('ra', 'dec', 'm', 'e_m', 'Si')}
    with open(smp.NVSS, encoding='utf-8') as f:
        lines = [l.rstrip('\n') for l in f if l.strip() and not l.startswith('#')]
    H = [h.strip() for h in lines[0].split('\t')]
    ix = {k: H.index(k) for k in ('RAJ2000', 'DEJ2000', 'm', 'e_m', 'Si')}
    for l in lines[3:]:
        v = l.split('\t')
        h, mi, s = (float(x) for x in v[ix['RAJ2000']].split()); d = v[ix['DEJ2000']].strip(); sg = -1 if d.startswith('-') else 1
        dd, dm, ds = (abs(float(x)) for x in d.replace('+', '').replace('-', '').split())
        out['ra'].append(15 * (h + mi / 60 + s / 3600)); out['dec'].append(sg * (dd + dm / 60 + ds / 3600))
        for k in ('m', 'e_m', 'Si'):
            out[k].append(float(v[ix[k]]) if v[ix[k]].strip() else np.nan)
    return {k: np.array(v) for k, v in out.items()}


def vslope(z, d, e, nbins):
    """Entry 188's variance slope: equal-count z bins, V = (1.4826 MAD d)^2 - mean e^2, OLS slope of V on mean log10(1+z)."""
    o = np.argsort(z); groups = np.array_split(o, nbins)
    x = np.array([np.mean(np.log10(1 + z[g])) for g in groups])
    V = np.array([(1.4826 * np.median(np.abs(d[g] - np.median(d[g])))) ** 2 - np.mean(e[g] ** 2) for g in groups])
    A = np.vstack([x, np.ones_like(x)]).T
    return float(np.linalg.lstsq(A, V, rcond=None)[0][0])


def cells_of(z, e, nbins):
    zb = np.searchsorted(np.quantile(z, np.linspace(0, 1, nbins + 1)[1:-1]), z, side='right')
    et = np.searchsorted(np.quantile(e, [1 / 3, 2 / 3]), e, side='right')
    return zb * 3 + et


def split_high(x, cells, rng=None):
    """Within each cell, True for the upper half by x (ties broken at random); with rng, a random half instead."""
    hi = np.zeros(len(x), bool)
    for c in np.unique(cells):
        g = np.nonzero(cells == c)[0]
        if rng is None:
            r = np.argsort(np.argsort(x[g] + 1e-12 * np.random.default_rng(int(c)).random(len(g))))
        else:
            r = np.argsort(rng.permutation(len(g)))
        hi[g[r >= len(g) / 2]] = True
    return hi


def delta_test(z, d, e, x, nbins, nshuf, rng):
    ok = np.isfinite(x)
    z, d, e, x = z[ok], d[ok], e[ok], x[ok]
    cells = cells_of(z, e, nbins)
    hi = split_high(x, cells)
    D = vslope(z[hi], d[hi], e[hi], nbins) - vslope(z[~hi], d[~hi], e[~hi], nbins)
    null = np.empty(nshuf)
    for s in range(nshuf):
        h = split_high(x, cells, rng)
        null[s] = vslope(z[h], d[h], e[h], nbins) - vslope(z[~h], d[~h], e[~h], nbins)
    mu, sd = float(null.mean()), float(null.std())
    eps = (D - mu) / (2 * CFG['G'])
    return dict(n=int(ok.sum()), delta=float(D), null_mean=mu, null_sd=sd, t=(D - mu) / sd, eps=float(eps),
                eps_up95=float((D - mu + 1.645 * sd) / (2 * CFG['G'])), eps_lo95=float((D - mu - 1.645 * sd) / (2 * CFG['G'])),
                s_V_all=vslope(z, d, e, nbins), s_V_high=vslope(z[hi], d[hi], e[hi], nbins), s_V_low=vslope(z[~hi], d[~hi], e[~hi], nbins),
                x_median_by_zbin=[float(np.median(x[cells // 3 == b])) for b in range(nbins)])


def decide(T):
    if T['n'] < CFG['min_n']:
        return 'not tested'
    if T['t'] >= 3:
        return 'the growth sits in depolarized sources'
    if T['t'] <= -3:
        return 'the growth sits in sources that are not depolarized'
    if abs(T['t']) < 2 and T['eps_up95'] < CFG['share_cut']:
        return 'not concentrated in depolarized sources'
    return 'unresolved'


def synthetic_d(z, e, x, rng, mode, G):
    """Student-t scatter (4 dof, 1.4826 MAD = 7.8 rad/m^2, about the union's low-z sigma) plus noise e, plus growth G per unit
    log10(1+z) in variance: on every source ('uniform'), on the upper half by x within z bins only ('in_high'), or none."""
    t = rng.standard_t(4, size=len(z)); t = t / (1.4826 * np.median(np.abs(t))) * 7.8
    xz = np.log10(1 + z); x0 = xz.min()
    extra = np.zeros(len(z))
    if mode == 'uniform':
        extra = G * (xz - x0)
    elif mode == 'in_high':
        cells = cells_of(z, e, CFG['nbins'])
        hi = split_high(np.where(np.isfinite(x), x, -1), cells)
        extra = np.where(hi, 2 * G * (xz - x0), 0.0)
    return t * np.sqrt(1 + extra / 7.8 ** 2) + e * rng.standard_normal(len(z))


def main(mode):
    t0 = time.time()
    rng = np.random.default_rng(CFG['seed'])
    U, src, rows = smp.union()
    ex = per_source_extras(src, rows['row_src'])
    s = U['src']
    sa = ex['sigma_add'][s]
    # NVSS counterpart and DP
    N = nvss_table()
    tr = cKDTree(q.unit(N['ra'], N['dec']))
    dd, j = tr.query(q.unit(src['ra'][s], src['dec'][s]))
    sep = 2 * np.arcsin(dd / 2) * 180 / np.pi * 3600
    has = sep < CFG['nvss_arcsec']
    out = dict(config=CFG, n_union=int(len(s)), n_nvss=int(has.sum()), n_sigma_add_finite=int(np.isfinite(sa).sum()))
    if mode == 'synthetic':
        cases = {}
        for label in ('none', 'uniform', 'in_high'):
            runs = []
            for k in range(3):
                d = synthetic_d(U['z'], U['e'], sa, rng, label, CFG['G'])
                T = delta_test(U['z'], d, U['e'], sa, CFG['nbins'], 200, rng)
                runs.append(dict(delta=T['delta'], null_sd=T['null_sd'], t=T['t'], eps=T['eps'], eps_up95=T['eps_up95'],
                                 s_V_all=T['s_V_all'], decision=decide(T)))
            cases[label] = runs
        out['synthetic'] = cases
        out['nvss_power_note'] = 'DP is not read in this mode'
    elif mode == 'run':
        out['primary_sigma_add'] = delta_test(U['z'], U['d'], U['e'], sa, CFG['nbins'], CFG['nshuf'], rng)
        out['decision'] = decide(out['primary_sigma_add'])
        fp = ex['fracpol'][s]
        lnDP = np.full(len(s), np.nan)
        m14 = N['m'][j] / 100.0
        good = has & np.isfinite(fp) & (fp > 0) & np.isfinite(m14) & (m14 > 0)
        lnDP[good] = np.log(fp[good] / m14[good])
        sub = np.isfinite(lnDP)
        # reported: depolarized = low DP, so pass -lnDP as the 'high' variable
        out['reported_dp'] = delta_test(U['z'][sub], U['d'][sub], U['e'][sub], -lnDP[sub], CFG['nbins'], CFG['nshuf'], rng)
        out['reported_dp']['lnDP_median_by_zbin'] = [-v for v in out['reported_dp']['x_median_by_zbin']]
        out['reported_sigma_add_on_nvss_subset'] = delta_test(U['z'][sub], U['d'][sub], U['e'][sub], sa[sub], CFG['nbins'], 300, rng)
        for name, k in (('milliquas', 0), ('desi_only', 1), ('quaia_new', 2)):
            m = U['sample'] == k
            out['reported_sample_' + name] = delta_test(U['z'][m], U['d'][m], U['e'][m], sa[m], CFG['nbins'], 300, rng)
    out['seconds'] = round(time.time() - t0)
    json.dump(out, open(os.path.join(HERE, {'synthetic': 'synthetic.json', 'run': 'results.json'}[mode]), 'w'), indent=1, default=float)
    print(json.dumps(out, default=float)[:2500])


if __name__ == '__main__':
    main(sys.argv[1] if len(sys.argv) > 1 else 'synthetic')
