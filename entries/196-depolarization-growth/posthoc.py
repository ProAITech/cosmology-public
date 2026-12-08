"""Entry 196, post hoc (written after the frozen result was seen; nothing here decides anything).

1. Overlap and agreement: how the NVSS subset falls across the three samples; Spearman correlation of sigma_add with ln DP.
2. The sigma_add test by halves of polarized signal-to-noise and of total flux (sigma_add is noise-dominated for faint
   sources, so a real concentration would show in the high-S/N half); the contrast between the Milliquas and new-Quaia samples.
3. The fall of ln DP = ln[fracpol(0.9 GHz) / m(1.4 GHz)] with redshift: its slope with a bootstrap, and whether it survives
   at fixed source size (SPICE-RACS deconvolved major axis, number of rows), spectral index and flux, since NVSS's 45" beam
   resolves nearby sources and lobe-dominated sources are more polarized at low frequency.
Run from the repository root:  .venv/bin/python -I entries/196-depolarization-growth/posthoc.py
"""
import json, os, sys
import numpy as np
from scipy.spatial import cKDTree
from scipy.stats import spearmanr
HERE = os.path.dirname(os.path.abspath(__file__)); ROOT = os.path.abspath(os.path.join(HERE, '..', '..'))
sys.path.insert(0, HERE)
import depol_growth as dg                              # noqa: E402
smp, q, CFG = dg.smp, dg.q, dg.CFG
COMP = os.path.join(ROOT, 'entries', '176-cluster-faraday-profile', 'work', 'components.npz')


def extras(src, rs):
    X = np.load(dg.EXTRA); C = np.load(COMP)
    pol = np.nan_to_num(X['polint'], nan=-1.0)
    order = np.lexsort((-pol, rs)); first = np.full(rs.max() + 1, -1); first[rs[order][::-1]] = order[::-1]
    out = {k: X[k][first].astype(float) for k in ('sigma_add', 'fracpol', 'snr_polint', 'spectral_index', 'polint')}
    out['I_sum'] = np.bincount(rs, weights=np.nan_to_num(X['total_I_flux']))
    dcm = np.nan_to_num(C['dc_maj'], nan=0.0)
    out['dc_maj_max'] = np.zeros(rs.max() + 1); np.maximum.at(out['dc_maj_max'], rs, dcm)
    out['nrow'] = np.bincount(rs).astype(float)
    out['s_code_S'] = (X['s_code'][first] == b'S').astype(float)
    return out


def nvss_full():
    """The NVSS RM catalogue with polarized peak and its error (the frozen depol_growth.nvss_table reads m only)."""
    cols = ('m', 'e_m', 'Si', 'Pk', 'e_Pk')
    out = {k: [] for k in ('ra', 'dec') + cols}
    with open(smp.NVSS, encoding='utf-8') as f:
        lines = [l.rstrip('\n') for l in f if l.strip() and not l.startswith('#')]
    H = [h.strip() for h in lines[0].split('\t')]
    ix = {k: H.index(k) for k in ('RAJ2000', 'DEJ2000') + cols}
    for l in lines[3:]:
        v = l.split('\t')
        h, mi, s = (float(x) for x in v[ix['RAJ2000']].split()); d = v[ix['DEJ2000']].strip(); sg = -1 if d.startswith('-') else 1
        dd, dm, ds = (abs(float(x)) for x in d.replace('+', '').replace('-', '').split())
        out['ra'].append(15 * (h + mi / 60 + s / 3600)); out['dec'].append(sg * (dd + dm / 60 + ds / 3600))
        for k in cols:
            out[k].append(float(v[ix[k]]) if v[ix[k]].strip() else np.nan)
    return {k: np.array(v) for k, v in out.items()}


def slope_boot(z, y, rng, nb=1000, nbins=8):
    """Median of y in 8 equal-count z bins; OLS slope of the medians on mean log10(1+z), with a bootstrap over sources."""
    def one(zz, yy):
        o = np.argsort(zz); g = np.array_split(o, nbins)
        x = np.array([np.mean(np.log10(1 + zz[k])) for k in g]); m = np.array([np.median(yy[k]) for k in g])
        return np.polyfit(x, m, 1)[0], m
    s0, m0 = one(z, y)
    bs = np.array([one(z[i], y[i])[0] for i in (rng.integers(0, len(z), len(z)) for _ in range(nb))])
    zmed = [round(float(np.median(z[k])), 3) for k in np.array_split(np.argsort(z), nbins)]
    return dict(n=int(len(z)), slope=float(s0), sd=float(bs.std()), t=float(s0 / bs.std()), medians=[round(float(v), 3) for v in m0], z_median=zmed)


def main():
    rng = np.random.default_rng(20261296)
    U, src, rows = smp.union()
    s = U['src']; E = extras(src, rows['row_src'])
    ex = {k: v[s] for k, v in E.items()}
    N = nvss_full()
    dd, j = cKDTree(q.unit(N['ra'], N['dec'])).query(q.unit(src['ra'][s], src['dec'][s]))
    sep = 2 * np.arcsin(dd / 2) * 180 / np.pi * 3600
    m14 = N['m'][j] / 100.0
    lnDP = np.full(len(s), np.nan)
    good = (sep < CFG['nvss_arcsec']) & (ex['fracpol'] > 0) & (m14 > 0)
    lnDP[good] = np.log(ex['fracpol'][good] / m14[good])
    sub = np.isfinite(lnDP)
    R = {}
    R['nvss_subset_by_sample'] = {n: int((sub & (U['sample'] == k)).sum()) for n, k in (('milliquas', 0), ('desi_only', 1), ('quaia_new', 2))}
    rho, p = spearmanr(ex['sigma_add'][sub], lnDP[sub])
    R['spearman_sigma_add_vs_lnDP'] = dict(rho=float(rho), p=float(p))
    R['median_I_mJy'] = dict(all=float(np.median(ex['I_sum'])), nvss_subset=float(np.median(ex['I_sum'][sub])),
                            by_sample={n: float(np.median(ex['I_sum'][U['sample'] == k])) for n, k in (('milliquas', 0), ('desi_only', 1), ('quaia_new', 2))})
    # 2. sigma_add test by halves
    halves = {}
    for name, v in (('snr_polint', ex['snr_polint']), ('I_sum', ex['I_sum'])):
        cut = np.median(v)
        for lab, m in (('high', v >= cut), ('low', v < cut)):
            T = dg.delta_test(U['z'][m], U['d'][m], U['e'][m], ex['sigma_add'][m], CFG['nbins'], 300, rng)
            halves['%s_%s' % (name, lab)] = {k: round(T[k], 3) for k in ('n', 'delta', 'null_sd', 't', 'eps', 'eps_up95', 's_V_all')}
    R['sigma_add_test_by_half'] = halves
    res = json.load(open(os.path.join(HERE, 'results.json')))
    a, b = res['reported_sample_milliquas'], res['reported_sample_quaia_new']
    diff = (a['delta'] - a['null_mean']) - (b['delta'] - b['null_mean'])
    R['milliquas_minus_quaia'] = dict(diff=diff, sd=float(np.hypot(a['null_sd'], b['null_sd'])), t=float(diff / np.hypot(a['null_sd'], b['null_sd'])))
    # 3. ln DP against redshift
    z, y = U['z'][sub], lnDP[sub]
    D = {'all': slope_boot(z, y, rng)}
    compact = (ex['nrow'][sub] == 1) & (ex['dc_maj_max'][sub] < 10.0)
    D['compact_one_row_dcmaj_lt10'] = slope_boot(z[compact], y[compact], rng)
    D['extended_rest'] = slope_boot(z[~compact], y[~compact], rng)
    al = ex['spectral_index'][sub]
    for lab, m in (('alpha_flat_gt_m0p5', al > -0.5), ('alpha_steep_le_m0p5', al <= -0.5)):
        D[lab] = slope_boot(z[m & np.isfinite(al)], y[m & np.isfinite(al)], rng)
    Iv = ex['I_sum'][sub]; c = np.median(Iv)
    D['I_bright'] = slope_boot(z[Iv >= c], y[Iv >= c], rng); D['I_faint'] = slope_boot(z[Iv < c], y[Iv < c], rng)
    # multiple regression of ln DP on log10(1+z) with size, spectral index, flux and NVSS separation as covariates
    ok = np.isfinite(al)
    Xr = np.vstack([np.log10(1 + z), np.log10(1 + ex['dc_maj_max'][sub]), (ex['nrow'][sub] > 1).astype(float), al,
                    np.log10(Iv), sep[sub], np.ones(sub.sum())]).T[ok]
    yr = y[ok]
    beta = np.linalg.lstsq(Xr, yr, rcond=None)[0]
    bb = []
    for _ in range(1000):
        i = rng.integers(0, len(yr), len(yr)); bb.append(np.linalg.lstsq(Xr[i], yr[i], rcond=None)[0])
    bb = np.array(bb)
    names = ['log10(1+z)', 'log10(1+dc_maj)', 'multi_row', 'alpha', 'log10 I', 'nvss_sep', 'const']
    D['regression'] = {nm: dict(coef=round(float(beta[k]), 4), sd=round(float(bb[:, k].std()), 4)) for k, nm in enumerate(names)}
    D['regression']['n'] = int(ok.sum())
    # what the trend means as a Burn-law dispersion: ln DP = -2 sigma^2 (lambda_0.9^4 - lambda_1.4^4)
    lam09, lam14 = 2.998e8 / 0.9435e9, 2.998e8 / 1.4e9
    dl4 = lam09 ** 4 - lam14 ** 4
    D['burn'] = dict(delta_lambda4=dl4, note='Delta sigma^2 (rad^2/m^4) = -Delta lnDP / (2 Delta lambda^4)',
                     dsigma2_per_unit_log1pz_all=float(-D['all']['slope'] / (2 * dl4)),
                     dsigma2_per_unit_log1pz_compact=float(-D['compact_one_row_dcmaj_lt10']['slope'] / (2 * dl4)))
    # NVSS selection: polarized S/N at 1.4 GHz (Pk/e_Pk) as a covariate, and both bands at high S/N
    snr14 = (N['Pk'][j] / N['e_Pk'][j])[sub]
    hs = (snr14 >= 15) & (ex['snr_polint'][sub] >= 15)
    D['both_snr_ge15'] = slope_boot(z[hs], y[hs], rng)
    hc = hs & compact
    D['both_snr_ge15_compact'] = slope_boot(z[hc], y[hc], rng)
    Xs = np.c_[Xr[:, :-1], np.log10(snr14[ok]), np.ones(ok.sum())]
    beta2 = np.linalg.lstsq(Xs, yr, rcond=None)[0]
    bb2 = np.array([np.linalg.lstsq(Xs[i], yr[i], rcond=None)[0] for i in (rng.integers(0, len(yr), len(yr)) for _ in range(1000))])
    D['regression_with_nvss_snr'] = {nm: dict(coef=round(float(beta2[k]), 4), sd=round(float(bb2[:, k].std()), 4))
                                     for k, nm in enumerate(names[:-1] + ['log10 snr_1.4', 'const'])}
    D['snr14_median_by_zbin'] = [round(float(np.median(snr14[g])), 2) for g in np.array_split(np.argsort(z), 8)]
    R['lnDP_vs_z'] = D
    json.dump(R, open(os.path.join(HERE, 'posthoc.json'), 'w'), indent=1)
    print(json.dumps(R, indent=1)[:6000])


if __name__ == '__main__':
    main()
