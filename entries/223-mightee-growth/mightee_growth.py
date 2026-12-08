# -*- coding: utf-8 -*-
"""Workbench Entry 223: does the Faraday growth with redshift appear in MIGHTEE-POL's faint polarized sources?

The union of Entries 171-174 (10,449 SPICE-RACS DR2 sight lines at 0.9 GHz) shows the RM scatter growing with redshift: Entry 188's
variance slope G = 62.8 +/- 20.6 rad^2/m^4 per unit log10(1+z) (Entry 196's configuration), about 5 rad/m^2 added in quadrature from
z = 0.5 to 2.7.  Entry 196 found, after its result, that the fainter half of those sources carries the whole growth.  MIGHTEE-POL
(Taylor et al. 2024) measured Faraday depths for 324 polarized sources down to ~20 uJy/beam in COSMOS and XMM-LSS with MeerKAT at
886-1380 MHz; 227 carry redshifts.  Its fields are small, so the Galactic foreground can be taken from neighbours a few arcminutes
away.  The authors report no redshift dependence of the Faraday-depth variance, without a stated limit.  Here Entry 188's
statistic is applied to them under a rule frozen before any Faraday depth is read.

Data (git-ignored, from the repository root):
  data/mightee-pol/COSMOS_poldetections.fits   37,440 bytes, sha256 763cebec74533ad5ed25f6a552084869c25299dfa3a1f3d553926cdeae84339f
  data/mightee-pol/XMMLSS_poldetections.fits   63,360 bytes, sha256 8f2d8c4c91fc91f682f6a00db7f0e64bd6f98893671ebfc4cb1733494d50dcea
  (also COSMOS_allsources.fits 705,600 bytes, e741670c...; XMMLSS_allsources.fits 1,716,480 bytes, 43ce5d14...; not used)
  from https://gateway.idia.ac.za/data/2023/mightee-pol/MIGHTEEPOL_DRESci/publication_data/ (MIGHTEE-POL early science release,
  DOI 10.48479/tedr-jf87; Taylor et al. 2024, MNRAS 528, 2511), downloaded 7 December 2026.
  Columns: RA, DEC, faraday_depth, faraday_depth_err, RM_QU, S_int, pol_flux, best_z, best_z_origin.
Run:  .venv/bin/python -I entries/223-mightee-growth/mightee_growth.py sample | synthetic | run
"""
import json, os, sys
import numpy as np
from astropy.io import fits
HERE = os.path.dirname(os.path.abspath(__file__)); ROOT = os.path.abspath(os.path.join(HERE, '..', '..'))
FILES = {'COSMOS': 'COSMOS_poldetections.fits', 'XMMLSS': 'XMMLSS_poldetections.fits'}
G, G_ERR = 62.8, 20.6
CFG = dict(fg_arcmin=15.0, fg_min=5, nbins=4, nshuf=1000, seed=20261223, nboot=1000)


def load(read_rm=False):
    out = []
    for field, fn in FILES.items():
        d = fits.open(os.path.join(ROOT, 'data', 'mightee-pol', fn))[1].data
        n = len(d)
        rec = dict(field=np.array([field] * n), ra=np.asarray(d['RA'], float), dec=np.asarray(d['DEC'], float),
                   e=np.asarray(d['faraday_depth_err'], float), z=np.asarray(d['best_z'], float),
                   zorig=np.array([str(s).strip() for s in d['best_z_origin']]), S=np.asarray(d['S_int'], float),
                   P=np.asarray(d['pol_flux'], float))
        if read_rm:
            rec['fd'] = np.asarray(d['faraday_depth'], float); rec['rmqu'] = np.asarray(d['RM_QU'], float)
        out.append(rec)
    return {k: np.concatenate([o[k] for o in out]) for k in out[0]}


def sep_arcmin(ra1, de1, ra2, de2):
    r1, d1, r2, d2 = map(np.radians, (ra1, de1, ra2, de2))
    c = np.sin(d1) * np.sin(d2) + np.cos(d1) * np.cos(d2) * np.cos(r1 - r2)
    return np.degrees(np.arccos(np.clip(c, -1, 1))) * 60


def neighbours(D, radius):
    """Indices of other polarized sources in the same field within radius (arcmin), for every source."""
    nb = []
    for i in range(len(D['ra'])):
        s = sep_arcmin(D['ra'][i], D['dec'][i], D['ra'], D['dec'])
        m = (s < radius) & (D['field'] == D['field'][i]); m[i] = False
        nb.append(np.where(m)[0])
    return nb


def has_z(D):
    return np.isfinite(D['z']) & (D['z'] > 0)


def vslope(z, d, e, nbins):
    """Entry 188's variance slope: equal-count z bins, V = (1.4826 MAD d)^2 - mean e^2, OLS slope of V on mean log10(1+z)."""
    o = np.argsort(z); groups = np.array_split(o, nbins)
    x = np.array([np.mean(np.log10(1 + z[g])) for g in groups])
    V = np.array([(1.4826 * np.median(np.abs(d[g] - np.median(d[g])))) ** 2 - np.mean(e[g] ** 2) for g in groups])
    A = np.vstack([x, np.ones_like(x)]).T
    return float(np.linalg.lstsq(A, V, rcond=None)[0][0]), x.tolist(), V.tolist()


def cells(field, e):
    out = np.zeros(len(e), int)
    for k, f in enumerate(np.unique(field)):
        m = field == f
        t = np.searchsorted(np.quantile(e[m], [1 / 3, 2 / 3]), e[m], side='right')
        out[m] = k * 3 + t
    return out


def test(z, d, e, field, rng, nbins=None, nshuf=None):
    nbins = nbins or CFG['nbins']; nshuf = nshuf or CFG['nshuf']
    s, x, V = vslope(z, d, e, nbins)
    c = cells(field, e); null = np.empty(nshuf)
    for k in range(nshuf):
        zz = z.copy()
        for u in np.unique(c):
            m = np.where(c == u)[0]; zz[m] = z[rng.permutation(m)]
        null[k] = vslope(zz, d, e, nbins)[0]
    mu, sd = float(null.mean()), float(null.std())
    t = (s - mu) / sd
    excl = (G - (s - mu)) / np.hypot(sd, G_ERR)
    if t >= 2:
        dec = 'replicated: the scatter grows with redshift'
    elif excl >= 1.645:
        dec = 'a growth of the union\'s size is excluded'
    else:
        dec = 'unresolved'
    return dict(n=int(len(z)), s_V=s, null_mean=mu, null_sd=sd, t=float(t), share=float((s - mu) / G),
                exclusion_z=float(excl), upper95=float(s - mu + 1.645 * sd), bins_x=x, bins_V=V, decision=dec)


def foreground(D, val, radius, nmin):
    nb = neighbours(D, radius)
    fg = np.array([np.median(val[n]) if len(n) >= nmin else np.nan for n in nb])
    return fg, np.array([len(n) for n in nb])


def sample():
    D = load(False); hz = has_z(D)
    _, n15 = foreground(D, np.zeros(len(D['ra'])), CFG['fg_arcmin'], CFG['fg_min'])
    keep = hz & (n15 >= CFG['fg_min']) & (D['e'] > 0)
    out = dict(n_pol=int(len(D['ra'])), n_with_z=int(hz.sum()),
               by_origin={o: int(((D['zorig'] == o) & hz).sum()) for o in np.unique(D['zorig'][hz])},
               neighbours_15arcmin_quantiles=[float(q) for q in np.quantile(n15, [0.1, 0.5, 0.9])],
               n_test=int(keep.sum()), by_field={f: int((keep & (D['field'] == f)).sum()) for f in FILES},
               z_quantiles=[float(q) for q in np.quantile(D['z'][keep], [0.1, 0.25, 0.5, 0.75, 0.9])],
               e_quantiles=[float(q) for q in np.quantile(D['e'][keep], [0.1, 0.5, 0.9])],
               field_area_note='COSMOS one pointing; XMM-LSS three pointings')
    json.dump(out, open(os.path.join(HERE, 'sample.json'), 'w'), indent=1)
    print(json.dumps(out, indent=1))


def synthetic():
    """Faraday depths simulated at the real positions, redshifts and errors: a foreground of random plane waves (wavelengths
    0.2-1.5 deg, rms A_fg), intrinsic scatter sigma_int, the real errors, and an added variance G_true x log10(1+z).  A_fg and
    sigma_int are set so that each field's MAD scatter is near the published 6.6 rad/m^2 (Taylor et al. 2024).  How often does the
    rule replicate, exclude, or stay unresolved?"""
    D = load(False); rng = np.random.default_rng(1)
    nb = neighbours(D, CFG['fg_arcmin'])
    hz = has_z(D); cnt = np.array([len(n) for n in nb]); keep = hz & (cnt >= CFG['fg_min']) & (D['e'] > 0)
    x0 = np.radians(D['ra'] - np.median(D['ra'])) * np.cos(np.radians(D['dec'])); y0 = np.radians(D['dec'])
    res = {}
    for A_fg, s_int in ((3.0, 5.0), (5.0, 3.5), (2.0, 3.0)):
        for Gt in (0.0, G):
            outc = {}; svs = []; mads = []
            for trial in range(150):
                fd = np.zeros(len(D['ra']))
                for k in range(12):
                    lam = np.radians(rng.uniform(0.2, 1.5)); th = rng.uniform(0, np.pi); ph = rng.uniform(0, 2 * np.pi)
                    fd += np.sqrt(2.0 / 12) * A_fg * np.cos(2 * np.pi * (x0 * np.cos(th) + y0 * np.sin(th)) / lam + ph)
                zz = np.where(hz, D['z'], 0.8)
                fd += rng.normal(0, 1, len(fd)) * np.sqrt(s_int ** 2 + Gt * np.log10(1 + zz)) + rng.normal(0, 1, len(fd)) * D['e']
                mads.append(1.4826 * np.median(np.abs(fd - np.median(fd))))
                fg = np.array([np.median(fd[n]) if len(n) >= CFG['fg_min'] else np.nan for n in nb])
                d = fd - fg
                T = test(D['z'][keep], d[keep], D['e'][keep], D['field'][keep], np.random.default_rng(trial), nshuf=200)
                key = T['decision'].split(':')[0]; outc[key] = outc.get(key, 0) + 1; svs.append(T['s_V'] - T['null_mean'])
                if trial == 0: sd0 = T['null_sd']
            k = f'Afg{A_fg}_sint{s_int}_G{Gt:.1f}'
            res[k] = dict(outcomes=outc, mean_sV=float(np.mean(svs)), sd_sV=float(np.std(svs)), null_sd_trial0=sd0,
                          median_total_MAD=float(np.median(mads)))
            print(k, res[k], flush=True)
    json.dump(res, open(os.path.join(HERE, 'synthetic.json'), 'w'), indent=1)


def run():
    D = load(True); hz = has_z(D)
    fg, cnt = foreground(D, D['fd'], CFG['fg_arcmin'], CFG['fg_min'])
    keep = hz & (cnt >= CFG['fg_min']) & (D['e'] > 0) & np.isfinite(D['fd'])
    d = D['fd'] - fg
    rng = np.random.default_rng(CFG['seed'])
    main = test(D['z'][keep], d[keep], D['e'][keep], D['field'][keep], rng)
    rep = {}
    spec = keep & np.array([('spec' in o) or o.startswith('ZBEST') for o in D['zorig']])
    rep['spectroscopic_only'] = test(D['z'][spec], d[spec], D['e'][spec], D['field'][spec], rng, nshuf=500)
    for f in FILES:
        m = keep & (D['field'] == f)
        rep[f'field_{f}'] = test(D['z'][m], d[m], D['e'][m], D['field'][m], rng, nshuf=500)
    fg2, cnt2 = foreground(D, D['fd'], 25.0, CFG['fg_min'])
    k2 = hz & (cnt2 >= CFG['fg_min']) & (D['e'] > 0)
    rep['foreground_25arcmin'] = test(D['z'][k2], (D['fd'] - fg2)[k2], D['e'][k2], D['field'][k2], rng, nshuf=500)
    fg3, _ = foreground(D, D['rmqu'], CFG['fg_arcmin'], CFG['fg_min'])
    k3 = keep & np.isfinite(D['rmqu']) & np.isfinite(fg3)
    rep['RM_QU'] = test(D['z'][k3], (D['rmqu'] - fg3)[k3], D['e'][k3], D['field'][k3], rng, nshuf=500)
    rep['eight_bins'] = test(D['z'][keep], d[keep], D['e'][keep], D['field'][keep], rng, nbins=8, nshuf=500)
    Smed = np.median(D['S'][keep])
    for lab, m in (('faint_half', keep & (D['S'] < Smed)), ('bright_half', keep & (D['S'] >= Smed))):
        rep[lab] = test(D['z'][m], d[m], D['e'][m], D['field'][m], rng, nshuf=500)
    out = dict(config=CFG, G=G, G_err=G_ERR, primary=main, reported=rep)
    json.dump(out, open(os.path.join(HERE, 'results.json'), 'w'), indent=1)
    print(json.dumps(out, indent=1))


if __name__ == '__main__':
    {'sample': sample, 'synthetic': synthetic, 'run': run}[sys.argv[1]]()
