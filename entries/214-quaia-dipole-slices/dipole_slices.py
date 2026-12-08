# -*- coding: utf-8 -*-
"""Workbench Entry 214: the count dipole in redshift slices, Quaia.  Is the excess count dipole (Entries 46, 55, 163) our motion
seen at more than the CMB speed, a fixed added dipole present at every depth, or neither?

Entry 55 showed that in redshift slices our motion does not give one dipole at every depth: in a slice from z1 to z2 it gives
  D_kin = beta [2 + x (1 + alpha) + ((1 + z2) n(z2) - (1 + z1) n(z1)) / N],  beta = 369.82 / 299792.458,
where x is the slope of the integral counts at the magnitude limit, alpha the spectral slope, n = dN/dz and N the slice's count.
A faster Sun multiplies every slice's D_kin by one factor k; a fixed added dipole adds one amount a along the CMB direction to
every slice.  The two predict different patterns across slices, so slices can tell them apart where a whole sample cannot.

Sample and mask (frozen in Workbench section 214):  Quaia G < 20.5 (Storey-Fisher et al. 2024), HEALPix NSIDE 64 (RING,
  equatorial, as the selection function), pixels with selection function S >= 0.5 and Galactic latitude of the pixel centre
  |b| >= 30 deg.  Eight slices of equal count in redshift_quaia over the masked sample.
Fit (each slice and the whole sample):  Poisson likelihood for pixel counts with mean A S^gamma (1 + d . n), A, gamma and the
  dipole vector d free.  Errors: inverse Hessian times the overdispersion phi = Pearson chi2 / (Npix - 5), which carries
  clustering.  The statistic is d_par = d . n_CMB (l = 264.021, b = 48.253 deg).
Expectations per slice, from the catalogue:  x = n(G_lim) / (0.4 ln10 N(<G_lim)), with n(G_lim) the count per magnitude in
  [G_lim - 0.1, G_lim] over the masked slice;  alpha the slice median of (BP - RP)_AB / (2.5 log10(7769.02 / 5109.71)), with
  (BP - RP)_AB = (BP - RP)_Vega + 0.0155 - 0.3561 (Gaia EDR3 zero points);  n(z) a Gaussian kernel estimate of the masked
  sample's redshift density (bandwidth 0.05) evaluated at the edges.  Whole sample: D_kin = beta [2 + x (1 + alpha)].
Decision (on the eight d_par with their errors):
  H_fast: d_par,i = k D_kin,i (k free);  H_add: d_par,i = D_kin,i + a (a free);  Delta = chi2_fast - chi2_add.
  Delta >= 4: a fixed added dipole is preferred to a faster Sun.  Delta <= -4: a faster Sun is preferred.  Otherwise unresolved.
  Separately, motion alone (k = 1, a = 0): rejected if its chi2 for 8 has p < 0.01; otherwise "motion alone not excluded".
Reported, not deciding:  the whole-sample dipole and D_kin; k and a with errors; a from the four slices above the median
  redshift against the four below (a nearby structure's dipole would fade with depth); G < 20.0; |b| >= 20 and 40 deg;
  gamma fixed at 1; adding the dust and star-count template maps (Quaia's own) to the fit.
  G < 20.5 is the primary sample for power (power.py: with Poisson pixel noise it picks the true reading 75% of the time if
  the Sun is faster and 45% if a dipole is added, against 53% and 35% for G < 20.0); G < 20.0, the purer sample, is reported.
  An added dipole cannot be told from a systematic dipole common to all slices: 'added' means 'not a faster Sun'.
Mode 'synthetic' (run before the rule, no dipole of the catalogue computed): mock pixel counts drawn from the G < 20.0 selection
  function with the masked sample's slice counts, gamma = 1, gamma-Poisson overdispersion (phi about 1.6), and an injected dipole
  of each hypothesis, to check recovery and error coverage (pulls 0.91 sd, unbiased).  Power for both samples: power.py.

Data: data/quaia/quaia_G20.0.fits, quaia_G20.5.fits, selection_function_NSIDE64_G20.0.fits, selection_function_NSIDE64_G20.5.fits,
  templates/selection_function_template_maps/*.npy (Zenodo doi:10.5281/zenodo.10403370; sizes and checksums in the README).
Run from the repository root:  .venv/bin/python -I entries/214-quaia-dipole-slices/dipole_slices.py synthetic | run
"""
import json, math, os, sys
import numpy as np
import healpy as hp
from astropy.io import fits
from scipy.stats import chi2 as chi2dist

HERE = os.path.dirname(os.path.abspath(__file__)); ROOT = os.path.abspath(os.path.join(HERE, '..', '..'))
Q = os.path.join(ROOT, 'data', 'quaia')
NSIDE = 64
BETA = 369.82 / 299792.458
CMB_RADEC = (167.94190, -6.94426)
CFG = dict(smin=0.5, bcut=30.0, nslice=8, glim=20.5, kde_bw=0.05, bp_ab=0.0155, rp_ab=0.3561, lam_bp=5109.71, lam_rp=7769.02,
           phi_syn=1.3, nsyn=200, seed=20261214, k_fast=2.3, gap=4.0, p_kin=0.01)


def unit(ra, dec):
    ra, dec = np.radians(ra), np.radians(dec)
    return np.stack([np.cos(dec) * np.cos(ra), np.cos(dec) * np.sin(ra), np.sin(dec)], -1)


NCMB = unit(*CMB_RADEC)
PIXRA, PIXDEC = hp.pix2ang(NSIDE, np.arange(hp.nside2npix(NSIDE)), lonlat=True)
NPIX = unit(PIXRA, PIXDEC)


def pix_b():
    from astropy.coordinates import SkyCoord; import astropy.units as u
    return SkyCoord(ra=PIXRA * u.deg, dec=PIXDEC * u.deg).galactic.b.deg


def selection(g):
    return fits.getdata(os.path.join(Q, 'selection_function_NSIDE64_G%.1f.fits' % g), 1)['T'].ravel().astype(float)


def fit(counts, S, mask, templates=(), gamma_free=True):
    """Poisson ML of counts = A S^gamma (1 + d.n + sum c_k t_k) on masked pixels.  Returns d, cov(d) scaled by phi, phi."""
    c = counts[mask].astype(float); s = S[mask]; n = NPIX[mask]; T = [t[mask] for t in templates]
    ls = np.log(s)

    def unpack(p):
        lnA = p[0]; g = p[1] if gamma_free else 1.0; d = p[2:5] if gamma_free else p[1:4]
        ck = p[5:] if gamma_free else p[4:]
        return lnA, g, d, ck

    def lam(p):
        lnA, g, d, ck = unpack(p)
        m = 1 + n @ d + (sum(ci * ti for ci, ti in zip(ck, T)) if len(T) else 0)
        return np.exp(lnA + g * ls) * np.clip(m, 1e-6, None)

    def grads(p):
        """Score vector components: dlambda/dp = lambda * v, v = [1, ln S, n/m, t/m]."""
        lnA, g, d, ck = unpack(p)
        m = np.clip(1 + n @ d + (sum(ci * ti for ci, ti in zip(ck, T)) if len(T) else 0), 1e-6, None)
        cols = [np.ones_like(s)] + ([ls] if gamma_free else []) + [n[:, j] / m for j in range(3)] + [t / m for t in T]
        return np.stack(cols, 1)

    # Fisher scoring (Poisson): p <- p + I^-1 U, U = sum (c - lam) v, I = sum lam v v^T
    p = np.r_[np.log(c.mean() / s.mean()), ([1.0] if gamma_free else []), np.zeros(3), np.zeros(len(T))]
    ok = False
    for it in range(100):
        L = lam(p); V = grads(p)
        U = V.T @ (c - L); I = (V * L[:, None]).T @ V
        step = np.linalg.solve(I, U)
        p = p + step
        if np.max(np.abs(step)) < 1e-10:
            ok = True; break
    L = lam(p); V = grads(p); I = (V * L[:, None]).T @ V
    C = np.linalg.inv(I); k = len(p)
    phi = float(np.sum((c - L) ** 2 / L) / (len(c) - k))
    lnA, g, d, ck = unpack(p)
    sl = slice(2, 5) if gamma_free else slice(1, 4)
    Cd = C[sl, sl] * max(phi, 1.0)
    return dict(d=d, cov=Cd, phi=phi, gamma=float(g), d_par=float(d @ NCMB), e_par=float(math.sqrt(NCMB @ Cd @ NCMB)),
                amp=float(np.linalg.norm(d)), n=int(c.sum()), ok=ok)


def kde(z, at, bw):
    z = np.asarray(z)
    return np.array([np.sum(np.exp(-0.5 * ((a - z) / bw) ** 2)) / (bw * math.sqrt(2 * math.pi)) for a in at])


def expectations(z, G, BP, RP, edges, glim):
    """Per slice: x, alpha, evolution term, D_kin; and whole sample."""
    out = []
    nz_edges = kde(z, edges, CFG['kde_bw'])
    for i in range(len(edges) - 1):
        s = (z >= edges[i]) & (z < edges[i + 1]) if i < len(edges) - 2 else (z >= edges[i]) & (z <= edges[i + 1])
        N = s.sum(); Gs = G[s]
        nlim = np.sum((Gs > glim - 0.1) & (Gs <= glim)) / 0.1
        x = nlim / (0.4 * math.log(10) * N)
        col = (BP[s] - RP[s]) + CFG['bp_ab'] - CFG['rp_ab']
        alpha = float(np.nanmedian(col) / (2.5 * math.log10(CFG['lam_rp'] / CFG['lam_bp'])))
        E = ((1 + edges[i + 1]) * nz_edges[i + 1] - (1 + edges[i]) * nz_edges[i]) / N
        out.append(dict(z1=float(edges[i]), z2=float(edges[i + 1]), N=int(N), x=float(x), alpha=alpha, E=float(E),
                        D_kin=float(BETA * (2 + x * (1 + alpha) + E))))
    nlim = np.sum((G > glim - 0.1) & (G <= glim)) / 0.1; x = nlim / (0.4 * math.log(10) * len(G))
    col = (BP - RP) + CFG['bp_ab'] - CFG['rp_ab']; alpha = float(np.nanmedian(col) / (2.5 * math.log10(CFG['lam_rp'] / CFG['lam_bp'])))
    whole = dict(N=int(len(G)), x=float(x), alpha=alpha, D_kin=float(BETA * (2 + x * (1 + alpha))))
    return out, whole


def hypotheses(dp, ep, Dk):
    dp, ep, Dk = map(np.asarray, (dp, ep, Dk)); w = 1 / ep ** 2
    k = float(np.sum(w * dp * Dk) / np.sum(w * Dk ** 2)); ek = float(1 / math.sqrt(np.sum(w * Dk ** 2)))
    a = float(np.sum(w * (dp - Dk)) / np.sum(w)); ea = float(1 / math.sqrt(np.sum(w)))
    c_fast = float(np.sum(w * (dp - k * Dk) ** 2)); c_add = float(np.sum(w * (dp - Dk - a) ** 2)); c_kin = float(np.sum(w * (dp - Dk) ** 2))
    return dict(k=k, e_k=ek, a=a, e_a=ea, chi2_fast=c_fast, chi2_add=c_add, chi2_kin=c_kin, Delta=c_fast - c_add,
                p_kin=float(chi2dist.sf(c_kin, len(dp))))


def decide(h):
    if h['Delta'] >= CFG['gap']:
        r1 = 'a fixed added dipole is preferred to a faster Sun'
    elif h['Delta'] <= -CFG['gap']:
        r1 = 'a faster Sun is preferred to a fixed added dipole'
    else:
        r1 = 'unresolved between a faster Sun and a fixed added dipole'
    r2 = 'motion alone rejected' if h['p_kin'] < CFG['p_kin'] else 'motion alone not excluded'
    return r1, r2


def slice_counts(ra, dec, z, edges):
    p = hp.ang2pix(NSIDE, ra, dec, lonlat=True); out = []
    for i in range(len(edges) - 1):
        s = (z >= edges[i]) & ((z < edges[i + 1]) if i < len(edges) - 2 else (z <= edges[i + 1]))
        out.append(np.bincount(p[s], minlength=hp.nside2npix(NSIDE)))
    return out


def load(g):
    t = fits.getdata(os.path.join(Q, 'quaia_G%.1f.fits' % g), 1)
    return {k: np.asarray(t[k], dtype=float) for k in ('ra', 'dec', 'b', 'redshift_quaia', 'phot_g_mean_mag', 'phot_bp_mean_mag', 'phot_rp_mean_mag')}


def masked(D, S, bpix, smin, bcut):
    p = hp.ang2pix(NSIDE, D['ra'], D['dec'], lonlat=True)
    m = (S >= smin) & (np.abs(bpix) >= bcut)
    keep = m[p]
    return {k: v[keep] for k, v in D.items()}, m


def synthetic():
    """Mock pixel counts from the selection function; no catalogue position is used beyond slice sizes."""
    rng = np.random.default_rng(CFG['seed'])
    S = selection(20.0); bpix = pix_b(); m = (S >= CFG['smin']) & (np.abs(bpix) >= CFG['bcut'])
    D = load(20.0); Dm, _ = masked(D, S, bpix, CFG['smin'], CFG['bcut'])
    Nslice = len(Dm['ra']) // CFG['nslice']
    # Entry 55's predicted slice multiples of beta for a Quaia-like sample
    Dk = BETA * np.array([8.8, 6.3, 5.1, 4.2, 3.2, 2.1, 0.6, -2.4])
    a_add = BETA * (CFG['k_fast'] - 1) * 3.49           # same whole-sample excess as k = 2.3
    res = {}
    for name, dtrue in (('motion', Dk), ('fast', CFG['k_fast'] * Dk), ('added', Dk + a_add)):
        rows = []
        for it in range(CFG['nsyn']):
            dp, ep = [], []
            for i in range(CFG['nslice']):
                mu = S * (1 + NPIX @ (dtrue[i] * NCMB))
                mu = mu / mu[m].sum() * Nslice
                r = CFG['phi_syn'] - 1
                lam = rng.gamma(1 / r, r * mu) if r > 0 else mu      # gamma-Poisson: variance mu + (phi - 1) mu^2
                cnt = rng.poisson(lam); cnt[~m] = 0
                f = fit(cnt, S, m)
                dp.append(f['d_par']); ep.append(f['e_par'])
            h = hypotheses(dp, ep, Dk)
            pulls = (np.array(dp) - dtrue) / np.array(ep)
            rows.append(dict(Delta=h['Delta'], p_kin=h['p_kin'], k=h['k'], a=h['a'], pull_sd=float(np.std(pulls)), pull_mean=float(np.mean(pulls)),
                             outcome=decide(h)))
        Ds = np.array([r['Delta'] for r in rows])
        res[name] = dict(Delta_median=float(np.median(Ds)), Delta_16_84=[float(np.percentile(Ds, 16)), float(np.percentile(Ds, 84))],
                         frac_add_preferred=float(np.mean(Ds >= CFG['gap'])), frac_fast_preferred=float(np.mean(Ds <= -CFG['gap'])),
                         frac_kin_rejected=float(np.mean([r['p_kin'] < CFG['p_kin'] for r in rows])),
                         pull_sd=float(np.mean([r['pull_sd'] for r in rows])), pull_mean=float(np.mean([r['pull_mean'] for r in rows])),
                         k_median=float(np.median([r['k'] for r in rows])), a_median=float(np.median([r['a'] for r in rows])))
        print(name, json.dumps(res[name]))
    out = dict(cfg=CFG, n_masked=int(len(Dm['ra'])), n_per_slice=int(Nslice), fsky=float(m.mean()), Dk_assumed_over_beta=[8.8, 6.3, 5.1, 4.2, 3.2, 2.1, 0.6, -2.4],
               a_add=a_add, results=res)
    json.dump(out, open(os.path.join(HERE, 'synthetic.json'), 'w'), indent=1)


def analyse(g, smin, bcut, gamma_free=True, templates=False, label=''):
    S = selection(g); bpix = pix_b()
    D = load(g); Dm, m = masked(D, S, bpix, smin, bcut)
    z = Dm['redshift_quaia']
    edges = np.quantile(z, np.linspace(0, 1, CFG['nslice'] + 1))
    exp_s, exp_w = expectations(z, Dm['phot_g_mean_mag'], Dm['phot_bp_mean_mag'], Dm['phot_rp_mean_mag'], edges, g)
    T = []
    if templates:
        base = os.path.join(Q, 'templates', 'selection_function_template_maps')
        for nm in ('dust', 'stars'):
            t = np.load(os.path.join(base, 'map_%s_NSIDE64.npy' % nm), allow_pickle=False).astype(float)
            t = np.log10(np.clip(t, 1e-3, None)) if nm == 'stars' else t
            t = (t - t[m].mean()) / t[m].std(); T.append(t)
    cnts = slice_counts(Dm['ra'], Dm['dec'], z, edges)
    fs = [fit(c, S, m, T, gamma_free) for c in cnts]
    whole = fit(np.sum(cnts, axis=0), S, m, T, gamma_free)
    dp = [f['d_par'] for f in fs]; ep = [f['e_par'] for f in fs]; Dk = [e['D_kin'] for e in exp_s]
    h = hypotheses(dp, ep, Dk)
    lo = hypotheses(dp[:4], ep[:4], Dk[:4]); hi = hypotheses(dp[4:], ep[4:], Dk[4:])
    slices = [dict(**e, d_par=f['d_par'], e_par=f['e_par'], amp=f['amp'], phi=f['phi'], gamma=f['gamma'], n_fit=f['n'],
                   d=[float(v) for v in f['d']]) for e, f in zip(exp_s, fs)]
    return dict(label=label, g=g, smin=smin, bcut=bcut, gamma_free=gamma_free, templates=templates, n_masked=int(len(z)),
                whole=dict(**exp_w, d_par=whole['d_par'], e_par=whole['e_par'], amp=whole['amp'], phi=whole['phi'], gamma=whole['gamma'],
                           d=[float(v) for v in whole['d']], ratio=whole['d_par'] / exp_w['D_kin']),
                slices=slices, hyp=h, decision=decide(h), a_low=[lo['a'], lo['e_a']], a_high=[hi['a'], hi['e_a']])


def run():
    out = dict(cfg=CFG, primary=analyse(CFG['glim'], CFG['smin'], CFG['bcut'], label='primary'))
    P = out['primary']
    print('whole:', json.dumps({k: P['whole'][k] for k in ('D_kin', 'd_par', 'e_par', 'amp', 'ratio', 'x', 'alpha', 'phi')}))
    for s in P['slices']:
        print('  z %.2f-%.2f N %d x %.2f alpha %.2f E %+.2f Dkin %+.4f  d_par %+.4f +- %.4f phi %.2f' % (s['z1'], s['z2'], s['N'], s['x'], s['alpha'], s['E'], s['D_kin'], s['d_par'], s['e_par'], s['phi']))
    print('hyp:', json.dumps(P['hyp']), P['decision'], 'a_low', P['a_low'], 'a_high', P['a_high'])
    rep = {}
    for lab, args in (('G20.0', (20.0, CFG['smin'], CFG['bcut'])), ('b20', (CFG['glim'], CFG['smin'], 20.0)), ('b40', (CFG['glim'], CFG['smin'], 40.0))):
        r = analyse(*args, label=lab); rep[lab] = dict(hyp=r['hyp'], decision=r['decision'], whole=r['whole'], a_low=r['a_low'], a_high=r['a_high'])
    r = analyse(CFG['glim'], CFG['smin'], CFG['bcut'], gamma_free=False, label='gamma1'); rep['gamma1'] = dict(hyp=r['hyp'], decision=r['decision'], whole=r['whole'])
    r = analyse(CFG['glim'], CFG['smin'], CFG['bcut'], templates=True, label='templates'); rep['templates'] = dict(hyp=r['hyp'], decision=r['decision'], whole=r['whole'])
    for k, v in rep.items():
        print(k, 'Delta %+.2f p_kin %.3g k %.2f+-%.2f a %+.4f+-%.4f whole ratio %.2f' % (v['hyp']['Delta'], v['hyp']['p_kin'], v['hyp']['k'], v['hyp']['e_k'], v['hyp']['a'], v['hyp']['e_a'], v['whole']['ratio']), v['decision'])
    out['reported'] = rep
    json.dump(out, open(os.path.join(HERE, 'results.json'), 'w'), indent=1)


if __name__ == '__main__':
    {'synthetic': synthetic, 'run': run}[sys.argv[1] if len(sys.argv) > 1 else 'synthetic']()
