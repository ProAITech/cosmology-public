# -*- coding: utf-8 -*-
"""Workbench Entry 222: where does the Milky Way's halo current flow?  Pulsars 0.3-2.5 kpc from the disc against the rings' profile.

The halo's field rings reverse across the disc (Entry 18), and Xu & Han's fit makes them rise linearly from zero at the disc,
B_phi = sgn(z) B0 (|z|/z0) exp(-(|z|-z0)/z0) exp(-((R-R0)/RT)^2), B0 = 0.73 uG, z0 = 3.0, R0 = 7.97, RT = 5.31 kpc: a radial
current spread through the lowest 3 kpc (Entry 107).  The alternative: rings already full at the disc, B_phi = sgn(z) B0
exp(-|z|/z0) exp(-((R-R0)/RT)^2), a current sheet in or near the disc.  A third reading: the sky's odd rotation is made by
local gas within 0.3 kpc of the Sun, as has long been argued, so every pulsar shows all of it.  A pulsar at height h sees only
the rotation made below it.
The part of the sky's rotation that is odd in latitude is the rings' (the disc field is even), so for pulsars in a height bin
  RM_psr = fe E + fo O,   E = (F(l,b) + F(l,-b))/2,  O = (F(l,b) - F(l,-b))/2
with F the Galactic Faraday sky (Hutschenreuter et al. 2022), and fo, the share of the odd rotation made below the pulsars, is
compared with what each reading predicts along each pulsar's own sight line (thick-disc electrons, YMW16 scale height 1.673 kpc;
the local reading predicts 1).

Data (from the repository root):
  data/atnf-psrcat/psrcat_tar/psrcat.db   ATNF Pulsar Catalogue v2.9.0 (Manchester et al. 2005), read by Entry 210's pulsars.py
  data/faraday-sky-2020/faraday2020v2.fits  Hutschenreuter et al. 2022, A&A 657, A43; https://wwwmpa.mpa-garching.mpg.de/ift/data/
      faraday2020/faraday2020v2.fits, 25,174,080 bytes, sha256 2540555659ddaf2fd9e44143c4ee5778dd04c922350b69f3fb3b759241aa97a0
      (ODC-By licence, data/faraday-sky-2020/faraday_license.txt); HEALPix Nside 512, RING, Galactic, rad/m^2.
Run:  .venv/bin/python -I entries/222-halo-rings-pulsars/rings.py sample | synthetic | run
"""
import json, os, sys
import numpy as np
import healpy as hp
from astropy.io import fits
HERE = os.path.dirname(os.path.abspath(__file__)); ROOT = os.path.abspath(os.path.join(HERE, '..', '..'))
sys.path.insert(0, os.path.join(ROOT, 'entries', '210-bubble-pulsars'))
import pulsars as PP
MAP = os.path.join(ROOT, 'data', 'faraday-sky-2020', 'faraday2020v2.fits')
XH = dict(B0=0.73, z0=3.0, R0=7.97, RT=5.31)
RSUN, H1 = 8.3, 1.673
BINS = [(0.3, 0.7), (0.7, 1.2), (1.2, 2.5)]
BMIN, NMIN = 10.0, 30
SEED, NBOOT = 2221, 2000


def load_map():
    d = fits.open(MAP)[1].data
    return np.asarray(d['faraday_sky_mean'], float), np.asarray(d['faraday_sky_std'], float)


def mapval(m, l, b):
    return hp.get_interp_val(m, np.radians(90.0 - np.asarray(b)), np.radians(np.asarray(l)))


def pulsars():
    P = PP.read(); out = []
    for p in P:
        if 'RM' not in p or 'RAJ' not in p or 'DECJ' not in p:
            continue
        try:
            ra, dec = PP.sexa(p['RAJ'], True), PP.sexa(p['DECJ'], False)
            dA, dD = p.get('DIST_A', '*'), p.get('DIST_DM', '*')
            d = float(dA) if dA != '*' else (float(dD) if dD != '*' else np.nan)
            rm = float(p['RM'])
            dm = float(p['DM']) if p.get('DM', '*') != '*' else np.nan
        except ValueError:
            continue
        gc = ('GC(' in p.get('ASSOC', '')) or ('GC:' in p.get('ASSOC', ''))
        out.append(dict(name=p.get('PSRJ', ''), ra=ra, dec=dec, d=d, rm=rm, dm=dm, gc=gc, indep=dA != '*'))
    l, b = PP.gal(np.array([o['ra'] for o in out]), np.array([o['dec'] for o in out]))
    for o, li, bi in zip(out, l, b):
        o['l'], o['b'] = float(li), float(bi); o['h'] = float(o['d'] * np.sin(np.radians(bi))) if np.isfinite(o['d']) else np.nan
    return out


def select(P):
    return [p for p in P if not p['gc'] and abs(p['b']) >= BMIN and np.isfinite(p['h']) and BINS[0][0] <= abs(p['h']) < BINS[-1][1]]


def los_fraction(l, b, d, profile, s_inf=40.0, n=4000):
    """Rotation made by the rings within distance d over that to s_inf, along the sight line (l, b) from the Sun."""
    s = np.linspace(0, s_inf, n + 1)[1:] - 0.5 * s_inf / n
    lr, br = np.radians(l), np.radians(b)
    x = -RSUN + s * np.cos(br) * np.cos(lr); y = s * np.cos(br) * np.sin(lr); z = s * np.sin(br)
    R = np.hypot(x, y); az = np.abs(z)
    if profile == 'linear':
        Bp = np.sign(z) * XH['B0'] * (az / XH['z0']) * np.exp(-(az - XH['z0']) / XH['z0'])
    else:
        Bp = np.sign(z) * XH['B0'] * np.exp(-az / XH['z0'])
    Bp = Bp * np.exp(-((R - XH['R0']) / XH['RT']) ** 2)
    phx, phy = -y / R, x / R                          # azimuthal unit vector (sense irrelevant for a ratio)
    ux, uy, uz = np.cos(br) * np.cos(lr), np.cos(br) * np.sin(lr), np.sin(br)
    w = np.exp(-az / H1) * Bp * (phx * ux + phy * uy)
    tot = w.sum()
    return float(w[s <= d].sum() / tot) if tot != 0 else np.nan


def column_fraction(b, d):
    return float(1 - np.exp(-abs(d * np.sin(np.radians(b))) / H1))


def huber_fit(X, y, c=1.345, it=30):
    beta = np.linalg.lstsq(X, y, rcond=None)[0]
    for _ in range(it):
        r = y - X @ beta; s = 1.4826 * np.median(np.abs(r - np.median(r))) or 1.0
        w = np.minimum(1.0, c * s / np.maximum(np.abs(r), 1e-9))
        Xw = X * w[:, None]
        nb = np.linalg.solve(X.T @ Xw, Xw.T @ y)
        if np.allclose(nb, beta, atol=1e-6):
            beta = nb; break
        beta = nb
    return beta


def fit_bin(E, O, rm, rng, nboot=NBOOT):
    X = np.stack([E, O], 1)
    beta = huber_fit(X, rm)
    bs = np.array([huber_fit(X[k], rm[k]) for k in (rng.integers(0, len(rm), len(rm)) for _ in range(nboot))])
    return dict(n=int(len(rm)), fe=float(beta[0]), fo=float(beta[1]), sd_fe=float(bs[:, 0].std()), sd_fo=float(bs[:, 1].std()))


def prepare():
    F, Fs = load_map()
    S = select(pulsars())
    l = np.array([p['l'] for p in S]); b = np.array([p['b'] for p in S])
    Fp, Fm = mapval(F, l, b), mapval(F, l, -b)
    for p, a, c in zip(S, Fp, Fm):
        p['E'], p['O'] = float(0.5 * (a + c)), float(0.5 * (a - c))
        p['F_lin'] = los_fraction(p['l'], p['b'], p['d'], 'linear')
        p['F_step'] = los_fraction(p['l'], p['b'], p['d'], 'step')
        p['u'] = column_fraction(p['b'], p['d'])
    return S


def predicted(S, which):
    """fo predicted for each bin: the same Huber fit on noise-free model RMs (even part scaled by the electron-column fraction)."""
    out = []
    for lo, hi in BINS:
        B = [p for p in S if lo <= abs(p['h']) < hi]
        if len(B) < 5:
            out.append(np.nan); continue
        E = np.array([p['E'] for p in B]); O = np.array([p['O'] for p in B])
        rm = np.array([p['u'] for p in B]) * E + np.array([p[which] for p in B]) * O
        out.append(float(huber_fit(np.stack([E, O], 1), rm)[1]))
    return out


READINGS = {
    'linear': 'the rings rise from zero at the disc, as fitted: the radial current is spread through the lower halo',
    'disc': 'the rings are full at the disc: the radial current runs in a sheet in or near the disc',
    'local': 'the odd rotation is made within 0.3 kpc of the Sun: local gas, not the halo rings'}


def decide(fo, sd, n, preds):
    """preds: {'linear': [..], 'disc': [..], 'local': [1, 1, 1]}.  chi2 of the measured fo against each over bands with >= 30 pulsars."""
    from scipy.stats import chi2
    ok = [k for k in range(len(BINS)) if n[k] >= NMIN]
    if len(ok) < 2:
        return 'not tested (fewer than two height bins with 30 pulsars)', {}
    c = {m: float(sum(((fo[k] - p[k]) / sd[k]) ** 2 for k in ok)) for m, p in preds.items()}
    lim, lim_bad = chi2.ppf(0.99, len(ok)), chi2.ppf(0.999, len(ok))
    if all(v > lim_bad for v in c.values()):
        return 'none of the three readings fits', c
    best = min(c, key=c.get)
    if c[best] <= lim and all(c[m] - c[best] >= 9 for m in c if m != best):
        return READINGS[best], c
    return 'unresolved', c


def sample():
    S = prepare()
    pl, ps = predicted(S, 'F_lin'), predicted(S, 'F_step')
    rows = []
    for (lo, hi), a, c in zip(BINS, pl, ps):
        B = [p for p in S if lo <= abs(p['h']) < hi]
        rows.append(dict(bin=[lo, hi], n=len(B), north=sum(1 for p in B if p['b'] > 0), indep=sum(1 for p in B if p['indep']),
                         rms_O=float(np.std([p['O'] for p in B])), rms_E=float(np.std([p['E'] for p in B])),
                         corr_EO=float(np.corrcoef([p['E'] for p in B], [p['O'] for p in B])[0, 1]),
                         fo_pred_linear=a, fo_pred_step=c, column_fraction_median=float(np.median([p['u'] for p in B]))))
    out = dict(n=len(S), bins=rows)
    json.dump(out, open(os.path.join(HERE, 'sample.json'), 'w'), indent=1)
    print(json.dumps(out, indent=1))


def synthetic():
    """Simulated pulsar RMs at the real positions and heights from each reading (even part scaled by the column fraction), with
    25% scatter in distance and noise of 20 or 60 rad/m^2 (pulsars sample nearby ionized gas the smoothed sky does not); at 60,
    also a uniform 0.3 uG vertical field, an odd part that follows the electron column.  300 bootstrap draws per fit here (2,000 in
    the run).  How often does the rule pick the true reading, and how precise is fo?"""
    S = prepare(); rng = np.random.default_rng(7)
    preds = dict(linear=predicted(S, 'F_lin'), disc=predicted(S, 'F_step'), local=[1.0] * len(BINS))
    res = {}
    for truth in ('linear', 'disc', 'local'):
        for noise, vert in ((20.0, 0.0), (60.0, 0.0), (60.0, 0.3)):
            picks, sds = {}, []
            for trial in range(30):
                fo, sd, n = [], [], []
                for lo, hi in BINS:
                    B = [p for p in S if lo <= abs(p['h']) < hi]
                    E = np.array([p['E'] for p in B]); O = np.array([p['O'] for p in B])
                    dscale = np.exp(rng.normal(0, 0.25, len(B)))
                    if truth == 'local':
                        ftrue = np.ones(len(B))
                    else:
                        ftrue = np.array([los_fraction(p['l'], p['b'], p['d'] * k, 'linear' if truth == 'linear' else 'step') for p, k in zip(B, dscale)])
                    u = np.array([column_fraction(p['b'], p['d'] * k) for p, k in zip(B, dscale)])
                    zsign = np.sign([p['b'] for p in B])
                    rm = u * E + ftrue * O + vert * 0.812 * 25.0 * u * zsign + rng.normal(0, noise, len(B))
                    f = fit_bin(E, O, rm, np.random.default_rng(trial), nboot=300)
                    fo.append(f['fo']); sd.append(f['sd_fo']); n.append(f['n'])
                sds.append(sd)
                dec = decide(fo, sd, n, preds)[0].split(':')[0]
                picks[dec] = picks.get(dec, 0) + 1
            key = f'{truth}_noise{int(noise)}_vertical{vert}'
            res[key] = dict(picks=picks, median_sd_fo=[float(x) for x in np.median(np.array(sds), 0)])
            print(key, res[key], flush=True)
    json.dump(dict(predictions=preds, outcomes=res), open(os.path.join(HERE, 'synthetic.json'), 'w'), indent=1)


def run():
    S = prepare(); rng = np.random.default_rng(SEED)
    preds = dict(linear=predicted(S, 'F_lin'), disc=predicted(S, 'F_step'), local=[1.0] * len(BINS))
    bins = []
    for (lo, hi) in BINS:
        B = [p for p in S if lo <= abs(p['h']) < hi]
        f = fit_bin(np.array([p['E'] for p in B]), np.array([p['O'] for p in B]), np.array([p['rm'] for p in B]), rng)
        f['bin'] = [lo, hi]; bins.append(f)
    dec, chi = decide([b['fo'] for b in bins], [b['sd_fo'] for b in bins], [b['n'] for b in bins], preds)
    out = dict(n=len(S), bins=bins, predictions=preds, chi2=chi, decision=dec)
    json.dump(out, open(os.path.join(HERE, 'results.json'), 'w'), indent=1)
    print(json.dumps(out, indent=1))


if __name__ == '__main__':
    {'sample': sample, 'synthetic': synthetic, 'run': run}[sys.argv[1]]()
