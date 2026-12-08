# -*- coding: utf-8 -*-
"""Entry 214 (power study, no frozen rule): how well can Quaia's redshift slices tell a faster Sun from a fixed added dipole?
Mock pixel counts from Quaia's selection function (S >= 0.5, |b| >= 30 deg), eight equal slices, Entry 55's predicted slice
dipoles for a Quaia-like sample, a faster Sun (k = 2.3) or the CMB speed plus a fixed added dipole of the same whole-sample size;
pixel overdispersion phi = 1.0 (Poisson) or 1.6 (gamma-Poisson); slice sizes from the masked G < 20.0 and G < 20.5 samples
(positions only; no dipole of the catalogue is computed) and ten times G < 20.5.  Reports the median Delta = chi2_fast - chi2_add
under each truth and how often |Delta| >= 4 picks the right one.  Uses dipole_slices.py's fit.
Run from the repository root:  .venv/bin/python -I entries/214-quaia-dipole-slices/power.py   (writes power.json)
"""
import json, os, sys
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
import dipole_slices as M

rng = np.random.default_rng(20261215)
bpix = M.pix_b()
Dk = M.BETA * np.array([8.8, 6.3, 5.1, 4.2, 3.2, 2.1, 0.6, -2.4])
a_add = M.BETA * 1.3 * 3.49
out = {}
for g in (20.0, 20.5):
    S = M.selection(g); m = (S >= 0.5) & (np.abs(bpix) >= 30)
    D = M.load(g); Dm, _ = M.masked(D, S, bpix, 0.5, 30.0); Nall = len(Dm['ra'])
    for mult in ((1, 10) if g == 20.5 else (1,)):
        for phi in (1.0, 1.6):
            key = 'G%.1f_x%d_phi%.1f' % (g, mult, phi); res = {}
            for name, dtrue in (('fast', 2.3 * Dk), ('added', Dk + a_add)):
                Ds = []
                for it in range(100):
                    dp, ep = [], []
                    for i in range(8):
                        mu = S * (1 + M.NPIX @ (dtrue[i] * M.NCMB)); mu = mu / mu[m].sum() * (Nall * mult / 8)
                        lam = rng.gamma(1 / (phi - 1), (phi - 1) * mu) if phi > 1 else mu
                        c = rng.poisson(lam); c[~m] = 0
                        f = M.fit(c, S, m); dp.append(f['d_par']); ep.append(f['e_par'])
                    Ds.append(M.hypotheses(dp, ep, Dk)['Delta'])
                Ds = np.array(Ds)
                res[name] = dict(Delta_median=float(np.median(Ds)), right=float(np.mean(Ds <= -4) if name == 'fast' else np.mean(Ds >= 4)),
                                 wrong=float(np.mean(Ds >= 4) if name == 'fast' else np.mean(Ds <= -4)))
            out[key] = dict(N=int(Nall * mult), per_slice=int(Nall * mult / 8), **res)
            print(key, json.dumps(out[key]))
json.dump(out, open(os.path.join(HERE, 'power.json'), 'w'), indent=1)
