# -*- coding: utf-8 -*-
"""Entry 240: what the standard model expects the independent DESI contrast to be (positions only).
For a group picked from a sparse sample, the expected true contrast in its volume is the regression of truth on what was seen:
E[delta_true | delta_SDSS] = s2 / (s2 + 1/E_SDSS) x delta_SDSS, with s2 = b^2 sigma_V^2 the variance of the quasar overdensity
averaged over the group's own volume (padded hull), from linear theory: Eisenstein & Hu (1998) no-wiggle P(k), Omega_m 0.315,
Omega_b 0.049, h 0.674, n_s 0.965, sigma_8 0.811, growth to the group's z, quasar bias b(z) = 0.278((1+z)^2 - 6.565) + 2.393
(Laurent et al. 2017).  sigma_V^2 = mean of xi(|x - y|) over pairs of 1,500 uniform points in the volume.  rho_LCDM is the
volume-weighted stack of these ratios, to set beside the measured rho of lqg_desi.py.
Run from the repository root:  .venv/bin/python -I entries/240-quasar-groups/lcdm_expect.py   (writes lcdm_expect.json)
"""
import json, os, sys
import numpy as np
from scipy.integrate import quad
from scipy.special import spherical_jn
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
import lqg_desi as L  # noqa: E402
h, Om, Ob, ns, s8 = 0.674, 0.315, 0.049, 0.965, 0.811


def T_eh(k):  # k in 1/Mpc; no-wiggle Eisenstein & Hu 1998
    om = Om * h * h; ob = Ob * h * h; fb = Ob / Om; th = 2.7255 / 2.7
    s = 44.5 * np.log(9.83 / om) / np.sqrt(1 + 10 * ob ** 0.75)
    a = 1 - 0.328 * np.log(431 * om) * fb + 0.38 * np.log(22.3 * om) * fb ** 2
    G = om / h * (a + (1 - a) / (1 + (0.43 * k * s) ** 4)) * h
    q = k / h * th ** 2 / (G / h)
    L0 = np.log(2 * np.e + 1.8 * q); C0 = 14.2 + 731 / (1 + 62.5 * q)
    return L0 / (L0 + C0 * q * q)


k = np.logspace(-4, 1.5, 4000); P0 = k ** ns * T_eh(k) ** 2
W = lambda x: 3 * (np.sin(x) - x * np.cos(x)) / x ** 3
R8 = 8 / h; A = s8 ** 2 / np.trapezoid(k ** 2 * P0 * W(k * R8) ** 2 / (2 * np.pi ** 2), k); P = A * P0
D = lambda z: (lambda g: g(z) / g(0))(lambda zz: (1 / (1 + zz)) * (lambda om: 2.5 * om / (om ** (4 / 7) - (1 - om) + (1 + om / 2) * (1 + (1 - om) / 70)))(Om * (1 + zz) ** 3 / (Om * (1 + zz) ** 3 + 1 - Om)))
r_grid = np.linspace(0.5, 1500, 1500)
xi0 = np.array([np.trapezoid(k ** 2 * P * np.sinc(k * r / np.pi) * np.exp(-(k * 0.5) ** 2), k) / (2 * np.pi ** 2) for r in r_grid])
bq = lambda z: 0.278 * ((1 + z) ** 2 - 6.565) + 2.393

fp = {(r['n'], round(r['z'], 3)): r for r in json.load(open(os.path.join(HERE, 'footprint.json')))['rows']}
G, Q, X = L.groups(); rng = np.random.default_rng(20261241); out = []
for g in G:
    f = fp[(g['n'], round(g['z'], 3))]
    Pp = L.mc_points(g, rng, 1500); d = np.sqrt(((Pp[:, None, :] - Pp[None, :, :]) ** 2).sum(-1))[np.triu_indices(1500, 1)]
    xi = np.interp(d * (h / 0.70), r_grid, xi0)      # chm coordinates use h = 0.70
    s2 = (bq(g['z']) * D(g['z'])) ** 2 * xi.mean()
    reg = s2 / (s2 + 1 / f['E_sdss'])
    out.append(dict(n=g['n'], z=g['z'], cov_desi=f['cov_desi'], cov_dr7=f['cov_dr7'], m_in=f['m_in'], sigma_V=float(np.sqrt(max(s2, 0))), E_sdss=f['E_sdss'], delta_sdss=f['delta_sdss'],
                    regression=float(reg), expected_delta_desi=float(reg * f['delta_sdss'])))
use = [o for o in out if o['cov_desi'] >= L.CFG['cov_desi'] and o['cov_dr7'] >= L.CFG['cov_dr7']]
E_s = sum(o['E_sdss'] for o in use); dS = sum(o['m_in'] for o in use) / E_s - 1
exp_D = sum(o['expected_delta_desi'] * o['E_sdss'] for o in use) / E_s
res = dict(groups_used=len(use), stack_delta_sdss=dS, expected_stack_delta_desi=exp_D, rho_LCDM=exp_D / dS,
           sigma_V_median=float(np.median([o['sigma_V'] for o in use])),
           key={name: [o for o in out if o['n'] == n and abs(o['z'] - z) < 0.002][0] for name, n, z in L.KEY}, rows=out)
json.dump(res, open(os.path.join(HERE, 'lcdm_expect.json'), 'w'), indent=1)
print(json.dumps({k_: v for k_, v in res.items() if k_ != 'rows'}, indent=1))
