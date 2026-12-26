"""Workbench Entry 247: does MOND predict the lensing-halo flattening Euclid DR1 measures around early-type galaxies?

Rule frozen in Workbench section 247 (id mondflat), 9 December 2026, before this calculation was run.
Measurement: Euclid Collaboration: Csizi et al. 2026, arXiv:2612.06413 (ref 770), f_h = 0.145 +/- 0.015 for early types,
per-bin values, fit ranges (40 h^-1 kpc to the shaded outer edge) and the best-fit Delta Sigma curve at 55 and 130 h^-1 kpc
read from its Fig. 6 (dr1_halo_shape_results_earlytype.png in the arXiv source; pixel calibration from the axis ticks).
Sizes: van der Wel et al. 2014 (ref 771), early types, Table 1. Concentration: Duffy et al. 2008 (ref 772), c200c.
Sersic deprojection: Lima Neto, Gerbal & Marquez 1999 (ref 773).

The calculation was added after the rule was committed (e53af3d) and published (Workbench v353).
Run from code/:  ../.venv/bin/python -I mond_halo_flattening.py   -> mond_halo_flattening.json
"""
# Inputs read from the published figure (h^-1 kpc; h M_sun/pc^2), before the rule:
# bin: (zc, logM*, f_h, sigma, r_out, DeltaSigma(55), DeltaSigma(130))
BINS = {
    1: (0.3, 10.25, 0.200, 0.0485, 125.2, 27.6, 9.8),
    2: (0.3, 10.75, 0.141, 0.0365, 154.4, 43.2, 16.8),
    3: (0.3, 11.25, 0.165, 0.0425, 213.7, 77.1, 34.7),
    7: (0.5, 10.25, 0.178, 0.0700, 117.3, 28.0, 9.9),
    8: (0.5, 10.75, 0.109, 0.0335, 145.4, 46.1, 18.1),
    9: (0.5, 11.25, 0.152, 0.0325, 207.3, 85.3, 39.6),
    13: (0.7, 10.25, 0.638, 0.2770, 117.3, 34.7, 12.6),
    14: (0.7, 10.75, 0.051, 0.0520, 143.3, 53.6, 21.5),
    15: (0.7, 11.25, 0.179, 0.0435, 194.3, 91.7, 42.6),
}

import json, sys
import numpy as np
from scipy.integrate import cumulative_trapezoid as ctz
from scipy.optimize import minimize_scalar

G = 4.30091e-6           # kpc (km/s)^2 / Msun
A0 = 3703.0              # 1.2e-10 m/s^2 in (km/s)^2 / kpc
H = 0.67
FH, FH_ERR = 0.145, 0.015
r = np.logspace(-3, 4.8, 9000); lr = np.log(r)
R = np.logspace(-1.3, 3.6, 700); lR = np.log(R)
T = np.linspace(-12, 12, 2400)
_RR = np.sqrt(R[:, None]**2 * (1 + np.sinh(T)[None, :]**2)); _LRR = np.log(_RR); _W = R[:, None] * np.cosh(T)[None, :]


def nu_rar(y):
    return 1.0 / (1.0 - np.exp(-np.sqrt(y)))


def cum0(f):
    return np.concatenate([[0], ctz(f * r, lr)])


def tail(f):
    c = cum0(f); return c[-1] - c


def effective(rho0, rho2, ye=0.0):
    """QUMOND effective density to first order in the quadrupole (Workbench section 247)."""
    M = 4 * np.pi * cum0(rho0 * r**2); G0 = G * M / r**2
    P2 = -(4 * np.pi * G / 5) * (r**-3 * cum0(rho2 * r**4) + r**2 * tail(rho2 / r))
    dP2 = np.gradient(P2, r)
    y = np.sqrt((G0 / A0)**2 + ye**2)
    n = nu_rar(y)
    L = np.gradient(np.log(n), lr) / np.gradient(np.log(y), lr)
    e0 = np.gradient(r**2 * n * G0, r) / r**2 / (4 * np.pi * G)
    e2 = (np.gradient(r**2 * n * (1 + L) * dP2, r) / r**2 - 6 * n * P2 / r**2) / (4 * np.pi * G)
    return e0, e2


def project(rho0, rho2):
    """Edge-on projection: Sigma_0(R) and the cos(2 phi) coefficient Sigma_2(R), phi from the major axis."""
    f0 = np.interp(_LRR, lr, rho0, right=0); f2 = np.interp(_LRR, lr, rho2, right=0)
    S0 = np.trapezoid(f0 * _W, T, axis=1); S2 = -0.75 * R**2 * np.trapezoid(f2 / _RR**2 * _W, T, axis=1)
    return S0, S2


def shear(S0, S2):
    """Delta Sigma_0 and the quadrupoles Gamma_t2, Gamma_x2 (Euclid's convention; van Uitert et al. 2017)."""
    c0 = np.concatenate([[0], ctz(S0 * R**2, lR)]) + S0[0] * R[0]**2 / 2
    dS = 2 * c0 / R**2 - S0
    I3 = np.concatenate([[0], ctz(S2 * R**4, lR)]); c = np.concatenate([[0], ctz(S2, lR)]); I1 = c[-1] - c
    psi = -0.5 * (I3 / R**2 + R**2 * I1); dpsi = np.gradient(psi, R)
    return dS, dpsi / R - 4 * psi / R**2 - S2, 2 * dpsi / R - 2 * psi / R**2


def sersic(M, Re, n):
    b = 2 * n - 1 / 3 + 0.009876 / n; p = 1 - 0.6097 / n + 0.05463 / n**2
    x = r / Re; rho = x**-p * np.exp(-b * x**(1 / n))
    return rho * M / (4 * np.pi * cum0(rho * r**2)[-1])


def hernquist(M, Re):
    a = Re / 1.8153
    return M * a / (2 * np.pi * r * (r + a)**3)


def beta_gas(M, rc, rcut):
    rho = (1 + (r / rc)**2)**-0.75 * (r < rcut)
    return rho * M / (4 * np.pi * cum0(rho * r**2)[-1])


def size(z, logM):
    t = (z - 0.25) / 0.5
    logA = 0.60 + (0.42 - 0.60) * t; al = 0.75 + (0.71 - 0.75) * t
    return 10**logA * (10**logM / 5e10)**al


def rho_crit(z):
    return 277.5 * H**2 * (0.31 * (1 + z)**3 + 0.69)   # Msun / kpc^3


def nfw(M200, z):
    c = 5.71 * (M200 * H / 2e12)**-0.084 * (1 + z)**-0.47
    r200 = (3 * M200 / (4 * np.pi * 200 * rho_crit(z)))**(1 / 3); rs = r200 / c
    x = r / rs; rho = 1 / (x * (1 + x)**2) * (r < 20 * r200)
    m = 4 * np.pi * cum0(rho * r**2)
    return rho * M200 / np.interp(r200, r, m), r200


DELTA = 0.1   # intrinsic flattening used for the first-order calculation (results are linear in it)


def predict(bin_, profile='sersic4', place='A', dRe=0.0, rc=10.0, ye=0.0, weights='R2'):
    z, logM, fh, sig, rout_h, d55, d130 = bin_
    Ms = 10**logM; Re = size(z, logM) * 10**dRe
    if profile == 'sersic4': st = sersic(Ms, Re, 4)
    elif profile == 'sersic6': st = sersic(Ms, Re, 6)
    else: st = hernquist(Ms, Re)
    st2 = (2 / 3) * DELTA * r * np.gradient(st, r)
    S0s, S2s = project(st, st2)
    eps = np.interp(Re, R, S2s / (-R * np.gradient(S0s, R)))           # light ellipticity, Euclid convention
    Rin, Rout = 40 / H, rout_h / H
    sel = (R >= Rin) & (R <= Rout)
    Rd = np.array([55, 130]) / H; Dd = np.array([d55, d130]) * H * 1e6   # Msun / kpc^2

    def model(x):
        if place == 'A':
            rho0 = st + beta_gas(x * Ms, rc, 3 * Rout) if x > 0 else st; rho2 = st2
        elif place == 'B':
            rho0 = st * (1 + x); rho2 = st2 * (1 + x)
        else:
            rho0, rho2 = st, st2
        e0, e2 = effective(rho0, rho2, ye)
        S0, S2 = project(e0, e2)
        return shear(S0, S2)

    def miss(lx):
        dS = model(10**lx)[0]
        return np.sum(np.log(np.interp(Rd, R, dS) / Dd)**2)

    if place in ('A', 'B'):
        o = minimize_scalar(miss, bounds=(-2, 1.5), method='bounded', options={'xatol': 0.01})
        x = 10**o.x
    else:
        x = 0.0
    dS, Gt, Gx = model(x)
    AM = (Gt + Gx) / 4 / eps
    w = R[sel]**2 if weights == 'R2' else np.ones(sel.sum())

    def nfw_fit(lm):
        rho, _ = nfw(10**lm, z); d = shear(*project(rho, np.zeros_like(r)))[0]
        return np.sum(w * (d[sel] - dS[sel])**2 / dS[sel]**2)
    o2 = minimize_scalar(nfw_fit, bounds=(11, 15), method='bounded', options={'xatol': 0.005})
    rho, r200 = nfw(10**o2.x, z)
    S0n, _ = project(rho, np.zeros_like(r)); S2n = -R * np.gradient(S0n, R)
    dSn, Gtn, Gxn = shear(S0n, S2n)
    AN = (Gtn + Gxn) / 4
    f = np.sum(w * AM[sel] * AN[sel]) / np.sum(w * AN[sel]**2)
    match = np.interp(Rd, R, dS) / Dd
    return dict(f_h=round(float(f), 4), extra_over_stars=round(float(x), 3), Re_kpc=round(float(Re), 2),
                eps_check=round(float(eps / (DELTA / 2)), 4), nfw_logM200=round(float(o2.x), 3),
                nfw_r200_h_kpc=round(float(r200 * H), 1), dS_match_55_130=[round(float(m), 3) for m in match],
                local_f=[[int(round(q * H)), round(float(np.interp(q, R, AM / np.where(AN != 0, AN, np.nan))), 4)] for q in (Rin, (Rin * Rout)**0.5, Rout)])


def combine(fs):
    w = np.array([1 / BINS[k][3]**2 for k in BINS]); f = np.array([fs[k] for k in BINS])
    meas = np.array([BINS[k][2] for k in BINS]); sig = np.array([BINS[k][3] for k in BINS])
    return dict(F=round(float(np.sum(w * f) / np.sum(w)), 4), chi2_9bins=round(float(np.sum(((meas - f) / sig)**2)), 2))


def run(tag, **kw):
    out = {k: predict(BINS[k], **kw) for k in BINS}
    c = combine({k: out[k]['f_h'] for k in out})
    print(tag, c, ' '.join('%d:%.3f' % (k, out[k]['f_h']) for k in out), flush=True)
    return dict(bins=out, **c)


if __name__ == '__main__':
    # check: the measured combination from the published per-bin values
    meas = combine({k: BINS[k][2] for k in BINS}); print('published per-bin values combine to', meas['F'])
    res = dict(what='Workbench Entry 247 (section 247, mondflat): QUMOND prediction of Euclid DR1 f_h for early-type lenses; rule frozen before this run.',
               measured=dict(f_h=FH, err=FH_ERR, recombined=meas['F']))
    res['baseline_A_round_gas'] = run('A', place='A')
    res['baseline_B_flattened'] = run('B', place='B')
    FA, FB = res['baseline_A_round_gas']['F'], res['baseline_B_flattened']['F']
    if FB < 0.10: verdict = 'disfavoured: Euclid flattening disfavours MOND at >= 3 sigma on these baryons'
    elif FA >= 0.115: verdict = 'predicted: MOND predicts the measured flattening; not a discriminating test'
    else: verdict = 'not decisive: depends on where the extra baryons sit'
    res['decision'] = dict(F_A=FA, F_B=FB, verdict=verdict)
    print('DECISION', res['decision'], flush=True)
    res['reported'] = {}
    res['reported']['stars_only'] = run('stars only', place='none')
    for tag, kw in (('sersic6_A', dict(profile='sersic6', place='A')), ('sersic6_B', dict(profile='sersic6', place='B')),
                    ('hernquist_A', dict(profile='hernquist', place='A')), ('hernquist_B', dict(profile='hernquist', place='B')),
                    ('Re_plus0.1_A', dict(place='A', dRe=0.1)), ('Re_minus0.1_A', dict(place='A', dRe=-0.1)),
                    ('Re_plus0.1_B', dict(place='B', dRe=0.1)), ('Re_minus0.1_B', dict(place='B', dRe=-0.1)),
                    ('gas_core50_A', dict(place='A', rc=50.0)), ('efe0.02_A', dict(place='A', ye=0.02)), ('efe0.02_B', dict(place='B', ye=0.02)),
                    ('uniform_weights_A', dict(place='A', weights='flat')), ('uniform_weights_B', dict(place='B', weights='flat'))):
        res['reported'][tag] = run(tag, **kw)
    json.dump(res, open('mond_halo_flattening.json', 'w'), indent=1)
    print('wrote mond_halo_flattening.json')
