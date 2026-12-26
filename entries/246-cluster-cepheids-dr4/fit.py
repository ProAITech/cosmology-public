# -*- coding: utf-8 -*-
"""Workbench Entry 246 (in preparation): the Cepheid anchor of H0 from open-cluster parallaxes on Gaia DR4.
Input: Riess et al. 2022 (ApJL 938, 36; arXiv:2208.01045), Tables 1 and 2 from the arXiv source (data/riess2022/, tarball
arxiv_2208.01045_src.tgz, 734,834 bytes, sha256 ac09697a...; bigtable_cluster.tex and bigtable_cc2.tex copied from it).
The fit (their eq. 4): chi2 = sum (pi_i - pi_phot,i(M) + zp)^2 / s_i^2 + (zp / s_zp)^2, with
pi_phot = 10^(-0.2 (mu - 10)) mas, mu = m_H^W - (M + b_W (logP - 1) + Z_W ([Fe/H] + 0.06)), b_W = -3.299, Z_W = -0.217,
s_i^2 = (0.4605 pi_phot e_m)^2 + (0.4605 pi_phot s_IS)^2 + e_pi^2, s_IS = 0.060 mag, s_zp = 5 uas (their choices).
Run from the repository root:  .venv/bin/python -I entries/246-cluster-cepheids-dr4/fit.py rehearse"""
import json, os, re, sys
import numpy as np
from scipy.optimize import minimize
ROOT = os.path.abspath(os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', '..'))
BW, ZW, SIS, SZP = -3.299, -0.217, 0.060, 0.005


def tables():
    t1 = open(os.path.join(ROOT, 'data', 'riess2022', 'bigtable_cluster.tex')).read()
    t2 = open(os.path.join(ROOT, 'data', 'riess2022', 'bigtable_cc2.tex')).read()
    cl = {}
    for l in t1.split('\\startdata')[1].split('\\enddata')[0].split('\n'):
        p = [x.strip() for x in l.replace('\\\\', '').split('&')]
        if len(p) < 10:
            continue
        name = re.sub(r'\$.*?\$', '', p[0]).strip()
        cl[p[1]] = dict(cluster=name, ra=float(p[2]), dec=float(p[3]), n=int(p[4]), size=p[5].replace('$', ''), plx=float(p[6]) / 1000,
                        stat=None if p[7] == '--' else float(p[7]) / 1000, ac=None if p[8] == '--' else float(p[8]) / 1000, tot=float(p[9]) / 1000)
    ce = {}
    for l in t2.split('\\startdata')[1].split('\\enddata')[0].split('\n'):
        p = [x.strip() for x in l.replace('\\\\', '').split('&')]
        if len(p) < 15:
            continue
        ce[p[0]] = dict(logP=float(p[1]), mHW=float(p[8]), e_mHW=float(p[9]), feh=float(p[10]), pi_r22=float(p[11]) / 1000, cluster=p[13], sample=p[14])
    for k in ce:
        ce[k].update(cl[k])
    return ce


def fit(names, plx, eplx, ce, szp=SZP, fix_zp=None):
    m = np.array([ce[n]['mHW'] for n in names]); em = np.array([ce[n]['e_mHW'] for n in names])
    lp = np.array([ce[n]['logP'] for n in names]); oh = np.array([ce[n]['feh'] for n in names]) + 0.06
    plx, eplx = np.asarray(plx), np.asarray(eplx)

    def chi2(p):
        M, zp = p[0], (p[1] if fix_zp is None else fix_zp)
        pp = 10 ** (-0.2 * (m - (M + BW * (lp - 1) + ZW * oh) - 10))
        s2 = (0.4605 * pp * em) ** 2 + (0.4605 * pp * SIS) ** 2 + eplx ** 2
        c = ((plx - pp + zp) ** 2 / s2).sum()
        return c + ((zp / szp) ** 2 if (fix_zp is None and szp) else 0.0)
    x0 = [-5.9, 0.0] if fix_zp is None else [-5.9]
    r = minimize(chi2, x0, method='Nelder-Mead', options=dict(xatol=1e-7, fatol=1e-9, maxiter=20000))
    # errors from the numerical Hessian
    k = len(r.x); h = np.array([1e-3, 1e-4][:k]); H = np.zeros((k, k))
    for i in range(k):
        for j in range(k):
            ei = np.eye(k)[i] * h[i]; ej = np.eye(k)[j] * h[j]
            H[i, j] = (chi2(r.x + ei + ej) - chi2(r.x + ei - ej) - chi2(r.x - ei + ej) + chi2(r.x - ei - ej)) / (4 * h[i] * h[j])
    C = np.linalg.inv(H / 2)
    out = dict(M=float(r.x[0]), e_M=float(np.sqrt(C[0, 0])), chi2=float(r.fun), n=len(names))
    if k == 2:
        out.update(zp_uas=float(r.x[1] * 1e3), e_zp_uas=float(np.sqrt(C[1, 1]) * 1e3))
    return out


def rehearse():
    ce = tables(); names = sorted(ce)
    plx = [ce[n]['plx'] for n in names]; e = [ce[n]['tot'] for n in names]
    r2 = fit(names, plx, e, ce); r1 = fit(names, plx, e, ce, fix_zp=0.0)
    gold = [n for n in names if ce[n]['sample'] == 'Gold']
    r2g = fit(gold, [ce[n]['plx'] for n in gold], [ce[n]['tot'] for n in gold], ce)
    r10 = fit(names, plx, e, ce, szp=0.010)
    out = dict(published=dict(fit2_GS=dict(M=-5.902, e_M=0.026, zp=-3, e_zp=4), fit1_GS=dict(M=-5.890, e_M=0.018), fit2_G=dict(M=-5.907, e_M=0.024, zp=-4),
                              szp10=dict(M=-5.923, e_M=0.034, zp=-8, e_zp=7)),
               reproduced=dict(fit2_GS=r2, fit1_GS=r1, fit2_G=r2g, szp10=r10), n=len(names), gold=len(gold))
    json.dump(out, open(os.path.join(os.path.dirname(os.path.abspath(__file__)), 'rehearsal_table.json'), 'w'), indent=1); print(json.dumps(out, indent=1))


if __name__ == '__main__':
    {'rehearse': rehearse}[sys.argv[1]]()
