# -*- coding: utf-8 -*-
"""Workbench Entry 232, after the frozen result (k = -6.6 against the misaligned null -4.9 +- 7.8, t = -0.22): checks chosen after
the result, all with the frozen misaligned-template null (bridge_possum.null_k; 300 draws each).
  1. high-pass radius 0.5, 1.5, 2, 3 deg, and none (Entry 208's statistic on POSSUM: RM = a + b s + c x + k T, raw values);
  2. the SMC and LMC halves of the box (s below / above s_LMC / 2) at 1 deg;
  3. why the real null is wider than the synthetic one: the robust scatter of the high-passed RM in the box and in the control,
     against the synthetic skies' (4 and 7 rad/m^2 foregrounds);
  4. the 95% upper bound on |excess| at 1 deg as a share of the claim, and B_par for the clumps at the 95% bound.
Run from the repository root:  .venv/bin/python -I entries/232-bridge-possum/posthoc.py
"""
import json, os, sys
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
import bridge_possum as bp   # noqa: E402
bh = bp.bh


def mad(a):
    a = a[np.isfinite(a)]
    return float(1.4826 * np.median(np.abs(a - np.median(a))))


def main():
    D, TM, F, box, s, x, ctrl, nb0, T_all, sL = bp.setup()
    rm = bp.load(True)['rm']; ib = np.nonzero(box)[0]; ic = np.nonzero(ctrl)[0]
    g = np.random.default_rng(bp.CFG['seed'] + 101); out = {}
    R0 = json.load(open(os.path.join(HERE, 'results.json')))['results']
    # 1. radii
    rad = {}
    for r in (0.5, 1.0, 1.5, 2.0, 3.0):
        bp.CFG['r_hp'] = r; nb = bp.neighbours(D)
        rb = bp.highpass(rm, ib, nb); Tb = bp.highpass(T_all, ib, nb)
        k, n, rho = bp.statistic(rb, Tb); nk = bp.null_k(rb, TM, D, box, s, x, sL, nb, T_all, g, 300)
        rad[str(r)] = dict(k=k, n=n, null_mean=float(nk.mean()), null_sd=float(nk.std(ddof=1)), t=float((k - nk.mean()) / nk.std(ddof=1)),
                           excess=float(k - nk.mean()), T_hp_sd=float(np.nanstd(Tb)), rm_hp_mad=mad(rb))
        print('r', r, json.dumps(rad[str(r)]), flush=True)
    bp.CFG['r_hp'] = 1.0; nb = bp.neighbours(D)
    # none: Entry 208's plane + k T fit on raw values, misaligned null
    def k_plane(Tvals):
        X = np.column_stack([np.ones(len(ib)), s[ib], x[ib], Tvals]); return float(bh.huber_fit(X, rm[ib])[3])
    k_raw = k_plane(T_all[ib]); nk = []
    for _ in range(300):
        ds = g.uniform(bp.CFG['ds_min'], sL - bp.CFG['ds_min']); sg = g.choice([-1, 1])
        nk.append(k_plane(TM.T(np.mod(s[ib] + ds, sL), sg * x[ib])))
    nk = np.array(nk)
    rad['none'] = dict(k=k_raw, n=int(len(ib)), null_mean=float(nk.mean()), null_sd=float(nk.std(ddof=1)), t=float((k_raw - nk.mean()) / nk.std(ddof=1)),
                       excess=float(k_raw - nk.mean()), note="Entry 208's statistic (plane + k T, raw values) on POSSUM, misaligned-template null")
    print('none', json.dumps(rad['none']), flush=True)
    out['radii'] = rad
    # 2. halves at 1 deg
    rb = bp.highpass(rm, ib, nb); Tb = bp.highpass(T_all, ib, nb); halves = {}
    for name, sel in (('SMC half', s[ib] < sL / 2), ('LMC half', s[ib] >= sL / 2)):
        rbh = np.where(sel, rb, np.nan); k, n, rho = bp.statistic(rbh, Tb)
        nk = []
        for _ in range(300):
            ds = g.uniform(bp.CFG['ds_min'], sL - bp.CFG['ds_min']); sg = g.choice([-1, 1])
            Tm = bp.misaligned_T(TM, D, box, s, x, sL, ds, sg, T_all); nk.append(bp.statistic(rbh, bp.highpass(Tm, ib, nb))[0])
        nk = np.array(nk)
        halves[name] = dict(k=k, n=n, null_mean=float(nk.mean()), null_sd=float(nk.std(ddof=1)), t=float((k - nk.mean()) / nk.std(ddof=1)))
        print(name, json.dumps(halves[name]), flush=True)
    out['halves'] = halves
    # 3. scatter
    rc = bp.highpass(rm, ic, nb)
    out['scatter'] = dict(box_rm_hp_mad=mad(rb), box_rm_hp_sd=float(np.nanstd(rb)), ctrl_rm_hp_mad=mad(rc), ctrl_rm_hp_sd=float(np.nanstd(rc)),
                          box_err_median=float(np.median(D['e'][ib])), ctrl_err_median=float(np.median(D['e'][ic])),
                          box_frac_beyond_3mad=float(np.mean(np.abs(rb[np.isfinite(rb)] - np.nanmedian(rb)) > 3 * mad(rb))))
    import healpy as hp
    ell = np.arange(3 * 1024); clv = np.zeros(len(ell)); clv[2:] = ell[2:] ** -2.5 * (1 - np.exp(-(ell[2:] / 90.0) ** 4))
    np.random.seed(bp.CFG['seed'] + 3); m = hp.synfast(clv, 1024, fwhm=np.radians(5 / 60)); m /= m.std()
    gg = np.random.default_rng(1)
    for fg in (4.0, 7.0):
        sim = fg * hp.get_interp_val(m, D['l'], D['b'], lonlat=True) + gg.normal(0, 1, len(D['l'])) * np.sqrt(16 + D['e'] ** 2)
        out['scatter'][f'synthetic_fg{fg}_box_mad'] = mad(bp.highpass(sim, ib, nb))
    print('scatter', json.dumps(out['scatter']), flush=True)
    # 4. bound
    r1 = R0; ex = r1['k'] - r1['null_mean']; sd = r1['null_sd']
    up = ex - 1.645 * sd      # most negative excess allowed at 95% (one-sided, claimed sign)
    out['bound'] = dict(excess=ex, sd=sd, excess_95_most_negative=up, share_of_claim_95=float(up / r1['k_claim']),
                        claim_excluded_sd=float((ex - r1['k_claim']) / sd))
    # B_par: RM = 0.812 n_e B L = 0.812 x_i N_H B (N in cm^-2 / 3.086e18 per pc) -> k [rad/m2 per 1e21] = 0.812 x_i B 1e21/3.086e18
    for xi in (0.1, 0.3, 1.0):
        out['bound'][f'B_par_uG_at_95_xi{xi}'] = float(abs(up) / (0.812 * xi * 1e21 / 3.086e18))
        out['bound'][f'B_par_uG_claim_xi{xi}'] = float(abs(r1['k_claim']) / (0.812 * xi * 1e21 / 3.086e18))
    print('bound', json.dumps(out['bound']), flush=True)
    json.dump(out, open(os.path.join(HERE, 'posthoc.json'), 'w'), indent=1)


if __name__ == '__main__':
    main()
