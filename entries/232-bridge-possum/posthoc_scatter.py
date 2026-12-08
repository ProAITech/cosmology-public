# -*- coding: utf-8 -*-
"""Workbench Entry 232, after the result: the box's high-passed RM scatter (MAD 9.8 rad/m^2) is larger than the control's (6.9)
and the synthetic skies' (5.2-6.4).  Does the extra scatter follow the gas (a tangled field in the Bridge: variance rising with
N_HI) or the distance from the SMC (its outskirts)?  Robust scatter (1.4826 MAD) of RM_hp (1 deg) in N_HI terciles and in bins of
distance from the SMC's centre, against the control's; the clipped variance slope on N_HI in the whole box and beyond 8 deg of
the SMC; bootstrap errors (500).
Run from the repository root:  .venv/bin/python -I entries/232-bridge-possum/posthoc_scatter.py
"""
import json, os, sys
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
import bridge_possum as bp   # noqa: E402
bh = bp.bh


def mad(a):
    a = a[np.isfinite(a)]
    return float(1.4826 * np.median(np.abs(a - np.median(a)))) if len(a) > 5 else float('nan')


def boot(a, g, n=500):
    a = a[np.isfinite(a)]
    return float(np.std([mad(a[g.integers(0, len(a), len(a))]) for _ in range(n)]))


def main():
    D, TM, F, box, s, x, ctrl, nb, T_all, sL = bp.setup()
    rm = bp.load(True)['rm']; ib = np.nonzero(box)[0]; ic = np.nonzero(ctrl)[0]
    rb = bp.highpass(rm, ib, nb); rc = bp.highpass(rm, ic, nb)
    g = np.random.default_rng(7); out = {}
    ctrl_mad = mad(rc); out['control'] = dict(mad=ctrl_mad, err=boot(rc, g), n=int(np.isfinite(rc).sum()))
    T = T_all[ib]; q = np.quantile(T, [1 / 3, 2 / 3]); terc = {}
    S0 = bh.unit(*bh.CFG['smc']); dS = np.degrees(np.arccos(np.clip(D['v'][ib] @ S0, -1, 1)))
    for name, sel in (('low', T < q[0]), ('mid', (T >= q[0]) & (T < q[1])), ('high', T >= q[1])):
        m = mad(rb[sel]); terc[name] = dict(N_HI_median=float(np.median(T[sel])), mad=m, err=boot(rb[sel], g), n=int(sel.sum()),
                                            excess_quadrature=float(np.sqrt(max(m ** 2 - ctrl_mad ** 2, 0))))
    out['N_HI_terciles'] = terc
    dist = {}
    for lo, hi in ((2.5, 5), (5, 8), (8, 12), (12, 25)):
        sel = (dS >= lo) & (dS < hi)
        if sel.sum() > 20:
            dist[f'{lo}-{hi}'] = dict(mad=mad(rb[sel]), err=boot(rb[sel], g), n=int(sel.sum()), N_HI_median=float(np.median(T[sel])))
    out['distance_from_SMC_deg'] = dist
    # variance vs N_HI: slope of (RM_hp^2 clipped) on N_HI, a tangled-field reading (variance proportional to column)
    ok = np.isfinite(rb); r2 = np.minimum(rb[ok] ** 2, (5 * mad(rb)) ** 2)
    A = np.column_stack([np.ones(ok.sum()), T[ok]]); coef = np.linalg.lstsq(A, r2, rcond=None)[0]
    bs = []
    for _ in range(500):
        j = g.integers(0, ok.sum(), ok.sum()); bs.append(np.linalg.lstsq(A[j], r2[j], rcond=None)[0][1])
    out['variance_slope'] = dict(per_1e21=float(coef[1]), err=float(np.std(bs)), intercept=float(coef[0]), clip='5 MAD')
    far = ok & (dS >= 8)                                  # away from the SMC's outskirts: is the column still the driver?
    r2f = np.minimum(rb[far] ** 2, (5 * mad(rb)) ** 2); Af = np.column_stack([np.ones(far.sum()), T[far]])
    cf = np.linalg.lstsq(Af, r2f, rcond=None)[0]; bsf = []
    for _ in range(500):
        j = g.integers(0, far.sum(), far.sum()); bsf.append(np.linalg.lstsq(Af[j], r2f[j], rcond=None)[0][1])
    out['variance_slope_beyond_8deg'] = dict(per_1e21=float(cf[1]), err=float(np.std(bsf)), n=int(far.sum()),
                                             N_HI_range=[float(np.quantile(T[far], 0.1)), float(np.quantile(T[far], 0.9))])
    json.dump(out, open(os.path.join(HERE, 'posthoc_scatter.json'), 'w'), indent=1)
    print(json.dumps(out, indent=1))


if __name__ == '__main__':
    main()
