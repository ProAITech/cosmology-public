# -*- coding: utf-8 -*-
"""Workbench Entry 232: does the Magellanic Bridge's rotation follow its gas clump by clump?  POSSUM's dense grid.

Kaczmarek et al. (2017) reported a coherent field along the Magellanic Bridge (rotation about -7 rad/m^2, pointing away).  On
SPICE-RACS DR2 the claim was tested twice: Entry 192 (a strip, t = -1.21) and Entry 208 (RM against the HI4PI column over the
Bridge box, k = -17.8 per 1e21 cm^-2 against +1.7 +- 10.2, t = -1.91).  Both are limited by the Galaxy's own rotation structure
on degree scales, which more SPICE-RACS sources cannot beat.  The POSSUM pilot (Anderson et al. 2024) has ~25 sources per square
degree over the Bridge (872 in Entry 192's box), enough to remove everything larger than a degree from both the rotation
measures and the gas column and to ask whether what is left, the Bridge's clumps, still lines up.

Frame and box: Entry 192/208's (bridge_hi.frame, place): s along the SMC-LMC great circle, x across it, |x| <= 8 deg, away from
the Clouds' centres, |b| >= 20 deg.  Template: HI4PI N_HI (1e21 cm^-2) at each source (bridge_hi.Template).
High-pass: for every quantity q (RM or N_HI), q_hp = q - median of q over the other POSSUM sources within 1 deg (at least 20).
Statistic: k = Huber slope of RM_hp on T_hp over the box sources (rad/m^2 per 1e21 cm^-2).
Null (primary): the Bridge's own pattern misaligned: each source's template read at (s + ds wrapped into the box's s-range,
  sign * x), ds uniform in [3 deg, s_LMC - 3 deg], sign +-1, then high-passed with the same neighbours; 500 draws.
Control: the same slope over POSSUM sources at |b| >= 20 away from the Bridge (outside |x| <= 12 deg, -3 < s < s_LMC + 3) and the
  Clouds (8 deg from the SMC, 12 deg from the LMC): the Milky Way's own gas, to see whether rotation follows HI in general; its
  error from 500 bootstrap resamples.
The rule is frozen in the Workbench (section 232) before any POSSUM rotation measure in or near the box is set beside a template.

Data (git-ignored): data/possum-anderson2024/table.tsv (Entry 224's; VizieR J/MNRAS/533/4068/table, 8,971,923 bytes, sha256
a96342767235a59a7966ecdc71fade54b2884c50514cea457fa6f0f07edb679b); data/hi4pi/NHI_HPX.fits (Entry 208's; HI4PI Collaboration 2016,
NASA LAMBDA, 603,993,600 bytes, sha256 628e6ec6...).
Run from the repository root:  .venv/bin/python -I entries/232-bridge-possum/bridge_possum.py sample | synthetic | run
"""
import json, os, sys
import numpy as np
from scipy.spatial import cKDTree
HERE = os.path.dirname(os.path.abspath(__file__)); ROOT = os.path.abspath(os.path.join(HERE, '..', '..'))
for p in ('208-bridge-hi', '224-possum-clusters', '176-cluster-faraday-profile'):
    sys.path.insert(0, os.path.join(ROOT, 'entries', p))
import bridge_hi as bh          # noqa: E402  (Entry 208)
import possum_clusters as pc    # noqa: E402  (Entry 224)
import cluster_rm as c          # noqa: E402  (Entry 176)
CFG = dict(r_hp=1.0, min_neigh=20, nnull=500, nboot=500, ds_min=3.0, seed=20261232, min_box=400, claim=bh.CFG['claim'], ctrl_avoid_smc=8.0, ctrl_avoid_lmc=12.0)


def load(values):
    T = pc.read_table(values); S = pc.merge(T, values)
    l, b = c.galactic(S['ra'], S['dec']); v = bh.unit(l, b)
    D = dict(l=l, b=b, v=v, e=S['e'])
    if values:
        D['rm'] = S['peakRM']
    return D


def neighbours(D):
    tr = cKDTree(D['v'])
    L = tr.query_ball_point(D['v'], 2 * np.sin(np.radians(CFG['r_hp']) / 2))
    return [np.array([k for k in li if k != i], int) for i, li in enumerate(L)]


def highpass(q, idx, nb):
    out = np.full(len(idx), np.nan)
    for n, i in enumerate(idx):
        if len(nb[i]) >= CFG['min_neigh']:
            out[n] = q[i] - np.median(q[nb[i]])
    return out


def huber_slope(x, y, c_=1.345, it=60):
    X = np.column_stack([np.ones(len(x)), x])
    return float(bh.huber_fit(X, y, c_, it)[1])


def setup():
    D = load(False); TM = bh.Template(); F = bh.frame(0.0)
    box, s, x = bh.place(D['v'], F); box &= np.abs(D['b']) >= bh.CFG['bmin']
    S0, L0 = bh.unit(*bh.CFG['smc']), bh.unit(*bh.CFG['lmc'])
    near_mc = (D['v'] @ S0 > np.cos(np.radians(CFG['ctrl_avoid_smc']))) | (D['v'] @ L0 > np.cos(np.radians(CFG['ctrl_avoid_lmc'])))
    wide = (s > -3) & (s < F[4] + 3) & (np.abs(x) <= 12)
    ctrl = (~box) & (~near_mc) & (~wide) & (np.abs(D['b']) >= bh.CFG['bmin'])
    nb = neighbours(D)
    T_all = TM.at_sky(D['v'])
    sL = F[4]
    return D, TM, F, box, s, x, ctrl, nb, T_all, sL


def template_hp(T_all, idx, nb):
    return highpass(T_all, idx, nb)


def misaligned_T(TM, D, box, s, x, sL, ds, sign, T_all):
    """template with the box sources' values replaced by the Bridge pattern read at shifted/flipped frame positions; the rest
    (neighbours outside the box) keep their own values"""
    Tm = T_all.copy(); ib = np.nonzero(box)[0]
    s2 = np.mod(s[ib] + ds, sL); x2 = sign * x[ib]
    Tm[ib] = TM.T(s2, x2)
    return Tm


def statistic(rm_hp, T_hp):
    ok = np.isfinite(rm_hp) & np.isfinite(T_hp)
    return huber_slope(T_hp[ok], rm_hp[ok]), int(ok.sum()), float(np.corrcoef(T_hp[ok], rm_hp[ok])[0, 1])


def null_k(rm_box_hp, TM, D, box, s, x, sL, nb, T_all, g, n):
    ib = np.nonzero(box)[0]; out = []
    for _ in range(n):
        ds = g.uniform(CFG['ds_min'], sL - CFG['ds_min']); sign = g.choice([-1, 1])
        Tm = misaligned_T(TM, D, box, s, x, sL, ds, sign, T_all)
        out.append(statistic(rm_box_hp, highpass(Tm, ib, nb))[0])
    return np.array(out)


def decide(R):
    if R['n_box'] < CFG['min_box']:
        return 'not tested: fewer than %d box sources' % CFG['min_box']
    t, k, m, sd = R['t'], R['k'], R['null_mean'], R['null_sd']
    if t <= -3:
        size = 'of the claimed size' if abs(k - m - R['k_claim']) <= 2 * sd else ('smaller than claimed' if k - m > R['k_claim'] else 'larger than claimed')
        return f'the rotation follows the Bridge\'s gas clump by clump, with the claimed sign (a field pointing away), {size}' + (
            '' if R['control_explains'] is False else '; but the control region couples as strongly, so it is not specific to the Bridge')
    if t >= 3:
        return 'the rotation follows the Bridge\'s gas with the opposite sign to the claim'
    if abs(t) < 2 and (k - m - 3 * sd) > R['k_claim']:
        return 'does not follow the Bridge\'s gas on sub-degree scales: the claimed coefficient is excluded at 3 sd'
    return 'unresolved'


def sample():
    D, TM, F, box, s, x, ctrl, nb, T_all, sL = setup()
    ib = np.nonzero(box)[0]; ic = np.nonzero(ctrl)[0]
    Tb = template_hp(T_all, ib, nb); Tc = template_hp(T_all, ic, nb)
    out = dict(n_box=int(box.sum()), n_box_hp=int(np.isfinite(Tb).sum()), n_ctrl=int(ctrl.sum()), n_ctrl_hp=int(np.isfinite(Tc).sum()),
               s_LMC_deg=float(sL), T_box_sd=float(np.std(T_all[ib])), T_box_hp_sd=float(np.nanstd(Tb)), T_ctrl_hp_sd=float(np.nanstd(Tc)),
               median_neighbours_box=float(np.median([len(nb[i]) for i in ib])), e_median_box=float(np.median(D['e'][ib])),
               k_claim=CFG['claim'] / 0.27505732964946694, k_claim_note='Entry 208: -7 rad/m2 over the on-minus-off column difference 0.275e21')
    json.dump(out, open(os.path.join(HERE, 'sample.json'), 'w'), indent=1)
    print(json.dumps(out, indent=1))


def synthetic():
    """synthetic RMs on the real positions: a small-scale Gaussian foreground (power ~ l^-2.5 above l ~ 90, 5' beam; 4 or 7 rad/m^2
    rms), the real errors, white scatter 4 rad/m^2, and optionally k_true x N_HI (the Bridge's coupling, in the box only) or a
    generic coupling k_mw x N_HI everywhere (rotation following any HI)."""
    import healpy as hp
    D, TM, F, box, s, x, ctrl, nb, T_all, sL = setup()
    ib = np.nonzero(box)[0]; ic = np.nonzero(ctrl)[0]
    Tb = template_hp(T_all, ib, nb); Tc = template_hp(T_all, ic, nb)
    kc = CFG['claim'] / 0.27505732964946694
    g = np.random.default_rng(CFG['seed'] + 5); res = {}
    ell = np.arange(3 * 1024); clv = np.zeros(len(ell)); clv[2:] = ell[2:] ** -2.5 * (1 - np.exp(-(ell[2:] / 90.0) ** 4))
    np.random.seed(CFG['seed'] + 3); maps = []
    for _ in range(4):
        m = hp.synfast(clv, 1024, fwhm=np.radians(5 / 60)); maps.append(m / m.std())
    for fg in (4.0, 7.0):
        for name, kb, kmw in (('none', 0, 0), ('Bridge at the claim', kc, 0), ('Bridge at half the claim', kc / 2, 0), ('generic coupling everywhere', 0, kc / 2)):
            ts = []; outc = {}; ctr = []
            for tr in range(6):
                rm = fg * hp.get_interp_val(maps[tr % 4], D['l'], D['b'], lonlat=True) + g.normal(0, 1, len(D['l'])) * np.sqrt(16 + D['e'] ** 2)
                rm = rm + kmw * T_all + np.where(box, kb * T_all, 0.0)
                rb = highpass(rm, ib, nb); rc = highpass(rm, ic, nb)
                k, n, rho = statistic(rb, Tb); nk = null_k(rb, TM, D, box, s, x, sL, nb, T_all, g, 100)
                kcn = statistic(rc, Tc)[0]
                ok = np.isfinite(rc) & np.isfinite(Tc); bs = []
                for _ in range(100):
                    j = g.integers(0, ok.sum(), ok.sum()); bs.append(huber_slope(Tc[ok][j], rc[ok][j]))
                R = dict(k=k, n_box=n, null_mean=float(nk.mean()), null_sd=float(nk.std(ddof=1)), t=float((k - nk.mean()) / nk.std(ddof=1)), k_claim=kc,
                         control_explains=bool(abs((k - nk.mean()) - kcn) <= 2 * np.hypot(nk.std(ddof=1), np.std(bs))))
                ts.append(R['t']); ctr.append(kcn); o = decide(R); outc[o] = outc.get(o, 0) + 1
            key = f'fg{fg}_{name}'
            res[key] = dict(t_mean=float(np.mean(ts)), t_sd=float(np.std(ts)), control_k_mean=float(np.mean(ctr)), outcomes=outc)
            print(key, json.dumps(res[key]), flush=True)
    json.dump(res, open(os.path.join(HERE, 'synthetic.json'), 'w'), indent=1)


def calibrate():
    """null skies only (no coupling), 15 per foreground level, 100 misaligned templates each: the spread of t sets the inflation
    of the null sd frozen in the rule"""
    import healpy as hp
    D, TM, F, box, s, x, ctrl, nb, T_all, sL = setup()
    ib = np.nonzero(box)[0]; Tb = template_hp(T_all, ib, nb)
    g = np.random.default_rng(CFG['seed'] + 9)
    ell = np.arange(3 * 1024); clv = np.zeros(len(ell)); clv[2:] = ell[2:] ** -2.5 * (1 - np.exp(-(ell[2:] / 90.0) ** 4))
    np.random.seed(CFG['seed'] + 11); out = {}
    for fg in (4.0, 7.0):
        ts = []
        for tr in range(15):
            m = hp.synfast(clv, 1024, fwhm=np.radians(5 / 60)); m /= m.std()
            rm = fg * hp.get_interp_val(m, D['l'], D['b'], lonlat=True) + g.normal(0, 1, len(D['l'])) * np.sqrt(16 + D['e'] ** 2)
            rb = highpass(rm, ib, nb); k = statistic(rb, Tb)[0]; nk = null_k(rb, TM, D, box, s, x, sL, nb, T_all, g, 100)
            ts.append(float((k - nk.mean()) / nk.std(ddof=1)))
        out[f'fg{fg}'] = dict(t=ts, t_sd=float(np.std(ts, ddof=1)), t_mean=float(np.mean(ts)))
        print(fg, out[f'fg{fg}']['t_mean'], out[f'fg{fg}']['t_sd'], flush=True)
    allt = out['fg4.0']['t'] + out['fg7.0']['t']
    out['t_sd_pooled'] = float(np.std(allt, ddof=1))
    json.dump(out, open(os.path.join(HERE, 'calibration.json'), 'w'), indent=1)
    print('pooled t sd', out['t_sd_pooled'])


def run():
    D, TM, F, box, s, x, ctrl, nb, T_all, sL = setup()
    V = load(True); rm = V['rm']
    ib = np.nonzero(box)[0]; ic = np.nonzero(ctrl)[0]
    Tb = template_hp(T_all, ib, nb); Tc = template_hp(T_all, ic, nb)
    rb = highpass(rm, ib, nb); rc = highpass(rm, ic, nb)
    g = np.random.default_rng(CFG['seed'])
    k, n, rho = statistic(rb, Tb); nk = null_k(rb, TM, D, box, s, x, sL, nb, T_all, g, CFG['nnull'])
    kcn, ncn, rhoc = statistic(rc, Tc)
    ok = np.isfinite(rc) & np.isfinite(Tc); bs = []
    for _ in range(CFG['nboot']):
        j = g.integers(0, ok.sum(), ok.sum()); bs.append(huber_slope(Tc[ok][j], rc[ok][j]))
    kc = CFG['claim'] / 0.27505732964946694
    R = dict(k=k, n_box=n, rho=rho, null_mean=float(nk.mean()), null_sd=float(nk.std(ddof=1)), t=float((k - nk.mean()) / nk.std(ddof=1)), k_claim=kc,
             control=dict(k=kcn, n=ncn, rho=rhoc, boot_sd=float(np.std(bs))))
    R['control_explains'] = bool(abs((k - R['null_mean']) - kcn) <= 2 * np.hypot(R['null_sd'], np.std(bs)))
    R['decision'] = decide(R)
    json.dump(dict(config=CFG, results=R, null_k=[round(float(a), 4) for a in nk]), open(os.path.join(HERE, 'results.json'), 'w'), indent=1)
    print(json.dumps(R, indent=1))


if __name__ == '__main__':
    {'sample': sample, 'synthetic': synthetic, 'calibrate': calibrate, 'run': run}[sys.argv[1]]()
