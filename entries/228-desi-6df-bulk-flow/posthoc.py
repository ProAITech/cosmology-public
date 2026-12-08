# -*- coding: utf-8 -*-
"""Workbench Entry 228, after the frozen result (z = 6.9): does the tie hold?
1. Internal consistency: joint minus DESI-alone along the axis, against the null (with the tie error).
2. DESI's weighted mean eta in redshift bins (a drift with z would bias a tie measured at z < 0.055).
3. The tie (DESI - 6dF on common galaxies) by declination, Galactic cap, RA, extinction (SFD, Entry 217's map).
4. Is the step DESI's? DESI alone with a free offset for its galaxies below Dec -9.5.
6. SDSS (Howlett et al. 2022) minus 6dF for the galaxies they share.
5. The joint flow with the tie from common galaxies below / above Dec -9.5, and with separate zero points (no tie), the latter
   against 400 standard-model skies fitted the same way (joint_flow.py sims_free; same seed as the frozen sims).
Run from the repository root (after joint_flow.py run and sims_free 400):  .venv/bin/python -I entries/228-desi-6df-bulk-flow/posthoc.py
"""
import json, os, sys
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
import joint_flow as J
B, PH = J.B, J.PH


def main():
    import healpy as hp
    G, S = J.build(True); ax = B.unit_lb(298.0, -8.0); R = json.load(open(os.path.join(HERE, 'results.json')))
    Z = np.load(os.path.join(HERE, 'sims_joint.npz')); rng = np.random.default_rng(9); out = {}
    N = J.null_stats(Z['U_joint'], Z['R_joint'], R['tie_sd'], ax, rng); d = (N - Z['U_desi']) @ ax
    obs = R['u_par'] - R['desi_alone_cmbz']['u_par']
    out['joint_minus_desi'] = dict(observed=float(obs), null_mean=float(d.mean()), null_sd=float(d.std(ddof=1)), z=float((obs - d.mean()) / d.std(ddof=1)), frac=float(np.mean(d >= obs)))
    dm = PH.masks(G, G['eta'])['desi_cut']; sm = J.sixdf_mask(S, S['eta'])

    def wmean(eta, eps, kap, m):
        w = 1 / (eps[m] ** 2 + (J.CFG['sigstar'] / kap[m]) ** 2); return [float(np.sum(w * eta[m]) / w.sum()), float(1 / np.sqrt(w.sum())), int(m.sum())]
    out['desi_eta_by_z'] = {f'{lo}-{hi}': wmean(G['eta'], G['eps'], G['kappa'], dm & (G['zc'] >= lo) & (G['zc'] < hi)) for lo, hi in ((0, 0.03), (0.03, 0.055), (0.055, 0.075), (0.075, 0.1))}
    com = S['in_desi'] & sm; com[com] = dm[S['desi_idx'][com]]
    j = S['desi_idx'][com]; dd = G['eta'][j] - S['eta'][com]; de = S['dec'][com]; ra = S['ra'][com]
    bg = np.degrees(np.arcsin(S['rhat'][com][:, 2])); lg = np.degrees(np.arctan2(S['rhat'][com][:, 1], S['rhat'][com][:, 0])) % 360
    ebv = hp.get_interp_val(hp.read_map(os.path.join(B.ROOT, 'data', 'sfd-ebv', 'lambda_sfd_ebv.fits')), lg, bg, lonlat=True)

    def med(m):
        if m.sum() < 5:
            return [None, int(m.sum())]
        bs = [np.median(dd[m][rng.integers(0, m.sum(), m.sum())]) for _ in range(500)]
        return [float(np.median(dd[m])), float(np.std(bs)), int(m.sum())]
    T = {'dec_2deg': {f'{lo}..{lo + 2}': med((de >= lo) & (de < lo + 2)) for lo in range(-19, 1, 2)},
         'below_-9.5': med(de < -9.5), 'above_-9.5': med(de >= -9.5), 'cap_north': med(bg > 0), 'cap_south': med(bg < 0),
         'cap_south_below_-9.5': med((bg < 0) & (de < -9.5)), 'cap_south_above_-9.5': med((bg < 0) & (de >= -9.5)),
         'ebv': {f'{lo}-{hi}': med((ebv >= lo) & (ebv < hi)) for lo, hi in ((0, 0.03), (0.03, 0.05), (0.05, 0.1), (0.1, 1))},
         'ra': {f'{lo}-{lo + 90}': med((ra >= lo) & (ra < lo + 90)) for lo in (0, 90, 180, 270)}}
    out['tie_by_region'] = T
    low = (G['dec'] < -9.5).astype(float)
    X = np.column_stack([G['rhat'][dm] / G['kappa'][dm, None], np.ones(dm.sum()), low[dm]]); w = 1 / (G['eps'][dm] ** 2 + (J.CFG['sigstar'] / G['kappa'][dm]) ** 2)
    A = (X * w[:, None]).T @ X; Ai = np.linalg.inv(A); p = Ai @ ((X * w[:, None]).T @ G['eta'][dm])
    out['desi_offset_below_-9.5'] = dict(offset=float(p[4]), sd=float(np.sqrt(Ai[4, 4])), u_par=float(p[:3] @ ax), n=int((low[dm] > 0).sum()))
    out['joint_tie_variants'] = {}
    for lab, mm in (('below_-9.5', S['dec'] < -9.5), ('above_-9.5', S['dec'] >= -9.5)):
        c = com & mm; t = float(np.median(G['eta'][S['desi_idx'][c]] - S['eta'][c]))
        bs = [np.median((G['eta'][S['desi_idx'][c]] - S['eta'][c])[rng.integers(0, c.sum(), c.sum())]) for _ in range(2000)]
        rh, kap, eps, eta, is6, _, _ = J.assemble(G, S, G['eta'], S['eta'], t); U, Rv, _ = J.fit(rh, kap, eps, eta, is6)
        Nn = J.null_stats(Z['U_joint'], Z['R_joint'], float(np.std(bs)), ax, rng); u = Nn @ ax
        l, b = B.lb_of(U)
        out['joint_tie_variants'][lab] = dict(n=int(c.sum()), tie=t, tie_sd=float(np.std(bs)), amp=float(np.linalg.norm(U)), l=l, b=b, u_par=float(U @ ax),
                                              null_sd=float(u.std(ddof=1)), z=float((U @ ax - u.mean()) / u.std(ddof=1)))
    rh, kap, eps, eta, is6, _, _ = J.assemble(G, S, G['eta'], S['eta'], 0.0)
    U, off, sd = J.fit_free_offset(rh, kap, eps, eta, is6); l, b = B.lb_of(U)
    F = np.load(os.path.join(HERE, 'sims_free.npz'))['U']; u = F @ ax
    from scipy.stats import chi2
    m = F.mean(0); C = np.cov(F.T); x2 = float((U - m) @ np.linalg.solve(C, U - m))
    out['joint_free_offsets'] = dict(amp=float(np.linalg.norm(U)), l=l, b=b, u_par=float(U @ ax), offset=off, offset_sd=float(sd[4]),
                                     null_mean=float(u.mean()), null_sd=float(u.std(ddof=1)), z=float((U @ ax - u.mean()) / u.std(ddof=1)),
                                     chi2=x2, p_chi2=float(chi2.sf(x2, 3)), n_skies=int(len(F)))
    # SDSS against 6dF for shared galaxies (data/sdss-pv-howlett2022/, Entry 226's file)
    from scipy.spatial import cKDTree
    path = os.path.join(B.ROOT, 'data', 'sdss-pv-howlett2022', 'SDSS_PV_public.dat'); head = open(path).readline().lstrip('#').split()
    Tq = np.genfromtxt(path, comments='#', usecols=[head.index(c) for c in ('RA', 'Dec', 'logdist_corr', 'logdist')])
    dq, iq = cKDTree(J.unit_radec(Tq[:, 0], Tq[:, 1])).query(J.unit_radec(S['ra'], S['dec']), distance_upper_bound=np.radians(5 / 3600))
    mq = np.isfinite(dq) & sm
    out['sdss_minus_6df'] = dict(n=int(mq.sum()), dec_range=[float(S['dec'][mq].min()), float(S['dec'][mq].max())],
                                 logdist_corr=float(np.median(Tq[iq[mq], 2] - S['eta'][mq])), logdist=float(np.median(Tq[iq[mq], 3] - S['eta'][mq])))
    json.dump(out, open(os.path.join(HERE, 'posthoc.json'), 'w'), indent=1)
    print(json.dumps({k: v for k, v in out.items() if k != 'tie_by_region'}, indent=1))


if __name__ == '__main__':
    main()
