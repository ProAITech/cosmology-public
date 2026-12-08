# -*- coding: utf-8 -*-
"""Workbench Entry 226, after the frozen result: is DESI's ~400 km/s flow a property of the sky or of the distance estimates?
1. Fundamental Plane and Tully-Fisher separately (independent distance indicators; FP 73,822, TF 6,806).
2. A separate zero point for the northern imaging region (Legacy Surveys BASS/MzLS, Dec > +32.375 deg in the north Galactic cap),
   where a photometric offset against DECaLS would make a north-south dipole.  Also a zero point per photometric region and per
   Galactic hemisphere.
3. Redshift shells (0.01-0.05, 0.05-0.075, 0.075-0.1).
4. The flow's direction in equatorial coordinates, and its angle to the celestial pole (the axis a north-south calibration step
   would follow) and to the anti-apex of the Sun's CMB motion (where a heliocentric redshift error would point).
5. DESI's own selection (Turner et al. 2025; Lai et al. 2025, section 5): Tully-Fisher only at z <= 0.05 (beyond it the collaboration
   finds TF systematics), then |eta - median| <= 4 x the sample's standard deviation, per catalogue.  This reproduces their 76,615
   galaxies exactly.  Its null: 'sims' mode draws new standard-model skies (bulk_flow.Field, seed 20261227) at the FP and TF positions
   and applies the same selection, including the outlier rule, in each sky; the variants are fitted on every sky.
Each U with its measurement-noise sd; the along-axis z against the standard-model skies.
Run from the repository root, in this order:  posthoc.py;  posthoc.py sims 400;  posthoc.py selection;  posthoc.py extinction;
  posthoc.py kappa;  posthoc.py pool   (each as .venv/bin/python -I entries/226-desi-bulk-flow/posthoc.py ...)
"""
import json, os, sys
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
import bulk_flow as B
D = os.path.dirname(B.NPY)


def gal_from_file(name):
    A = np.load(os.path.join(D, f'data_all_{name}.npy'))
    ra, dec, z, eps, eta = (A[:, k].astype(float) for k in (1, 2, 3, 4, 0))
    zt, dt, Et = B.dist_table(); d = np.interp(z, zt, dt); E = np.interp(z, zt, Et)
    kappa = B.C * np.log(10) / ((1 + z) * B.C / (100.0 * E * d) - 1)
    v = np.stack([np.cos(dec) * np.cos(ra), np.cos(dec) * np.sin(ra), np.sin(dec)])
    return dict(r=d, rhat=(B.MG @ v).T, kappa=kappa, eps=eps, z=z, eta=eta, ra=np.degrees(ra), dec=np.degrees(dec))


def fit_general(G, m, extra_cols=()):
    X = np.column_stack([G['rhat'][m] / G['kappa'][m, None], np.ones(m.sum())] + [c[m] for c in extra_cols])
    w = 1.0 / (G['eps'][m] ** 2 + (B.CFG['sigstar'] / G['kappa'][m]) ** 2)
    A = (X * w[:, None]).T @ X; cov = np.linalg.inv(A); p = cov @ ((X * w[:, None]).T @ G['eta'][m])
    U = p[:3]; l, b = B.lb_of(U)
    return dict(n=int(m.sum()), U=[float(x) for x in U], amp=float(np.linalg.norm(U)), l=l, b=b,
                noise_sd=[float(x) for x in np.sqrt(np.diag(cov)[:3])], extra=[float(x) for x in p[4:]],
                extra_sd=[float(x) for x in np.sqrt(np.diag(cov)[4:])])


def main():
    L = B.load_sims('lcdm'); ax = B.unit_lb(298.0, -8.0); S = L['desi_1e+09'] @ ax
    out = {}
    for name in ('combined', 'FP', 'TF'):
        G = gal_from_file(name); m = np.ones(len(G['r']), bool)
        r = fit_general(G, m); r['u_par'] = float(np.array(r['U']) @ ax); out[name] = r
    G = gal_from_file('combined'); allm = np.ones(len(G['r']), bool)
    # northern imaging region: Dec > 32.375 in the north Galactic cap (b > 0)
    bgal = np.degrees(np.arcsin(G['rhat'][:, 2]))
    north = ((G['dec'] > 32.375) & (bgal > 0)).astype(float)
    r = fit_general(G, allm, (north,)); r['u_par'] = float(np.array(r['U']) @ ax); out['north_zero_point'] = r
    r = fit_general(G, allm, ((bgal < 0).astype(float),)); r['u_par'] = float(np.array(r['U']) @ ax); out['south_cap_zero_point'] = r
    r = fit_general(G, allm, (north, (bgal < 0).astype(float))); r['u_par'] = float(np.array(r['U']) @ ax); out['three_zero_points'] = r
    out['shells'] = {}
    for lo, hi in ((0.01, 0.05), (0.05, 0.075), (0.075, 0.1001)):
        m = (G['z'] >= lo) & (G['z'] < hi); r = fit_general(G, m); r['u_par'] = float(np.array(r['U']) @ ax); out['shells'][f'{lo}-{hi:.3f}'] = r
    out['lcdm_u_par'] = dict(mean=float(S.mean()), sd=float(S.std(ddof=1)))
    U = np.array(out['combined']['U']); u = U / np.linalg.norm(U)
    eq = B.MG.T @ u
    out['direction_equatorial'] = dict(ra=float(np.degrees(np.arctan2(eq[1], eq[0])) % 360), dec=float(np.degrees(np.arcsin(eq[2]))))
    ncp = B.MG @ np.array([0, 0, 1.0]); apex = B.unit_lb(264.02, 48.25)
    out['angle_to_celestial_pole'] = float(np.degrees(np.arccos(abs(u @ ncp))))
    out['angle_to_cmb_antiapex'] = float(np.degrees(np.arccos(u @ -apex)))
    json.dump(out, open(os.path.join(HERE, 'posthoc.json'), 'w'), indent=1)
    def line(k, r): print(f"{k:22s} n {r['n']:6d} |U| {r['amp']:5.0f} (l,b)=({r['l']:5.1f},{r['b']:5.1f}) u_par {r['u_par']:5.0f} noise sd {np.round(r['noise_sd'],0)} extra {np.round(r['extra'],4)} +- {np.round(r['extra_sd'],4)}")
    for k in ('combined', 'FP', 'TF', 'north_zero_point', 'south_cap_zero_point', 'three_zero_points'):
        line(k, out[k])
    for k, r in out['shells'].items():
        line('shell ' + k, r)
    print('LCDM u_par', out['lcdm_u_par'], 'equatorial', out['direction_equatorial'], 'angle to pole axis', round(out['angle_to_celestial_pole'], 1), 'to anti-apex', round(out['angle_to_cmb_antiapex'], 1))


def desi_sample():
    """FP and TF concatenated, with flags; DESI's selection as a mask built from eta (data) or from simulated eta"""
    F = gal_from_file('FP'); T = gal_from_file('TF')
    G = {k: np.concatenate([F[k], T[k]]) for k in ('r', 'kappa', 'eps', 'z', 'eta', 'ra', 'dec')}
    G['rhat'] = np.concatenate([F['rhat'], T['rhat']]); G['isTF'] = np.r_[np.zeros(len(F['z']), bool), np.ones(len(T['z']), bool)]
    # eta and its error from the combined file (DESI's combined catalogue: FP shifted by a constant -0.00416 dex to match TF's zero
    # point; TF unchanged), matched row for row by position and redshift
    Cb = np.load(B.NPY).astype(float); S = np.vstack([np.load(os.path.join(D, 'data_all_FP.npy')), np.load(os.path.join(D, 'data_all_TF.npy'))]).astype(float)
    kc = np.lexsort((Cb[:, 3], Cb[:, 2], Cb[:, 1])); ks = np.lexsort((S[:, 3], S[:, 2], S[:, 1]))
    assert np.allclose(Cb[kc, 1:4], S[ks, 1:4], atol=1e-6)
    eta = np.empty(len(S)); eps = np.empty(len(S)); eta[ks] = Cb[kc, 0]; eps[ks] = Cb[kc, 4]
    G['eta'], G['eps'] = eta, eps
    return G


def masks(G, eta):
    base = ~(G['isTF'] & (G['z'] > 0.05))
    keep = base.copy()
    for t in (False, True):
        m = base & (G['isTF'] == t); e = eta[m]; med = np.median(e); sd = e.std()
        keep[m] = np.abs(eta[m] - med) <= 4 * sd
    allm = np.ones(len(eta), bool)
    return {'all': allm, 'desi_cut': keep, 'FP_cut': keep & ~G['isTF'], 'TF_le05_cut': keep & G['isTF'],
            'TF_gt05': G['isTF'] & (G['z'] > 0.05), 'FP_all': ~G['isTF'], 'TF_all': G['isTF']}


def fit_mask(G, eta, m, twozp=False):
    cols = [G['rhat'][m] / G['kappa'][m, None], np.ones(m.sum())]
    if twozp:
        cols.append(G['isTF'][m].astype(float))
    X = np.column_stack(cols)
    w = 1.0 / (G['eps'][m] ** 2 + (B.CFG['sigstar'] / G['kappa'][m]) ** 2)
    A = (X * w[:, None]).T @ X; p = np.linalg.solve(A, (X * w[:, None]).T @ eta[m])
    return p[:3], np.sqrt(np.diag(np.linalg.inv(A))[:3])


VARIANTS = [('all', False), ('desi_cut', False), ('desi_cut', True), ('FP_cut', False), ('TF_le05_cut', False), ('TF_gt05', False), ('FP_all', False), ('TF_all', False)]


def vname(v):
    return v[0] + ('_2zp' if v[1] else '')


def sims(n):
    import time
    G = desi_sample(); Fd = B.Field(); rng = np.random.default_rng(20261227)
    pos = G['rhat'] * G['r'][:, None]; res = {vname(v): [] for v in VARIANTS}; t0 = time.time()
    for s in range(n):
        comps = Fd.velocity(rng); vg = Fd.sample(comps, pos)
        vr = (vg * G['rhat']).sum(1) + rng.normal(0, B.CFG['sigstar'], len(vg))
        eta = vr / G['kappa'] + rng.normal(0, 1, len(vr)) * G['eps']
        M = masks(G, eta)
        for v in VARIANTS:
            res[vname(v)].append(fit_mask(G, eta, M[v[0]], v[1])[0])
        if s % 20 == 0:
            print('posthoc sims', s, round(time.time() - t0), flush=True)
    np.savez(os.path.join(HERE, 'sims_posthoc.npz'), **{k: np.array(v) for k, v in res.items()})


def selection():
    G = desi_sample(); M = masks(G, G['eta']); S = np.load(os.path.join(HERE, 'sims_posthoc.npz'))
    ax = B.unit_lb(298.0, -8.0); out = {'counts': {k: int(v.sum()) for k, v in M.items()}}
    for v in VARIANTS:
        U, sd = fit_mask(G, G['eta'], M[v[0]], v[1]); sim = S[vname(v)]
        cm = sim.mean(0); C = np.cov(sim.T); x = float((U - cm) @ np.linalg.solve(C, U - cm))
        from scipy.stats import chi2
        up = float(U @ ax); su = sim @ ax
        l, b = B.lb_of(U)
        out[vname(v)] = dict(n=int(M[v[0]].sum()), U=[float(t) for t in U], amp=float(np.linalg.norm(U)), l=l, b=b, noise_sd=[float(t) for t in sd],
                             u_par=up, z_lcdm=float((up - su.mean()) / su.std(ddof=1)), lcdm_sd=float(su.std(ddof=1)), chi2=x, p_chi2=float(chi2.sf(x, 3)),
                             p_empirical=float(np.mean([float((u - cm) @ np.linalg.solve(C, u - cm)) >= x for u in sim])))
        r = out[vname(v)]
        print(f"{vname(v):16s} n {r['n']:6d} |U| {r['amp']:5.0f} (l,b)=({l:5.1f},{b:5.1f}) u_par {up:5.0f} z {r['z_lcdm']:+.2f} (sd {r['lcdm_sd']:.0f}) chi2 {x:5.1f} p {r['p_chi2']:.4f} emp {r['p_empirical']:.3f}")
    P = json.load(open(os.path.join(HERE, 'posthoc.json'))); P['desi_selection'] = out
    json.dump(P, open(os.path.join(HERE, 'posthoc.json'), 'w'), indent=1)


def extinction():
    """the flow with a Galactic-extinction term: SFD E(B-V) (data/sfd-ebv/lambda_sfd_ebv.fits, NASA LAMBDA; Entry 217's file), A_r =
    2.285 E(B-V); beta free, or eta shifted by -+0.0941 A_r (the DESI - SDSS slope of frame_check.py, either catalogue at fault)"""
    import healpy as hp
    mp = hp.read_map(os.path.join(B.ROOT, 'data', 'sfd-ebv', 'lambda_sfd_ebv.fits'))
    G = desi_sample(); M = masks(G, G['eta']); ax = B.unit_lb(298.0, -8.0)
    l = np.degrees(np.arctan2(G['rhat'][:, 1], G['rhat'][:, 0])) % 360; b = np.degrees(np.arcsin(G['rhat'][:, 2]))
    Ar = 2.285 * hp.get_interp_val(mp, l, b, lonlat=True); out = {'A_r_median': float(np.median(Ar))}
    for name in ('all', 'desi_cut', 'FP_cut'):
        m = M[name]; rec = {}
        for lab, shift, free in (('plain', 0, False), ('beta_free', 0, True), ('minus', 0.0941, False), ('plus', -0.0941, False)):
            eta = G['eta'] - shift * Ar
            cols = [G['rhat'][m] / G['kappa'][m, None], np.ones(m.sum())] + ([Ar[m]] if free else [])
            X = np.column_stack(cols); w = 1 / (G['eps'][m] ** 2 + (B.CFG['sigstar'] / G['kappa'][m]) ** 2)
            A = (X * w[:, None]).T @ X; p = np.linalg.solve(A, (X * w[:, None]).T @ eta[m]); cov = np.linalg.inv(A)
            U = p[:3]; lU, bU = B.lb_of(U)
            rec[lab] = dict(amp=float(np.linalg.norm(U)), l=lU, b=bU, u_par=float(U @ ax), beta=float(p[4]) if free else None,
                            beta_sd=float(np.sqrt(cov[4, 4])) if free else None)
        out[name] = rec
        print(name, json.dumps(rec))
    P = json.load(open(os.path.join(HERE, 'posthoc.json'))); P['extinction'] = out
    json.dump(P, open(os.path.join(HERE, 'posthoc.json'), 'w'), indent=1)


def kappa_cmb():
    """the figure data's redshift column is heliocentric (frame_check.py); eta itself is CMB-frame.  Refit with distances and kappa
    from z_cmb = (1 + z_h) / (1 - v.r/c) - 1 (Planck 2018 dipole) instead of z_h"""
    G = desi_sample(); M = masks(G, G['eta']); ax = B.unit_lb(298.0, -8.0)
    beta = 369.82 / B.C * (G['rhat'] @ B.unit_lb(264.021, 48.253)); zc = (1 + G['z']) / (1 - beta) - 1
    zt, dt, Et = B.dist_table(); d = np.interp(zc, zt, dt); E = np.interp(zc, zt, Et)
    H = dict(G); H['r'] = d; H['kappa'] = B.C * np.log(10) / ((1 + zc) * B.C / (100.0 * E * d) - 1); out = {}
    for name in ('all', 'desi_cut'):
        U, sd = fit_mask(H, H['eta'], M[name]); l, b = B.lb_of(U)
        out[name] = dict(amp=float(np.linalg.norm(U)), l=l, b=b, u_par=float(U @ ax))
        print(name, out[name])
    P = json.load(open(os.path.join(HERE, 'posthoc.json'))); P['kappa_from_zcmb'] = out
    json.dump(P, open(os.path.join(HERE, 'posthoc.json'), 'w'), indent=1)


def pool():
    """the along-axis component at each radius against the frozen skies, and the frozen statistic against the frozen 400, the post hoc
    400 and all 800 standard-model skies (how much the null itself moves); test B for DESI's selection with the frozen skies' mismatch"""
    from scipy.stats import chi2
    L = B.load_sims('lcdm'); S = np.load(os.path.join(HERE, 'sims_posthoc.npz')); ax = B.unit_lb(298.0, -8.0)
    R = json.load(open(os.path.join(HERE, 'results.json')))['result']; P = json.load(open(os.path.join(HERE, 'posthoc.json')))
    out = {}
    for k in ('desi_100', 'desi_150', 'desi_200', 'desi_1e+09'):
        u = L[k] @ ax; obs = float(np.array(R['R_' + k.split('_')[1]]['U']) @ ax)
        out[k] = dict(mean=float(u.mean()), sd=float(u.std(ddof=1)), obs=obs, z=float((obs - u.mean()) / u.std(ddof=1)))
    P['along_axis_by_radius'] = out
    Uo = np.array(R['R_1e+09']['U']); res = {}
    for name, X in (('frozen_400', L['desi_1e+09']), ('posthoc_400', S['all']), ('pooled_800', np.vstack([L['desi_1e+09'], S['all']]))):
        u = X @ ax; m = X.mean(0); C = np.cov(X.T); x = float((Uo - m) @ np.linalg.solve(C, Uo - m))
        res[name] = dict(mean=float(u.mean()), sd=float(u.std(ddof=1)), sd_err=float(u.std(ddof=1) / np.sqrt(2 * len(u))),
                         z=float((Uo @ ax - u.mean()) / u.std(ddof=1)), chi2=x, p=float(chi2.sf(x, 3)), rms3d=float(np.sqrt((X ** 2).sum(1).mean())))
    P['null_spread'] = res
    Ud = np.array(P['desi_selection']['desi_cut']['U']); tb = {}
    for w in ('g', 'g2', 't'):
        D = (L['desi_1e+09'] - L['ideal_%s_200' % w]) @ ax
        tb[w] = float((Ud @ ax - 419.0 - D.mean()) / np.sqrt(D.var(ddof=1) + 36.0 ** 2))
    P['testB_desi_selection'] = tb
    json.dump(P, open(os.path.join(HERE, 'posthoc.json'), 'w'), indent=1)
    print(json.dumps(dict(along=out, null=res, testB=tb), indent=1))


if __name__ == '__main__':
    if len(sys.argv) > 1 and sys.argv[1] == 'sims':
        sims(int(sys.argv[2]))
    elif len(sys.argv) > 1 and sys.argv[1] == 'selection':
        selection()
    elif len(sys.argv) > 1 and sys.argv[1] == 'extinction':
        extinction()
    elif len(sys.argv) > 1 and sys.argv[1] == 'kappa':
        kappa_cmb()
    elif len(sys.argv) > 1 and sys.argv[1] == 'pool':
        pool()
    else:
        main()
