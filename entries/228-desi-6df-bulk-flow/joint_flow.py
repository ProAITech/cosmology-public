# -*- coding: utf-8 -*-
"""Workbench Entry 228: the bulk flow of DESI DR1 and 6dFGSv together, against the standard model.

Entry 226 found DESI DR1's peculiar velocities moving at about 360-390 km/s toward l = 289, b = +15: z = 2.97 along the
Cosmicflows-4 direction by its frozen rule (unresolved), 3.5-3.6 sigma in three components after the result.  DESI sees a third of
the sky, mostly north.  The 6dF Galaxy Survey's Fundamental Plane distances (Springob et al. 2014) cover the southern sky; the two
overlap at -19 < Dec < 0, so their zero points can be tied on galaxies both measure.  Together they cover far more of the sky, so the
fitted flow leaks less of the small-scale field and its standard-model spread is smaller.
Data.  DESI: as Entry 226 (data/desi-dr1-pv/, Zenodo 17602818), with DESI's own selection (Tully-Fisher only at z <= 0.05;
  |eta - median| <= 4 sample sd per catalogue; 76,615 galaxies) and CMB-frame redshifts made from the file's heliocentric column
  with the Planck 2018 dipole.  6dFGSv: VizieR J/MNRAS/445/2677/table1 via the CfA mirror,
  data/6dfgsv-springob2014/table1.tsv (998,082 bytes, sha256 98e9ff07d2e4b6d1f3bc6c3dd50e0f19eed91e1bf0e7a0fbc584ce1b8b09082e,
  fetched 8 December 2026): RA, Dec, CMB-frame czgal and czgr (group), log(Dz/DH) and its error.
Run:  .venv/bin/python -I entries/228-desi-6df-bulk-flow/joint_flow.py sample | sims N | synthetic | run
"""
import json, os, sys, time
import numpy as np
from scipy.spatial import cKDTree
HERE = os.path.dirname(os.path.abspath(__file__)); ROOT = os.path.abspath(os.path.join(HERE, '..', '..'))
sys.path.insert(0, os.path.join(ROOT, 'entries', '226-desi-bulk-flow'))
import bulk_flow as B          # noqa: E402
import posthoc as PH           # noqa: E402
SIXDF = os.path.join(ROOT, 'data', '6dfgsv-springob2014', 'table1.tsv')
CFG = dict(match_arcsec=5.0, sigstar=300.0, seed=20261228, cf4=dict(l=298.0, b=-8.0, amp=419.0, err=36.0),
           apex=dict(v=369.82, l=264.021, b=48.253))


def unit_radec(ra, dec):
    ra, dec = np.radians(ra), np.radians(dec)
    return np.stack([np.cos(dec) * np.cos(ra), np.cos(dec) * np.sin(ra), np.sin(dec)], axis=-1)


def read_6df(read_eta=False):
    lines = [l.rstrip('\n') for l in open(SIXDF, encoding='utf-8') if l.strip() and not l.startswith('#')]
    H = [h.strip() for h in lines[0].split('\t')]
    idx = {k: H.index(k) for k in ('RAJ2000', 'DEJ2000', 'czgal', 'czgr', 'e_log(Dz/DH)', 'log(Dz/DH)')}
    out = {k: [] for k in idx}
    for l in lines[3:]:
        v = l.split('\t')
        if len(v) < len(H):
            continue
        for k, i in idx.items():
            s = v[i].strip(); out[k].append(float(s) if s else np.nan)
    o = {k: np.array(v) for k, v in out.items()}
    cz = np.where(np.isfinite(o['czgr']), o['czgr'], o['czgal'])
    S = dict(ra=o['RAJ2000'], dec=o['DEJ2000'], z=cz / B.C, eps=o['e_log(Dz/DH)'])
    if read_eta:
        S['eta'] = o['log(Dz/DH)']
    return S


def kinematics(z, uvec_eq):
    zt, dt, Et = B.dist_table(); d = np.interp(z, zt, dt); E = np.interp(z, zt, Et)
    kappa = B.C * np.log(10) / ((1 + z) * B.C / (100.0 * E * d) - 1)
    return d, kappa, (B.MG @ uvec_eq.T).T


def build(read_eta=False):
    """joint sample: DESI's selection + 6dF galaxies not in DESI's full list; common galaxies keep DESI's value (their 6dF value
    is used only for the zero-point tie)"""
    G = PH.desi_sample()                                     # FP + TF rows, eta and eps from the combined file
    beta = CFG['apex']['v'] / B.C * (G['rhat'] @ B.unit_lb(CFG['apex']['l'], CFG['apex']['b']))
    zc = (1 + G['z']) / (1 - beta) - 1
    ueq = unit_radec(G['ra'], G['dec'])
    G['r'], G['kappa'], G['rhat'] = kinematics(zc, ueq); G['zc'] = zc
    S = read_6df(read_eta)
    seq = unit_radec(S['ra'], S['dec'])
    S['r'], S['kappa'], S['rhat'] = kinematics(S['z'], seq)
    dist, j = cKDTree(ueq).query(seq, distance_upper_bound=np.radians(CFG['match_arcsec'] / 3600))
    S['in_desi'] = np.isfinite(dist); S['desi_idx'] = np.where(S['in_desi'], j, -1)
    if not read_eta:
        G['eta'] = None
    return G, S


def joint_fit(G, S, eta_d, eta_s, desi_mask):
    """tie 6dF to DESI on common galaxies (median of eta_DESI - eta_6dF over common galaxies that pass DESI's selection), then fit
    U and one zero point to DESI's selection plus 6dF galaxies not in DESI's full list"""
    com = S['in_desi'].copy(); com[com] = desi_mask[S['desi_idx'][com]]
    tie = float(np.median(eta_d[S['desi_idx'][com]] - eta_s[com]))
    uniq = ~S['in_desi']
    rhat = np.vstack([G['rhat'][desi_mask], S['rhat'][uniq]]); kap = np.r_[G['kappa'][desi_mask], S['kappa'][uniq]]
    eps = np.r_[G['eps'][desi_mask], S['eps'][uniq]]; eta = np.r_[eta_d[desi_mask], eta_s[uniq] + tie]
    X = np.column_stack([rhat / kap[:, None], np.ones(len(kap))]); w = 1.0 / (eps ** 2 + (CFG['sigstar'] / kap) ** 2)
    A = (X * w[:, None]).T @ X; p = np.linalg.solve(A, (X * w[:, None]).T @ eta)
    return p[:3], tie, int(com.sum()), int(uniq.sum()), np.sqrt(np.diag(np.linalg.inv(A))[:3])


def desi_only_fit(G, eta_d, desi_mask):
    X = np.column_stack([G['rhat'][desi_mask] / G['kappa'][desi_mask, None], np.ones(desi_mask.sum())])
    w = 1.0 / (G['eps'][desi_mask] ** 2 + (CFG['sigstar'] / G['kappa'][desi_mask]) ** 2)
    A = (X * w[:, None]).T @ X; p = np.linalg.solve(A, (X * w[:, None]).T @ eta_d[desi_mask])
    return p[:3]


def sample():
    G, S = build(False)
    uniq = ~S['in_desi']
    rh = np.vstack([G['rhat'], S['rhat'][uniq]])
    b = np.degrees(np.arcsin(rh[:, 2]))
    import healpy as hp
    def fsky(r):
        th = np.arccos(np.clip(r[:, 2], -1, 1)); ph = np.arctan2(r[:, 1], r[:, 0]); return float(len(np.unique(hp.ang2pix(16, th, ph))) / hp.nside2npix(16))
    # noise of the fitted flow with the full DESI list (DESI's selection depends on eta, applied in the run and the sims)
    def noise(rhat, kap, eps):
        X = np.column_stack([rhat / kap[:, None], np.ones(len(kap))]); w = 1.0 / (eps ** 2 + (CFG['sigstar'] / kap) ** 2)
        return [float(x) for x in np.sqrt(np.linalg.eigvalsh(np.linalg.inv((X * w[:, None]).T @ X)[:3, :3]))]
    out = dict(n_6df=int(len(S['z'])), n_common=int(S['in_desi'].sum()), n_6df_unique=int(uniq.sum()),
               sixdf_dec_range=[float(S['dec'].min()), float(S['dec'].max())], sixdf_z_range=[float(S['z'].min()), float(S['z'].max())],
               sixdf_eps_median=float(np.nanmedian(S['eps'])), common_dec_range=[float(S['dec'][S['in_desi']].min()), float(S['dec'][S['in_desi']].max())] if S['in_desi'].any() else None,
               fsky_desi=fsky(G['rhat']), fsky_6df=fsky(S['rhat']), fsky_joint=fsky(rh), frac_b_south_joint=float(np.mean(b < 0)), frac_b_south_desi=float(np.mean(np.degrees(np.arcsin(G['rhat'][:, 2])) < 0)),
               noise_sd_desi=noise(G['rhat'], G['kappa'], G['eps']), noise_sd_joint=noise(rh, np.r_[G['kappa'], S['kappa'][uniq]], np.r_[G['eps'], S['eps'][uniq]]))
    json.dump(out, open(os.path.join(HERE, 'sample.json'), 'w'), indent=1)
    print(json.dumps(out, indent=1))


def sixdf_mask(S, eta_s):
    """6dF's own outlier cut, the same rule as DESI's: |eta - median| <= 4 sample sd (finite values only)"""
    ok = np.isfinite(eta_s) & np.isfinite(S['eps'])
    med = np.median(eta_s[ok]); sd = eta_s[ok].std()
    return ok & (np.abs(eta_s - med) <= 4 * sd)


def assemble(G, S, eta_d, eta_s, tie):
    """design for the joint fit: DESI's selection + 6dF galaxies not in DESI's full list that pass 6dF's cut, 6dF shifted by tie"""
    dm = PH.masks(G, eta_d)['desi_cut']; sm = sixdf_mask(S, eta_s) & ~S['in_desi']
    rhat = np.vstack([G['rhat'][dm], S['rhat'][sm]]); kap = np.r_[G['kappa'][dm], S['kappa'][sm]]
    eps = np.r_[G['eps'][dm], S['eps'][sm]]; eta = np.r_[eta_d[dm], eta_s[sm] + tie]
    is6 = np.r_[np.zeros(dm.sum(), bool), np.ones(sm.sum(), bool)]
    return rhat, kap, eps, eta, is6, dm, sm


def fit(rhat, kap, eps, eta, is6):
    X = np.column_stack([rhat / kap[:, None], np.ones(len(kap))]); w = 1.0 / (eps ** 2 + (CFG['sigstar'] / kap) ** 2)
    A = (X * w[:, None]).T @ X; Ainv = np.linalg.inv(A); p = Ainv @ ((X * w[:, None]).T @ eta)
    R = (Ainv @ ((X * w[:, None]).T @ is6.astype(float)))[:3]          # dU / d(tie), exact (the fit is linear)
    return p[:3], R, np.sqrt(np.diag(Ainv)[:3])


def tie_of(G, S, eta_d, eta_s, nboot=2000, seed=1):
    """median of eta_DESI - eta_6dF over common galaxies that pass both cuts; bootstrap sd"""
    dm = PH.masks(G, eta_d)['desi_cut']; sm = sixdf_mask(S, eta_s)
    com = S['in_desi'] & sm; com[com] = dm[S['desi_idx'][com]]
    d = eta_d[S['desi_idx'][com]] - eta_s[com]
    rng = np.random.default_rng(seed); bs = np.array([np.median(d[rng.integers(0, len(d), len(d))]) for _ in range(nboot)])
    return float(np.median(d)), float(bs.std()), int(com.sum()), float(1.4826 * np.median(np.abs(d - np.median(d))))


def sims(n):
    G, S = build(False); F = B.Field(); rng = np.random.default_rng(CFG['seed'])
    posd = G['rhat'] * G['r'][:, None]; poss = S['rhat'] * S['r'][:, None]
    out = {'U_joint': [], 'R_joint': [], 'U_desi': []}; t0 = time.time()
    for k in range(n):
        comps = F.velocity(rng)
        vd = (F.sample(comps, posd) * G['rhat']).sum(1); vs = (F.sample(comps, poss) * S['rhat']).sum(1)
        nd = rng.normal(0, CFG['sigstar'], len(vd)); ns = rng.normal(0, CFG['sigstar'], len(vs))
        ns[S['in_desi']] = nd[S['desi_idx'][S['in_desi']]]          # the same galaxy keeps its own random motion
        eta_d = (vd + nd) / G['kappa'] + rng.normal(0, 1, len(vd)) * G['eps']
        eta_s = (vs + ns) / S['kappa'] + rng.normal(0, 1, len(vs)) * S['eps']
        rhat, kap, eps, eta, is6, dm, sm = assemble(G, S, eta_d, eta_s, 0.0)     # perfect tie; its error is added at evaluation
        U, R, _ = fit(rhat, kap, eps, eta, is6)
        out['U_joint'].append(U); out['R_joint'].append(R); out['U_desi'].append(desi_only_fit(G, eta_d, dm))
        if k % 20 == 0:
            print('joint sims', k, round(time.time() - t0), flush=True)
    np.savez(os.path.join(HERE, 'sims_joint.npz'), **{k: np.array(v) for k, v in out.items()})


def null_stats(Usim, Rsim, sig_tie, ax, rng):
    """the standard-model distribution of U with a tie error drawn from N(0, sig_tie) along each sky's own response vector"""
    dt = rng.normal(0, sig_tie, len(Usim))
    return Usim + Rsim * dt[:, None]


def decide(z):
    if z >= 3:
        return 'a flow beyond the standard model along the Cosmicflows-4 direction'
    if z <= -3:
        return 'a flow beyond the standard model, opposite to Cosmicflows-4'
    if abs(z) < 2:
        return 'consistent with the standard model'
    return 'unresolved against the standard model'


def run():
    from scipy.stats import chi2
    G, S = build(True)
    tie, tie_sd, ncom, diff_sd = tie_of(G, S, G['eta'], S['eta'])
    rhat, kap, eps, eta, is6, dm, sm = assemble(G, S, G['eta'], S['eta'], tie)
    U, R, nsd = fit(rhat, kap, eps, eta, is6)
    Z = np.load(os.path.join(HERE, 'sims_joint.npz'))
    ax = B.unit_lb(CFG['cf4']['l'], CFG['cf4']['b']); rng = np.random.default_rng(CFG['seed'] + 1)
    N = null_stats(Z['U_joint'], Z['R_joint'], tie_sd, ax, rng)
    u = N @ ax; upar = float(U @ ax); zA = (upar - u.mean()) / u.std(ddof=1)
    m = N.mean(0); C = np.cov(N.T); x2 = float((U - m) @ np.linalg.solve(C, U - m))
    l, b = B.lb_of(U)
    res = dict(tie=tie, tie_sd=tie_sd, n_common=ncom, common_diff_robust_sd=diff_sd, n_desi=int(dm.sum()), n_6df_added=int(sm.sum()),
               U=[float(v) for v in U], amp=float(np.linalg.norm(U)), l=l, b=b, noise_sd=[float(v) for v in nsd], R_per_dex=[float(v) for v in R],
               u_par=upar, null_mean=float(u.mean()), null_sd=float(u.std(ddof=1)), z_A=float(zA), decision=decide(zA),
               chi2=x2, p_chi2=float(chi2.sf(x2, 3)), p_empirical=float(np.mean([(v - m) @ np.linalg.solve(C, v - m) >= x2 for v in N])))
    # reported: the null without the tie error, and the 6dF part alone (its own zero point)
    u0 = Z['U_joint'] @ ax; res['z_A_no_tie_error'] = float((upar - u0.mean()) / u0.std(ddof=1))
    X = np.column_stack([S['rhat'][sm] / S['kappa'][sm, None], np.ones(sm.sum())]); w = 1 / (S['eps'][sm] ** 2 + (CFG['sigstar'] / S['kappa'][sm]) ** 2)
    p6 = np.linalg.solve((X * w[:, None]).T @ X, (X * w[:, None]).T @ S['eta'][sm]); l6, b6 = B.lb_of(p6[:3])
    res['sixdf_alone'] = dict(U=[float(v) for v in p6[:3]], amp=float(np.linalg.norm(p6[:3])), l=l6, b=b6, u_par=float(p6[:3] @ ax))
    res['desi_alone_cmbz'] = dict(u_par=float(desi_only_fit(G, G['eta'], dm) @ ax))
    json.dump(res, open(os.path.join(HERE, 'results.json'), 'w'), indent=1)
    print(json.dumps(res, indent=1))


def synthetic():
    """power from the standard-model skies alone (no data): the null's spread on u_par for several tie errors, and the z a flow of
    300 or 400 km/s along the axis would reach; DESI alone for comparison"""
    Z = np.load(os.path.join(HERE, 'sims_joint.npz')); ax = B.unit_lb(CFG['cf4']['l'], CFG['cf4']['b'])
    rng = np.random.default_rng(5); out = {'n_skies': int(len(Z['U_joint']))}
    ud = Z['U_desi'] @ ax; out['desi_alone'] = dict(mean=float(ud.mean()), sd=float(ud.std(ddof=1)))
    R = Z['R_joint']; out['R_along_axis_per_0.001dex'] = float(np.mean(R @ ax) * 0.001); out['R_dir'] = list(B.lb_of(R.mean(0)))
    out['joint'] = {}
    for st in (0.0, 0.002, 0.004, 0.006, 0.009):
        N = null_stats(Z['U_joint'], R, st, ax, rng); u = N @ ax; sd = float(u.std(ddof=1))
        out['joint'][f'{st:.3f}'] = dict(mean=float(u.mean()), sd=sd, z_for_300=300 / sd, z_for_400=400 / sd, rms3d=float(np.sqrt((N ** 2).sum(1).mean())))
    json.dump(out, open(os.path.join(HERE, 'synthetic.json'), 'w'), indent=1)
    print(json.dumps(out, indent=1))


# ------------------------------------------------------------------------------------------------ after the result (post hoc)
def fit_free_offset(rhat, kap, eps, eta, is6):
    """U with separate zero points for DESI and 6dF (no tie)"""
    X = np.column_stack([rhat / kap[:, None], np.ones(len(kap)), is6.astype(float)]); w = 1.0 / (eps ** 2 + (CFG['sigstar'] / kap) ** 2)
    A = (X * w[:, None]).T @ X; Ai = np.linalg.inv(A); p = Ai @ ((X * w[:, None]).T @ eta)
    return p[:3], float(p[4]), np.sqrt(np.diag(Ai))


def sims_free(n):
    """standard-model skies (seed as the frozen sims) fitted with separate zero points"""
    G, S = build(False); F = B.Field(); rng = np.random.default_rng(CFG['seed'])
    posd = G['rhat'] * G['r'][:, None]; poss = S['rhat'] * S['r'][:, None]; out = []; t0 = time.time()
    for k in range(n):
        comps = F.velocity(rng)
        vd = (F.sample(comps, posd) * G['rhat']).sum(1); vs = (F.sample(comps, poss) * S['rhat']).sum(1)
        nd = rng.normal(0, CFG['sigstar'], len(vd)); ns = rng.normal(0, CFG['sigstar'], len(vs))
        ns[S['in_desi']] = nd[S['desi_idx'][S['in_desi']]]
        eta_d = (vd + nd) / G['kappa'] + rng.normal(0, 1, len(vd)) * G['eps']
        eta_s = (vs + ns) / S['kappa'] + rng.normal(0, 1, len(vs)) * S['eps']
        rhat, kap, eps, eta, is6, dm, sm = assemble(G, S, eta_d, eta_s, 0.0)
        out.append(fit_free_offset(rhat, kap, eps, eta, is6)[0])
        if k % 20 == 0:
            print('free-offset sims', k, round(time.time() - t0), flush=True)
    np.savez(os.path.join(HERE, 'sims_free.npz'), U=np.array(out))


if __name__ == '__main__':
    if sys.argv[1] == 'sample':
        sample()
    elif sys.argv[1] == 'sims':
        sims(int(sys.argv[2]))
    elif sys.argv[1] == 'synthetic':
        synthetic()
    elif sys.argv[1] == 'run':
        run()
    elif sys.argv[1] == 'sims_free':
        sims_free(int(sys.argv[2]))
