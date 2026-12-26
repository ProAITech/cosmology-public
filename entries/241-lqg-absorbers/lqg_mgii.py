# -*- coding: utf-8 -*-
"""Workbench Entry 241: do DESI DR1's Mg II absorbers corroborate the Huge-LQG, as Clowes et al. (2013, Section 3.1) said SDSS's did?

Clowes et al. offered "some independent corroboration": a kernel-smoothed sky map of Mg II absorbers (W_r(2796) >= 0.5 A) at
z = 1.1742-1.4232 on background DR7 quasars (z > 1.4232, non-BAL, i <= 19.1), whose track follows the Huge-LQG's.  No significance
was given.  Here: absorbers of that strength and slice on DESI DR1 background quasars, counted in the Huge-LQG's sky footprint,
against the same footprint turned elsewhere on the sky.

Data (git-ignored; README.md):
  data/desi-dr1-mgii/MgII-Absorbers-DR1.fits   DESI DR1 Mg II absorber VAC v1.0 (Entry 167; 65,750,400 bytes, sha256 38c2e628...)
  data/desi-dr1-qso/QSO_cat_iron_cumulative_v0.fits   DESI DR1 quasars (Entry 173), used for sight-line coverage only
  entries/240-quasar-groups/groups_all.json and lqg_desi.py (the Huge-LQG's padded hull, Entry 240)
Rule: Workbench section 241 (lqgmgii), frozen before any absorber in either footprint was read.
  Absorbers  ZWARN = 0, LINE_SNR_MIN >= 3, EW_2796 >= 0.5 A, Z_QSO >= 1.47, at least 10,000 km/s blueward of the quasar and redward of
             its Lyman alpha; one row per absorber (Entry 167's merge: same TARGETID within dz 0.001, or two TARGETIDs within 1" and dz
             0.001; keep the larger LINE_SNR_MIN, then the larger TSNR2_QSO).
  Slice S    1.1742 <= Z_MGII <= 1.4232 (Clowes et al.'s joint range); outer O: 0.80 <= Z_MGII <= 1.10 on the same sight lines.
  Footprint  HEALPix nside 128 pixels hit by 200,000 uniform points of the Huge-LQG's padded hull (Entry 240).
  Statistic  E = N_S / (R N_O) - 1 in the footprint; R = N_S / N_O over the whole catalogue with the Huge-LQG and CCLQG footprints
             left out.
  Null       300 rigid random rotations of the footprint holding at least 0.8 of its DESI sight lines (quasars Z >= 1.47 in the
             DR1 quasar catalogue); X = E - null mean, t = X / null sd.
  Predicted  X_pred = f_depth x (b_abs / b_q) x delta_q: f_depth 0.469 (the hull's mean depth over the slice's), b_abs / b_q 0.75-1.0,
             delta_q 0.40 (Clowes et al.'s whole hull) or 1.12 (their main and branch sets): low 0.141, high 0.525.
  Decision   t >= 3: corroborated.  Otherwise X + 1.645 sd < 0.141: not seen, even at the conservative contrast; X + 1.645 sd < 0.525:
             not seen at the contrast of the main and branch sets; else unresolved.
  Reported   the CCLQG the same way; both footprints together.

Modes (from the repository root):
  forecast   footprint, sight lines and the predicted contrast, from the hull and DESI quasar positions only (no absorber read)
  run        the frozen test -> results.json
"""
import json, os, sys, time
import numpy as np, healpy as hp
from astropy.io import fits
HERE = os.path.dirname(os.path.abspath(__file__)); ROOT = os.path.abspath(os.path.join(HERE, '..', '..'))
sys.path.insert(0, os.path.join(ROOT, 'entries', '240-quasar-groups'))
import lqg_desi as L   # noqa: E402
import chm             # noqa: E402
CFG = dict(nside=128, nmc=200000, slice=(1.1742, 1.4232), outer=(0.80, 1.10), zq_min=1.47, dv_min_kms=10000.0, ew_min=0.5,
           snr_min=3.0, nplace=300, cover_min=0.8, seed=20261241, b_ratio=(0.75, 1.0), dq=(0.40, 1.12))
QSO = os.path.join(ROOT, 'data', 'desi-dr1-qso', 'QSO_cat_iron_cumulative_v0.fits')
MGII = os.path.join(ROOT, 'data', 'desi-dr1-mgii', 'MgII-Absorbers-DR1.fits')
NAMES = (('HugeLQG', 73, 1.269), ('CCLQG', 34, 1.282))


def unit(ra, dec):
    return L.unitv(ra, dec)


def group(name):
    G, Q, X = L.groups()
    n, z = [(n, z) for k, n, z in NAMES if k == name][0]
    return [g for g in G if g['n'] == n and abs(g['z'] - z) < 0.002][0]


def footprint(g, rng):
    P = L.mc_points(g, rng, CFG['nmc'])
    r = np.linalg.norm(P, axis=1); ra = np.degrees(np.arctan2(P[:, 1], P[:, 0])) % 360; dec = np.degrees(np.arcsin(P[:, 2] / r))
    m = np.zeros(hp.nside2npix(CFG['nside']), bool); m[hp.ang2pix(CFG['nside'], ra, dec, lonlat=True)] = True
    return m, P, r


def comoving(z):
    return float(np.linalg.norm(chm.xyz(np.array([0.0]), np.array([0.0]), np.array([z]))[0]))


def sightlines():
    d = fits.open(QSO, memmap=True)[1].data
    tid = np.asarray(d['TARGETID']); z = np.asarray(d['Z'], float); ra = np.asarray(d['TARGET_RA'], float); dec = np.asarray(d['TARGET_DEC'], float)
    _, k = np.unique(tid, return_index=True)
    ok = np.isfinite(z[k]) & (z[k] >= CFG['zq_min'])
    return ra[k][ok], dec[k][ok], z[k][ok]


def in_mask(m, v, R=None):
    if R is not None:
        v = v @ R          # rotate the objects by R^T: same as turning the footprint by R
    return m[hp.vec2pix(CFG['nside'], v[:, 0], v[:, 1], v[:, 2])]


def depth_fraction(g, m, P, r):
    """mean comoving depth of the hull along sight lines through its footprint, over the slice's comoving depth"""
    V = L.volume(g, np.random.default_rng(1)); area_sr = m.sum() * hp.nside2pixarea(CFG['nside'])
    # volume = sum over pixels of (pixel solid angle x int r^2 dr) -> mean depth at the hull's mean distance
    rm = float(np.mean(r)); mean_depth = V / (area_sr * rm ** 2)
    return mean_depth, rm


def forecast():
    rng = np.random.default_rng(CFG['seed']); out = {}
    ra, dec, zq = sightlines(); v = unit(ra, dec)
    full = np.zeros(hp.nside2npix(CFG['nside']), int); np.add.at(full, hp.vec2pix(CFG['nside'], v[:, 0], v[:, 1], v[:, 2]), 1)
    for name, _, _ in NAMES:
        g = group(name); m, P, r = footprint(g, rng)
        depth, rm = depth_fraction(g, m, P, r)
        z_lo, z_hi = CFG['slice']; d_lo, d_hi = comoving(z_lo), comoving(z_hi)
        f_depth = depth / (d_hi - d_lo)
        n_sl = int(in_mask(m, v).sum()); area = float(m.sum() * hp.nside2pixarea(CFG['nside'], degrees=True))
        occ = full[m] > 0
        pred = {f'dq_{dq}': [f_depth * b * dq for b in CFG['b_ratio']] for dq in CFG['dq']}
        out[name] = dict(footprint_deg2=area, pixels=int(m.sum()), pixels_with_desi_sightlines=int(occ.sum()), sightlines=n_sl,
                         mean_depth_Mpc=depth, slice_depth_Mpc=d_hi - d_lo, f_depth=f_depth, predicted_E=pred,
                         expected_slice_absorbers_for_dNdz=[round(n_sl * dndz * (z_hi - z_lo)) for dndz in (0.2, 0.3)])
        print(name, json.dumps(out[name]), flush=True)
    json.dump(out, open(os.path.join(HERE, 'forecast.json'), 'w'), indent=1)


def load_absorbers():
    d = fits.open(MGII, memmap=True)[1].data
    cols = ['TARGETID', 'RA', 'DEC', 'ZWARN', 'Z_QSO', 'Z_MGII', 'EW_2796', 'LINE_SNR_MIN', 'TSNR2_QSO']
    t = {c: np.asarray(d[c]) for c in cols}
    zq, za = t['Z_QSO'].astype(float), t['Z_MGII'].astype(float)
    beta = ((1 + zq) ** 2 - (1 + za) ** 2) / ((1 + zq) ** 2 + (1 + za) ** 2)
    ok = ((t['ZWARN'] == 0) & (t['LINE_SNR_MIN'] >= CFG['snr_min']) & (t['EW_2796'] >= CFG['ew_min']) & (zq >= CFG['zq_min'])
          & (beta * 299792.458 >= CFG['dv_min_kms']) & (2796.35 * (1 + za) > 1215.67 * (1 + zq)))
    t = {c: v[ok] for c, v in t.items()}
    # Entry 167's merge
    order = np.lexsort((-t['TSNR2_QSO'], -t['LINE_SNR_MIN'])); t = {c: v[order] for c, v in t.items()}
    v = unit(t['RA'].astype(float), t['DEC'].astype(float)); keep = np.ones(len(order), bool)
    from scipy.spatial import cKDTree
    pairs = cKDTree(v).query_pairs(2 * np.sin(np.radians(1.0 / 3600) / 2), output_type='ndarray')
    pairs = pairs[np.abs(t['Z_MGII'][pairs[:, 0]] - t['Z_MGII'][pairs[:, 1]]) <= 0.001]
    keep[pairs.max(1)] = False                  # sorted best-first, so the later index is the worse row (as Entry 167)
    tid = t['TARGETID']; o = np.argsort(tid, kind='stable')       # same TARGETID within dz 0.001 at differing coordinates
    for a_, b_ in zip(o[:-1], o[1:]):
        if tid[a_] == tid[b_] and abs(t['Z_MGII'][a_] - t['Z_MGII'][b_]) <= 0.001:
            keep[max(a_, b_)] = False
    return dict(v=v[keep], z=t['Z_MGII'][keep].astype(float), n_raw=int(ok.sum()), n=int(keep.sum()))


def counts(A, m, R=None):
    inside = in_mask(m, A['v'], R)
    zs = A['z'][inside]
    return int(((zs >= CFG['slice'][0]) & (zs <= CFG['slice'][1])).sum()), int(((zs >= CFG['outer'][0]) & (zs <= CFG['outer'][1])).sum())


def run():
    t0 = time.time(); rng = np.random.default_rng(CFG['seed'])
    A = load_absorbers()
    ra, dec, zq = sightlines(); vs = unit(ra, dec)
    masks = {name: footprint(group(name), rng)[0] for name, _, _ in NAMES}
    both = masks['HugeLQG'] | masks['CCLQG']
    out_both = ~in_mask(both, A['v']); zz = A['z'][out_both]
    R = float(((zz >= CFG['slice'][0]) & (zz <= CFG['slice'][1])).sum() / ((zz >= CFG['outer'][0]) & (zz <= CFG['outer'][1])).sum())
    g2 = np.random.default_rng(CFG['seed'] + 1); res = {}
    for name, m in (('HugeLQG', masks['HugeLQG']), ('CCLQG', masks['CCLQG']), ('both', both)):
        nS, nO = counts(A, m); E = nS / (R * nO) - 1; n_sl = int(in_mask(m, vs).sum())
        nullE, tries = [], 0
        while len(nullE) < CFG['nplace'] and tries < 50 * CFG['nplace']:
            tries += 1; Rm = L.rand_rot(g2)
            if in_mask(m, vs, Rm).sum() < CFG['cover_min'] * n_sl:
                continue
            a, b = counts(A, m, Rm)
            if b > 0:
                nullE.append(a / (R * b) - 1)
        nullE = np.array(nullE); mu, sd = float(nullE.mean()), float(nullE.std(ddof=1)); X = E - mu
        r = dict(N_S=nS, N_O=nO, expected=R * nO, E=E, sightlines=n_sl, placements=len(nullE), null_mean=mu, null_sd=sd, X=X, t=X / sd,
                 X_upper95=X + 1.645 * sd, poisson_sd=float((1 + E) * np.sqrt(1 / max(nS, 1) + 1 / nO)),
                 null_rank_p=float((nullE >= E).mean()), null_E=[round(float(x), 5) for x in nullE])
        r['decision'] = ('corroborated' if r['t'] >= 3 else 'not seen, even at the conservative contrast' if r['X_upper95'] < 0.141 else
                         'not seen at the contrast of the main and branch sets' if r['X_upper95'] < 0.525 else 'unresolved')
        res[name] = r
        print(name, json.dumps({k: (round(v, 4) if isinstance(v, float) else v) for k, v in r.items() if k != 'null_E'}), flush=True)
    out = dict(rule='Workbench section 241 (lqgmgii), frozen before any absorber in either footprint was read', config=CFG,
               absorbers=dict(raw_after_cuts=A['n_raw'], merged=A['n']), R=R, results=res, seconds=round(time.time() - t0, 1))
    json.dump(out, open(os.path.join(HERE, 'results.json'), 'w'), indent=1)


if __name__ == '__main__':
    {'forecast': forecast, 'run': run}[sys.argv[1]]()
