# -*- coding: utf-8 -*-
"""Workbench Entry 238: does the Faraday-rotation scatter of SPICE-RACS sight lines follow the density of the nearby cosmic web?
A check, independent of any void finder, of Entry 237's reported lean (void interiors scatter less, t = -2.3).

Galaxies: DESI DR1 Bright Galaxy Survey clustering catalogues, BGS_BRIGHT, LSS v1.5 (data/desi-dr1-bgs/; see README.md for paths,
URLs, sizes and checksums), 0.05 <= Z < 0.24 (the void catalogue's range), weights WEIGHT, with the same cut on the first random
file of each cap.  Maps: HEALPix nside 256 in Galactic coordinates; each cap's galaxy map scaled by its random-to-galaxy total, then
the aperture (radius 1 deg) sums AG and AR for every pixel; delta = AG/AR - 1; coverage = AR / (median full-pixel random count x
pixels in the aperture).
Sight lines: Entry 237's sample (Entry 176's SPICE-RACS DR2 sample beyond 2 theta500 of Entry 180's clusters) with coverage >= 0.8.
Statistic: D = V(densest third) - V(sparsest third), V = (1.4826 MAD)^2 - <e^2> (Entry 176).
Null: the maps turned in Galactic longitude by 300 angles (10-350 deg), the sight lines re-read on the turned maps and kept where
coverage >= 0.8, terciles redrawn; t = (D - null mean)/null sd.
Modes (from the repository root):
  maps    build work/maps.npz from the catalogues (positions only)
  power   synthetic skies at the real positions and errors (no rotation measure read) -> power.json
  run     the frozen test (Workbench section 238) -> results.json
"""
import json, os, sys, time
import numpy as np, healpy as hp
from astropy.io import fits
HERE = os.path.dirname(os.path.abspath(__file__)); ROOT = os.path.abspath(os.path.join(HERE, '..', '..')); WORK = os.path.join(HERE, 'work')
os.makedirs(WORK, exist_ok=True)
sys.path.insert(0, os.path.join(ROOT, 'entries', '237-void-walls'))
import void_walls as VW  # noqa: E402
C = VW.C
CFG = dict(nside=256, zmin=0.05, zmax=0.24, ap_deg=1.0, cov_min=0.8, nrot=300, seed=20261238, sigma_sky2=74.0,
           power_reps=6, power_nrot=40, aps_reported=(0.5, 2.0))
DATA = os.path.join(ROOT, 'data', 'desi-dr1-bgs')


def galactic_pix(ra, dec, nside):
    l, b = C.galactic(ra, dec)
    return hp.ang2pix(nside, l, b, lonlat=True)


def build_maps():
    npix = hp.nside2npix(CFG['nside']); G = {}; R = {}; info = {}
    for cap in ('NGC', 'SGC'):
        for kind, fn in (('dat', f'BGS_BRIGHT_{cap}_clustering.dat.fits'), ('ran', f'BGS_BRIGHT_{cap}_0_clustering.ran.fits')):
            d = fits.open(os.path.join(DATA, fn), memmap=True)[1].data
            z = np.asarray(d['Z'], float); ok = (z >= CFG['zmin']) & (z < CFG['zmax'])
            w = np.asarray(d['WEIGHT'], float)[ok]
            pix = galactic_pix(np.asarray(d['RA'], float)[ok], np.asarray(d['DEC'], float)[ok], CFG['nside'])
            m = np.bincount(pix, weights=w, minlength=npix)
            (G if kind == 'dat' else R)[cap] = m; info[f'{cap}_{kind}_rows'] = int(ok.sum())
    Gs = sum(G[c] * R[c].sum() / G[c].sum() for c in G); Rs = sum(R.values())
    full = float(np.median(Rs[Rs > 0]))
    ap = np.radians(CFG['ap_deg']); vec = np.array(hp.pix2vec(CFG['nside'], np.arange(npix))).T
    cand = np.unique(np.concatenate([hp.query_disc(CFG['nside'], vec[p], np.radians(CFG['ap_deg'] + 0.3)) for p in np.nonzero(Rs > 0)[0][::7]]))
    AG = np.zeros(npix); AR = np.zeros(npix); NP = np.zeros(npix)
    for p in cand:
        L = hp.query_disc(CFG['nside'], vec[p], ap)
        AG[p] = Gs[L].sum(); AR[p] = Rs[L].sum(); NP[p] = len(L)
    np.savez_compressed(os.path.join(WORK, 'maps.npz'), G=Gs, R=Rs, AG=AG, AR=AR, NP=NP, full=full)
    info.update(full_pixel_random=full, pixels_with_randoms=int((Rs > 0).sum()), area_deg2=float((Rs > 0).sum() * hp.nside2pixarea(CFG['nside'], degrees=True)))
    json.dump(info, open(os.path.join(HERE, 'maps.json'), 'w'), indent=1); print(json.dumps(info))


def load_maps():
    z = np.load(os.path.join(WORK, 'maps.npz'))
    return {k: z[k] for k in z.files}


def read_at(M, l, b, shift=0.0):
    """delta and coverage at (l - shift, b): the maps turned by +shift in longitude, read at the sight lines"""
    p = hp.ang2pix(CFG['nside'], np.mod(l - shift, 360.0), b, lonlat=True)
    AR, AG, NP = M['AR'][p], M['AG'][p], M['NP'][p]
    cov = np.where(NP > 0, AR / (M['full'] * np.maximum(NP, 1)), 0.0)
    delta = np.where(AR > 0, AG / np.maximum(AR, 1e-9) - 1.0, np.nan)
    return delta, cov


def D_of(d, e, delta, cov):
    ok = (cov >= CFG['cov_min']) & np.isfinite(delta)
    q1, q2 = np.quantile(delta[ok], [1 / 3, 2 / 3])
    lo = ok & (delta <= q1); hi = ok & (delta > q2)
    return C.V_of(d[hi], e[hi]) - C.V_of(d[lo], e[lo]), dict(n=int(ok.sum()), V_dense=C.V_of(d[hi], e[hi]), V_sparse=C.V_of(d[lo], e[lo]),
                                                              delta_terciles=[float(q1), float(q2)])


def test(d, e, l, b, M, rng, nrot):
    delta, cov = read_at(M, l, b); D, info = D_of(d, e, delta, cov); null = []
    for s in rng.uniform(10, 350, nrot):
        dl, cv = read_at(M, l, b, s); null.append(D_of(d, e, dl, cv)[0])
    null = np.array(null); return D, info, float(null.mean()), float(null.std(ddof=1))


def sightlines():
    src, k, _ = VW.positions()
    return src, k


def interior_flag(l, b):
    """positions only: sight lines within 0.7 radii of an Entry 237 void, and those at 1.3-2.0 radii of one (and not interior)"""
    from scipy.spatial import cKDTree
    V = VW.voids(); tree = cKDTree(C.gal_unit(l, b)); si, vi, rho = VW.pairs(tree, V)
    inn = np.zeros(len(l), bool); inn[si[rho < 0.7]] = True
    ref = np.zeros(len(l), bool); ref[si[(rho >= 1.3) & (rho < 2.0)]] = True
    return inn, ref & ~inn


def power():
    src, k = sightlines(); M = load_maps(); rng = np.random.default_rng(CFG['seed'])
    l, b, e = src['l'][k], src['b'][k], src['e'][k]
    delta, cov = read_at(M, l, b); ok = (cov >= CFG['cov_min']) & np.isfinite(delta)
    inn, ref = interior_flag(l, b)
    out = dict(sightlines=int(len(l)), covered=int(ok.sum()), delta_median=float(np.median(delta[ok])),
               delta_interior_mean=float(np.mean(delta[ok & inn])), delta_reference_mean=float(np.mean(delta[ok & ref])),
               n_interior=int((ok & inn).sum()), n_reference=int((ok & ref).sum()), runs={})
    gap = out['delta_reference_mean'] - out['delta_interior_mean']
    models = {'none': np.zeros(len(l)),
              'void_interiors_as_entry_237': np.where(inn, 0.0, 6.3),                         # every non-interior sight line +6.3
              'proportional_to_density': np.clip(6.3 / gap * (np.nan_to_num(delta) - out['delta_interior_mean']), 0, None)}
    for name, X in models.items():
        ts, Ds = [], []
        for rep in range(CFG['power_reps']):
            d = rng.normal(0, np.sqrt(CFG['sigma_sky2'] + e ** 2 + X))
            D, info, mu, sd = test(d, e, l, b, M, rng, CFG['power_nrot'])
            ts.append((D - mu) / sd); Ds.append(D - mu)
        out['runs'][name] = dict(t=[round(x, 2) for x in ts], t_mean=float(np.mean(ts)), excess_mean=float(np.mean(Ds)), null_sd_last=sd)
        print(name, json.dumps(out['runs'][name]), flush=True)
    json.dump(out, open(os.path.join(HERE, 'power.json'), 'w'), indent=1)
    print(json.dumps({k_: v for k_, v in out.items() if k_ != 'runs'}))


if __name__ == '__main__':
    {'maps': build_maps, 'power': power}[sys.argv[1]]()
