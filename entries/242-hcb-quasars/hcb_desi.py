# -*- coding: utf-8 -*-
"""Workbench Entry 242: is the Hercules-Corona Borealis Great Wall a matter overdensity?  DESI DR1 quasars at 1.6 <= z <= 2.1.

Horvath et al. (2014, 2015, 2020, 2026) report that gamma-ray bursts at 1.6 < z <= 2.1 crowd into part of the northern sky:
13 of 44 inside a circle of radius 22.3 deg, 18 inside 34.4 deg, 25 inside 51.3 deg (2015), a structure of 2-3 Gpc; their 2026
papers keep the overdensity and ask for "confirmation with independent tracers such as galaxy or quasar samples".  They give no
centre in numbers, only the densest circles of their burst sample, so the test scans every centre DESI can reach.

Data (git-ignored; README.md): DESI DR1 LSS v1.5 QSO clustering catalogues and first random files, NGC and SGC
(data/desi-dr1-qso-lss/, Entry 240), weights WEIGHT.

Rule (Workbench section 242, hcbdesi):
  Ranges      H: 1.6 <= z <= 2.1 (the claim's); L: 0.8 <= z < 1.5 on the same sky (control for angular selection).
  Expected    E_X(C) = (weighted randoms with z in X inside circle C / all weighted randoms with z in X) x (all weighted data in X).
              DESI draws random redshifts from the data in each photometric region, so they carry each region's n(z), which
              differs by several per cent (angular-only expectations scattered by 0.04 between circles on mock data); a real
              excess is diluted by about its circle's share of its region's area.
  Excess      delta_X(C) = N_X(C) / E_X(C) - 1;  Delta(C) = (1 + delta_H) / (1 + delta_L) - 1.
  Circles     radius 22.3 and 34.4 deg (the claim's two smaller circles; 51.3 deg reported), centred on the HEALPix nside-16 pixel
              centres at Galactic b > 0 whose circle has at least 60% of its area on DESI pixels (nside 32, at least half the
              median random count).
  Decision    claimed matter overdensity seen: max Delta >= +0.10 for a radius and that circle's Delta exceeds every circle of
              the same radius on the control pair (1.1-1.5 against 0.8-1.05); excluded as a matter overdensity: max Delta < +0.10
              at both radii; else unresolved.  Predicted, if the bursts trace matter with bias at most the quasars' (2.8 at
              z = 1.85): Delta of order +3 to +7; the standard model: about +0.003.
  Reported    delta_H alone; the 51.3 deg circles; where the maxima lie.
Modes (from the repository root):
  coverage   randoms only: the circles that qualify
  synthetic  randoms only: mock data drawn from the randoms, with a +20% excess injected in one circle -> synthetic.json
  run        the frozen test -> results.json
"""
import json, os, sys, time
import numpy as np, healpy as hp
HERE = os.path.dirname(os.path.abspath(__file__)); ROOT = os.path.abspath(os.path.join(HERE, '..', '..'))
sys.path.insert(0, os.path.join(ROOT, 'entries', '240-quasar-groups'))
import lqg_desi as L   # noqa: E402  (reads the DESI files)
CFG = dict(H=(1.6, 2.1), L=(0.8, 1.5), ctrl_H=(1.1, 1.5), ctrl_L=(0.8, 1.05), radii=(22.3, 34.4, 51.3), decide_radii=(22.3, 34.4),
           centre_nside=16, cover_nside=32, cover_min=0.6, threshold=0.10, seed=20261242)


def read_all(kind):
    """positions, redshifts and weights over 0.8-2.1 (Entry 240's reader)"""
    return L.read(kind)


def cover_map(rra, rdec):
    ns = CFG['cover_nside']; cnt = np.bincount(hp.ang2pix(ns, rra, rdec, lonlat=True), minlength=hp.nside2npix(ns))
    return cnt >= 0.5 * np.median(cnt[cnt > 0])


def centres(full):
    ns = CFG['centre_nside']; ip = np.arange(hp.nside2npix(ns)); v = np.array(hp.pix2vec(ns, ip)).T
    ra, dec = hp.pix2ang(ns, ip, lonlat=True)
    from astropy.coordinates import SkyCoord; import astropy.units as u
    b = SkyCoord(ra=ra * u.deg, dec=dec * u.deg).galactic.b.deg
    out = {}
    for r in CFG['radii']:
        keep = []
        for i in np.nonzero(b > 0)[0]:
            disc = hp.query_disc(CFG['cover_nside'], v[i], np.radians(r))
            if full[disc].mean() >= CFG['cover_min']:
                keep.append(int(i))
        out[r] = keep
    return out, v, ra, dec, b


def circle_sums(vec_obj, w_obj, cen_v, r):
    """weighted sums of objects inside each circle (dot product test)"""
    c = np.cos(np.radians(r)); out = np.empty(len(cen_v))
    for k, cv in enumerate(cen_v):
        out[k] = w_obj[vec_obj @ cv >= c].sum()
    return out


def excess(dv, dz, dw, rv, rz, rw, cen_v, r, H, Lr):
    """expected counts from the randoms in the same redshift range, which carry each photometric region's n(z)"""
    out = []
    for lo, hi, top in ((H[0], H[1], True), (Lr[0], Lr[1], False)):
        md = (dz >= lo) & ((dz <= hi) if top else (dz < hi)); mr = (rz >= lo) & ((rz <= hi) if top else (rz < hi))
        R = circle_sums(rv[mr], rw[mr], cen_v, r) / rw[mr].sum()
        N = circle_sums(dv[md], dw[md], cen_v, r)
        out.append(N / (R * dw[md].sum()) - 1)
    dH, dL = out
    return dH, dL, (1 + dH) / (1 + dL) - 1


def coverage():
    rra, rdec, rz, rw = read_all('ran'); full = cover_map(rra, rdec)
    C, v, ra, dec, b = centres(full)
    out = {str(r): dict(n=len(C[r]), ra_range=[float(ra[C[r]].min()), float(ra[C[r]].max())] if C[r] else None) for r in CFG['radii']}
    json.dump(out, open(os.path.join(HERE, 'coverage.json'), 'w'), indent=1); print(json.dumps(out))


def setup():
    rra, rdec, rz, rw = read_all('ran'); full = cover_map(rra, rdec)
    C, v, ra, dec, b = centres(full)
    sub = np.random.default_rng(CFG['seed']).uniform(size=len(rw)) < 0.25        # a quarter of the randoms is ample
    return dict(rv=L.unitv(rra[sub], rdec[sub]), rw=rw[sub], rz=rz[sub], C=C, v=v, ra=ra, dec=dec, b=b)


def synthetic():
    S = setup(); g = np.random.default_rng(CFG['seed'] + 7)
    rra, rdec, rz, rw = read_all('ran')
    pick = g.uniform(size=len(rw)) < 0.07                                   # mock "data" from other randoms
    mv, mz, mw = L.unitv(rra[pick], rdec[pick]), rz[pick], rw[pick]
    r = 22.3; cen = S['C'][r][len(S['C'][r]) // 2]; cv = S['v'][cen]
    inH = (mv @ cv >= np.cos(np.radians(r))) & (mz >= CFG['H'][0]) & (mz <= CFG['H'][1])
    extra = np.nonzero(inH)[0]; add = g.choice(extra, int(0.2 * len(extra)), replace=False)
    mv2, mz2, mw2 = np.vstack([mv, mv[add]]), np.r_[mz, mz[add]], np.r_[mw, mw[add]]
    res = {}
    for name, (a, b_, c_) in (('none', (mv, mz, mw)), ('inject_0.2', (mv2, mz2, mw2))):
        dH, dL, D = excess(a, b_, c_, S['rv'], S['rz'], S['rw'], S['v'][S['C'][r]], r, CFG['H'], CFG['L'])
        k = S['C'][r].index(cen)
        res[name] = dict(max=float(D.max()), at_injected=float(D[k]), sd=float(D.std()), n=len(D))
        print(name, res[name], flush=True)
    json.dump(res, open(os.path.join(HERE, 'synthetic.json'), 'w'), indent=1)


def run():
    t0 = time.time(); S = setup()
    dra, ddec, dz, dw = read_all('dat'); dv = L.unitv(dra, ddec)
    out = dict(rule='Workbench section 242 (hcbdesi), frozen before any DESI quasar was counted in these circles', config=CFG, radii={})
    for r in CFG['radii']:
        idx = S['C'][r]; cv = S['v'][idx]
        if not idx:
            out['radii'][str(r)] = dict(circles=0, note='no circle of this radius has 60% of its area on DESI'); continue
        dH, dL, D = excess(dv, dz, dw, S['rv'], S['rz'], S['rw'], cv, r, CFG['H'], CFG['L'])
        cH, cL, Dc = excess(dv, dz, dw, S['rv'], S['rz'], S['rw'], cv, r, CFG['ctrl_H'], CFG['ctrl_L'])
        k = int(np.argmax(D))
        row = dict(circles=len(idx), max_Delta=float(D[k]), at_ra=float(S['ra'][idx[k]]), at_dec=float(S['dec'][idx[k]]), at_b=float(S['b'][idx[k]]),
                   delta_H_at_max=float(dH[k]), delta_L_at_max=float(dL[k]), mean_Delta=float(D.mean()), sd_Delta=float(D.std()),
                   max_delta_H=float(dH.max()), min_Delta=float(D.min()), control_max=float(Dc.max()), control_sd=float(Dc.std()),
                   all=[[float(S['ra'][i]), float(S['dec'][i]), float(a), float(b_), float(c_)] for i, a, b_, c_ in zip(idx, D, dH, dL)])
        out['radii'][str(r)] = row
        print(r, json.dumps({kk: (round(vv, 4) if isinstance(vv, float) else vv) for kk, vv in row.items() if kk != 'all'}), flush=True)
    dec = [out['radii'][str(r)] for r in CFG['decide_radii']]
    if any(x['max_Delta'] >= CFG['threshold'] and x['max_Delta'] > x['control_max'] for x in dec):
        verdict = 'a matter overdensity of the claimed kind is seen'
    elif all(x['max_Delta'] < CFG['threshold'] for x in dec):
        verdict = 'excluded as a matter overdensity: no circle of either radius exceeds +0.10'
    else:
        verdict = 'unresolved'
    out['decision'] = verdict; out['seconds'] = round(time.time() - t0, 1)
    json.dump(out, open(os.path.join(HERE, 'results.json'), 'w'), indent=1); print(verdict)


if __name__ == '__main__':
    {'coverage': coverage, 'synthetic': synthetic, 'run': run}[sys.argv[1]]()
