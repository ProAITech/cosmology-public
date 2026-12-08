# -*- coding: utf-8 -*-
"""Workbench Entry 233, before the rule is frozen: the clouds, their spines from dust alone, and the SPICE-RACS source counts in each
window and at each null placement.  No rotation measure is read here.

Clouds: eight large nearby star-forming clouds in SPICE-RACS DR2's sky (Dec < +49 deg) with centres at |b| >= 8 deg, none tested for a
step at its spine before (Orion A and Perseus, Entries 161, 162, 166, 217, 218, are listed for the reported stack only; California's
off-cloud SPICE-RACS rotation measures were read for Entry 218's gradient, and SPICE-RACS rotation measures over Ophiuchus, Lupus and
Corona Australis were read in Entries 197, 205 and 209 as parts of a Galactic-centre symmetry fit, never across a cloud's spine).
Boxes (Galactic centre and radius, deg) are set from the clouds' catalogued extents; distances (Zucker et al. 2020) are for reporting.

Spine: in a flat frame at the box centre (x = (l - l0) cos b0, y = b - b0), SFD E(B-V) at HEALPix pixels within the box radius;
  background a plane in (x, y) fitted with clipping (pixels 2 robust sd above or 4 below the plane are left out, 10 passes); weights
  w = E - plane where that is at least 0.2 mag, otherwise 0; a cloud is kept only if the weighted moments' axis ratio (elongation,
  the square root of the eigenvalue ratio) is at least 1.5, so that it has a spine; the spine passes through
  the weighted centroid along the principal axis of the weighted second moments; its length L = 4 sqrt(major eigenvalue), at most
  twice the box radius.  Coordinates of a source: s along the spine from its midpoint, d across it (positive to the left of the
  direction of increasing Galactic longitude along the spine).
Window: |s| <= L/2 + 1 deg, 0.05 < |d| <= 6 deg.
Null placements: the same frame (spine midpoint, orientation, length) moved by dl = +-10, +-12.5, ..., +-60 deg and db = -4, 0, +4 deg;
  kept if the moved midpoint has |b| >= 5 deg, lies more than 8 deg from every listed cloud's centre, and its window holds at least
  half as many sources as the real one.
Data: data/sfd-ebv/lambda_sfd_ebv.fits (Entry 217's; SFD 1998 on HEALPix, NASA LAMBDA); SPICE-RACS DR2 positions through
  entries/171-spice-faraday-redshift/work/spice_rm.npz (merged per source as in Entry 174).
Run from the repository root:  .venv/bin/python -I entries/233-cloud-currents-stack/positions.py
"""
import json, os, sys
import numpy as np
import healpy as hp
HERE = os.path.dirname(os.path.abspath(__file__)); ROOT = os.path.abspath(os.path.join(HERE, '..', '..'))
sys.path.insert(0, os.path.join(ROOT, 'entries', '174-quaia-replication'))
import quaia_growth as q   # noqa: E402

CLOUDS = {   # key: (name, l0, b0, box radius deg, distance pc, role)
    'tau': ('Taurus', 171.5, -14.5, 7.0, 140, 'new'),
    'orib': ('Orion B', 206.5, -14.5, 3.5, 400, 'new'),
    'cal': ('California', 161.0, -8.8, 4.0, 470, 'new'),
    'oph': ('Ophiuchus', 354.5, 17.0, 5.0, 140, 'new'),
    'lup': ('Lupus', 339.5, 14.5, 6.0, 160, 'new'),
    'cra': ('Corona Australis', 0.0, -18.5, 3.0, 150, 'new'),
    'cha': ('Chamaeleon I', 297.0, -15.5, 2.5, 190, 'new'),
    'mus': ('Musca', 301.0, -8.8, 2.5, 170, 'new'),
    'oria': ('Orion A', 211.5, -19.3, 3.5, 420, 'earlier'),
    'per': ('Perseus', 159.7, -18.7, 3.0, 300, 'earlier'),
}
CFG = dict(dE=0.2, min_elong=1.5, wmax=6.0, dmin=0.05, spad=1.0, inner=2.0, shifts_l=[s * v for v in np.arange(10.0, 60.01, 2.5) for s in (-1, 1)],
           shifts_b=[-4.0, 0.0, 4.0], bmin_null=5.0, avoid=8.0, min_src=150, half=0.5)
SFD = os.path.join(ROOT, 'data', 'sfd-ebv', 'lambda_sfd_ebv.fits')


def unit_lb(l, b):
    l, b = np.radians(l), np.radians(b)
    return np.stack([np.cos(b) * np.cos(l), np.cos(b) * np.sin(l), np.sin(b)], axis=-1)


def spines(m=None):
    m = hp.read_map(SFD) if m is None else m
    nside = hp.get_nside(m); out = {}
    for k, (name, l0, b0, R, dist, role) in CLOUDS.items():
        pix = hp.query_disc(nside, unit_lb(l0, b0), np.radians(R))
        th, ph = hp.pix2ang(nside, pix); l = np.degrees(ph); b = 90 - np.degrees(th)
        E = m[pix]; x = ((l - l0 + 180) % 360 - 180) * np.cos(np.radians(b0)); y = b - b0
        A = np.column_stack([np.ones(len(x)), x, y]); keep = np.ones(len(x), bool)
        for _ in range(10):                               # background plane, clipped above (the cloud) and below
            c = np.linalg.lstsq(A[keep], E[keep], rcond=None)[0]; r = E - A @ c
            sd = 1.4826 * np.median(np.abs(r[keep] - np.median(r[keep])))
            keep = (r < 2 * sd) & (r > -4 * sd)
        Ebg = float(np.median(A @ c)); resid = E - A @ c
        w = np.where(resid >= CFG['dE'], resid, 0.0)
        W = w.sum(); cx, cy = (w * x).sum() / W, (w * y).sum() / W
        C = np.cov(np.vstack([x - cx, y - cy]), aweights=w)
        ev, evec = np.linalg.eigh(C); ax = evec[:, 1]
        if ax[0] < 0:
            ax = -ax                                      # point toward increasing l
        L = float(min(4 * np.sqrt(ev[1]), 2 * R))
        lm = l0 + cx / np.cos(np.radians(b0)); bm = b0 + cy
        out[k] = dict(name=name, role=role, dist_pc=dist, box=[l0, b0, R], E_bg=Ebg, n_pix_weighted=int((w > 0).sum()),
                      mid=[float(lm % 360), float(bm)], pa_deg=float(np.degrees(np.arctan2(ax[1], ax[0]))), length_deg=L,
                      elongation=float(np.sqrt(ev[1] / ev[0])))
    return out


def frame_coords(l, b, mid, pa_deg):
    """flat frame at the spine midpoint: s along the spine (toward increasing l), d across (to its left)"""
    lm, bm = mid
    x = ((l - lm + 180) % 360 - 180) * np.cos(np.radians(bm)); y = b - bm
    a = np.radians(pa_deg); s = x * np.cos(a) + y * np.sin(a); d = -x * np.sin(a) + y * np.cos(a)
    return s, d


def window(s, d, L):
    return (np.abs(s) <= L / 2 + CFG['spad']) & (np.abs(d) > CFG['dmin']) & (np.abs(d) <= CFG['wmax'])


def placements(sp, src):
    """real and null frames per cloud; each with the indices of its window's sources"""
    l, b = src['l'], src['b']; centres = {k: (v[1], v[2]) for k, v in CLOUDS.items()}
    vc = {k: unit_lb(*c) for k, c in centres.items()}
    out = {}
    for k, S in sp.items():
        near = (np.abs(b - S['mid'][1]) <= 12) & (np.abs(((l - S['mid'][0] + 180) % 360) - 180) <= 20 / max(np.cos(np.radians(abs(S['mid'][1]) + 12)), 0.2))
        s, d = frame_coords(l[near], b[near], S['mid'], S['pa_deg']); w = window(s, d, S['length_deg'])
        real_idx = np.nonzero(near)[0][w]
        nulls = []
        for dl in CFG['shifts_l']:
            for db in CFG['shifts_b']:
                mid = [(S['mid'][0] + dl) % 360, S['mid'][1] + db]
                if abs(mid[1]) < CFG['bmin_null']:
                    continue
                vm = unit_lb(*mid)
                if any(np.degrees(np.arccos(np.clip(vm @ v, -1, 1))) <= CFG['avoid'] for v in vc.values()):
                    continue
                nr = (np.abs(b - mid[1]) <= 12) & (np.abs(((l - mid[0] + 180) % 360) - 180) <= 20 / max(np.cos(np.radians(abs(mid[1]) + 12)), 0.2))
                s2, d2 = frame_coords(l[nr], b[nr], mid, S['pa_deg']); w2 = window(s2, d2, S['length_deg'])
                idx = np.nonzero(nr)[0][w2]
                if len(idx) >= CFG['half'] * len(real_idx):
                    nulls.append(dict(dl=float(dl), db=float(db), mid=mid, idx=idx))
        out[k] = dict(real=real_idx, nulls=nulls)
    return out


def main():
    m = hp.read_map(SFD); sp = spines(m)
    rows, src, info = q.load_spice()
    P = placements(sp, src)
    rep = {}
    for k, S in sp.items():
        r = P[k]['real']; s, d = frame_coords(src['l'][r], src['b'][r], S['mid'], S['pa_deg'])
        Ein = hp.get_interp_val(m, src['l'][r], src['b'][r], lonlat=True)
        rep[k] = dict(S, kept_by_axis_ratio=bool(S['elongation'] >= CFG['min_elong']), n_window=int(len(r)), n_inner=int((np.abs(d) <= CFG['inner']).sum()), n_left=int((d > 0).sum()),
                      n_right=int((d < 0).sum()), median_e=float(np.median(src['e'][r])), n_null=len(P[k]['nulls']),
                      E_median_at_sources_inner=float(np.median(Ein[np.abs(d) <= CFG['inner']])),
                      E_median_at_sources_outer=float(np.median(Ein[np.abs(d) > CFG['inner']])),
                      null_counts_median=float(np.median([len(n['idx']) for n in P[k]['nulls']])) if P[k]['nulls'] else 0.0)
        print(k, json.dumps({kk: (round(v, 3) if isinstance(v, float) else v) for kk, v in rep[k].items() if kk not in ('box',)}), flush=True)
    json.dump(dict(config={kk: (v if not isinstance(v, list) else [float(x) for x in v]) for kk, v in CFG.items()}, clouds=rep, spice=info),
              open(os.path.join(HERE, 'positions.json'), 'w'), indent=1)


if __name__ == '__main__':
    main()
