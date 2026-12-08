# -*- coding: utf-8 -*-
"""Workbench Entry 217, before the rule: Perseus's dust spine from the SFD map, and the VLA sight lines' places relative to it.
No rotation measure is read here: the VLA table is fetched with its identifier and position columns only.
Spine: the chord from L1448 (RA 51.41, Dec +30.74) to IC 348 (RA 56.14, Dec +32.16), in a gnomonic Galactic frame at its midpoint;
  t along the chord (toward higher longitude), n across it (positive toward higher latitude).  For t from -1.5 to the chord length + 0.5
  in steps of 0.1 deg, the ridge h(t) is the n in [-1, +1] deg (step 0.05) with the largest E(B-V), the map smoothed along t by a
  0.5 deg running mean; h is then smoothed by a running median of 5 points (0.5 deg).  The rule freezes the vertices printed here.
Data: data/sfd-ebv/lambda_sfd_ebv.fits (Schlegel, Finkbeiner & Davis 1998 on HEALPix Nside 512, Galactic; NASA LAMBDA,
  https://lambda.gsfc.nasa.gov/data/foregrounds/SFD/lambda_sfd_ebv.fits, 25,174,080 bytes,
  sha256 a4a8b81dbc6da0c8a6e3562f04e07cf358cdae1862d2c68ae6eb44aa6bd71076);
  VLA Perseus RM catalogue (Hajizadeh et al. 2026, ApJS 283, 54; VizieR J/ApJS/283/54/table2), columns VCPMC, RAJ2000, DEJ2000 only.
Run from the repository root:  .venv/bin/python -I entries/217-perseus-vla/positions.py
"""
import json, os, urllib.request
import numpy as np
import healpy as hp
from astropy.coordinates import SkyCoord
import astropy.units as u
HERE = os.path.dirname(os.path.abspath(__file__)); ROOT = os.path.abspath(os.path.join(HERE, '..', '..'))
END_A = (51.41, 30.74); END_B = (56.14, 32.16)          # L1448, IC 348 (RA, Dec, deg)
URL = 'https://vizier.cfa.harvard.edu/viz-bin/asu-tsv?-source=J/ApJS/283/54/table2&-out=VCPMC,RAJ2000,DEJ2000&-out.max=unlimited'


def gal(ra, dec):
    c = SkyCoord(ra=np.atleast_1d(ra) * u.deg, dec=np.atleast_1d(dec) * u.deg).galactic
    return c.l.deg, c.b.deg


def frame():
    la, ba = gal(*END_A); lb, bb = gal(*END_B)
    va = hp.ang2vec(la[0], ba[0], lonlat=True); vb = hp.ang2vec(lb[0], bb[0], lonlat=True)
    m = va + vb; m /= np.linalg.norm(m); l0, b0 = hp.vec2ang(m, lonlat=True)
    return float(l0[0]), float(b0[0])


def gnomonic(l, b, l0, b0):
    l, b, l0, b0 = map(np.radians, (l, b, l0, b0))
    cosc = np.sin(b0) * np.sin(b) + np.cos(b0) * np.cos(b) * np.cos(l - l0)
    x = np.cos(b) * np.sin(l - l0) / cosc
    y = (np.cos(b0) * np.sin(b) - np.sin(b0) * np.cos(b) * np.cos(l - l0)) / cosc
    return np.degrees(x), np.degrees(y)


def inv_gnomonic(x, y, l0, b0):
    x, y = np.radians(x), np.radians(y); l0r, b0r = np.radians(l0), np.radians(b0)
    rho = np.hypot(x, y); c = np.arctan(rho)
    with np.errstate(invalid='ignore', divide='ignore'):
        b = np.arcsin(np.cos(c) * np.sin(b0r) + np.where(rho > 0, y * np.sin(c) * np.cos(b0r) / rho, 0))
        l = l0r + np.arctan2(x * np.sin(c), rho * np.cos(b0r) * np.cos(c) - y * np.sin(b0r) * np.sin(c))
    return np.degrees(l) % 360, np.degrees(b)


def chord_axes(l0, b0):
    la, ba = gal(*END_A); lb, bb = gal(*END_B)
    xa, ya = gnomonic(la, ba, l0, b0); xb, yb = gnomonic(lb, bb, l0, b0)
    e = np.array([xb[0] - xa[0], yb[0] - ya[0]]); L = float(np.hypot(*e)); e /= L
    nvec = np.array([-e[1], e[0]])                        # left of the chord direction
    return np.array([xa[0], ya[0]]), e, nvec, L


def main():
    l0, b0 = frame(); A, e, nv, L = chord_axes(l0, b0)
    print('frame centre l,b', round(l0, 4), round(b0, 4), 'chord length', round(L, 4), 'n-vector', nv.round(4), '(toward higher b if n_y > 0)')
    m = hp.read_map(os.path.join(ROOT, 'data', 'sfd-ebv', 'lambda_sfd_ebv.fits'), verbose=False) if 'verbose' in hp.read_map.__code__.co_varnames else hp.read_map(os.path.join(ROOT, 'data', 'sfd-ebv', 'lambda_sfd_ebv.fits'))
    nside = hp.get_nside(m)
    ts = np.round(np.arange(-1.5, L + 0.5 + 1e-9, 0.1), 3); ns = np.round(np.arange(-1.0, 1.0 + 1e-9, 0.05), 3)
    grid = np.zeros((len(ts), len(ns)))
    for i, t in enumerate(ts):
        for j, n in enumerate(ns):
            p = A + t * e + n * nv; l, b = inv_gnomonic(p[0], p[1], l0, b0)
            grid[i, j] = hp.get_interp_val(m, l, b, lonlat=True)
    sm = np.array([grid[max(0, i - 2):i + 3].mean(0) for i in range(len(ts))])
    h = ns[np.argmax(sm, 1)]; hmed = np.array([np.median(h[max(0, i - 2):i + 3]) for i in range(len(ts))])
    peak = sm.max(1)
    # VLA positions only
    raw = urllib.request.urlopen(URL, timeout=120).read().decode('utf-8', 'replace')
    rows = [r.split('\t') for r in raw.splitlines() if r and not r.startswith('#')]
    hdr = rows[0]; data = [r for r in rows[2:] if len(r) >= 3 and r[0].strip().startswith('J')]
    ra = np.array([float(r[hdr.index('RAJ2000')]) for r in data]); de = np.array([float(r[hdr.index('DEJ2000')]) for r in data])
    l, b = gal(ra, de); x, y = gnomonic(l, b, l0, b0)
    P = np.stack([x, y], 1) - A; t = P @ e; n = P @ nv
    hs = np.interp(t, ts, hmed); d = n - hs
    ebv = hp.get_interp_val(m, l, b, lonlat=True)
    zones = [(0.05, 0.5), (0.5, 1.0), (1.0, 2.0), (2.0, 9)]
    counts = {f'{a}-{c}': dict(plus=int(((d > a) & (d <= c)).sum()), minus=int(((d < -a) & (d >= -c)).sum())) for a, c in zones}
    out = dict(frame_lb=[l0, b0], chord_length=L, n_vector=nv.tolist(), ridge=dict(t=ts.tolist(), h=hmed.tolist(), h_raw=h.tolist(), ebv_peak=peak.round(4).tolist()),
               vla=dict(n=len(ra), t_range=[float(t.min()), float(t.max())], d_range=[float(d.min()), float(d.max())], zone_counts=counts,
                        within_spine_extent=int(((t >= -1.0) & (t <= L + 0.5)).sum()), ebv_quantiles=np.percentile(ebv, [5, 25, 50, 75, 95]).round(3).tolist(),
                        ebv_by_absd=[[a, c, float(np.median(ebv[(np.abs(d) > a) & (np.abs(d) <= c)])) if ((np.abs(d) > a) & (np.abs(d) <= c)).any() else None] for a, c in zones]))
    json.dump(out, open(os.path.join(HERE, 'positions.json'), 'w'), indent=1)
    print('ridge h(t) every 0.5 deg:', [(float(tt), float(hh), float(pp)) for tt, hh, pp in zip(ts[::5], hmed[::5], peak[::5].round(3))])
    print(json.dumps(out['vla'], indent=0))


if __name__ == '__main__':
    main()
