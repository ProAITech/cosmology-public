"""Power note (7 December 2026; no rotation measure is read, no rule frozen): would SPICE-RACS see magnetized gas flowing into
clusters along filaments?  Clusters at 0.05 <= z < 0.155 (Entry 176's eRASS1 clusters plus Entry 179's MCXC and PSZ2) with Tempel
et al. (2014) SDSS filaments attached within 1-5 Mpc/h, and SPICE-RACS source positions at 1-3 R500 split by whether they lie
within 30 deg of an attached filament's position angle.
Data: as entries/176-cluster-faraday-profile/cluster_rm.py, entries/179-cluster-faraday-other-half/other_half.py and
      data/tempel-filaments/table2.tsv (see entries/195-filament-currents-dr2/README.md).
Result: 304 clusters with filaments (3.0 per cluster), 388 sources at 1-3 R500, 159 toward a filament.  With RM variance near
100 rad^2/m^4 a difference below about 55 rad^2/m^4 cannot be seen at 3 sigma, while Entry 176 already bounds the whole excess at
1-2 R500 below about 11; so the test was not frozen.  It needs POSSUM's density or filaments over more sky.
Run from the repository root:  .venv/bin/python -I code/cluster_filament_power.py"""
import json, os, sys
import numpy as np
from scipy.spatial import cKDTree
HERE = os.path.dirname(os.path.abspath(__file__)); ROOT = os.path.abspath(os.path.join(HERE, '..'))
for sub in ('176-cluster-faraday-profile', '195-filament-currents-dr2', '179-cluster-faraday-other-half'):
    sys.path.insert(0, os.path.join(ROOT, 'entries', sub))
import cluster_rm as c176                                        # noqa: E402
import filaments_dr2 as f195                                     # noqa: E402
import other_half as oh                                          # noqa: E402
D2R = np.pi / 180
CFG = dict(zmin=0.05, zmax=0.155, Om_tempel=0.27, attach_lo=1.0, attach_hi=5.0, min_proj=0.5, along_deg=30.0,
           xlo=1.0, xhi=3.0)


def comoving_hmpc(z, Om, n=400):
    z = np.atleast_1d(z).astype(float)
    zz = (np.arange(n) + 0.5)[None, :] * z[:, None] / n
    return 2997.9 * (1 / np.sqrt(Om * (1 + zz) ** 3 + 1 - Om)).sum(1) * z / n


def radec_from_lb(l, b):
    from astropy.coordinates import SkyCoord
    import astropy.units as u
    c = SkyCoord(l=l * u.deg, b=b * u.deg, frame='galactic').icrs
    return c.ra.deg, c.dec.deg


def clusters_all():
    e, _ = c176.load_clusters()
    o, _ = oh.load_clusters()
    cl = {k: np.concatenate([e[k], o[k]]) for k in ('l', 'b', 'th', 'z', 'm500')}
    cl['cat'] = np.r_[np.zeros(len(e['z']), int), np.ones(len(o['z']), int)]
    return cl


def filament_pas(cl, F):
    """For clusters at zmin <= z < zmax: position angles (deg, east of north) of filaments attached within attach_lo-attach_hi Mpc/h."""
    ra, dec = radec_from_lb(cl['l'], cl['b'])
    sel = np.nonzero((cl['z'] >= CFG['zmin']) & (cl['z'] < CFG['zmax']))[0]
    tree = cKDTree(F['P'])
    out = {}
    for k in sel:
        n = f195.nvec(ra[k], dec[k]); D = comoving_hmpc(cl['z'][k], CFG['Om_tempel'])[0]
        C = n * D
        idx = tree.query_ball_point(C, CFG['attach_hi'])
        if not idx:
            continue
        idx = np.array(idx); dist = np.linalg.norm(F['P'][idx] - C, axis=1)
        idx = idx[dist >= CFG['attach_lo']]
        pas = []
        for fid in np.unique(F['fid'][idx]):
            pts = F['P'][idx[F['fid'][idx] == fid]]
            v = pts.mean(0) - C
            vt = v - (v @ n) * n                        # on the sky (survey frame)
            if np.linalg.norm(vt) < CFG['min_proj'] * np.linalg.norm(v):
                continue
            # position angle in equatorial terms: convert the tangent vector by comparing with small steps north and east
            e_n = f195.nvec(ra[k], dec[k] + 0.01) - n; e_n /= np.linalg.norm(e_n)
            e_e = f195.nvec(ra[k] + 0.01 / np.cos(dec[k] * D2R), dec[k]) - n; e_e /= np.linalg.norm(e_e)
            pas.append(np.degrees(np.arctan2(vt @ e_e, vt @ e_n)) % 360)
        if pas:
            out[int(k)] = pas
    return out, ra, dec


def source_split(S_ra, S_dec, x, which, pas, cra, cdec):
    """For sources at xlo <= x < xhi of a cluster with filaments: True if within along_deg of any filament PA."""
    m = (x >= CFG['xlo']) & (x < CFG['xhi']) & np.isin(which, list(pas.keys()))
    idx = np.nonzero(m)[0]
    along = np.zeros(len(idx), bool); pa_src = np.zeros(len(idx))
    for j, s in enumerate(idx):
        k = which[s]
        r1, d1, r2, d2 = cra[k] * D2R, cdec[k] * D2R, S_ra[s] * D2R, S_dec[s] * D2R
        pa = np.degrees(np.arctan2(np.sin(r2 - r1) * np.cos(d2), np.cos(d1) * np.sin(d2) - np.sin(d1) * np.cos(d2) * np.cos(r2 - r1))) % 360
        pa_src[j] = pa
        along[j] = any(abs((pa - p + 180) % 360 - 180) <= CFG['along_deg'] for p in pas[k])
    return idx, along, pa_src


if __name__ == '__main__':
    cl = clusters_all()
    F = f195.load_filaments()
    pas, cra, cdec = filament_pas(cl, F)
    _, src, _ = c176.load_spice()
    S, _ = c176.sample(src, c176.CFG['fg_radius'], c176.CFG['min_neigh'])
    Sra, Sdec = radec_from_lb(S['l'], S['b'])
    tree = cKDTree(c176.gal_unit(S['l'], S['b']))
    x, which = c176.scaled_distance(tree, len(S['l']), cl)
    idx, along, _ = source_split(Sra, Sdec, x, which, pas, cra, cdec)
    nf = [len(v) for v in pas.values()]
    out = dict(clusters_z=int(((cl['z'] >= CFG['zmin']) & (cl['z'] < CFG['zmax'])).sum()), clusters_with_filaments=len(pas),
               filaments_per_cluster_mean=float(np.mean(nf)), sources_1_3=int(len(idx)), along=int(along.sum()),
               along_expected_frac=float(np.mean([min(1, len(v) * 60 / 360) for v in pas.values()])))
    print(json.dumps(out))
