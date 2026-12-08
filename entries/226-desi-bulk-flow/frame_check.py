# -*- coding: utf-8 -*-
"""Workbench Entry 226, after the frozen result: are the figure data's redshifts in the CMB frame, corrected once?
DESI's flow (386 km/s toward l = 289, b = +15) lies 39 deg from the Sun's CMB apex.  If the redshifts were corrected for the Sun's
motion twice, the fitted flow would carry about 370 km/s toward the apex; if not at all, toward the anti-apex.  The PV catalogue is
not yet public (Zenodo 17784593 holds only a README), so the figure data's redshift column is compared with DESI DR1's heliocentric
redshifts for the same galaxies.
Data.  data/desi-dr1-zcat/zpix-sv3-bright.fits (DESI DR1, https://data.desi.lbl.gov/public/dr1/spectro/redux/iron/zcatalog/v1/
  zpix-sv3-bright.fits; size and sha256 in frame_check.json), columns TARGET_RA, TARGET_DEC, Z, ZWARN, SPECTYPE only; and the figure
  data's RA, Dec and redshift columns (no log-distance ratio is read).
Method.  Match within 1.5 arcsec (ZWARN = 0, GALAXY).  Planck 2018 dipole: 369.82 km/s toward (l, b) = (264.021, 48.253).  One
  correction predicts z_fig - z_helio = d1 = (1 + z_h) / (1 - v.r/c) - 1 - z_h.  Fit z_fig - z_h = a d1 + c0: a = 1 once, 0 none, 2 twice.
  A free dipole fit (3 components and a constant, in km/s) is reported as well.
Second check (mode sdss): which frame is the log-distance ratio in?  The SDSS peculiar-velocity catalogue (Howlett et al. 2022,
  Zenodo 6824749, data/sdss-pv-howlett2022/SDSS_PV_public.dat; size and sha256 in frame_check.json) gives zhelio, zcmb and logdist
  (CMB frame).  For galaxies in both catalogues (match within 3 arcsec), fit eta_DESI - logdist_SDSS = a t + c, with
  t = log10(D(zhelio)/D(zcmb)) from the SDSS redshifts: a = +1 if DESI's eta used no correction, 0 once, -1 twice.  Huber-weighted
  least squares (k = 1.5 robust sd), error from 1,000 bootstrap resamples of the matched galaxies.  Because t varies across SDSS's
  northern footprint mostly through 1/z, a is also fitted with free offsets in 12 equal-count redshift bins (the sky pattern at fixed
  z), against logdist and logdist_corr (SDSS's bias-corrected value), with the free dipole of the difference in km/s and the slope of
  the difference on SDSS's extinction_r (300 bootstrap resamples each); and the dipole of the difference with the extinction term
  included, with its component along DESI's flow (288.6, +15.3).
Run from the repository root:  .venv/bin/python -I entries/226-desi-bulk-flow/frame_check.py [sdss]
"""
import hashlib, json, os, sys
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
import bulk_flow as B
ROOT = os.path.abspath(os.path.join(HERE, '..', '..'))
ZCAT = os.path.join(ROOT, 'data', 'desi-dr1-zcat', 'zpix-sv3-bright.fits')
C = 299792.458; VSUN = 369.82; APEX = (264.021, 48.253)


def unit_radec(ra, dec):
    ra, dec = np.radians(ra), np.radians(dec)
    return np.stack([np.cos(dec) * np.cos(ra), np.cos(dec) * np.sin(ra), np.sin(dec)], axis=-1)


def main():
    from astropy.io import fits
    from scipy.spatial import cKDTree
    h = hashlib.sha256()
    with open(ZCAT, 'rb') as f:
        for chunk in iter(lambda: f.read(1 << 24), b''):
            h.update(chunk)
    with fits.open(ZCAT, memmap=True) as hd:
        d = hd[1].data
        ra, dec, zh, zw, st = (np.array(d[c]) for c in ('TARGET_RA', 'TARGET_DEC', 'Z', 'ZWARN', 'SPECTYPE'))
    st = np.char.strip(st.astype(str))
    ok = (zw == 0) & (st == 'GALAXY') & (zh > 0.005) & (zh < 0.11)
    ra, dec, zh = ra[ok], dec[ok], zh[ok]
    A = np.load(B.NPY)
    fra, fdec, fz = np.degrees(A[:, 1].astype(float)), np.degrees(A[:, 2].astype(float)), A[:, 3].astype(float)
    tree = cKDTree(unit_radec(ra, dec))
    dist, idx = tree.query(unit_radec(fra, fdec), distance_upper_bound=np.radians(1.5 / 3600) * 1.0001)
    m = np.isfinite(dist)
    rh = unit_radec(fra[m], fdec[m]); zhm = zh[idx[m]]; zf = fz[m]
    # equatorial unit vector of the apex
    apg = B.unit_lb(*APEX); ape = B.MG.T @ apg
    beta = VSUN / C * (rh @ ape)
    d1 = (1 + zhm) / (1 - beta) - 1 - zhm
    y = zf - zhm
    X = np.column_stack([d1, np.ones(len(y))]); p, res, *_ = np.linalg.lstsq(X, y, rcond=None)
    r = y - X @ p; s = np.sqrt(np.sum(r ** 2) / (len(y) - 2)); cov = s ** 2 * np.linalg.inv(X.T @ X)
    # free dipole in km/s, Galactic
    g = (B.MG @ rh.T).T
    Xd = np.column_stack([g * (1 + zhm)[:, None] / C, np.ones(len(y))]); pd, *_ = np.linalg.lstsq(Xd, y, rcond=None)
    Ud = pd[:3]; l, b = B.lb_of(Ud)
    out = dict(zcat=dict(path='data/desi-dr1-zcat/zpix-sv3-bright.fits', size=os.path.getsize(ZCAT), sha256=h.hexdigest(), n_good=int(ok.sum())),
               n_matched=int(m.sum()), n_unique_zcat=int(len(np.unique(idx[m]))), sep_arcsec_median=float(np.degrees(np.median(dist[m])) * 3600),
               scale_a=float(p[0]), scale_a_sd=float(np.sqrt(cov[0, 0])), const=float(p[1]), resid_rms_kms=float(s * C),
               free_dipole=dict(amp=float(np.linalg.norm(Ud)), l=l, b=b, const_kms=float(pd[3] * C)),
               d1_range_kms=[float(d1.min() * C), float(d1.max() * C)],
               frac_within_30kms_of_once=float(np.mean(np.abs(y - d1) * C < 30)), frac_within_30kms_of_none=float(np.mean(np.abs(y) * C < 30)))
    json.dump(out, open(os.path.join(HERE, 'frame_check.json'), 'w'), indent=1)
    print(json.dumps(out, indent=1))


def sdss():
    from scipy.spatial import cKDTree
    path = os.path.join(ROOT, 'data', 'sdss-pv-howlett2022', 'SDSS_PV_public.dat')
    h = hashlib.sha256(open(path, 'rb').read()).hexdigest()
    head = open(path).readline().lstrip('#').split()
    T = np.genfromtxt(path, comments='#', usecols=[head.index(c) for c in ('RA', 'Dec', 'zhelio', 'zcmb', 'logdist', 'logdist_err')])
    ra, dec, zh, zc, ld, lde = T.T
    A = np.load(B.NPY)
    fra, fdec = np.degrees(A[:, 1].astype(float)), np.degrees(A[:, 2].astype(float))
    eta, eps, zf = A[:, 0].astype(float), A[:, 4].astype(float), A[:, 3].astype(float)
    dist, idx = cKDTree(unit_radec(ra, dec)).query(unit_radec(fra, fdec), distance_upper_bound=np.radians(3 / 3600))
    m = np.isfinite(dist)
    i = idx[m]; zt, dt, _ = B.dist_table()
    t = np.log10(np.interp(zh[i], zt, dt) / np.interp(zc[i], zt, dt))
    y = eta[m] - ld[i]; w0 = 1 / (eps[m] ** 2 + lde[i] ** 2)

    def huber(y, t, w0):
        X = np.column_stack([t, np.ones(len(t))]); p = np.linalg.lstsq(X * np.sqrt(w0)[:, None], y * np.sqrt(w0), rcond=None)[0]
        for _ in range(50):
            r = (y - X @ p) * np.sqrt(w0); s = 1.4826 * np.median(np.abs(r - np.median(r)))
            u = np.abs(r) / (1.5 * s); w = w0 * np.where(u <= 1, 1, 1 / np.maximum(u, 1e-12))
            p = np.linalg.lstsq(X * np.sqrt(w)[:, None], y * np.sqrt(w), rcond=None)[0]
        return p
    p = huber(y, t, w0); rng = np.random.default_rng(20261226); bs = []
    for _ in range(1000):
        k = rng.integers(0, len(y), len(y)); bs.append(huber(y[k], t[k], w0[k])[0])
    zdiff = float(np.median(np.abs(zf[m] - zh[i])) * C)
    head2 = ('logdist_corr', 'l', 'b', 'extinction_r')
    T2 = np.genfromtxt(path, comments='#', usecols=[head.index(c) for c in head2]); ldc, lg, bg, ext = T2.T
    zc_i = zc[i]; edges = np.quantile(zc_i, np.linspace(0, 1, 13)); Z = np.eye(12)[np.clip(np.searchsorted(edges, zc_i, side='right') - 1, 0, 11)]
    _, _, Et = B.dist_table()
    kap = C * np.log(10) / ((1 + zc_i) * C / (100 * np.interp(zc_i, zt, Et) * np.interp(zc_i, zt, dt)) - 1)
    g = B.unit_lb(lg[i], bg[i]).T; apex = B.unit_lb(*APEX)

    def hub(X, yy, ww):
        q = np.linalg.lstsq(X * np.sqrt(ww)[:, None], yy * np.sqrt(ww), rcond=None)[0]
        for _ in range(40):
            r = (yy - X @ q) * np.sqrt(ww); sc = 1.4826 * np.median(np.abs(r - np.median(r))); u = np.abs(r) / (1.5 * sc)
            w = ww * np.where(u <= 1, 1, 1 / np.maximum(u, 1e-12)); q = np.linalg.lstsq(X * np.sqrt(w)[:, None], yy * np.sqrt(w), rcond=None)[0]
        return q
    zbin = {}
    for name, ref in (('logdist', ld[i]), ('logdist_corr', ldc[i])):
        yy = eta[m] - ref; rb = np.random.default_rng(20261228)
        X = np.column_stack([t, Z]); q = hub(X, yy, w0)
        bq = [hub(X[k], yy[k], w0[k])[0] for k in (rb.integers(0, len(yy), len(yy)) for _ in range(300))]
        Xd = np.column_stack([g / kap[:, None], Z]); qd = hub(Xd, yy, w0)
        bd = np.array([hub(Xd[k], yy[k], w0[k])[:3] for k in (rb.integers(0, len(yy), len(yy)) for _ in range(300))])
        Xe = np.column_stack([ext[i], Z]); qe = hub(Xe, yy, w0)
        be = [hub(Xe[k], yy[k], w0[k])[0] for k in (rb.integers(0, len(yy), len(yy)) for _ in range(300))]
        Xj = np.column_stack([t, ext[i], Z]); qj = hub(Xj, yy, w0)
        bj = [hub(Xj[k], yy[k], w0[k])[0] for k in (rb.integers(0, len(yy), len(yy)) for _ in range(300))]
        Xde = np.column_stack([g / kap[:, None], ext[i], Z]); qde = hub(Xde, yy, w0)
        bde = np.array([hub(Xde[k], yy[k], w0[k])[:3] for k in (rb.integers(0, len(yy), len(yy)) for _ in range(300))])
        desi_axis = B.unit_lb(288.6, 15.3); lE, bE = B.lb_of(qde[:3])
        dip_ext = dict(amp=float(np.linalg.norm(qde[:3])), l=lE, b=bE, sd_axes=[float(v) for v in bde.std(0)],
                       along_desi_flow=float(qde[:3] @ desi_axis), along_desi_flow_sd=float(np.std(bde @ desi_axis)))
        lU, bU = B.lb_of(qd[:3])
        zbin[name] = dict(dipole_with_extinction_kms=dip_ext, a=float(q[0]), a_sd=float(np.std(bq)), a_with_extinction=float(qj[0]), a_with_extinction_sd=float(np.std(bj)),
                          extinction_slope_joint=float(qj[1]), dipole_kms=dict(amp=float(np.linalg.norm(qd[:3])), l=lU, b=bU, along_apex=float(qd[:3] @ apex),
                          along_apex_sd=float(np.std(bd @ apex)), sd_axes=[float(v) for v in bd.std(0)]),
                          extinction_slope_dex_per_mag=float(qe[0]), extinction_slope_sd=float(np.std(be)))
        print(name, json.dumps(zbin[name]))
    out = json.load(open(os.path.join(HERE, 'frame_check.json')))
    out['sdss'] = dict(path='data/sdss-pv-howlett2022/SDSS_PV_public.dat', size=os.path.getsize(path), sha256=h, n_sdss=int(len(ra)),
                       n_matched=int(m.sum()), median_abs_zdiff_fig_vs_sdss_zhelio_kms=zdiff, t_range=[float(t.min()), float(t.max())], t_sd=float(t.std()),
                       a=float(p[0]), a_sd=float(np.std(bs)), offset=float(p[1]), resid_robust_sd=float(1.4826 * np.median(np.abs(y - np.median(y)))), zbin_offsets=zbin)
    json.dump(out, open(os.path.join(HERE, 'frame_check.json'), 'w'), indent=1)
    print(json.dumps(out['sdss'], indent=1))


if __name__ == '__main__':
    if len(sys.argv) > 1 and sys.argv[1] == 'sdss':
        sdss()
    else:
        main()
