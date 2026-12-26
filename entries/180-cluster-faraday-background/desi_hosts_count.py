# -*- coding: utf-8 -*-
"""Entry 180, dated note of 8 December 2026 (a power count, no rule frozen, no rotation measure read): can DESI DR1 galaxy redshifts
identify more SPICE-RACS sources behind (or in front of) clusters than Entry 180's quasars?

Entry 180 found the RM scatter raised inside R500 on 74 sources identified with quasars at least 0.1 in redshift behind their nearest
cluster (t = +4.8).  The cluster-field draft lists, before submission, "a larger sample with optical identifications of the
non-quasar sources".  DESI DR1's spectroscopic galaxies supply them, and also sources in front of the clusters, which gas in the
cluster cannot rotate: the cleanest test of where the rotation is made.

Data (git-ignored under data/; sizes and sha256 in README.md):
  SPICE-RACS DR2 through Entry 171's cache, Entry 176's sample (|b| >= 20 deg, at least 10 neighbours within 3 deg)
  data/desi-dr1-bgs/BGS_BRIGHT_{NGC,SGC}_clustering.dat.fits   DESI DR1 LSS v1.5 (Entry 207)
  data/desi-dr1-lrg/LRG_{NGC,SGC}_clustering.dat.fits          DESI DR1 LSS v1.5, fetched 8 December 2026
  Milliquas v8, DESI DR1 quasars and Quaia as Entry 180 (to set aside sources Entry 180 already used)
  Clusters: Entry 180's 10,151 (eRASS1, MCXC, PSZ2)
Imports cluster_rm.py, background.py and other_half.py from this folder.

Modes (from the repository root):
  count  positions and redshifts only (no rotation measure is read): class sizes inside R500 and in the rotated null
         -> desi_hosts_count.json
Run: .venv/bin/python -I entries/180-cluster-faraday-background/desi_hosts_count.py count
"""
import json, os, sys, time
import numpy as np
from astropy.io import fits
from scipy.spatial import cKDTree
HERE = os.path.dirname(os.path.abspath(__file__)); ROOT = os.path.abspath(os.path.join(HERE, '..', '..'))
sys.path.insert(0, HERE)
import cluster_rm as c          # noqa: E402
import background as bg        # noqa: E402
CFG = dict(match_arcsec=5.0, dz_behind=0.1, dz_front=0.1, dz_member=0.02, nrot=100, seed=20261208)


def load_galaxies():
    out = []
    for kind, folder in (('BGS_BRIGHT', 'desi-dr1-bgs'), ('LRG', 'desi-dr1-lrg')):
        for cap in ('NGC', 'SGC'):
            d = fits.open(os.path.join(ROOT, 'data', folder, f'{kind}_{cap}_clustering.dat.fits'), memmap=True)[1].data
            z = np.asarray(d['Z'], float); ok = np.isfinite(z) & (z > 0)
            out.append((np.asarray(d['RA'], float)[ok], np.asarray(d['DEC'], float)[ok], z[ok], np.full(ok.sum(), 0 if kind == 'BGS_BRIGHT' else 1)))
    return dict(ra=np.concatenate([o[0] for o in out]), dec=np.concatenate([o[1] for o in out]), z=np.concatenate([o[2] for o in out]),
                kind=np.concatenate([o[3] for o in out]))


def galaxy_redshifts(rows, nsrc, gal, arcsec):
    """nearest DESI galaxy within `arcsec` of any catalogue row of a source"""
    tree = cKDTree(c.unit(gal['ra'], gal['dec']))
    d, j = tree.query(c.unit(rows['row_ra'], rows['row_dec']), k=1, distance_upper_bound=c.chord(arcsec / 3600.0))
    zg, kind, best = np.full(nsrc, np.nan), np.full(nsrc, -1), np.full(nsrc, np.inf)
    for r in np.nonzero(np.isfinite(d))[0]:
        s = rows['row_src'][r]
        if d[r] < best[s]:
            best[s], zg[s], kind[s] = d[r], gal['z'][j[r]], gal['kind'][j[r]]
    return zg, kind


def sample_positions(src):
    """Entry 176's sample by position alone: |b| >= 20 and at least 10 neighbours within 3 deg (no RM value used)"""
    idx = np.nonzero(np.abs(src['b']) >= c.CFG['bcut'])[0]
    tree = cKDTree(c.unit(src['ra'], src['dec']))
    L = tree.query_ball_point(c.unit(src['ra'][idx], src['dec'][idx]), c.chord(c.CFG['fg_radius']))
    nn = np.array([len(x) - 1 for x in L])
    return idx[nn >= c.CFG['min_neigh']]


def classes(x, which, zg, zcl):
    ok = np.isfinite(zg) & (which >= 0)
    dz = np.where(ok, zg - zcl[np.maximum(which, 0)], np.nan)
    return dict(behind=ok & (dz > CFG['dz_behind']), front=ok & (dz < -CFG['dz_front']), member=ok & (np.abs(dz) <= CFG['dz_member']))


def count():
    t0 = time.time()
    rows, src, sinfo = c.load_spice()
    k = sample_positions(src)
    zq, cat = bg.source_redshifts(rows, len(src['rm']), [bg.load_milliquas(), bg.load_desi(), bg.load_quaia()])
    gal = load_galaxies()
    out = dict(config=CFG, sources=int(len(k)), galaxies=int(len(gal['z'])))
    cl, cinfo = bg.all_clusters()
    tree = cKDTree(c.gal_unit(src['l'][k], src['b'][k]))
    for arcsec in (3.0, 5.0, 10.0):
        zg, kind = galaxy_redshifts(rows, len(src['rm']), gal, arcsec)
        zg_k = np.where(np.isfinite(zq[k]), np.nan, zg[k])            # sources Entry 180 used (quasar redshift) are set aside
        x, which = c.scaled_distance(tree, len(k), cl)
        C = classes(x, which, zg_k, cl['z'])
        g = np.random.default_rng(CFG['seed']); rot = {n: [] for n in C}
        for i in range(CFG['nrot']):
            xr, wr = c.scaled_distance(tree, len(k), cl, shift=g.uniform(10.0, 350.0))
            Cr = classes(xr, wr, zg_k, cl['z'])
            for n in C:
                rot[n].append(int((Cr[n] & (xr < 1)).sum()))
        row = dict(identified=int(np.isfinite(zg_k).sum()), lrg=int((np.isfinite(zg_k) & (kind[k] == 1)).sum()),
                   median_z=float(np.nanmedian(zg_k)))
        for n in C:
            row[n] = dict(x_lt_1=int((C[n] & (x < 1)).sum()), x_1_2=int((C[n] & (x >= 1) & (x < 2)).sum()),
                          rotated_x_lt_1=float(np.mean(rot[n])))
        inside = np.isfinite(zg_k) & (x < 1) & (which >= 0)
        row['inside_R500_identified'] = int(inside.sum()); row['median_cluster_z_inside'] = float(np.median(cl['z'][which[inside]])) if inside.any() else None
        out[f'{arcsec:.0f}arcsec'] = row
        print(arcsec, json.dumps(row), flush=True)
    # chance matches: the same with galaxy positions shifted by 1 arcmin in declination
    sh = dict(gal); sh['dec'] = np.clip(gal['dec'] + 1 / 60, -90, 90)
    for arcsec in (3.0, 5.0, 10.0):
        zg, _ = galaxy_redshifts(rows, len(src['rm']), sh, arcsec)
        out[f'chance_{arcsec:.0f}arcsec'] = int((np.isfinite(zg[k]) & ~np.isfinite(zq[k])).sum())
    out['seconds'] = round(time.time() - t0)
    json.dump(out, open(os.path.join(HERE, 'desi_hosts_count.json'), 'w'), indent=1)
    print(json.dumps({k2: v for k2, v in out.items() if k2.startswith('chance') or k2 in ('sources', 'galaxies', 'seconds')}))


if __name__ == '__main__':
    {'count': count}[sys.argv[1]]()
