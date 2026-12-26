# -*- coding: utf-8 -*-
"""Entry 236, before any rule: a labelled calibration set to tune the classifier (none of these galaxies enters the test).

Galaxy Zoo 1 (Lintott et al. 2011, VizieR J/MNRAS/410/166/galaxies, CfA mirror): galaxies whose debiased-free vote fraction for a
clockwise spiral (pcS) or an anticlockwise spiral (paS) is at least 0.8.  A seeded draw of 300 of each; grz cutouts from the Legacy
Survey viewer (layer ls-dr9, 0.262"/pixel, 255 pixels), one request in flight with back-off on HTTP 429, kept in
entries/236-spin-handedness/work/gz1_cutouts.npz (git-ignored) for offline tuning.  Writes work/gz1_sample.json.
Run from the repository root:  .venv/bin/python -I entries/236-spin-handedness/calib_gz1.py fetch
"""
import io, json, os, sys, time, urllib.request
import numpy as np
from astropy.io import fits
HERE = os.path.dirname(os.path.abspath(__file__)); WORK = os.path.join(HERE, 'work'); os.makedirs(WORK, exist_ok=True)
VZ = 'https://vizier.cfa.harvard.edu/viz-bin/asu-tsv?-source=J/MNRAS/410/166/galaxies&-out=objID,pcS,paS&-out.add=_RAJ,_DEJ&-oc.form=d&-out.max=200000&'
CUT = 'https://www.legacysurvey.org/viewer/cutout.fits?ra={ra:.6f}&dec={dec:.6f}&layer=ls-dr9&pixscale=0.262&size=255&bands=grz'


def get(url, tries=6):
    for k in range(tries):
        try:
            return urllib.request.urlopen(urllib.request.Request(url, headers={'User-Agent': 'research-client'}), timeout=120).read()
        except urllib.error.HTTPError as e:
            time.sleep(10 * (k + 1) if e.code == 429 else 3)
        except Exception:
            time.sleep(3 * (k + 1))
    return None


def sample():
    out = {}
    for lab, col in (('cw', 'pcS'), ('acw', 'paS')):
        t = get(VZ + f'{col}=%3E%3D0.8').decode()
        rows = [l.split('\t') for l in t.splitlines() if l and not l.startswith('#')][3:]
        out[lab] = [(r[2].strip(), float(r[0]), float(r[1])) for r in rows if len(r) >= 5 and r[0].strip()]
    return out


def fetch():
    S = sample(); rng = np.random.default_rng(20261236)
    pick = []
    for lab in ('cw', 'acw'):
        idx = rng.choice(len(S[lab]), 300, replace=False); pick += [(lab,) + S[lab][i] for i in idx]
    meta, imgs = [], []
    t0 = time.time()
    for j, (lab, oid, ra, dec) in enumerate(pick):
        b = get(CUT.format(ra=ra, dec=dec))
        if b is None:
            continue
        try:
            d = fits.getdata(io.BytesIO(b)).astype(np.float32)
        except Exception:
            continue
        if d.shape != (3, 255, 255):
            continue
        meta.append(dict(label=lab, objID=oid, ra=ra, dec=dec)); imgs.append(d)
        if j % 50 == 0:
            print(j, len(imgs), round(time.time() - t0), flush=True)
        time.sleep(0.5)
    np.savez_compressed(os.path.join(WORK, 'gz1_cutouts.npz'), imgs=np.array(imgs))
    json.dump(dict(n_pool={k: len(v) for k, v in S.items()}, galaxies=meta, seconds=round(time.time() - t0)),
              open(os.path.join(WORK, 'gz1_sample.json'), 'w'), indent=1)
    print('done', len(imgs))


if __name__ == '__main__':
    if sys.argv[1:] == ['fetch']:
        fetch()
