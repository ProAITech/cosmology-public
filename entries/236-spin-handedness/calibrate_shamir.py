# -*- coding: utf-8 -*-
"""Entry 236, before any rule: fix which sign of our score is Shamir's "clockwise", and how often the two classifiers agree.

Input: Shamir's public SDSS spin annotations (https://people.cs.ksu.edu/~lshamir/data/assym_72k/all_galaxies.xlsx, 5,536,811 bytes,
sha256 099140d5cc56a630d90dbd61604c53f6a9bbafd47d750bb50224205cdcfddb85, saved to data/shamir-assym72k/; columns ID, RA, Dec,
cw/ccw).  A seeded draw of 200 galaxies of each label; r-band cutouts from the Legacy Survey viewer (layer ls-dr9, 0.262"/pixel,
127 pixels), read in memory and not stored; spin_classifier.score on each.  These 400 galaxies are excluded from the test sample.
Writes entries/236-spin-handedness/calibration.json.  Run from the repository root:
  .venv/bin/python -I entries/236-spin-handedness/calibrate_shamir.py
"""
import io, json, os, re, sys, time, urllib.request, zipfile
from concurrent.futures import ThreadPoolExecutor
import numpy as np
from astropy.io import fits
HERE = os.path.dirname(os.path.abspath(__file__)); ROOT = os.path.abspath(os.path.join(HERE, '..', '..'))
sys.path.insert(0, HERE); import spin_classifier as SC  # noqa: E402
URL = 'https://www.legacysurvey.org/viewer/cutout.fits?ra={ra:.6f}&dec={dec:.6f}&layer=ls-dr9&pixscale=0.262&size=127&bands=r'


def load():
    z = zipfile.ZipFile(os.path.join(ROOT, 'data', 'shamir-assym72k', 'all_galaxies.xlsx'))
    ss = [re.sub('<[^>]+>', '', x) for x in re.findall(r'<si>(.*?)</si>', z.read('xl/sharedStrings.xml').decode(), flags=re.S)]
    out = []
    for r in re.findall(r'<row[^>]*>(.*?)</row>', z.read('xl/worksheets/sheet1.xml').decode(), flags=re.S)[1:]:
        cells = dict((c, ss[int(v)] if 't="s"' in a else v) for c, a, v in re.findall(r'<c r="([A-Z]+)\d+"([^>]*)>(?:<v>([^<]*)</v>)?', r))
        try:
            out.append((cells['A'], float(cells['B']), float(cells['C']), int(float(cells['D']))))
        except (KeyError, TypeError, ValueError):
            continue
    return out


def fetch(ra, dec, tries=4):
    for k in range(tries):
        try:
            req = urllib.request.Request(URL.format(ra=ra, dec=dec), headers={'User-Agent': 'research-client'})
            b = urllib.request.urlopen(req, timeout=60).read()
            d = fits.getdata(io.BytesIO(b)).astype(float)
            return d[0] if d.ndim == 3 else d
        except Exception:
            time.sleep(2 * (k + 1))
    return None


def main():
    rows = load(); rng = np.random.default_rng(20261236)
    labels = sorted(set(r[3] for r in rows))
    pick = []
    for lab in labels:
        idx = [i for i, r in enumerate(rows) if r[3] == lab]
        pick += [rows[i] for i in rng.choice(idx, 200, replace=False)]
    def one(r):
        img = fetch(r[1], r[2])
        if img is None or not np.isfinite(img).any():
            return None
        img = np.nan_to_num(img - np.nanmedian(img))
        return dict(id=r[0], ra=r[1], dec=r[2], label=r[3], score=SC.score(img))
    t0 = time.time()
    with ThreadPoolExecutor(4) as ex:
        res = [x for x in ex.map(one, pick) if x]
    s = np.array([x['score'] for x in res]); lab = np.array([x['label'] for x in res])
    out = dict(n=len(res), labels=labels, seconds=round(time.time() - t0), by_label={}, agreement={})
    for L in labels:
        v = s[lab == L]; out['by_label'][str(L)] = dict(n=int(len(v)), median=float(np.median(v)), share_positive=float(np.mean(v > 0)))
    for tau in (0.0, 0.05, 0.1, 0.2, 0.3):
        called = np.abs(s) >= tau; pos = s > 0
        agree = np.mean((pos[called]) == (lab[called] == labels[1])) if called.any() else float('nan')
        out['agreement'][str(tau)] = {'called_share': float(called.mean()), 'share_where_positive_means_label_' + str(labels[1]): float(agree)}
    out['galaxies'] = res
    json.dump(out, open(os.path.join(HERE, 'calibration.json'), 'w'), indent=1)
    print(json.dumps({k: v for k, v in out.items() if k != 'galaxies'}, indent=1))


if __name__ == '__main__':
    main()
