"""Entry 206, before the rule: the tracer alone.  Galactic Halpha (Finkbeiner 2003) at the 10,449 union sight lines, against
redshift and latitude.  No rotation measure is read.  Writes tracer.json.
Run from the repository root:  .venv/bin/python -I entries/206-growth-galactic/tracer.py
"""
import json, os, sys
import numpy as np
import healpy as hp
HERE = os.path.dirname(os.path.abspath(__file__)); ROOT = os.path.abspath(os.path.join(HERE, '..', '..'))
sys.path.insert(0, os.path.join(ROOT, 'entries', '196-depolarization-growth'))
import sample as smp                                  # noqa: E402
MAP = os.path.join(ROOT, 'data', 'halpha-finkbeiner2003', 'lambda_halpha_fwhm06_0512.fits')


def halpha_at(l, b):
    return hp.read_map(MAP, nest=True)[hp.ang2pix(512, l % 360.0, b, lonlat=True, nest=True)]


if __name__ == '__main__':
    U, src, rows = smp.union()
    I = halpha_at(U['l'], U['b'])
    z = U['z']; ab = np.abs(U['b'])
    zq = np.quantile(z, np.linspace(0, 1, 9))
    out = dict(n=int(len(z)), halpha_quantiles_R=[float(v) for v in np.quantile(I, [0.05, 0.25, 0.5, 0.75, 0.95])],
               negative_or_zero=int((I <= 0).sum()),
               median_halpha_by_z_octile=[float(np.median(I[(z >= zq[k]) & (z <= zq[k + 1])])) for k in range(8)],
               median_abs_b_by_z_octile=[float(np.median(ab[(z >= zq[k]) & (z <= zq[k + 1])])) for k in range(8)],
               spearman_halpha_z=None, by_sample={})
    from scipy.stats import spearmanr
    out['spearman_halpha_z'] = float(spearmanr(I, z)[0])
    for name, k in (('milliquas', 0), ('desi_only', 1), ('quaia_new', 2)):
        m = U['sample'] == k
        out['by_sample'][name] = dict(n=int(m.sum()), median_halpha=float(np.median(I[m])), median_z=float(np.median(z[m])))
    print(json.dumps(out, indent=1))
    json.dump(out, open(os.path.join(HERE, 'tracer.json'), 'w'), indent=1)
