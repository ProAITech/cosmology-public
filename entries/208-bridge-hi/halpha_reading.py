"""Entry 208, log note (7 December 2026; no rotation measure is read, no rule frozen): can Halpha give a Bridge-only template?
Reads the Finkbeiner (2003) Halpha map (Entry 205's file) in Entry 208's Bridge frame: the box, the strip |x| <= 2.5 deg against
3.5-8 deg, a profile across the Bridge, and the rank correlation with Entry 208's HI4PI template.
Data: data/halpha-finkbeiner2003/lambda_halpha_fwhm06_0512.fits (see entries/205-axial-feature-halpha/README.md);
      data/hi4pi/NHI_HPX.fits (see README.md here).
Run from the repository root:  .venv/bin/python -I entries/208-bridge-hi/halpha_reading.py
"""
import json, os, sys
import numpy as np
import healpy as hp
from scipy.stats import spearmanr
HERE = os.path.dirname(os.path.abspath(__file__)); ROOT = os.path.abspath(os.path.join(HERE, '..', '..'))
sys.path.insert(0, HERE)
import bridge_hi as bh                                   # noqa: E402

if __name__ == '__main__':
    m = hp.read_map(os.path.join(ROOT, 'data', 'halpha-finkbeiner2003', 'lambda_halpha_fwhm06_0512.fits'), nest=True)
    F0 = bh.frame(0.0); sL = F0[4]
    S, X = np.meshgrid(np.linspace(0.2, sL - 0.2, 300), np.linspace(-8, 8, 161))
    v = bh.sky_of(S.ravel(), X.ravel(), F0); box, s, x = bh.place(v, F0)
    th = np.arccos(np.clip(v[:, 2], -1, 1)); ph = np.arctan2(v[:, 1], v[:, 0])
    I = m[hp.ang2pix(512, th, ph, nest=True)]
    on = box & (np.abs(x) <= 2.5); off = box & (np.abs(x) >= 3.5) & (np.abs(x) <= 8)
    prof = {int(xc): float(np.median(I[box & (np.abs(x - xc) < 0.5)])) for xc in range(-8, 9)}
    t = bh.Template().T(s[box], x[box])
    out = dict(box_quantiles_R=[float(q) for q in np.quantile(I[box], [0.05, 0.25, 0.5, 0.75, 0.95])],
               on_median_R=float(np.median(I[on])), off_median_R=float(np.median(I[off])), profile_across_R=prof,
               spearman_with_hi4pi_template=float(spearmanr(I[box], t)[0]))
    print(json.dumps(out, indent=1))
    json.dump(out, open(os.path.join(HERE, 'halpha_reading.json'), 'w'), indent=1)
