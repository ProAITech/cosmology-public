# -*- coding: utf-8 -*-
"""Entry 236, before any rule: tune the classifier on the Galaxy Zoo 1 calibration set (work/gz1_cutouts.npz, calib_gz1.py).
Variants: field (the central 127 px at 0.262"/px = 33"; or the full 255 px binned 2x2 to 127 px at 0.524"/px = 67"), band
(r; g+r+z summed), and the radial range of the log-spiral transform.  For each: the sign that matches Galaxy Zoo's clockwise label,
and the agreement and call share at thresholds tau.  Every variant is antisymmetric by construction, so none can make a handedness.
Writes work/tune_gz1.json (git-ignored; the chosen variant and its numbers go into the rule).
Run from the repository root:  .venv/bin/python -I entries/236-spin-handedness/tune_gz1.py
"""
import json, os, sys
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); WORK = os.path.join(HERE, 'work')
sys.path.insert(0, HERE); import spin_classifier as SC  # noqa: E402

D = np.load(os.path.join(WORK, 'gz1_cutouts.npz'))['imgs']                      # (n, 3, 255, 255) g, r, z
meta = json.load(open(os.path.join(WORK, 'gz1_sample.json')))['galaxies']
lab = np.array([+1 if m['label'] == 'cw' else -1 for m in meta])


def prep(d, field, band):
    img = d[1] if band == 'r' else d.sum(axis=0)
    img = np.nan_to_num(img - np.nanmedian(img))
    if field == 'inner33':
        return img[64:191, 64:191]
    b = img[:254, :254].reshape(127, 2, 127, 2).sum(axis=(1, 3))            # 2x2 bins; 127 px, centre pixel = 127 -> 63
    return b


res = {}
for field in ('inner33', 'binned67'):
    for band in ('r', 'grz'):
        for rin, rout in ((0.12, 0.9), (0.2, 0.9), (0.12, 0.6), (0.25, 0.75)):
            SC.R_IN, SC.R_OUT = rin, rout; SC._GRID.clear()
            s = np.array([SC.score(prep(d, field, band)) for d in D])
            sign = 1 if np.mean(np.sign(s) == lab) >= 0.5 else -1             # which score sign is Galaxy Zoo's clockwise
            row = dict(sign_for_cw=sign, by_tau={})
            for tau in (0.0, 0.05, 0.1, 0.15, 0.2, 0.3):
                c = np.abs(s) >= tau
                a = float(np.mean(np.sign(s[c]) * sign == lab[c])) if c.any() else float('nan')
                row['by_tau'][str(tau)] = dict(called=float(c.mean()), agree=a, figure_of_merit=float(c.mean() * (2 * a - 1) ** 2))
            res[f'{field}|{band}|{rin}-{rout}'] = row
best = max(((k, t, v['figure_of_merit']) for k, r in res.items() for t, v in r['by_tau'].items()), key=lambda x: x[2])
out = dict(n=int(len(lab)), n_cw=int((lab > 0).sum()), variants=res, best_by_figure_of_merit=dict(variant=best[0], tau=best[1], fom=best[2]))
json.dump(out, open(os.path.join(WORK, 'tune_gz1.json'), 'w'), indent=1)
for k, r in res.items():
    print(k, r['sign_for_cw'], ' '.join(f"{t}:{v['called']:.2f}/{v['agree']:.2f}" for t, v in r['by_tau'].items()))
print('best', out['best_by_figure_of_merit'])
