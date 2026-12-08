"""Entry 204, after the frozen result (post hoc; changes nothing in the decision of section 204).
The optical clusters' rotation excess at 0.5-1 R500 was about five times weaker per unit catalogue mass than eRASS1's (Entry 176).
Faraday rotation needs hot gas, which X-ray selection guarantees and optical richness does not.  Within eRASS1's footprint
(Galactic longitude > 180 deg) and z 0.05-0.5, Wen & Han clusters with 1.0 <= M500 < 3.0 x 1e14 Msun are split into those eRASS1
also detects (an eRASS1 cluster within 2' and |dz| < 0.05) and those it does not; the excess at 0.5-1 R500 of each against 100
rotations, the median catalogue mass of each, and the excess per unit model weight w (field_evolution.py) relative to
eRASS1's (Entry 176).  Writes posthoc.json.
Run from the repository root:  .venv/bin/python -I entries/204-cluster-field-evolution/posthoc.py
"""
import json, os, sys
import numpy as np
from scipy.spatial import cKDTree
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import field_evolution as fe                              # noqa: E402
c, wh = fe.c, fe.wh
rng = np.random.default_rng(20261205)
# Entry 176's excess at 0.5-1 R500 (79.66 rad2/m4) over the same weight at eRASS1's medians (M500 2.055e14, z 0.295): R0 = 72.1
R0_ERASS1 = 79.66 / (2.055 ** 0.86 * 1.295 ** -4 * fe.E(0.295) ** (10 / 3))
cl, _ = wh.load()
er, _ = c.load_clusters()
_, src, _ = c.load_spice()
S, _ = c.sample(src, c.CFG['fg_radius'], c.CFG['min_neigh'])
sv = c.gal_unit(S['l'], S['b'])
base = (cl['l'] > 180) & (cl['z'] >= 0.05) & (cl['z'] < 0.5) & (cl['m500'] >= 10) & (cl['m500'] < 30)
tr = cKDTree(c.gal_unit(er['l'], er['b']))
idx = np.nonzero(base)[0]
lists = tr.query_ball_point(c.gal_unit(cl['l'][idx], cl['b'][idx]), c.chord(2 / 60))
det = np.zeros(len(cl['z']), bool)
for k, L in zip(idx, lists):
    if L and np.any(np.abs(er['z'][L] - cl['z'][k]) < 0.05):
        det[k] = True
out = {}
for name, m in (('detected_by_eRASS1', base & det), ('not_detected', base & ~det)):
    sub = {k: v[m] for k, v in cl.items()}
    r = fe.bin_test(S, sv, sub, rng, 100)
    out[name] = dict(clusters=int(m.sum()), m500_median_1e14=float(np.median(sub['m500']) / 10), z_median=float(np.median(sub['z'])),
                     **{k: r[k] for k in ('n', 'V', 'null_mean', 'null_sd', 'A', 't', 'w', 'z_mean', 'n_inside_0p5', 'V_inside_0p5')},
                     per_w_relative_to_eRASS1=float(r['A'] / r['w'] / R0_ERASS1), per_w_sd=float(r['null_sd'] / r['w'] / R0_ERASS1))
    print(name, out[name], flush=True)
d = out['detected_by_eRASS1']; u = out['not_detected']
out['difference'] = dict(A=d['A'] - u['A'], sd=float(np.hypot(d['null_sd'], u['null_sd'])), t=float((d['A'] - u['A']) / np.hypot(d['null_sd'], u['null_sd'])))
json.dump(out, open(os.path.join(HERE, 'posthoc.json'), 'w'), indent=1, default=float)
print(json.dumps(out['difference']))
