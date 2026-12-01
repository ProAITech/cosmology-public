"""Entry 188, after the result: could the LoTSS DR2 footprint decide where the 0.9 GHz Faraday growth lives?

The natural next test runs Entry 171's statistic on the growth sight lines inside the LoTSS DR2 RM-grid footprint, split by whether
LoTSS detects them in polarization.  This counts them.  It reads only positions and sample labels of the union of Entries 171-174
(entries/174-quaia-replication/work/union.npz; the rotation measures are not read) and the LoTSS grid positions
(data/lotss-dr2-rm/rmcat.tsv through two_band.py).  Footprint proxy: a LoTSS grid component within 2 deg.  Expected t scales the
union's t = 3.54 (10,449 sight lines) by sqrt(n / 10,449), if the growth were spread evenly.  Writes power_next.json.
Run from the repository root:  .venv/bin/python -I entries/188-two-band-faraday/power_next.py
"""
import importlib.util
import json
import os

import astropy.units as U
import numpy as np
from astropy.coordinates import SkyCoord
from scipy.spatial import cKDTree

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.abspath(os.path.join(HERE, '..', '..'))
spec = importlib.util.spec_from_file_location('two_band', os.path.join(HERE, 'two_band.py'))
tb = importlib.util.module_from_spec(spec); spec.loader.exec_module(tb)

u = np.load(os.path.join(ROOT, 'entries', '174-quaia-replication', 'work', 'union.npz'))
l, b, smp = u['l'], u['b'], u['sample']
c = SkyCoord(l=l * U.deg, b=b * U.deg, frame='galactic').icrs
L, info = tb.load_lotss()
tree = cKDTree(tb.unit(L['ra'], L['dec']))
v = tb.unit(c.ra.deg, c.dec.deg)
inside = np.array([len(x) for x in tree.query_ball_point(v, tb.chord(2 * 3600))]) >= 1
dd, _ = tree.query(v, k=1)
inGrid = inside & ((2 * np.arcsin(dd / 2) * 180 / np.pi * 3600) <= 15)
N, t_all = len(l), 3.54
rows = {}
for lab, m in (('inside', inside), ('inside_not_in_grid', inside & ~inGrid), ('inside_in_grid', inGrid)):
    n = int(m.sum()); rows[lab] = dict(n=n, expected_t_if_uniform=round(float(t_all * np.sqrt(n / N)), 2))
out = dict(note='positions and sample labels only; no rotation measure of the subset was read', union=N, union_t=t_all,
           lotss_sha256=info['sha256'], footprint_proxy='a LoTSS DR2 RM-grid component within 2 deg', rows=rows,
           inside_by_sample={int(k): int(((smp == k) & inside).sum()) for k in np.unique(smp)})
json.dump(out, open(os.path.join(HERE, 'power_next.json'), 'w'), indent=1)
print(json.dumps(out['rows']))
