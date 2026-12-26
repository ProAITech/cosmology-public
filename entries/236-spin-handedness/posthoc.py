# -*- coding: utf-8 -*-
"""Entry 236, checks made AFTER the frozen result was read (25 December 2026); none changes the decision.
Reads work/spin_scores.jsonl, work/overlap_scores.jsonl, work/gz1_cutouts.npz (the 600 calibration galaxies) and Galaxy Zoo 1
strong votes (Lintott et al. 2011, VizieR J/MNRAS/410/166/galaxies, CfA mirror, through calib_gz1.sample()).
 1 k_needed      the smallest dilution k at which the claim D = 0.013 is still excluded at 3 sigma
 2 k_by_score    agreement with Galaxy Zoo 1 by |score|, reweighted to the whole called sample's |score| distribution
 3 k_smaller     calibration galaxies shrunk 1, 1.5 and 2 times inside the same 33" cutout: k and share called
 4 free_fit      monopole plus full dipole vector by least squares; permutation null for its length
 5 hemisphere    clockwise share in the hemisphere centred at (232, -6), as Shamir (2022) counts it, minus the other
 6 cameras       whether the two cameras' scores are distinct measurements
Run from the repository root:  .venv/bin/python -I entries/236-spin-handedness/posthoc.py   (writes posthoc.json)
"""
import json, os, sys
import numpy as np
from scipy.ndimage import zoom
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
import spin_run as R, calib_gz1 as G1  # noqa: E402
res = json.load(open(os.path.join(HERE, 'results.json'))); d, sd = res['d_obs'], res['null_sd']
out = dict(k_needed_for_3_sigma=(d + 3 * sd) / R.D_CLAIM)
z_exc = lambda k: (R.D_CLAIM - d / k) / (sd / k)
rows = [r for r in map(json.loads, open(R.OUT)) if r['status'] == 'ok']
sc = np.array([r['score'] for r in rows]); ra = np.array([r['ra'] for r in rows]); de = np.array([r['dec'] for r in rows])
m = np.abs(sc) >= R.TAU; sc, ra, de = sc[m], ra[m], de[m]; s = np.where(sc < 0, 1.0, -1.0); n = R.unit(ra, de)
rng = np.random.default_rng(1)
# 2
S1 = G1.sample(); g = [(a, b, 1) for _, a, b in S1['cw']] + [(a, b, -1) for _, a, b in S1['acw']]
from scipy.spatial import cKDTree
gv = R.unit(np.array([x[0] for x in g]), np.array([x[1] for x in g])); gl = np.array([x[2] for x in g])
dist, j = cKDTree(gv).query(n); hit = dist < np.radians(3 / 3600); ag = (s[hit] == gl[j[hit]]).astype(float); ah = np.abs(sc[hit])
ed = np.quantile(np.abs(sc), np.linspace(0, 1, 11)); ed[0], ed[-1] = 0, 9
b_all, b_h = np.digitize(np.abs(sc), ed) - 1, np.digitize(ah, ed) - 1
w = np.bincount(b_all, minlength=10) / len(sc); a_b = np.array([ag[b_h == i].mean() for i in range(10)]); nb = np.bincount(b_h, minlength=10)
a_w = float((w * a_b).sum()); e_w = float(np.sqrt((w ** 2 * a_b * (1 - a_b) / nb).sum())); k_w = 2 * a_w - 1
out['k_by_score'] = dict(n=int(hit.sum()), k_plain=float(2 * ag.mean() - 1), agreement_by_decile=[round(float(x), 4) for x in a_b],
                         n_by_decile=nb.tolist(), k_reweighted=k_w, k_err=2 * e_w, z_exclusion=z_exc(k_w))
# 3
im = np.load(os.path.join(HERE, 'work', 'gz1_cutouts.npz'))['imgs']; lab = np.array([1 if x['label'] == 'cw' else -1 for x in json.load(open(os.path.join(HERE, 'work', 'gz1_sample.json')))['galaxies']])
im = np.nan_to_num(im).sum(1); out['k_smaller'] = {}
for f in (1.0, 1.5, 2.0):
    q = []
    for a in im:
        b = a if f == 1 else zoom(a.astype(float), (127 if f == 2 else 171) / 255, order=1, grid_mode=True, mode='nearest') 
        c = (b.shape[0] - 127) // 2; b = b[c:c + 127, c:c + 127]; q.append(R.SC.score(b - np.median(b)))
    q = np.array(q); c = np.abs(q) >= R.TAU; a = float((np.where(q[c] < 0, 1, -1) == lab[c]).mean()); k = 2 * a - 1
    out['k_smaller'][str(f)] = dict(called_share=float(c.mean()), k=k, k_err=float(2 * np.sqrt(a * (1 - a) / c.sum())), z_exclusion=z_exc(k))
out['called_share_test_sample'] = res['called'] / res['ok']
# 4
X = np.c_[np.ones(len(s)), n]; P = np.linalg.solve(X.T @ X, X.T); b = P @ s
nul = np.array([P @ rng.permutation(s) for _ in range(1000)]); C = np.cov(nul[:, 1:].T); chi = lambda v: float(v @ np.linalg.solve(C, v))
c0, cn = chi(b[1:]), np.array([chi(v) for v in nul[:, 1:]]); ax = R.unit(*R.AXIS); v = b[1:]; L = np.linalg.norm(v)
out['free_fit'] = dict(monopole=float(b[0]), dipole_length_called=float(L), null_length_median=float(np.median(np.linalg.norm(nul[:, 1:], axis=1))),
                       ra=float(np.degrees(np.arctan2(v[1], v[0])) % 360), dec=float(np.degrees(np.arcsin(v[2] / L))), chi2_3=c0, p=float((cn >= c0).mean()),
                       along_claimed_axis=float(v @ ax), along_sd=float((nul[:, 1:] @ ax).std()))
# 5
h = n @ R.unit(232.0, -6.0) > 0; A = s[h].mean() - s[~h].mean(); An = 1 / np.sqrt(h.sum()) ** 2 + 1 / (~h).sum()
cw, ccw = 297099, 304020
out['hemisphere'] = dict(n=int(h.sum()), clockwise_minus_counter=float(s[h].mean()), sd=float(1 / np.sqrt(h.sum())), difference=float(A), difference_sd=float(np.sqrt(An)),
                         shamir_same_hemisphere=(cw - ccw) / (cw + ccw))
# 6
d2 = {}
for r in map(json.loads, open(os.path.join(HERE, 'work', 'overlap_scores.jsonl'))):
    if r['status'] == 'ok': d2.setdefault(r['id'], []).append(r['score'])
p = np.array([v for v in d2.values() if len(v) == 2])
out['cameras'] = dict(pairs=len(p), identical_scores=int((p[:, 0] == p[:, 1]).sum()), median_abs_difference=float(np.median(np.abs(p[:, 0] - p[:, 1]))))
json.dump(out, open(os.path.join(HERE, 'posthoc.json'), 'w'), indent=1); print(json.dumps(out, indent=1))
