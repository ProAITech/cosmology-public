"""Workbench Entry 251, power study before the rule: is there a surplus of no-redshift sources near the test clusters (lobes of
cluster radio galaxies the association missed would be members, not background)? Positions only; no polarized flag is read.
Per cluster: sources within theta500 (disc), 1-2 theta500, and 4-6 theta500 (annulus, 20 times the disc area); surplus =
disc count / (annulus count / 20). With and without a cut removing no-z sources within 60 arcsec of a member radio source.
Run from the repository root:  .venv/bin/python -I entries/251-lofar-noz/power_counts.py"""
import json, os, sys
import numpy as np
from scipy.spatial import cKDTree
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
import lofar_noz as N   # noqa: E402
c = N.c


def ring_counts(vec, cl, lo, hi):
    tree = cKDTree(vec); cv = c.gal_unit(cl['l'], cl['b']); tot = 0
    for s0 in range(0, len(cv), 40000):
        v = cv[s0:s0 + 40000]; th = cl['th'][s0:s0 + 40000]
        nh = tree.query_ball_point(v, c.chord(hi * th), return_length=True)
        nl = tree.query_ball_point(v, c.chord(lo * th), return_length=True) if lo > 0 else 0
        tot += int(np.sum(nh - nl))
    return tot


V = N.vac(); S = N.sources(V); vec = c.gal_unit(S['l'], S['b'])
allcl = N.L.wen_han(); out = {}
for zmax in (0.3, 0.4):
    cl = {k: v[allcl['z'] <= zmax] for k, v in allcl.items()}
    mvec = N.members(V, cl); nm = N.near_member(vec, mvec, 60.0)
    for lab, sel in (('all', np.ones(len(vec), bool)), ('member_cut_60', ~nm)):
        d = ring_counts(vec[sel], cl, 0, 1); b = ring_counts(vec[sel], cl, 1, 2); a = ring_counts(vec[sel], cl, 4, 6)
        out[f'z<={zmax}_{lab}'] = dict(members=int(len(mvec)), removed=int((~sel).sum()), disc=d, ring_1_2=b, annulus_4_6=a,
                                       surplus_A=float(d / (a / 20.0)), surplus_B=float(b / (a * 3 / 20.0)))
        print(zmax, lab, out[f'z<={zmax}_{lab}'], flush=True)
json.dump(out, open(os.path.join(HERE, 'power_counts.json'), 'w'), indent=1)
