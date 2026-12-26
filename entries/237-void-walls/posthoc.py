# -*- coding: utf-8 -*-
"""Entry 237, post hoc (after the frozen result; not part of the rule): the radial profile of the noise-removed RM variance about
the voids, each bin against the outer reference (1.3-2.0) under 300 turns of the void list, to see whether the reported interior
deficit (t = -2.3) is centred on the voids.  Also the interior deficit in halves (size, distance, Galactic hemisphere, latitude).
Same sample, statistic and null as void_walls.py.  Run from the repository root: .venv/bin/python -I entries/237-void-walls/posthoc.py
"""
import json, os, sys
import numpy as np
from scipy.spatial import cKDTree
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
import void_walls as W  # noqa: E402
C = W.C
EDGES = [(0.0, 0.35), (0.35, 0.7), (0.7, 0.85), (0.85, 1.15), (1.15, 1.3), (1.3, 2.0)]


def stats(d, e, si, vi, rho, V, S):
    ref = (rho >= 1.3) & (rho < 2.0); Vr = C.V_of(d[si][ref], e[si][ref]); out = {}
    for lo, hi in EDGES[:-1]:
        m = (rho >= lo) & (rho < hi); out[f'{lo}-{hi}'] = C.V_of(d[si][m], e[si][m]) - Vr
    inn = rho < 0.7
    thm, Dm = np.median(V['th']), np.median(V['D'])
    bsrc = S['b'][si]
    for name, sel in (('int_large', V['th'][vi] >= thm), ('int_small', V['th'][vi] < thm), ('int_near', V['D'][vi] < Dm),
                      ('int_far', V['D'][vi] >= Dm), ('int_north', bsrc > 0), ('int_south', bsrc < 0),
                      ('int_lowlat', np.abs(bsrc) < 45), ('int_highlat', np.abs(bsrc) >= 45)):
        a = sel & inn; r = sel & ref
        out[name] = C.V_of(d[si][a], e[si][a]) - C.V_of(d[si][r], e[si][r])
    return out


def main():
    _, src, _ = C.load_spice()
    S, _ = C.sample(src, C.CFG['fg_radius'], C.CFG['min_neigh'])
    m = W.cluster_mask(S['l'], S['b']); V = W.voids()
    S = {k: v[m] for k, v in S.items()}
    tree = cKDTree(C.gal_unit(S['l'], S['b']))
    obs = stats(S['d'], S['e'], *W.pairs(tree, V), V, S)
    rng = np.random.default_rng(20261238); nulls = {k: [] for k in obs}
    for s in rng.uniform(10, 350, 300):
        r = stats(S['d'], S['e'], *W.pairs(tree, V, s), V, S)
        for k in obs:
            nulls[k].append(r[k])
    out = {}
    for k in obs:
        nv = np.array(nulls[k]); mu, sd = float(np.nanmean(nv)), float(np.nanstd(nv, ddof=1))
        out[k] = dict(obs=float(obs[k]), excess=float(obs[k] - mu), sd=sd, t=float((obs[k] - mu) / sd))
        print(k, json.dumps({a: round(b, 2) for a, b in out[k].items()}), flush=True)
    json.dump(out, open(os.path.join(HERE, 'posthoc.json'), 'w'), indent=1)


if __name__ == '__main__':
    main()
