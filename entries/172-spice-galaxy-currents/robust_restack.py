# -*- coding: utf-8 -*-
"""Workbench section 172, dated note of 7 December 2026 (after Entry 221): Entry 172's stack, re-read with robust statistics.

Entry 221 found that fits at blank places have long tails (about 7% beyond three robust spreads), so a weighted mean against blank
draws is set by a few wild values.  Entry 172's frozen stack of the through current had a blank spread of 0.136 x 1e18 A for 20
galaxies, about twice what their robust spreads imply.  This script reruns Entry 172's frozen per-galaxy fits and blank places
(galaxy_currents.py, unchanged; same seeds) for the 20 galaxies of its primary stack and computes, with every blank draw treated
exactly as the data, the stack clipped at three spreads and the weighted median.  Post hoc; the frozen decision stands.
Writes robust_restack.json.  Run from the repository root:  .venv/bin/python -I entries/172-spice-galaxy-currents/robust_restack.py
"""
import json, os, sys
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import galaxy_currents as GC


def wmedian(v, w):
    o = np.argsort(v); c = np.cumsum(w[o]); return float(v[o][np.searchsorted(c, 0.5 * c[-1])])


def main():
    src = GC.load_sources(); sky = GC.Sky(src); G = GC.load_galaxies()
    use = [g for g in G if g['first'] and not g['dup']]
    R = [GC.analyse_galaxy(sky, g, use, log=lambda s: None) for g in use]
    good = [r for r in R if r['status'] == 'fitted' and GC.passes(next(g for g in use if g['name'] == r['name']))
            and np.isfinite(r.get('rob', np.nan))]
    frozen = GC.stack_null(good)
    a = np.array([r['A'] for r in good]); rb = np.array([r['rob'] for r in good]); w = 1 / rb ** 2
    def st(x):
        z = np.clip(x / rb, -3, 3); return float(np.sum(w * rb * z) / w.sum()), wmedian(x, w)
    obs = st(a)
    g = np.random.default_rng(GC.STACK['seed']); nd = 50000
    D = np.stack([r['nulls'][g.integers(0, len(r['nulls']), nd)] for r in good], axis=1)
    N = np.array([st(D[k]) for k in range(nd)])
    out = dict(n=len(good), names=[r['name'] for r in good], frozen=dict(A=frozen['A'], sd=frozen['sd'], upper95=frozen['upper95_one_sided']),
               gaussian_sd_from_robust=float(1 / np.sqrt(w.sum())), tail_fraction_null=float(np.mean(np.abs(D / rb) > 3)),
               tail_fraction_obs=float(np.mean(np.abs(a / rb) > 3)))
    for k, key in enumerate(('clipped3', 'wmedian')):
        s = N[:, k]; ss = np.sort(s)
        out[key] = dict(obs=obs[k], null_mean=float(s.mean()), null_sd=float(s.std()), p_upper=float((s >= obs[k]).mean()),
                        upper95=float(obs[k] - ss[int(0.05 * nd)]), lower95=float(obs[k] - ss[int(0.95 * nd)]))
    json.dump(out, open(os.path.join(HERE, 'robust_restack.json'), 'w'), indent=1)
    print(json.dumps(out, indent=1))


if __name__ == '__main__':
    main()
