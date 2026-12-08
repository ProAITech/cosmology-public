# -*- coding: utf-8 -*-
"""Workbench Entry 221, post hoc (after the frozen result): the fits have heavy tails, at the galaxies and at blank places alike,
so the frozen weighted mean is set by a few wild values.  Robust stacks, with every blank draw treated exactly as the data:
  winsorized: each galaxy's Q/spread clipped at +-3, then the weighted mean of spread x clipped z;
  weighted median of Q (weights 1/spread^2);
and the sign-free power with each term clipped at 9 (|z| = 3).  Recomputes the blank values with the frozen code and seed.
Also lists the galaxies beyond 3 spreads.  Writes posthoc.json.
Run from the repository root:  .venv/bin/python -I entries/221-pole-currents/posthoc.py
"""
import json, os, sys
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); ROOT = os.path.abspath(os.path.join(HERE, '..', '..'))
sys.path.insert(0, HERE)
import pole_currents as PC
GC = PC.GC


def wmedian(v, w):
    o = np.argsort(v); c = np.cumsum(w[o]); return float(v[o][np.searchsorted(c, 0.5 * c[-1])])


def stats(q, rb, w):
    z = np.clip(q / rb, -3, 3)
    return dict(wins=float(np.sum(w * rb * z) / w.sum()), wmed=wmedian(q, w), Sc=float(np.sum(z ** 2)))


def main():
    kept, allok = PC.load_sample()
    src = dict(np.load(os.path.join(ROOT, 'entries', '172-spice-galaxy-currents', 'work', 'spice_rm.npz')))
    sky = GC.Sky(dict(ra=src['ra'], dec=src['dec'], rm=src['rm']))
    R = [PC.analyse(sky, g, allok, log=lambda s: None) for g in kept]
    R = [r for r in R if np.isfinite(r.get('rob', np.nan)) and np.isfinite(r['Q'])]
    out = {}
    for label, sel in (('all', R), ('KLum_ge_9', [r for r in R if r['KLum'] is not None and r['KLum'] >= 9.0])):
        q = np.array([r['Q'] for r in sel]); rb = np.array([r['rob'] for r in sel]); w = 1 / rb ** 2
        obs = stats(q, rb, w)
        g = np.random.default_rng(PC.STACK['seed']); nd = 20000
        D = np.stack([r['nulls'][g.integers(0, len(r['nulls']), nd)] for r in sel], axis=1)
        N = [stats(D[k], rb, w) for k in range(nd)]
        res = {}
        for key in ('wins', 'wmed', 'Sc'):
            s = np.array([x[key] for x in N]); ss = np.sort(s)
            res[key] = dict(obs=obs[key], null_mean=float(s.mean()), null_sd=float(s.std()), p_upper=float((s >= obs[key]).mean()),
                            p_lower=float((s <= obs[key]).mean()))
            if key != 'Sc':
                res[key].update(upper95=float(obs[key] - ss[int(0.05 * nd)]), lower95=float(obs[key] - ss[int(0.95 * nd)]))
        res['n'] = len(sel)
        res['tail_fraction_null'] = float(np.mean(np.abs(D / rb) > 3)); res['tail_fraction_obs'] = float(np.mean(np.abs(q / rb) > 3))
        edges = np.arange(-6.0, 6.01, 0.5)
        zn = np.clip(np.concatenate([r['nulls'] / r['rob'] for r in sel]), -5.99, 5.99); zo = np.clip(q / rb, -5.99, 5.99)
        res['hist'] = dict(edges=edges.tolist(), null=(np.histogram(zn, edges)[0] / len(zn)).tolist(), obs=np.histogram(zo, edges)[0].tolist())
        out[label] = res
        print(label, json.dumps(res), flush=True)
    out['beyond_3'] = [dict(name=r['name'], D=r['D'], b=r['b'], n=r['n'], Q=round(r['Q'], 3), rob=round(r['rob'], 3), z=round(r['Q'] / r['rob'], 2))
                       for r in R if abs(r['Q'] / r['rob']) > 3]
    print(json.dumps(out['beyond_3']))
    json.dump(out, open(os.path.join(HERE, 'posthoc.json'), 'w'), indent=1)


if __name__ == '__main__':
    main()
