# -*- coding: utf-8 -*-
"""Workbench Entry 223, after the frozen result.
1. The excess variance V in each of the 4 redshift bins with bootstrap errors (1,000 resamplings within each bin).
2. The floor an intervening screen would set: if the union's growth is rotation added along the way from z = 0, the top bin's V
   must be at least G x mean log10(1+z) (G = 62.8 +/- 20.6), whatever else adds to it.  Compared with the measured top-bin V.
3. The difference V(top) - V(bottom) against G x (x_top - x_bottom).
Run from the repository root:  .venv/bin/python -I entries/223-mightee-growth/posthoc.py
"""
import json, os, sys
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
import mightee_growth as M


def main():
    D = M.load(True); hz = M.has_z(D)
    fg, cnt = M.foreground(D, D['fd'], M.CFG['fg_arcmin'], M.CFG['fg_min'])
    keep = hz & (cnt >= M.CFG['fg_min']) & (D['e'] > 0) & np.isfinite(D['fd'])
    z, d, e = D['z'][keep], (D['fd'] - fg)[keep], D['e'][keep]
    rng = np.random.default_rng(2232)
    o = np.argsort(z); groups = np.array_split(o, 4)
    V = lambda g: (1.4826 * np.median(np.abs(d[g] - np.median(d[g])))) ** 2 - np.mean(e[g] ** 2)
    bins = []
    for g in groups:
        bs = np.array([V(rng.choice(g, len(g))) for _ in range(1000)])
        bins.append(dict(n=int(len(g)), z_median=float(np.median(z[g])), x=float(np.mean(np.log10(1 + z[g]))), V=float(V(g)), V_sd=float(bs.std()),
                         mad_sigma=float(1.4826 * np.median(np.abs(d[g] - np.median(d[g])))), rms_err=float(np.sqrt(np.mean(e[g] ** 2)))))
    top, bot = bins[-1], bins[0]
    floor = M.G * top['x']; floor_sd = M.G_ERR * top['x']
    diff = top['V'] - bot['V']; diff_sd = np.hypot(top['V_sd'], bot['V_sd']); pred = M.G * (top['x'] - bot['x']); pred_sd = M.G_ERR * (top['x'] - bot['x'])
    out = dict(bins=bins,
               floor_test=dict(top_V=top['V'], top_V_sd=top['V_sd'], screen_floor=floor, floor_sd=floor_sd,
                               z=float((floor - top['V']) / np.hypot(top['V_sd'], floor_sd))),
               difference=dict(observed=diff, sd=diff_sd, predicted=pred, predicted_sd=pred_sd, z=float((pred - diff) / np.hypot(diff_sd, pred_sd))))
    json.dump(out, open(os.path.join(HERE, 'posthoc.json'), 'w'), indent=1)
    print(json.dumps(out, indent=1))


if __name__ == '__main__':
    main()
