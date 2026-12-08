# -*- coding: utf-8 -*-
"""Workbench Entry 233, after the result (S = 1.41, p_S = 0.93, A0_95 = 4.0 rad/m^2): the frozen S fell at the low end of its null, which
tightens the bound.  Checks chosen after the result:
  1. the bound an average null sky would give (A0_95 at S equal to the null median), the test's sensitivity;
  2. the bound and p_S with Orion A and Perseus added (eight clouds);
  3. the inflation of formal errors by the sky: the null sd of A_in over each cloud's median formal error at its placements.
Run from the repository root:  .venv/bin/python -I entries/233-cloud-currents-stack/posthoc.py
"""
import json, os, sys
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
import cloud_stack as C   # noqa: E402


def main():
    sp, src, P, keep, info = C.setup()
    keys = [k for k in C.PRIMARY if keep[k]]; rep = [k for k in C.REPORTED if keep[k]]
    F = C.cloud_fits(sp, src, P, src['rm'], keys + rep)
    g = np.random.default_rng(C.CFG['seed'] + 77); out = {}
    S, pS, Sn, draws, mu, sd = C.stack(F, keys, g)
    out['six'] = dict(S=S, p_S=pS, A0_95=C.bound(S, draws, mu, sd, g), S_null_median=float(np.median(Sn)),
                      A0_95_at_null_median=C.bound(float(np.median(Sn)), draws, mu, sd, g),
                      A0_95_at_null_84th=C.bound(float(np.quantile(Sn, 0.84)), draws, mu, sd, g))
    S8, p8, Sn8, d8, mu8, sd8 = C.stack(F, keys + rep, g)
    out['eight'] = dict(S=S8, p_S=p8, A0_95=C.bound(S8, d8, mu8, sd8, g), A0_95_at_null_median=C.bound(float(np.median(Sn8)), d8, mu8, sd8, g))
    infl = {}
    for k in keys + rep:
        l, b, e, rm = src['l'], src['b'], src['e'], src['rm']
        ef = [C.fit_frame(l, b, rm, e, C.nearby(l, b, n['mid']), n['mid'], sp[k]['pa_deg'], sp[k]['length_deg'])['e_in'] for n in P[k]['nulls']]
        infl[k] = dict(null_sd=F[k]['sd'], median_formal=float(np.median(ef)), inflation=float(F[k]['sd'] / np.median(ef)))
    out['inflation'] = infl
    for key in ('six', 'eight'):
        for kk in [x for x in out[key] if x.startswith('A0_95')]:
            v = out[key][kk]; out[key][kk.replace('A0_95', 'I95_1e15_at_0p03')] = None if v is None else v * C.CFG['k_I'] / 0.03 / 1e15
    json.dump(out, open(os.path.join(HERE, 'posthoc.json'), 'w'), indent=1)
    print(json.dumps(out, indent=1))


if __name__ == '__main__':
    main()
