# -*- coding: utf-8 -*-
"""Workbench Entry 217, after the frozen result (post hoc, not part of the rule).
(1) Does the cloud add rotation of one sign rather than a reversal?  Model S: RM = c0 + c1 t + c2 d + b [|d| <= 0.5], and Model SE:
    RM = c0 + c1 t + c2 d + Ks (E - E_bg), E the SFD E(B-V); both against the same 21 rotated placements as the rule (inflation
    k = max(1, rms of coefficient / formal error)).
(2) The window's RM gradient: size and direction in (l, b), against the gradient a cosec|b| law gives at the frame centre.
(3) What the bound on a1 means for a current along the cloud: a line current I in ionized gas of density n_e filling a path much longer
    than 10 pc gives A = 0.812 n_e (mu0 I / 2) sgn(d); I < a1_95 / (0.812 n_e mu0/2) for n_e = 0.01, 0.03, 0.1 cm^-3.
Reads data/perseus-vla/table2.tsv (see results.json for its checksum) and data/sfd-ebv/lambda_sfd_ebv.fits.
Run from the repository root:  .venv/bin/python -I entries/217-perseus-vla/posthoc.py
"""
import json, math, os, sys
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
import perseus_vla as V                                                    # noqa: E402
import positions as PO                                                     # noqa: E402


def fit(cols, rm, e, m):
    X = np.stack([c[m] for c in cols], 1); beta, err, s = V.wls(X, rm[m], e[m], V.CFG['passes'])
    return beta, err, s


def main():
    G = V.geometry(); T, info = V.fetch(); l, b = PO.gal(T['ra'], T['dec']); E = V.sfd(l, b)
    T0, N0 = V.tn(G, l, b); rm, e = T['rm'], T['e']
    t, d = V.spine_d(G, T0, N0); m = V.clip(rm, V.window(G, t, d))
    Ebg = float(np.median(E[m & (np.abs(d) > 1.0)]))
    one = np.ones_like(rm)

    def stats(t, d, m):
        bS, eS, _ = fit([one, t, d, (np.abs(d) <= 0.5).astype(float)], rm, e, m)
        bE, eE, _ = fit([one, t, d, E - Ebg], rm, e, m)
        return bS[3], eS[3], bE[3], eE[3]
    bs, es, ke, ee = stats(t, d, m)
    nS, nE = [], []
    for tc in V.CFG['rot_t']:
        for rot in V.CFG['rot_deg']:
            tr, dr = V.spine_d(G, T0, N0, rot, tc); mr = V.clip(rm, V.window(G, tr, dr))
            if min((dr[mr] > 0).sum(), (dr[mr] < 0).sum()) < 10:
                continue
            x = stats(tr, dr, mr); nS.append(x[0] / x[1]); nE.append(x[2] / x[3])
    kS = max(1.0, float(np.sqrt(np.mean(np.square(nS))))); kE = max(1.0, float(np.sqrt(np.mean(np.square(nE)))))
    out = dict(symmetric=dict(b=float(bs), e=float(es), k=kS, t=float(bs / (kS * es)), null_t=np.round(nS, 3).tolist()),
               column_symmetric=dict(Ks=float(ke), e=float(ee), k=kE, t=float(ke / (kE * ee)), E_bg=Ebg, null_t=np.round(nE, 3).tolist()))
    # (2) gradient: plane in the gnomonic (x = l, y = b) frame over the window
    x, y = PO.gnomonic(l, b, G['l0'], G['b0'])
    bP, eP, sP = fit([one, x, y], rm, e, m)
    bcs = G['b0']; rm0 = float(np.median(rm[m]))
    csc_grad = rm0 * math.cos(math.radians(abs(bcs))) / math.sin(math.radians(abs(bcs))) ** 2 * math.pi / 180   # per degree toward the plane
    out['gradient'] = dict(dRM_dl=float(bP[1]), e_dl=float(eP[1]), dRM_db=float(bP[2]), e_db=float(eP[2]),
                           magnitude=float(math.hypot(bP[1], bP[2])), direction_deg_from_plus_b_toward_plus_l=float(math.degrees(math.atan2(bP[1], bP[2]))),
                           median_rm=rm0, b_centre=bcs, cosec_law_gradient_toward_plane=csc_grad, scatter=sP)
    # (3) currents from the bound on a1
    R = json.load(open(os.path.join(HERE, 'results.json'), encoding='utf-8')); a95 = R['primary']['a1_95']
    k_uGpc = 4 * math.pi * 1e-7 / 2 * 1e10 * 3.2408e-17                     # mu0/2 (T m per A) in uG pc per ampere
    out['current_bound_A'] = {f'ne_{ne}': a95 / (0.812 * ne * k_uGpc) for ne in (0.01, 0.03, 0.1)}
    out['current_bound_A']['a1_95'] = a95
    json.dump(out, open(os.path.join(HERE, 'posthoc.json'), 'w'), indent=1)
    print(json.dumps({k: (v if k not in ('symmetric', 'column_symmetric') else {kk: vv for kk, vv in v.items() if kk != 'null_t'}) for k, v in out.items()}, indent=1))


if __name__ == '__main__':
    main()
