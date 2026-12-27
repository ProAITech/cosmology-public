# -*- coding: utf-8 -*-
"""Entry 234, after the result (post hoc, decides nothing).  Three parts, run at the same time from the repository root with
.venv/bin/python -I <this file> PART:
  sources   which sources carry the growth: true fractional polarisation (pol_peak_fit_debias / flux_I_median, work/extra.npz), the frozen
            flux split's two halves, flux split at fixed fractional polarisation, S/N, image edge
  union     are any quasars shared with Entry 174's union, and what do the two samples give together
  sky       is it a sky effect: every quasar's redshift given to the nearest other selected component of the same file at 1.5-60 arcmin
            (a stand-in on nearly the same sky, without a redshift of its own)
Writes posthoc_<PART>.json."""
import json, os, sys
import numpy as np
from scipy.spatial import cKDTree
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
import possum_growth as P
import posthoc_fraction as H


def show(k, v):
    print('%-44s' % k, {a: round(b, 2) if isinstance(b, float) else b for a, b in v.items()}, flush=True)


def sources():
    S = H.sample(); out = {}; X = np.load(os.path.join(P.WORK, 'extra.npz')); W = np.load(os.path.join(P.WORK, 'columns.npz'))
    # rows of the sample in the raw arrays: same file and identical position and error
    f, ra, dec, err = (W[k] for k in ('fileno', 'ra', 'dec', 'rm_err'))
    dt = [('f', float), ('ra', float), ('dec', float), ('e', float)]; raw = np.zeros(len(f), dt); one = np.zeros(len(S['ra']), dt)
    raw['f'], raw['ra'], raw['dec'], raw['e'] = f, ra, dec, err; one['f'], one['ra'], one['dec'], one['e'] = S['fileno'], S['ra'], S['dec'], S['e']
    near = np.nonzero(np.isin(ra, S['ra']))[0]; near = near[np.argsort(raw[near], order=('f', 'ra', 'dec', 'e'))]
    row = near[np.searchsorted(raw[near], one)]; assert (raw[row] == one).all()
    pt = X['pdeb'][row] / S['I']; allm = np.ones(len(pt), bool)
    out['check_rounding'] = dict(median_abs_difference=float(np.median(np.abs(pt - S['pfrac']))), n_true_below_1pc=int((pt < .01).sum()))
    for a, b in ((0, .01), (.01, .3), (.02, .3), (.03, .3)):
        out['true pfrac %g-%g' % (a, b)] = H.test(S, (pt >= a) & (pt <= b))
    z, e, I = S['z'], S['e'], S['I']
    zb = np.searchsorted(np.quantile(z, np.linspace(0, 1, 9)[1:-1]), z, side='right'); et = np.searchsorted(np.quantile(e, [1 / 3, 2 / 3]), e, side='right')
    faint = np.zeros(len(z), bool)
    for g in np.unique(zb * 3 + et):
        m = np.nonzero(zb * 3 + et == g)[0]; faint[m] = I[m] <= np.median(I[m])
    out['frozen split, fainter half'] = dict(H.test(S, faint), V=H.V(S['d'][faint], e[faint]), pfrac=float(np.median(pt[faint])), I=float(np.median(I[faint])))
    out['frozen split, brighter half'] = dict(H.test(S, ~faint), V=H.V(S['d'][~faint], e[~faint]), pfrac=float(np.median(pt[~faint])), I=float(np.median(I[~faint])))
    pb = np.searchsorted(np.quantile(pt, np.linspace(0, 1, 7)[1:-1]), pt, side='right'); f2 = np.zeros(len(z), bool); lowp = np.zeros(len(z), bool)
    ib = np.searchsorted(np.quantile(I, np.linspace(0, 1, 7)[1:-1]), I, side='right')
    for g in np.unique(zb * 6 + pb):
        m = np.nonzero(zb * 6 + pb == g)[0]; f2[m] = I[m] <= np.median(I[m])
    for g in np.unique(zb * 6 + ib):
        m = np.nonzero(zb * 6 + ib == g)[0]; lowp[m] = pt[m] <= np.median(pt[m])
    for n, m in (('fainter at fixed pfrac', f2), ('brighter at fixed pfrac', ~f2), ('less polarised at fixed flux', lowp), ('more polarised at fixed flux', ~lowp)):
        out[n] = dict(H.test(S, m), V=H.V(S['d'][m], e[m]))
    c1, c2, ed = X['cpx1'][row], X['cpx2'][row], X['edge'][row]      # the complexity measures do not split the sample: reported as counts only
    out['complexity columns'] = dict(c1_finite=int(np.isfinite(c1).sum()), c1_distinct=int(len(np.unique(c1[np.isfinite(c1)]))), c2_finite=int(np.isfinite(c2).sum()),
                                     c2_distinct=int(len(np.unique(c2[np.isfinite(c2)]))), edge_flagged=int((ed > 0).sum()))
    out['S/N 8-16'] = H.test(S, S['snr'] < 16); out['S/N above 16'] = H.test(S, S['snr'] >= 16); out['not edge-flagged'] = H.test(S, ~(ed > 0))
    return out


def sky():
    S = H.sample(); out = {}; C, _ = P.load_components(True); z, cat = P.redshifts(C); u = P.q.unit(C['ra'], C['dec'])
    free = np.nonzero(~np.isfinite(z))[0]; tree = cKDTree(u[free]); i = S['idx']; k = 40
    dd, jj = tree.query(u[i], k=k, distance_upper_bound=P.q.chord(1.0)); used = np.zeros(len(free), bool); st = np.full(len(i), -1)
    for a in np.random.default_rng(3).permutation(len(i)):
        for d, j in zip(dd[a], jj[a]):
            if np.isfinite(d) and d > P.q.chord(1.5 / 60) and not used[j] and C['file'][free[j]] == C['file'][i[a]]:
                used[j] = True; st[a] = free[j]; break
    ok = st >= 0; want = np.zeros(len(z), bool); want[st[ok]] = True; fg = P.foreground(C, 1.0, True, want); s = st[ok]; g = np.isfinite(fg[s]); s = s[g]
    T = dict(z=S['z'][ok][g], d=(C['rm'] - fg)[s], e=C['rm_err'][s], dec=C['dec'][s], b=C['b'][s], cat=S['cat'][ok][g])
    out['stand-ins at the quasars\' positions'] = dict(H.test(T, np.ones(len(s), bool), nshuf=1000), V=H.V(T['d'], T['e']),
                                                    sep_arcmin=float(np.median(np.degrees(np.arccos(np.clip((u[s] * u[i[ok][g]]).sum(1), -1, 1))) * 60)))
    out['the quasars they stand for'] = {a: b for a, b in H.test({k2: S[k2][ok][g] for k2 in ('z', 'd', 'e', 'dec', 'b', 'cat')}, np.ones(len(s), bool), nshuf=1000).items()}
    return out


def union():
    """quasars shared with Entry 174's union (its cache holds l and b), and the inverse-variance mean of the two growths"""
    S = H.sample(); U = np.load(P.UNION); out = {}
    dm, j = cKDTree(P.q.unit(U['l'], U['b'])).query(P.q.unit(S['l'], S['b'])); a = np.degrees(2 * np.arcsin(dm / 2)) * 3600
    out['union sight lines near'] = dict(n_union=len(U['z']), **{'within_%d_arcsec' % r: int((a < r).sum()) for r in (15, 30, 60)},
                                         same_z_within_60=int(((a < 60) & (np.abs(U['z'][j] - S['z']) < 0.01)).sum()))
    out['without any within 60 arcsec'] = H.test(S, a > 60, nshuf=1000)
    x = np.array([P.CFG['G'], json.load(open(os.path.join(HERE, 'results.json')))['primary']['excess']])
    sd = np.array([P.CFG['G_err'], json.load(open(os.path.join(HERE, 'results.json')))['primary']['null_sd']]); w = sd ** -2.
    out['with the union'] = dict(mean=float((x * w).sum() / w.sum()), sd=float(w.sum() ** -.5), t=float((x * w).sum() / w.sum() ** .5), difference_sigma=float((x[1] - x[0]) / np.hypot(*sd)))
    return out


if __name__ == '__main__':
    part = sys.argv[1]; r = {'sources': sources, 'sky': sky, 'union': union}[part]()
    json.dump(r, open(os.path.join(HERE, 'posthoc_%s.json' % part), 'w'), indent=1)
    for k, v in r.items(): show(k, v)
