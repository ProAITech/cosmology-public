# -*- coding: utf-8 -*-
"""Entry 234, after the result (post hoc, decides nothing): is the growth on POSSUM's new sight lines made by weakly polarised sources?

At fixed error (polarised S/N) the brighter half in Stokes I is the less polarised half, so 'carried by bright sources' may mean 'carried
by sources near the 1% limit', where instrumental leakage (a false signal at a Faraday depth near zero) is worst.  Prints, for the primary
sample of possum_growth.py: V per redshift bin; the growth in bands of fractional polarisation; how fractional polarisation runs with
redshift; the share of rotation measures within 5 rad/m^2 of zero against that of the foreground; and the growth with z shuffled inside
cells that also hold fractional polarisation.  Writes posthoc_fraction.json.  Run from the repository root: .venv/bin/python -I <this file>
"""
import json, os, sys
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
import possum_growth as P

CACHE = os.path.join(P.WORK, 'primary.npz')


def sample():
    """the primary sample with the columns the run did not keep; cached in work/"""
    if os.path.exists(CACHE):
        return dict(np.load(CACHE))
    C, _ = P.load_components(True); near, _, _ = P.on_spice(C); z, cat = P.redshifts(C); S = P.build(C, z, cat, ~near); i = S['idx']
    S.update(rm=C['rm'][i], pfrac=C['pfrac'][i], snr=C['snr'][i], ra=C['ra'][i], l=C['l'][i], fileno=C['file'][i], r_tile=C['r_tile'][i])
    np.savez(CACHE, **S); return S


def V(d, e):
    return float((1.4826 * np.median(np.abs(d - np.median(d)))) ** 2 - np.mean(e ** 2))


def test(S, m, cells=None, nshuf=300, seed=5):
    c = P.cells_of(S['e'][m], S['dec'][m], S['b'][m], S['cat'][m]) if cells is None else cells[m]
    r = P.growth_test(S['z'][m], S['d'][m], S['e'][m], c, np.random.default_rng(seed), nshuf)
    return {k: r[k] for k in ('n', 'excess', 'null_sd', 't')}


def main():
    S = sample(); z, d, e, p = S['z'], S['d'], S['e'], S['pfrac']; fg = S['rm'] - d; out = {}
    r = P.growth_test(z, d, e, S['cells'], np.random.default_rng(P.CFG['seed'])); out['reproduces_run'] = dict(t=r['t'], n=r['n'])
    g = np.array_split(np.argsort(z), 8)
    out['bins'] = [dict(z=float(np.median(z[i])), n=len(i), V=V(d[i], e[i]), V_rm=V(S['rm'][i], e[i]), V_fg=V(fg[i], 0 * e[i]), pfrac=float(np.median(p[i])),
                        I=float(np.median(S['I'][i])), snr=float(np.median(S['snr'][i])), err=float(np.median(e[i])),
                        near0=float((np.abs(S['rm'][i]) < 5).mean()), fg_near0=float((np.abs(fg[i]) < 5).mean())) for i in g]
    edges = [(0.005, 0.015), (0.015, 0.025), (0.025, 0.035), (0.035, 0.055), (0.055, 0.31), (0.015, 0.31), (0.025, 0.31)]  # CASDA rounds to 0.01
    out['by_pfrac'] = {'%g-%g' % (a, b): dict(test(S, (p >= a) & (p < b)), V=V(d[(p >= a) & (p < b)], e[(p >= a) & (p < b)]),
                       near0=float((np.abs(S['rm'][(p >= a) & (p < b)]) < 5).mean()), fg_near0=float((np.abs(fg[(p >= a) & (p < b)]) < 5).mean())) for a, b in edges}
    pq = np.searchsorted([0.015, 0.025, 0.035, 0.055], p, side='right')
    out['z_shuffled_within_pfrac_too'] = test(S, np.ones(len(z), bool), S['cells'] * 5 + pq, 1000)
    json.dump(out, open(os.path.join(HERE, 'posthoc_fraction.json'), 'w'), indent=1)
    print('run', out['reproduces_run'])
    for b in out['bins']: print({k: round(v, 3) for k, v in b.items()})
    for k, v in out['by_pfrac'].items(): print('pfrac', k, {a: round(b, 2) for a, b in v.items()})
    print('z shuffled within pfrac too', out['z_shuffled_within_pfrac_too'])


if __name__ == '__main__':
    main()
