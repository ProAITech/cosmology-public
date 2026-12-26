# -*- coding: utf-8 -*-
"""Entry 244, post hoc (after the frozen result; Workbench section 244).  Where does the slope sit?
 1. V in each of the 8 redshift bins of the primary sample, against the shuffle mean of each bin;
 2. Legacy Survey hosts split by declination (the LoTSS hosts lie at Dec +16 to +49), by morphological type, by photometric error,
    and by optical brightness (r flux);
 3. the slope with the top redshift bin removed.
Run from the repository root:  .venv/bin/python -I entries/244-photoz-growth/posthoc.py   (writes posthoc.json)"""
import json, os, sys
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
import photoz_growth as P  # noqa: E402

A, beta, src, tree = P.combined(return_all=True)
fg, nn = P.C.foreground(src, A['src'], P.CFG['fg_radius'], P.CFG['min_neigh'], tree)
d = src['rm'][A['src']] - fg; m0 = A['far'] & np.isfinite(d)
z, e, b, spec, cat, dec, zerr = (A[k][m0] for k in ('z', 'e', 'b', 'spec', 'cat', 'dec', 'zerr')); d = d[m0]
# Legacy Survey host properties (type, r flux) from the cross-match rows
L = {}
for line in open(P.LSJ):
    B = json.loads(line)
    for r in B['rows']:
        L.setdefault((round(float(r['ra']), 5), round(float(r['dec']), 5)), r)
hosts = P.ls_hosts(src)
rng = np.random.default_rng(P.CFG['seed'] + 9)
out = {}


def V(dd, ee):
    return float((1.4826 * np.median(np.abs(dd - np.median(dd)))) ** 2 - np.mean(ee ** 2))


# 1. bins
o = np.argsort(z); groups = np.array_split(o, P.CFG['nbins'])
cells = P.cells2(e, b, spec, cat)
sh = []
for k in range(200):
    zz = z.copy()
    for g in np.unique(cells):
        i = np.nonzero(cells == g)[0]; zz[i] = z[i][rng.permutation(len(i))]
    oo = np.argsort(zz); sh.append([V(d[gg], e[gg]) for gg in np.array_split(oo, P.CFG['nbins'])])
sh = np.array(sh)
out['bins'] = [dict(z_mean=float(z[g].mean()), V=V(d[g], e[g]), V_null_mean=float(sh[:, k].mean()), V_null_sd=float(sh[:, k].std()),
                    n=int(len(g)), spec_share=float(spec[g].mean()), lotss_share=float(cat[g].mean())) for k, g in enumerate(groups)]


def T(m, ns=300):
    r = P.growth_test(z[m], d[m], e[m], P.cells2(e[m], b[m], spec[m], cat[m]), rng, 1.0, ns)
    return {k: r[k] for k in ('n', 'excess', 'null_sd', 't', 'share')}


ls = cat == 0
out['LS, Dec < 0'] = T(ls & (dec < 0)); out['LS, Dec 0 to +16'] = T(ls & (dec >= 0) & (dec < 16)); out['LS, Dec >= +16'] = T(ls & (dec >= 16))
out['LoTSS'] = T(cat == 1)
out['without the top redshift bin'] = T(np.isin(np.arange(len(z)), np.concatenate(groups[:-1])))
out['photometric hosts, z_phot > 1.0 share in top bin'] = float((~spec[groups[-1]]).mean())
# LS host type and brightness
typ = np.empty(len(z), object); rflux = np.full(len(z), np.nan)
sids = A['src'][m0]
for i, s_ in enumerate(sids):
    h = hosts.get(int(s_))
    if h is not None and cat[i] == 0:
        typ[i] = h['type']
for i, s_ in enumerate(sids):
    if cat[i] == 0:
        pass
for t_ in ('REX', 'EXP', 'DEV', 'SER'):
    mm = ls & (typ == t_)
    if mm.sum() > 1000:
        out[f'LS type {t_}'] = T(mm)
out['LS type counts'] = {str(t_): int(((typ == t_) & ls).sum()) for t_ in ('REX', 'EXP', 'DEV', 'SER')}
ferr = zerr / (1 + z)
out['LS photometric, error <= median'] = T(ls & ~spec & (ferr <= np.median(ferr[ls & ~spec])))
out['LS photometric, error > median'] = T(ls & ~spec & (ferr > np.median(ferr[ls & ~spec])))
json.dump(out, open(os.path.join(HERE, 'posthoc.json'), 'w'), indent=1)
print(json.dumps(out, indent=1))
