# -*- coding: utf-8 -*-
"""Entry 244, post hoc (after the frozen result): is the top redshift bin's excess carried by hosts with active-nucleus mid-infrared
colours?  WISE fluxes of the chosen Legacy Survey DR10 hosts (ls_dr10.tractor flux_w1, flux_w2 in nanomaggies, AB) from Data Lab's
TAP by ls_id; W1 - W2 (Vega) = W1_AB - W2_AB + 0.64; AGN-like if >= 0.8 (Stern et al. 2012) with both fluxes at S/N >= 3.
For the primary sight lines with Legacy Survey hosts: the slope test within the AGN-like and the other hosts, and the top bin's
excess in each.  Writes posthoc_wise.json and keeps the fetched fluxes in work/wise.json.
Run from the repository root:  .venv/bin/python -I entries/244-photoz-growth/posthoc_wise.py"""
import json, os, sys, time, urllib.parse, urllib.request
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
import photoz_growth as P  # noqa: E402
TAP = 'https://datalab.noirlab.edu/tap/sync'; CACHE = os.path.join(HERE, 'work', 'wise.json')


def fetch(ids):
    have = json.load(open(CACHE)) if os.path.exists(CACHE) else {}
    todo = [i for i in ids if i not in have]
    for k in range(0, len(todo), 400):
        chunk = todo[k:k + 400]
        q = f"SELECT ls_id, flux_w1, flux_w2, flux_ivar_w1, flux_ivar_w2 FROM ls_dr10.tractor WHERE ls_id IN ({','.join(chunk)})"
        data = urllib.parse.urlencode(dict(REQUEST='doQuery', LANG='ADQL', FORMAT='csv', QUERY=q)).encode()
        for a in range(6):
            try:
                txt = urllib.request.urlopen(urllib.request.Request(TAP, data=data, headers={'User-Agent': 'research-client'}), timeout=600).read().decode()
                if 'QUERY_STATUS' in txt:
                    raise RuntimeError(txt[txt.find('QUERY_STATUS'):][:300])
                break
            except Exception as e:  # noqa: BLE001
                print('retry', a, str(e)[:200], flush=True); time.sleep(30 * (a + 1))
        lines = txt.strip().split('\n'); hdr = lines[0].split(',')
        for l in lines[1:]:
            r = dict(zip(hdr, l.split(','))); have[r['ls_id']] = [float(r[c]) for c in hdr[1:]]
        json.dump(have, open(CACHE, 'w'))
        print(k + len(chunk), 'of', len(todo), flush=True)
    return have


A, beta, src, tree = P.combined(return_all=True)
hosts = P.ls_hosts(src)
fg, nn = P.C.foreground(src, A['src'], P.CFG['fg_radius'], P.CFG['min_neigh'], tree)
d = src['rm'][A['src']] - fg; m0 = A['far'] & np.isfinite(d) & (A['cat'] == 0)
sids = A['src'][m0]; z, e, b, spec, cat = (A[k][m0] for k in ('z', 'e', 'b', 'spec', 'cat')); d = d[m0]
ids = [str(hosts[int(s)]['ls_id']) for s in sids]
W = fetch(sorted(set(ids)))
f1, f2, i1, i2 = (np.array([W.get(i, [np.nan] * 4)[k] for i in ids]) for k in range(4))
ok = (f1 * np.sqrt(i1) >= 3) & (f2 * np.sqrt(i2) >= 3) & (f1 > 0) & (f2 > 0)
w12 = np.where(ok, -2.5 * np.log10(np.clip(f1, 1e-9, None) / np.clip(f2, 1e-9, None)) + 0.64, np.nan)
agn = ok & (w12 >= 0.8)
rng = np.random.default_rng(P.CFG['seed'] + 11)
def T(m, ns=300):
    r = P.growth_test(z[m], d[m], e[m], P.cells2(e[m], b[m], spec[m], cat[m]), rng, 1.0, ns)
    return {k: r[k] for k in ('n', 'excess', 'null_sd', 't', 'share')}
top = z >= np.quantile(A['z'][A['far']], 7 / 8)
out = dict(n_ls=int(len(z)), wise_detected=int(ok.sum()), agn_like=int(agn.sum()),
           agn_share_by_z_octile=[float(agn[(z >= lo) & (z < hi)].mean()) for lo, hi in
                                  zip(np.quantile(z, np.linspace(0, 1, 9))[:-1], np.quantile(z, np.linspace(0, 1, 9))[1:])],
           agn_share_top_bin=float(agn[top].mean()), all_ls=T(np.ones(len(z), bool)), agn_like_hosts=T(agn), other_hosts=T(~agn),
           wise_detected_not_agn=T(ok & ~agn))
def Vb(m):
    dd, ee = d[m], e[m]; return float((1.4826 * np.median(np.abs(dd - np.median(dd)))) ** 2 - np.mean(ee ** 2))
out['top_bin_V'] = dict(agn_like=Vb(top & agn), other=Vb(top & ~agn), n_agn=int((top & agn).sum()), n_other=int((top & ~agn).sum()),
                        below_top_agn=Vb(~top & agn), below_top_other=Vb(~top & ~agn))
json.dump(out, open(os.path.join(HERE, 'posthoc_wise.json'), 'w'), indent=1); print(json.dumps(out, indent=1))
