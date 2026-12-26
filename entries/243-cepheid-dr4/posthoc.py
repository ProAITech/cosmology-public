# -*- coding: utf-8 -*-
"""Entry 243, post hoc (after the frozen result; Workbench section 243).  Reads results.json, dr4_rows.json and the paper's table.
 1. the four stars dropped (DR4 gives them no parallax);
 2. DR3 with the same code on the 61 stars DR4 kept, so the shift is not the dropped stars;
 3. per-star DR4 - EDR3 parallax differences and the DPAC bias at G = 6-11;
 4. the fit's chi^2 (93 for 61): the strip width fitted so chi^2/dof = 1, errors scaled, and the largest residuals removed;
 5. the decision's n for each.
Run from the repository root:  .venv/bin/python entries/243-cepheid-dr4/posthoc.py   (writes posthoc.json)"""
import json, os, sys
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
import cepheid_dr4 as C  # noqa: E402

R = json.load(open(os.path.join(HERE, 'results.json'))); D = json.load(open(os.path.join(HERE, 'dr4_rows.json')))
T = {t['name']: t for t in C.table1()}
P = R['per_star']; names = [p['name'] for p in P]; M3 = R['M_DR3_same_code']
rows = [T[n] for n in names]; a = C.arr(rows)
p4 = np.array([p['plx_dr4'] - p['bias'] for p in P]); e4 = np.array([p['e_dr4'] for p in P])
p3 = np.array([p['pi_EDR3'] for p in P]); e3 = np.array([p['e_EDR3'] for p in P]) / 1.1
out = {}
out['dropped'] = [dict(name=n, G=r['phot_g_mean_mag'], parallax=r['parallax'], bias=r['tentative_parallax_bias']) for n in R['missing']
                  for r in D if r['dr3_source_id'] == next(s['dr3']['source_id'] for s in json.load(open(os.path.join(HERE, 'sample.json'))) if s['name'] == n)]
f3 = C.fit(a, p3, e3); out['DR3 same code, the 61 stars'] = f3
out['dM on the same 61 stars'] = R['primary']['M'] - f3['M']
out['H0 from DR4 scaled by the 61-star DR3 fit'] = C.h0_from(R['primary']['M'], f3['M'], 73.0)
g = np.array([p['G'] for p in P]); b = np.array([p['bias'] for p in P])
out['bias_uas'] = dict(median=1000 * float(np.median(b)), lo=1000 * float(b.min()), hi=1000 * float(b.max()))
d = p4 - p3
out['DR4corr_minus_EDR3_uas'] = dict(median=1000 * float(np.median(d)), mean=1000 * float(d.mean()), sd=1000 * float(d.std()),
                                    by_G={f'{lo}-{hi}': 1000 * float(np.median(d[(g >= lo) & (g < hi)])) for lo, hi in ((6, 7.5), (7.5, 8.5), (8.5, 9.5), (9.5, 11.5))})
out['e4_over_e3_median'] = float(np.median(e4 / e3))
# residuals at the primary fit
pp = C.pi_phot(R['primary']['M'], a); s = np.sqrt((pp * 0.4605 * a['e_mHW']) ** 2 + (pp * 0.4605 * 0.06) ** 2 + (1.1 * e4) ** 2)
res = (p4 - pp + R['primary']['zp_uas'] / 1000) / s
order = np.argsort(-np.abs(res))
out['largest_residuals'] = [dict(name=names[k], res=float(res[k]), G=float(g[k]), ruwe=P[k]['ruwe'], gof=P[k]['gof']) for k in order[:6]]
# strip width that brings chi2/dof to 1
best = None
for sw in np.arange(0.06, 0.16, 0.0025):
    C.CFG['sig_int'] = float(sw); f = C.fit(a, p4, e4, zp_errors=False)
    if f['chi2_data'] / (len(p4) - 2) <= 1.0:
        best = (float(sw), f); break
C.CFG['sig_int'] = best[0]; fw = C.fit(a, p4, e4); C.CFG['sig_int'] = 0.06
out['strip width for chi2/dof = 1'] = dict(sig_int=best[0], fit=fw, verdict=C.verdict(fw['M'], fw['M_err'], M3))
# the same width on DR3, so the shift is measured like for like
C.CFG['sig_int'] = best[0]; f3w = C.fit(a, p3, e3); C.CFG['sig_int'] = 0.06
out['DR3 with the same strip width'] = f3w; out['dM, wider strip'] = fw['M'] - f3w['M']
# errors scaled
k = np.sqrt(R['primary']['chi2_data'] / (len(p4) - 2))
out['errors scaled by sqrt(chi2/dof)'] = dict(factor=float(k), M_err=R['primary']['M_err'] * k, verdict=C.verdict(R['primary']['M'], R['primary']['M_err'] * k, M3))
# drop |res| > 3
keep = np.abs(res) <= 3
fk = C.fit({kk: v[keep] for kk, v in a.items()}, p4[keep], e4[keep])
out['without |residual| > 3'] = dict(dropped=[names[i] for i in np.nonzero(~keep)[0]], fit=fk, verdict=C.verdict(fk['M'], fk['M_err'], M3))
json.dump(out, open(os.path.join(HERE, 'posthoc.json'), 'w'), indent=1)
print(json.dumps(out, indent=1))

# 6. which is wider than assumed, the strip or DR4's errors?  Gaussian likelihood (with its log-sigma term) over strip width w and
#    an inflation f of DR4's parallax errors, M and zp (prior 10 uas) at each point
def nll(w, f, M, zp):
    pp = C.pi_phot(M, a); s2 = (pp * 0.4605 * a['e_mHW']) ** 2 + (pp * 0.4605 * w) ** 2 + (f * e4) ** 2
    return 0.5 * np.sum((p4 - pp + zp) ** 2 / s2 + np.log(s2)) + 0.5 * (zp / 0.010) ** 2
from scipy.optimize import minimize  # noqa: E402
grid = []
for w in np.arange(0.03, 0.14, 0.005):
    for f in np.arange(0.8, 2.6, 0.05):
        r = minimize(lambda x: nll(w, f, x[0], x[1]), [R['primary']['M'], R['primary']['zp_uas'] / 1000], method='Nelder-Mead',
                     options=dict(xatol=1e-5, fatol=1e-4))
        grid.append((r.fun, float(w), float(f), float(r.x[0]), float(r.x[1])))
grid.sort(); L0 = grid[0][0]
best_w, best_f = grid[0][1], grid[0][2]
prof_w = {round(w, 3): min(g[0] for g in grid if abs(g[1] - w) < 1e-9) - L0 for w in sorted(set(g[1] for g in grid))}
prof_f = {round(f, 2): min(g[0] for g in grid if abs(g[2] - f) < 1e-9) - L0 for f in sorted(set(g[2] for g in grid))}
okw = [w for w, v in prof_w.items() if v <= 0.5]; okf = [f for f, v in prof_f.items() if v <= 0.5]
at = grid[0]
out['likelihood: strip width and DR4 error inflation'] = dict(best_width=best_w, width_68=[min(okw), max(okw)], best_inflation=best_f,
    inflation_68=[min(okf), max(okf)], M_at_best=at[3], zp_uas_at_best=1000 * at[4],
    H0_at_best=C.h0_from(at[3], M3, 73.0), note='M at the joint best point; reported only')
print(json.dumps(out['likelihood: strip width and DR4 error inflation'], indent=1))
json.dump(out, open(os.path.join(HERE, 'posthoc.json'), 'w'), indent=1)

# 7. the frozen fit with DR4's errors inflated by the likelihood's 1.95 instead of 1.10
f195 = C.fit(a, p4, e4, inflate=1.95)
out['DR4 errors x 1.95'] = dict(fit=f195, verdict=C.verdict(f195['M'], f195['M_err'], M3))
out['DR4 minus DR3 parallax scatter, expected if nested'] = 1000 * float(np.sqrt(np.median(e3) ** 2 - np.median(e4) ** 2))
json.dump(out, open(os.path.join(HERE, 'posthoc.json'), 'w'), indent=1)
print(json.dumps(out['DR4 errors x 1.95'], indent=1))
