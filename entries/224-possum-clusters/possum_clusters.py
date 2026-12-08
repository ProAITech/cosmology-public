# -*- coding: utf-8 -*-
"""Workbench Entry 224: does the cluster Faraday signal of Entries 176-180 appear on POSSUM pilot sight lines SPICE-RACS never measured?

Entry 176 found the noise-removed RM variance of SPICE-RACS DR2 sources raised inside R500 of eRASS1 clusters (t = +9.77), Entry 179
on the other half of the sky (MCXC + PSZ2, t = +7.1), Entry 180 on background quasars (t = +4.8).  All three use SPICE-RACS.  The
POSSUM pilot catalogue (Anderson et al. 2024) is deeper, with ~30 RMs per square degree and median errors of 1.1 rad/m^2.  This entry
applies Entry 176's statistic and null to the POSSUM sources with no SPICE-RACS DR2 row within 10", around Entry 180's 10,151
clusters, under a rule frozen before any POSSUM rotation measure is read.

Data (git-ignored, from the repository root):
  data/possum-anderson2024/table.tsv   Anderson et al. 2024 (MNRAS 533, 4068), VizieR J/MNRAS/533/4068/table, 8,971,923 bytes,
      sha256 a96342767235a59a7966ecdc71fade54b2884c50514cea457fa6f0f07edb679b; 22,817 rows.  Columns: RAJ2000, DEJ2000, peakRM,
      e_peakRM, peakRMc (reported variant only).
  SPICE-RACS DR2 positions (Entry 176's cache) and the clusters of Entry 180 (eRASS1, MCXC, PSZ2), as cited in those entries.
Run:  .venv/bin/python -I entries/224-possum-clusters/possum_clusters.py sample | synthetic | run
"""
import json, os, sys
import numpy as np
from scipy.spatial import cKDTree
HERE = os.path.dirname(os.path.abspath(__file__)); ROOT = os.path.abspath(os.path.join(HERE, '..', '..'))
for p in ('176-cluster-faraday-profile', '179-cluster-faraday-other-half', '180-cluster-faraday-background'):
    sys.path.insert(0, os.path.join(ROOT, 'entries', p))
import cluster_rm as c          # noqa: E402  (Entry 176)
import background as bg         # noqa: E402  (Entry 180)
TAB = os.path.join(ROOT, 'data', 'possum-anderson2024', 'table.tsv')
CFG = dict(merge_arcsec=3.0, new_arcsec=10.0, fg_radius=1.0, min_neigh=10, nrot=500, nperm=1000, seed=20261224, min_A=40,
           ranges=dict(A=[0.0, 1.0], B=[1.0, 2.0], C=[2.0, 4.0]), ref_176=dict(excess_at_2p54e14=105.5, exponent=0.86))


def read_table(values=False):
    lines = [l.rstrip('\n') for l in open(TAB, encoding='utf-8') if l.strip() and not l.startswith('#')]
    H = [h.strip() for h in lines[0].split('\t')]
    cols = ['RAJ2000', 'DEJ2000', 'e_peakRM'] + (['peakRM', 'peakRMc'] if values else [])
    ix = {k: H.index(k) for k in cols}
    out = {k: np.array([float(l.split('\t')[ix[k]]) if l.split('\t')[ix[k]].strip() else np.nan for l in lines[3:]]) for k in cols}
    return out


def merge(T, values=False):
    """Repeated measurements of one source (overlapping fields) within 3": inverse-variance mean, at the first row's position."""
    ra, dec = T['RAJ2000'], T['DEJ2000']
    tr = cKDTree(c.unit(ra, dec)); pairs = tr.query_pairs(c.chord(CFG['merge_arcsec'] / 3600), output_type='ndarray')
    par = np.arange(len(ra))
    def f(i):
        while par[i] != i:
            par[i] = par[par[i]]; i = par[i]
        return i
    for a, b in pairs:
        x, y = f(a), f(b)
        if x != y:
            par[max(x, y)] = min(x, y)
    root = np.array([f(i) for i in range(len(ra))]); u, inv = np.unique(root, return_inverse=True)
    w = 1.0 / T['e_peakRM'] ** 2
    W = np.bincount(inv, w)
    S = dict(ra=ra[u], dec=dec[u], e=1 / np.sqrt(W), nrep=np.bincount(inv))
    if values:
        for k in ('peakRM', 'peakRMc'):
            ok = np.isfinite(T[k])
            S[k] = np.bincount(inv, np.where(ok, w * T[k], 0)) / np.bincount(inv, np.where(ok, w, 0))
    return S


def new_flag(S):
    rows, _, _ = c.load_spice()
    st = cKDTree(c.unit(rows['row_ra'], rows['row_dec']))
    d, _ = st.query(c.unit(S['ra'], S['dec']))
    return d > c.chord(CFG['new_arcsec'] / 3600)


def prepare(S, key, radius=None):
    radius = radius or CFG['fg_radius']
    tr = cKDTree(c.unit(S['ra'], S['dec']))
    L = tr.query_ball_point(c.unit(S['ra'], S['dec']), c.chord(radius))
    med = np.array([np.median(S[key][[m for m in l if m != i]]) if len(l) - 1 >= CFG['min_neigh'] else np.nan for i, l in enumerate(L)])
    return S[key] - med


def sample():
    T = read_table(False); S = merge(T); new = new_flag(S)
    l, b = c.galactic(S['ra'], S['dec'])
    cl, info = bg.all_clusters()
    tree = cKDTree(c.gal_unit(l[new], b[new]))
    x, which = c.scaled_distance(tree, new.sum(), cl)
    out = dict(rows=int(len(T['RAJ2000'])), sources=int(len(S['ra'])), new=int(new.sum()), clusters=info,
               ranges={f'{lo}-{hi}': dict(n=int(((x >= lo) & (x < hi)).sum()), clusters=int(len(np.unique(which[(x >= lo) & (x < hi)]))))
                       for lo, hi in ((0, 0.5), (0.5, 1), (0, 1), (1, 2), (2, 4))},
               e_quantiles=[float(q) for q in np.quantile(S['e'][new], [0.1, 0.5, 0.9])],
               median_m500_1e13_inside=float(np.median(cl['m500'][which[x < 1]])), median_z_inside=float(np.median(cl['z'][which[x < 1]])))
    json.dump(out, open(os.path.join(HERE, 'sample.json'), 'w'), indent=1)
    print(json.dumps(out, indent=1))


def decide(R):
    if R['A']['n'] < CFG['min_A']:
        return dict(A='not tested: fewer than %d sight lines inside R500' % CFG['min_A'])
    tA = R['A']['t']
    out = dict(A=('replicated: the scatter inside R500 is raised (t >= +3)' if tA >= 3 else
                  'not replicated: no excess inside R500 (t < +2)' if tA < 2 else 'unresolved inside R500 (2 <= t < 3)'))
    for k, name in (('B', '1 to 2 R500'), ('C', '2 to 4 R500')):
        t = R[k]['t']
        out[k] = ('excess scatter at %s (t >= +3)' % name if t >= 3 else 'no excess at %s (|t| < 2)' % name if abs(t) < 2 else
                  'less scatter at %s (t <= -3)' % name if t <= -3 else 'unresolved at %s (2 <= |t| < 3)' % name)
    return out


def analyse(D, cl, nrot, seed, log=print, label='primary', nperm=None):
    """Primary null: dRM and its error shuffled together among the sight lines within |b| band x error tercile, positions and
    clusters fixed (Entry 176's second null), so every range keeps its own count.  The rotation null of Entry 176 is reported: on a
    patchy footprint the rotated clusters land on varying numbers of sight lines, which widens it (synthetic.json)."""
    names = list(CFG['ranges'])
    rr, x, which = c.profile_test(D, cl, [CFG['ranges'][k] for k in names], nrot, seed, log=log, label=label + ' rotation')
    pp = c.permutation_test(D, x, [CFG['ranges'][k] for k in names], nperm or CFG['nperm'], seed + 1)
    R = {}
    for k, r, q in zip(names, rr, pp):
        R[k] = dict(n=r['n'], V=r['V'], perm_null_mean=q['null_mean'], perm_null_sd=q['null_sd'], t=q['t'],
                    excess_variance=r['V'] - q['null_mean'], upper95=r['V'] - q['null_mean'] + 1.645 * q['null_sd'],
                    rotation=dict(null_mean=r['null_mean'], null_sd=r['null_sd'], t=r['t'], null_n_mean=r['null_n_mean']))
    return R, x, which


def synthetic():
    """Simulated dRM on the real new sight lines: field scatter sigma_f (5 or 9 rad/m^2) plus the real errors, and inside R500 an
    added variance from Entry 176's mass relation (105.5 x (M500 / 2.54e14)^0.86 rad^2/m^4 at x < 1, none beyond), or none."""
    T = read_table(False); S = merge(T); new = new_flag(S)
    l, b = c.galactic(S['ra'], S['dec']); cl, _ = bg.all_clusters()
    tree = cKDTree(c.gal_unit(l[new], b[new])); x, which = c.scaled_distance(tree, new.sum(), cl)
    amp = np.where(x < 1, CFG['ref_176']['excess_at_2p54e14'] * (cl['m500'][np.maximum(which, 0)] / 25.4) ** CFG['ref_176']['exponent'], 0.0)
    rng = np.random.default_rng(5); res = {}
    for sf in (5.0, 9.0):
        for signal in (0, 1):
            ts = []; outc = {}
            for trial in range(20):
                d = rng.normal(0, 1, new.sum()) * np.sqrt(sf ** 2 + S['e'][new] ** 2 + signal * amp)
                D = dict(l=l[new], b=b[new], d=d, e=S['e'][new])
                R, _, _ = analyse(D, cl, 100, 100 + trial, log=lambda *a: None, nperm=200)
                ts.append([R[k]['t'] for k in ('A', 'B', 'C')] + [R['A']['rotation']['t']]); k = decide(R)['A'].split(':')[0]; outc[k] = outc.get(k, 0) + 1
            ts = np.array(ts)
            res[f'field{sf}_signal{signal}'] = dict(outcomes=outc, t_A_median=float(np.median(ts[:, 0])), t_A_10_90=[float(q) for q in np.quantile(ts[:, 0], [0.1, 0.9])],
                                                    t_B_median=float(np.median(ts[:, 1])), t_C_median=float(np.median(ts[:, 2])),
                                                    t_A_rotation_median=float(np.median(ts[:, 3])), t_A_rotation_10_90=[float(q) for q in np.quantile(ts[:, 3], [0.1, 0.9])])
            print(f'field{sf}_signal{signal}', res[f'field{sf}_signal{signal}'], flush=True)
    json.dump(res, open(os.path.join(HERE, 'synthetic.json'), 'w'), indent=1)


def run():
    T = read_table(True); S = merge(T, True); new = new_flag(S)
    l, b = c.galactic(S['ra'], S['dec']); cl, info = bg.all_clusters()
    d = prepare(S, 'peakRM'); ok = new & np.isfinite(d) & np.isfinite(S['e'])
    D = dict(l=l[ok], b=b[ok], d=d[ok], e=S['e'][ok])
    R, x, which = analyse(D, cl, CFG['nrot'], CFG['seed'])
    out = dict(config=CFG, n=int(ok.sum()), ranges=R, decision=decide(R))
    rep = {}
    names = list(CFG['ranges'])
    inA = x < 1; mA = float(np.median(cl['m500'][which[inA]]))
    pred = CFG['ref_176']['excess_at_2p54e14'] * (mA / 25.4) ** CFG['ref_176']['exponent']
    rep['amplitude'] = dict(median_m500_1e13=mA, excess_A=R['A']['excess_variance'], error_A=R['A']['perm_null_sd'], entry176_predicts=pred,
                            ratio=R['A']['excess_variance'] / pred)
    rep['inner_outer'] = c.permutation_test(D, x, [[0.0, 0.5], [0.5, 1.0]], 500, CFG['seed'] + 7)
    rep['inner_outer_V'] = [a for a, _ in c.stats_in(x, D['d'], D['e'], [[0.0, 0.5], [0.5, 1.0]])]
    d2 = prepare(S, 'peakRM', 0.5); ok2 = new & np.isfinite(d2)
    rep['foreground_0p5deg'] = dict(zip(names, analyse(dict(l=l[ok2], b=b[ok2], d=d2[ok2], e=S['e'][ok2]), cl, 300, CFG['seed'] + 9, label='fg0.5', nperm=500)[0].values()))
    d3 = prepare(S, 'peakRMc'); ok3 = new & np.isfinite(d3)
    rep['peakRMc'] = dict(zip(names, analyse(dict(l=l[ok3], b=b[ok3], d=d3[ok3], e=S['e'][ok3]), cl, 300, CFG['seed'] + 11, label='peakRMc', nperm=500)[0].values()))
    okall = np.isfinite(d)
    rep['all_possum_sources'] = dict(zip(names, analyse(dict(l=l[okall], b=b[okall], d=d[okall], e=S['e'][okall]), cl, 300, CFG['seed'] + 13, label='all', nperm=500)[0].values()))
    out['reported'] = rep
    json.dump(out, open(os.path.join(HERE, 'results.json'), 'w'), indent=1, default=float)
    print(json.dumps(dict(n=out['n'], decision=out['decision'], A=R['A'], B=R['B'], C=R['C'], amplitude=rep['amplitude']), indent=1, default=float))


if __name__ == '__main__':
    {'sample': sample, 'synthetic': synthetic, 'run': run}[sys.argv[1]]()
