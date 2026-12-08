"""Workbench Entry 204: have cluster magnetic fields changed since redshift 1?  The Faraday excess of 1.3 million optical clusters.

Entry 176 found the rotation-measure scatter of SPICE-RACS sources raised inside R500 of eRASS1 clusters (about 2 uG at 0.75 R500),
Entry 179 on MCXC and PSZ2 clusters and Entry 180 on background quasars.  Entry 178 asked whether the field has changed since
z ~ 0.4 and found the farther half's field 0.18 times the nearer half's (95% 0.10-1.10), unresolved; eRASS1 has few clusters
beyond z ~ 0.5.  Wen & Han (2024) list 1.58 million clusters from the DESI Legacy Surveys and WISE to z ~ 1.7, with masses from
richness.  When cluster fields grew is a plasma question: a turbulent dynamo amplifies fields in a few eddy turnovers, so they
could already be near saturation at z ~ 1, or still growing.

Sample: Entry 176's SPICE-RACS sample (|b| >= 20, RM minus the median of >= 10 sources within 3 deg).  Clusters: Wen & Han (2024)
at |b| >= 20 with z, r500 and M500, in four bins: z 0.05-0.3, 0.3-0.5, 0.5-0.7, 0.7-1.0 (1.0-1.6 reported only).  theta500 from
r500 and Entry 176's cosmology.
Statistic, per bin: x = the smallest theta/theta500 over the bin's clusters; A_k = V(0.5 <= x < 1) - the mean over 200 rotations
of the bin's cluster list in Galactic longitude (Entry 176's V and rotation null; shifts 10-350 deg); sd_k from the rotations.
Model: A_k = R0 * w_k * ((1+z)/1.3)^(2 beta_B), with w_k the mean over the bin's sight lines in range of (M500/1e14)^0.86
(Entry 176's mass slope) * (1+z)^-4 (the observed frame) * E(z)^(10/3) (self-similar gas at fixed mass: n_e^2 * R500, with a
constant field and reversal length), each sight line taking its nearest cluster.  beta_B = 0 is a field constant with time at
fixed mass; beta_B is fitted by profile likelihood on a grid from -6 to +6 (95%: delta chi^2 = 3.84).
Decision: R0 below 3 sd: not tested (no cluster signal).  Otherwise the 95% interval of beta_B: entirely below 0, the fields were
weaker in the past; entirely above 0, stronger in the past; containing 0 and narrower than 2, no evolution detected; else unresolved.

Data: as entries/176-cluster-faraday-profile/cluster_rm.py, and data/wen-han-2024/table2_dec_lt50.tsv (see clusters.py).
Run from the repository root:
  .venv/bin/python -I entries/204-cluster-field-evolution/field_evolution.py synthetic   # synthetic RMs; no real RM is read
  .venv/bin/python -I entries/204-cluster-field-evolution/field_evolution.py run
"""
import json, math, os, sys, time
import numpy as np
from scipy.spatial import cKDTree
HERE = os.path.dirname(os.path.abspath(__file__)); ROOT = os.path.abspath(os.path.join(HERE, '..', '..'))
sys.path.insert(0, HERE); sys.path.insert(0, os.path.join(ROOT, 'entries', '176-cluster-faraday-profile'))
import cluster_rm as c                                   # noqa: E402
import clusters as wh                                    # noqa: E402
CFG = dict(seed=20261204, nrot=200, bins=[[0.05, 0.3], [0.3, 0.5], [0.5, 0.7], [0.7, 1.0]], extra_bin=[1.0, 1.6],
           range=[0.5, 1.0], mass_slope=0.86, z0=0.3, beta_grid=[-6.0, 6.0, 1201], t_signal=3.0, width_max=2.0,
           syn_A0=40.0, syn_nrot=40)


def E(z):
    return np.sqrt(c.CFG['Om'] * (1 + z) ** 3 + 1 - c.CFG['Om'])


def scaled_distance_fast(src_vec, cl, shift=0.0, xmax=1.0):
    """Smallest theta/theta500 over the clusters for each source (inf beyond xmax), and that cluster; queried from the sources."""
    v = c.gal_unit(np.mod(cl['l'] + shift, 360.0), cl['b'])
    tree = cKDTree(v)
    rmax = c.chord(min(xmax * cl['th'].max(), 60.0))
    lists = tree.query_ball_point(src_vec, rmax)
    lens = np.fromiter((len(L) for L in lists), int, len(lists))
    x = np.full(len(src_vec), np.inf); which = np.full(len(src_vec), -1)
    if lens.sum() == 0:
        return x, which
    si = np.repeat(np.arange(len(src_vec)), lens); ci = np.fromiter((j for L in lists for j in L), int, lens.sum())
    sep = 2 * np.arcsin(np.clip(np.linalg.norm(src_vec[si] - v[ci], axis=1) / 2, 0, 1)) / c.D2R
    xs = sep / cl['th'][ci]
    order = np.lexsort((xs, si)); si, ci, xs = si[order], ci[order], xs[order]
    first = np.r_[True, si[1:] != si[:-1]]
    keep = first & (xs <= xmax)
    x[si[keep]] = xs[keep]; which[si[keep]] = ci[keep]
    return x, which


def weights(cl, which, m):
    k = which[m]
    return float(np.mean((cl['m500'][k] / 10.0) ** CFG['mass_slope'] * (1 + cl['z'][k]) ** -4 * E(cl['z'][k]) ** (10 / 3))), \
        float(np.mean(cl['z'][k]))


def bin_test(S, src_vec, cl, rng, nrot, d=None):
    d = S['d'] if d is None else d
    lo, hi = CFG['range']
    x, which = scaled_distance_fast(src_vec, cl)
    m = (x >= lo) & (x < hi)
    V = c.V_of(d[m], S['e'][m])
    nul = np.empty(nrot)
    for i in range(nrot):
        xr, _ = scaled_distance_fast(src_vec, cl, shift=rng.uniform(10.0, 350.0))
        mr = (xr >= lo) & (xr < hi)
        nul[i] = c.V_of(d[mr], S['e'][mr])
    w, zbar = weights(cl, which, m)
    inner = x < 0.5; allin = x < 1.0
    return dict(n=int(m.sum()), V=V, null_mean=float(nul.mean()), null_sd=float(nul.std(ddof=1)), A=float(V - nul.mean()),
                t=float((V - nul.mean()) / nul.std(ddof=1)), w=w, z_mean=zbar, n_clusters=int(len(cl['z'])),
                V_inside_0p5=c.V_of(d[inner], S['e'][inner]) if inner.sum() >= 20 else None, n_inside_0p5=int(inner.sum()),
                V_inside_1=c.V_of(d[allin], S['e'][allin]) if allin.sum() >= 20 else None, n_inside_1=int(allin.sum()))


def fit_beta(R):
    A = np.array([r['A'] for r in R]); sd = np.array([r['null_sd'] for r in R]); w = np.array([r['w'] for r in R])
    zb = np.array([r['z_mean'] for r in R])
    g = np.linspace(*CFG['beta_grid'][:2], int(CFG['beta_grid'][2]))
    chi = np.empty(len(g)); R0s = np.empty(len(g))
    for i, b in enumerate(g):
        f = w * ((1 + zb) / (1 + CFG['z0'])) ** (2 * b)
        R0 = np.sum(A * f / sd ** 2) / np.sum(f ** 2 / sd ** 2); R0s[i] = R0
        chi[i] = np.sum((A - R0 * f) ** 2 / sd ** 2)
    j = int(chi.argmin()); ok = g[chi <= chi[j] + 3.84]
    f0 = w * ((1 + zb) / (1 + CFG['z0'])) ** (2 * g[j])
    R0_sd = float(1 / math.sqrt(np.sum(f0 ** 2 / sd ** 2)))
    # constant-beta shape (field tracking pressure: an extra E(z)^(8/3)) against constant field, both with R0 free
    f_cb = w * E(zb) ** (8 / 3)
    R0cb = np.sum(A * f_cb / sd ** 2) / np.sum(f_cb ** 2 / sd ** 2)
    chi_cb = float(np.sum((A - R0cb * f_cb) ** 2 / sd ** 2))
    f_c = w
    R0c = np.sum(A * f_c / sd ** 2) / np.sum(f_c ** 2 / sd ** 2)
    chi_c = float(np.sum((A - R0c * f_c) ** 2 / sd ** 2))
    return dict(beta=float(g[j]), lo95=float(ok.min()), hi95=float(ok.max()), at_edge=bool(ok.min() <= g[0] or ok.max() >= g[-1]),
                R0=float(R0s[j]), R0_sd=R0_sd, R0_t=float(R0s[j] / R0_sd), chi2_min=float(chi[j]),
                chi2_constant_field=chi_c, chi2_constant_beta_pressure=chi_cb)


def decide(F):
    if F['R0_t'] < CFG['t_signal']:
        return 'not tested (no cluster signal)'
    if F['hi95'] < 0:
        return 'cluster fields were weaker in the past'
    if F['lo95'] > 0:
        return 'cluster fields were stronger in the past'
    if F['hi95'] - F['lo95'] < CFG['width_max']:
        return 'no evolution detected'
    return 'unresolved'


def main(mode):
    t0 = time.time()
    rng = np.random.default_rng(CFG['seed'])
    cl, info = wh.load()
    _, src, _ = c.load_spice()
    if mode == 'synthetic':
        src = dict(src, rm=np.zeros_like(src['rm']))       # no real rotation measure is read
    S, cnt = c.sample(src, c.CFG['fg_radius'], c.CFG['min_neigh'])
    src_vec = c.gal_unit(S['l'], S['b'])
    sub = lambda lo, hi, extra=None: {k: v[(cl['z'] >= lo) & (cl['z'] < hi) & (extra if extra is not None else True)] for k, v in cl.items()}
    out = dict(config=CFG, clusters=info, sources=cnt)
    if mode == 'synthetic':
        res = {}
        for beta_true in (-1.0, 0.0, 1.0):
            t = rng.standard_t(4, len(S['e'])); t = t / (1.4826 * np.median(np.abs(t))) * 8.4
            d = t + S['e'] * rng.standard_normal(len(S['e']))
            for lo, hi in CFG['bins']:
                C = sub(lo, hi)
                x, which = scaled_distance_fast(src_vec, C)
                m = (x >= CFG['range'][0]) & (x < CFG['range'][1])
                k = which[m]
                amp = CFG['syn_A0'] * (C['m500'][k] / 7.8) ** CFG['mass_slope'] * ((1 + C['z'][k]) / 1.3) ** -4 * (E(C['z'][k]) / E(0.3)) ** (10 / 3) \
                    * ((1 + C['z'][k]) / 1.3) ** (2 * beta_true)
                d[np.nonzero(m)[0]] += np.sqrt(amp) * rng.standard_normal(m.sum())
            R = [bin_test(S, src_vec, sub(lo, hi), rng, CFG['syn_nrot'], d=d) for lo, hi in CFG['bins']]
            F = fit_beta(R)
            res['beta=%+.0f' % beta_true] = dict(bins=[{k: r[k] for k in ('n', 'A', 'null_sd', 't', 'w', 'z_mean')} for r in R], fit=F, decision=decide(F))
            print(beta_true, [(round(r['A'], 1), round(r['null_sd'], 1)) for r in R], {k: round(v, 2) if isinstance(v, float) else v for k, v in F.items()}, decide(F), flush=True)
        out['synthetic'] = res
    else:
        R = []
        for lo, hi in CFG['bins']:
            r = bin_test(S, src_vec, sub(lo, hi), rng, CFG['nrot']); r['z_bin'] = [lo, hi]; R.append(r)
            print(lo, hi, {k: (round(v, 2) if isinstance(v, float) else v) for k, v in r.items()}, flush=True)
        F = fit_beta(R)
        out['bins'] = R; out['fit'] = F; out['decision'] = decide(F)
        rep = {}
        lo, hi = CFG['extra_bin']; rep['bin_1.0_1.6'] = bin_test(S, src_vec, sub(lo, hi), rng, 100)
        massive = [bin_test(S, src_vec, sub(a, b, cl['m500'] >= 12.0), rng, 100) for a, b in CFG['bins']]
        rep['massive_M500_ge_1p2e14'] = dict(bins=massive, fit=fit_beta(massive))
        spec = [bin_test(S, src_vec, sub(a, b, cl['spec']), rng, 100) for a, b in CFG['bins'][:3]]
        rep['spectroscopic_z_only_first_three_bins'] = dict(bins=spec)
        # relaxed (Gamma above the bin median) against disturbed, per bin: Entry 198's question on another catalogue
        st = []
        for a, b in CFG['bins']:
            zb = (cl['z'] >= a) & (cl['z'] < b) & np.isfinite(cl['gamma'])
            med = np.median(cl['gamma'][zb])
            st.append(dict(z_bin=[a, b], gamma_median=float(med), relaxed=bin_test(S, src_vec, sub(a, b, np.isfinite(cl['gamma']) & (cl['gamma'] >= med)), rng, 100),
                           disturbed=bin_test(S, src_vec, sub(a, b, np.isfinite(cl['gamma']) & (cl['gamma'] < med)), rng, 100)))
        rep['relaxed_vs_disturbed'] = st
        out['reported'] = rep
    out['seconds'] = round(time.time() - t0)
    json.dump(out, open(os.path.join(HERE, {'synthetic': 'synthetic.json', 'run': 'results.json'}[mode]), 'w'), indent=1, default=float)
    print(json.dumps({k: v for k, v in out.items() if k not in ('synthetic', 'bins', 'reported')}, default=float)[:2000])


if __name__ == '__main__':
    main(sys.argv[1] if len(sys.argv) > 1 else 'synthetic')
