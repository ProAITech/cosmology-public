# -*- coding: utf-8 -*-
"""Workbench Entry 237: do the walls of cosmic voids carry magnetized plasma (Alfven's cell walls), seen as extra Faraday rotation
where a sight line grazes a void's edge?

Voids: DESI DR1 BGS volume-limited void catalogue, VoidFinder (DESIVAST v1.0, https://data.desi.lbl.gov/public/dr1/vac/dr1/desivast/v1.0/,
data/desivast/DESIVAST_BGS_VOLLIM_VoidFinder_{NGC,SGC}.fits, 3,864,960 and 578,880 bytes, sha256 c69f2f7b... and 47c43b9b... as in
the release's dr1_vac_dr1_desivast_v1.0.sha256sum), HDU MAXIMALS: RA, DEC, R (comoving distance, Mpc/h), R_EFF (Mpc/h), EDGE.
Voids with EDGE = 0 (clear of the survey edge) and Dec < 49 deg (SPICE-RACS sky).  theta = R_EFF / R (radians).
Sight lines: Entry 176's SPICE-RACS DR2 sample and statistic unchanged (entries/176-cluster-faraday-profile/cluster_rm.py: Entry 171's
cuts and merge, |b| >= 20 deg, dRM = RM - median of the other sources within 3 deg, at least 10 of them; V = (1.4826 MAD)^2 - <e^2>).
For every (sight line, void) pair within 2 theta: rho = separation / theta.  Classes: limb 0.85 <= rho < 1.15, interior rho < 0.7,
reference 1.3 <= rho < 2.0.  E = V(limb) - V(reference); null: the void list turned in Galactic longitude by 500 random angles
(10-350 deg), latitudes fixed; t = (E - mean) / sd.
Modes (run from the repository root):
  power   synthetic skies at the real positions and errors (no rotation measure read): null and injected thin shells
  run     the frozen test (Workbench section 237), writes results.json
"""
import json, os, sys, time
import numpy as np
from astropy.io import fits
from scipy.spatial import cKDTree
HERE = os.path.dirname(os.path.abspath(__file__)); ROOT = os.path.abspath(os.path.join(HERE, '..', '..'))
for _p in ('180-cluster-faraday-background', '176-cluster-faraday-profile'):
    sys.path.insert(0, os.path.join(ROOT, 'entries', _p))
import cluster_rm as C  # noqa: E402  (Entry 176; Entry 180's copy is identical)
import background as BG  # noqa: E402  (Entry 180: eRASS1 + MCXC + PSZ2, 10,151 clusters)
CFG = dict(rho_limb=(0.85, 1.15), rho_int=(0.0, 0.7), rho_ref=(1.3, 2.0), rho_max=2.0, nrot=500, seed=20261237, dec_max=49.0,
           sigma_sky2=74.0, cluster_excl=2.0, shell_t=2.0, power_reps=6, power_nrot=60)
D2R = np.pi / 180


def voids():
    out = []
    for cap in ('NGC', 'SGC'):
        m = fits.open(os.path.join(ROOT, 'data', 'desivast', f'DESIVAST_BGS_VOLLIM_VoidFinder_{cap}.fits'))['MAXIMALS'].data
        ok = (m['EDGE'] == 0) & (m['DEC'] < CFG['dec_max'])
        for r in m[ok]:
            out.append((float(r['RA']), float(r['DEC']), float(r['R']), float(r['R_EFF'])))
    a = np.array(out); l, b = C.galactic(a[:, 0], a[:, 1])
    return dict(l=l, b=b, D=a[:, 2], R=a[:, 3], th=np.degrees(a[:, 3] / a[:, 2]))


def cluster_mask(l, b):
    """True for sight lines at least 2 theta500 from every one of Entry 180's 10,151 clusters (Entry 215's exclusion)"""
    cl, _ = BG.all_clusters()
    x, _ = C.scaled_distance(cKDTree(C.gal_unit(l, b)), len(l), cl)
    return x >= CFG['cluster_excl']


def positions():
    """Entry 176's sample without reading a rotation measure: sources at |b| >= 20 deg that keep a 3-deg foreground (>= 10
    neighbours), then the cluster mask.  Returns the merged source table and the kept indices."""
    _, src, _ = C.load_spice()
    idx = np.nonzero(np.abs(src['b']) >= C.CFG['bcut'])[0]
    tree = cKDTree(C.unit(src['ra'], src['dec']))
    lists = tree.query_ball_point(C.unit(src['ra'][idx], src['dec'][idx]), C.chord(C.CFG['fg_radius']))
    ok = np.array([len(L) - 1 >= C.CFG['min_neigh'] for L in lists])
    k = idx[ok]
    m = cluster_mask(src['l'][k], src['b'][k])
    return src, k[m], k


def pairs(tree, V, shift=0.0):
    """all (source, void) pairs within rho_max: source index, void index, rho"""
    v = C.gal_unit(np.mod(V['l'] + shift, 360.0), V['b'])
    lists = tree.query_ball_point(v, C.chord(np.minimum(CFG['rho_max'] * V['th'], 60.0)))
    si, vi, rho = [], [], []
    for k, L in enumerate(lists):
        if not L:
            continue
        L = np.asarray(L)
        sep = 2 * np.arcsin(np.clip(np.linalg.norm(tree.data[L] - v[k], axis=1) / 2, 0, 1)) / D2R
        si.append(L); vi.append(np.full(len(L), k)); rho.append(sep / V['th'][k])
    return np.concatenate(si), np.concatenate(vi), np.concatenate(rho)


def E_of(d, e, rho):
    lo, hi = CFG['rho_limb']; ml = (rho >= lo) & (rho < hi)
    lo, hi = CFG['rho_ref']; mr = (rho >= lo) & (rho < hi)
    lo, hi = CFG['rho_int']; mi = (rho >= lo) & (rho < hi)
    vl, vr, vi = C.V_of(d[ml], e[ml]), C.V_of(d[mr], e[mr]), C.V_of(d[mi], e[mi])
    return vl - vr, dict(V_limb=vl, V_ref=vr, V_interior=vi, n_limb=int(ml.sum()), n_ref=int(mr.sum()), n_interior=int(mi.sum()))


def shell_path(rho, R, t):
    """path (Mpc/h) through a spherical shell of radius R, thickness t, at impact b = rho R"""
    b = rho * R; ro, ri = R + t / 2, R - t / 2
    return 2 * (np.sqrt(np.clip(ro ** 2 - b ** 2, 0, None)) - np.sqrt(np.clip(ri ** 2 - b ** 2, 0, None)))


def test(d, e, tree, V, rng, nrot):
    si, vi, rho = pairs(tree, V)
    E, info = E_of(d[si], e[si], rho)
    null = []
    for s in rng.uniform(10, 350, nrot):
        a, _, r = pairs(tree, V, s); null.append(E_of(d[a], e[a], r)[0])
    null = np.array(null); return E, info, float(null.mean()), float(null.std(ddof=1))


def fg_operator(tree, P, support):
    """the 3-deg foreground's response to an added signal on the support sources: for small signals the median of the
    neighbours moves by about their mean, so d = d0 + add - shift, shift[j] = mean of add over j's neighbours (self excluded)"""
    r = C.chord(C.CFG['fg_radius'])
    nn = np.asarray(tree.query_ball_point(P, r, return_length=True)) - 1
    lists = tree.query_ball_point(P[support], r)
    rows = np.concatenate([np.asarray(L) for L in lists]); cols = np.concatenate([np.full(len(L), j) for j, L in enumerate(lists)])
    keep = rows != support[cols]
    rows, cols = rows[keep], cols[keep]
    return lambda add: add - np.bincount(rows, weights=add[support][cols] / np.maximum(nn[rows], 1), minlength=len(add))


def injected(rng, n, si, vi, rho, V, A, fg):
    """a thin shell (2 Mpc/h) at each void's effective radius, its limb peak A rad/m2, a random sign per void, through the foreground step"""
    sign = rng.choice([-1.0, 1.0], len(V['l']))
    Lref = shell_path(np.array([1.0]), 15.0, CFG['shell_t'])[0]
    add = np.zeros(n); np.add.at(add, si, A * sign[vi] * shell_path(rho, V['R'][vi], CFG['shell_t']) / Lref)
    return fg(add)


def setup():
    src, k, _ = positions(); V = voids()
    P = C.gal_unit(src['l'][k], src['b'][k]); tree = cKDTree(P)
    si, vi, rho = pairs(tree, V)
    support = np.unique(si[shell_path(rho, V['R'][vi], CFG['shell_t']) > 0])
    return src, k, V, P, tree, si, vi, rho, fg_operator(tree, P, support)


def power():
    """synthetic skies only (Gaussian residuals of the field scatter plus each source's own error); no rotation measure is read"""
    src, k, V, P, tree, si, vi, rho, fg = setup(); rng = np.random.default_rng(CFG['seed'])
    e = src['e'][k]; n = len(k)
    out = dict(voids=int(len(V['l'])), theta_median_deg=float(np.median(V['th'])), D_median=float(np.median(V['D'])),
               R_eff_median=float(np.median(V['R'])), sources=int(n), pairs=int(len(si)), unique_limb=int(len(np.unique(si[(rho >= 0.85) & (rho < 1.15)]))), runs={})
    resp = []; curve = {}
    for A in (0.0, 1.0, 2.0, 3.0, 4.0, 6.0):
        ts, Es, dE = [], [], []
        for rep in range(CFG['power_reps']):
            d0 = rng.normal(0, np.sqrt(CFG['sigma_sky2'] + e ** 2))
            d = d0 + (injected(rng, n, si, vi, rho, V, A, fg) if A else 0.0)
            E, info, mu, sd = test(d, e, tree, V, rng, CFG['power_nrot'])
            ts.append((E - mu) / sd); Es.append(E - mu)
            if A:
                E0, _ = E_of(d0[si], e[si], rho); resp.append((E - E0) / A ** 2); dE.append(E - E0)
        curve[str(A)] = float(np.mean(dE)) if dE else 0.0
        out['runs'][str(A)] = dict(t=[round(x, 2) for x in ts], t_mean=float(np.mean(ts)), excess_mean=float(np.mean(Es)),
                                   null_sd_last=float(sd), share_t_ge_3=float(np.mean(np.array(ts) >= 3)))
        print(A, json.dumps(out['runs'][str(A)]), flush=True)
    out['excess_curve'] = curve; out['response_per_A2'] = float(np.mean(resp)); out['response_sd'] = float(np.std(resp, ddof=1) / np.sqrt(len(resp)))
    json.dump(out, open(os.path.join(HERE, 'power.json'), 'w'), indent=1)
    print(json.dumps({k_: v for k_, v in out.items() if k_ != 'runs'}))




# ------------------------------------------------------------------------------------------------ the frozen test
VARIANTS = ('E', 'E_interior', 'E_narrow', 'E_large', 'E_small', 'E_near', 'E_far')


def stats_all(d, e, si, vi, rho, V):
    """the primary E (limb minus reference) and the reported variants, on one set of pairs"""
    out = {}
    out['E'], info = E_of(d[si], e[si], rho)
    lo, hi = CFG['rho_int']; mi = (rho >= lo) & (rho < hi); lo, hi = CFG['rho_ref']; mr = (rho >= lo) & (rho < hi)
    out['E_interior'] = C.V_of(d[si][mi], e[si][mi]) - C.V_of(d[si][mr], e[si][mr])
    mn = (rho >= 0.9) & (rho < 1.1)
    out['E_narrow'] = C.V_of(d[si][mn], e[si][mn]) - C.V_of(d[si][mr], e[si][mr])
    thm, Dm = np.median(V['th']), np.median(V['D'])
    for name, sel in (('E_large', V['th'][vi] >= thm), ('E_small', V['th'][vi] < thm), ('E_near', V['D'][vi] < Dm), ('E_far', V['D'][vi] >= Dm)):
        out[name] = E_of(d[si][sel], e[si][sel], rho[sel])[0]
    return out, info


def null_of(d, e, tree, V, nrot, seed):
    rng = np.random.default_rng(seed); obs, info = stats_all(d, e, *pairs(tree, V), V); nulls = {k_: [] for k_ in VARIANTS}
    for s_ in rng.uniform(10, 350, nrot):
        r_, _ = stats_all(d, e, *pairs(tree, V, s_), V)
        for k_ in VARIANTS:
            nulls[k_].append(r_[k_])
    res = {}
    for k_ in VARIANTS:
        nv = np.array(nulls[k_]); mu, sd = float(np.nanmean(nv)), float(np.nanstd(nv, ddof=1))
        res[k_] = dict(obs=float(obs[k_]), null_mean=mu, null_sd=sd, excess=float(obs[k_] - mu), t=float((obs[k_] - mu) / sd),
                       upper95=float(obs[k_] - mu + 1.645 * sd), p_ge=float((np.sum(nv >= obs[k_]) + 1) / (len(nv) + 1)))
    return res, info


def field(A, z=0.19, Ltan_Mpc=13.9):
    """B parallel (uG) for a limb amplitude A (rad/m2, observed): coherent along the tangent path, or reversing every 1 Mpc;
    wall electron density 3 and 10 times the mean (mean 2.2e-7 (1+z)^3 cm^-3)"""
    out = {}
    for delta in (3, 10):
        ne = 2.2e-7 * (1 + z) ** 3 * delta
        out[f'delta{delta}_coherent'] = A * (1 + z) ** 2 / (0.812 * ne * Ltan_Mpc * 1e6)
        out[f'delta{delta}_reversal_1Mpc'] = A * (1 + z) ** 2 / (0.812 * ne * 1e6 * np.sqrt(Ltan_Mpc))
    return out


def run():
    t0 = time.time()
    _, src, _ = C.load_spice()
    S, cnt = C.sample(src, C.CFG['fg_radius'], C.CFG['min_neigh'])
    m = cluster_mask(S['l'], S['b']); V = voids()
    pw = json.load(open(os.path.join(HERE, 'power.json'))); resp = pw['response_per_A2']
    cA = np.array(sorted(float(a) for a in pw['excess_curve'])); cE = np.maximum.accumulate(np.array([pw['excess_curve'][str(a)] for a in cA]))
    amp = lambda E_: float(np.interp(E_, cE, cA)) if E_ <= cE[-1] else float(np.sqrt(E_ / resp))   # limb amplitude giving excess E_
    tree = cKDTree(C.gal_unit(S['l'][m], S['b'][m]))
    prim, info = null_of(S['d'][m], S['e'][m], tree, V, CFG['nrot'], CFG['seed'])
    P = prim['E']
    if P['t'] >= 3:
        dec_ = 'extra Faraday rotation at void walls seen (t = %.2f)' % P['t']
    elif P['t'] <= -3:
        dec_ = 'less Faraday rotation at void walls than around them (t = %.2f)' % P['t']
    else:
        dec_ = 'not seen: E below %.2f rad^2/m^4 at 95%%' % P['upper95']
    A95 = amp(max(P['upper95'], 0.0)); Aobs = float(np.sign(P['excess']) * amp(abs(P['excess'])))
    tree_all = cKDTree(C.gal_unit(S['l'], S['b']))
    nomask, _ = null_of(S['d'], S['e'], tree_all, V, 200, CFG['seed'] + 1)
    out = dict(rule='Workbench section 237 (voidwalls), frozen before any rotation measure was set beside a void', config=CFG,
               counts=dict(sources_with_foreground=int(len(S['d'])), beyond_clusters=int(m.sum()), voids=int(len(V['l']))), pairs=info,
               primary=P, decision=dec_, response_per_A2=resp, A_observed=Aobs, A_upper95=A95, field_upper95_uG=field(A95),
               reported=dict(variants={k_: prim[k_] for k_ in VARIANTS if k_ != 'E'}, without_cluster_mask=nomask['E']),
               seconds=round(time.time() - t0, 1))
    json.dump(out, open(os.path.join(HERE, 'results.json'), 'w'), indent=1); print(json.dumps(out, indent=1))


if __name__ == '__main__':
    {'power': power, 'run': run}[sys.argv[1]]()
