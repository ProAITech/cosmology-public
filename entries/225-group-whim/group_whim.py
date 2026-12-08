# -*- coding: utf-8 -*-
"""Workbench Entry 225: do nearby galaxy groups carry magnetized gas out to seven splashback radii?

Anderson et al. (2024, MNRAS 533, 4068) found, around 55 nearby groups (z < 0.025, 10^12.5-10^14 Msun, >= 3 members) in the POSSUM
pilot fields, the RM scatter raised by 6.9 +/- 1.8 rad/m^2 in quadrature within 2 splashback radii (the intragroup medium) and by
4.2 +/- 1.2 at 2-7 splashback radii (a warm-hot intergalactic medium on Mpc scales), measured against sources beyond 7 radii.
Here the same question is put to SPICE-RACS DR2 over the whole southern sky, with the groups of Tully (2015), R_2t as the radius
(the radius Anderson et al. list as the splashback radius), and a null that turns the group list in Galactic longitude so that the
sky's own structure stays in place.

Statistic: classes by x = min over groups of theta / theta_2t: A (x < 2), B (2 <= x < 7), F (x >= 7 or no group within 8 theta_2t).
  V = (1.4826 MAD dRM)^2 - mean e^2 in each class (Entry 176's); D_A = V_A - V_F, D_B = V_B - V_F.
Null: 500 turns of the group list in Galactic longitude (10-350 deg); the classes and D recomputed each time on the fixed sky.
Masks (fixed, the same in every turn): sight lines within 2 theta500 of Entry 180's 10,151 clusters, and within 2 theta_2t of Tully
  nests above 10^14 Msun (Anderson et al. also set aside RMs tied to clusters).
Prediction (Anderson et al.): D_A = 6.9^2 = 47.6 (26.0-75.7), D_B = 4.2^2 = 17.6 (9.0-29.2) rad^2/m^4.
Data: data/tully2015-groups/table3.tsv (Tully 2015, AJ 149, 171; VizieR J/AJ/149/171/table3 via the CfA mirror, fetched 7 December
  2026; 3,213,599 bytes, sha256 a23134de1e71396b0f1ba9186023c7f2f18aa65e65a7a85a526cbb0653186e0c); SPICE-RACS DR2 through Entry 176's
  cache and sample (3 deg foreground); clusters as Entry 180.
Run:  .venv/bin/python -I entries/225-group-whim/group_whim.py sample | synthetic | run
"""
import json, os, sys
import numpy as np
from scipy.spatial import cKDTree
HERE = os.path.dirname(os.path.abspath(__file__)); ROOT = os.path.abspath(os.path.join(HERE, '..', '..'))
for p in ('176-cluster-faraday-profile', '179-cluster-faraday-other-half', '180-cluster-faraday-background'):
    sys.path.insert(0, os.path.join(ROOT, 'entries', p))
import cluster_rm as c   # noqa: E402
import background as bg  # noqa: E402
TAB = os.path.join(ROOT, 'data', 'tully2015-groups', 'table3.tsv')
CFG = dict(nmin=3, mlo=10 ** 12.5, mhi=1e14, vmax=7500.0, xa=2.0, xb=7.0, search=8.0, mask_cl=2.0, mask_big=2.0, nrot=500,
           seed=20261225, pred=dict(A=47.6, A_lo=26.0, B=17.6, B_lo=9.0))


def groups():
    L = [l.rstrip('\n') for l in open(TAB, encoding='utf-8') if l.strip() and not l.startswith('#')]
    H = [h.strip() for h in L[0].split('\t')]; rows = [r.split('\t') for r in L[3:]]
    col = lambda k: np.array([float(r[H.index(k)]) if r[H.index(k)].strip() else np.nan for r in rows])
    N, M, V, DM, R2t, ra, de = (col(k) for k in ('Nmb', 'Mlum', '<Vcmba>', 'DM', 'R2t', '_RA.icrs', '_DE.icrs'))
    D = 10 ** ((DM - 25) / 5); th = np.degrees(R2t / D)
    l, b = c.galactic(ra, de)
    ok = np.isfinite(th) & (th > 0) & (V <= CFG['vmax'])
    sel = ok & (N >= CFG['nmin']) & (M >= CFG['mlo']) & (M <= CFG['mhi'])
    big = ok & (M > CFG['mhi'])
    G = dict(l=l[sel], b=b[sel], th=th[sel], m=M[sel], D=D[sel])
    B = dict(l=l[big], b=b[big], th=th[big])
    return G, B


def xmin(tree, n, l, b, th, shift=0.0, cap=None):
    cap = cap or CFG['search']
    x = np.full(n, np.inf); v = c.gal_unit(np.mod(l + shift, 360), b)
    for k, L in enumerate(tree.query_ball_point(v, c.chord(np.minimum(cap * th, 60.0)))):
        if not L:
            continue
        L = np.asarray(L); sep = np.degrees(2 * np.arcsin(np.clip(np.linalg.norm(tree.data[L] - v[k], axis=1) / 2, 0, 1)))
        x[L] = np.minimum(x[L], sep / th[k])
    return x


def masks(S):
    tree = cKDTree(c.gal_unit(S['l'], S['b'])); n = len(S['l'])
    cl, _ = bg.all_clusters()
    xc, _ = c.scaled_distance(tree, n, cl)
    G, B = groups()
    xb = xmin(tree, n, B['l'], B['b'], B['th'], cap=CFG['mask_big'])
    return (xc < CFG['mask_cl']) | (xb < CFG['mask_big'])


def classes(x):
    return np.where(x < CFG['xa'], 0, np.where(x < CFG['xb'], 1, 2))


def D_of(d, e, cls):
    V = [c.V_of(d[cls == k], e[cls == k]) for k in range(3)]
    return V[0] - V[2], V[1] - V[2], V


def test(S, d, keep, G, nrot, seed, log=print):
    l, b, e = S['l'][keep], S['b'][keep], S['e'][keep]; d = d[keep]
    tree = cKDTree(c.gal_unit(l, b)); n = len(l)
    cls = classes(xmin(tree, n, G['l'], G['b'], G['th']))
    DA, DB, V = D_of(d, e, cls)
    rng = np.random.default_rng(seed); nA, nB = [], []
    for _ in range(nrot):
        cr = classes(xmin(tree, n, G['l'], G['b'], G['th'], shift=rng.uniform(10, 350)))
        a, bb, _ = D_of(d, e, cr); nA.append(a); nB.append(bb)
    nA, nB = np.array(nA), np.array(nB)
    out = dict(n=int(n), counts=[int((cls == k).sum()) for k in range(3)], V=V)
    for lab, Dv, nv in (('A', DA, nA), ('B', DB, nB)):
        mu, sd = float(nv.mean()), float(nv.std(ddof=1))
        out[lab] = dict(D=float(Dv), null_mean=mu, null_sd=sd, excess=float(Dv - mu), t=float((Dv - mu) / sd), upper95=float(Dv - mu + 1.645 * sd))
    return out


def decide(R):
    P = CFG['pred']; out = {}
    for lab, lo, name in (('A', P['A_lo'], 'within 2 splashback radii'), ('B', P['B_lo'], 'at 2-7 splashback radii')):
        r = R[lab]
        if r['t'] >= 3:
            out[lab] = 'seen: the scatter is raised %s' % name
        elif r['upper95'] < lo:
            out[lab] = 'not seen: below the lower end of Anderson et al.\'s excess %s (%.1f rad^2/m^4)' % (name, lo)
        else:
            out[lab] = 'unresolved %s' % name
    return out


def load_sample():
    """Entry 176's sample (|b| >= 20, dRM = RM - median of other sources within 3 deg, at least 10), keeping the raw RM as well."""
    rows, src, info = c.load_spice()
    idx = np.nonzero(np.abs(src['b']) >= c.CFG['bcut'])[0]
    med, nn = c.foreground(src, idx, c.CFG['fg_radius'], c.CFG['min_neigh'])
    ok = np.isfinite(med); k = idx[ok]
    S = dict(l=src['l'][k], b=src['b'][k], d=src['rm'][k] - med[ok], e=src['e'][k], rm=src['rm'][k])
    keep = ~masks(S)
    return S, keep


def sample():
    S, keep = load_sample(); G, B = groups()
    tree = cKDTree(c.gal_unit(S['l'][keep], S['b'][keep]))
    cls = classes(xmin(tree, keep.sum(), G['l'], G['b'], G['th']))
    out = dict(groups=int(len(G['l'])), big_nests_masked=int(len(B['l'])), sightlines=int(len(S['l'])), masked=int((~keep).sum()),
               kept=int(keep.sum()), counts_A_B_F=[int((cls == k).sum()) for k in range(3)],
               theta2t_deg_quantiles=[float(q) for q in np.quantile(G['th'], [0.1, 0.5, 0.9])],
               mass_quantiles=[float(q) for q in np.quantile(G['m'], [0.1, 0.5, 0.9])], D_median_Mpc=float(np.median(G['D'])))
    json.dump(out, open(os.path.join(HERE, 'sample.json'), 'w'), indent=1)
    print(json.dumps(out, indent=1))


def synthetic():
    """dRM simulated at the real kept positions: a correlated foreground residual (plane waves, wavelengths 1-10 deg, rms A_fg), white
    scatter so the total is near Entry 176's field (V about 80), the real errors, and Anderson et al.'s excesses added in A and B, or
    nothing.  100 turns per sky, 20 skies per case."""
    S, keep = load_sample(); G, _ = groups(); rng = np.random.default_rng(3)
    l, b = S['l'], S['b']; u = c.gal_unit(l, b); res = {}
    tree = cKDTree(c.gal_unit(l[keep], b[keep])); cls_real = np.full(len(l), 2)
    cls_real[keep] = classes(xmin(tree, keep.sum(), G['l'], G['b'], G['th']))
    for A_fg in (3.0, 6.0):
        for sig in (0, 1):
            outc = {'A': {}, 'B': {}}; tA, tB = [], []
            for trial in range(20):
                f = np.zeros(len(l))
                for k in range(30):
                    kv = rng.normal(size=3); kv /= np.linalg.norm(kv); lam = np.radians(rng.uniform(1, 10))
                    f += np.sqrt(2 / 30) * A_fg * np.cos(2 * np.pi * (u @ kv) / lam + rng.uniform(0, 2 * np.pi))
                add = sig * np.where(cls_real == 0, CFG['pred']['A'], np.where(cls_real == 1, CFG['pred']['B'], 0.0))
                d = f + rng.normal(0, 1, len(l)) * np.sqrt(max(80 - A_fg ** 2, 1) + S['e'] ** 2 + add)
                R = test(S, d, keep, G, 100, 100 + trial)
                dec = decide(R)
                for lab in ('A', 'B'):
                    k = dec[lab].split(':')[0].split(' within')[0].split(' at')[0]; outc[lab][k] = outc[lab].get(k, 0) + 1
                tA.append(R['A']['t']); tB.append(R['B']['t'])
            key = f'Afg{A_fg}_signal{sig}'
            res[key] = dict(outcomes=outc, tA_median=float(np.median(tA)), tB_median=float(np.median(tB)),
                            tB_10_90=[float(q) for q in np.quantile(tB, [0.1, 0.9])], null_sd_B_last=R['B']['null_sd'])
            print(key, res[key], flush=True)
    json.dump(res, open(os.path.join(HERE, 'synthetic.json'), 'w'), indent=1)


def run():
    S, keep = load_sample(); G, B = groups()
    R = test(S, S['d'], keep, G, CFG['nrot'], CFG['seed'])
    out = dict(config=CFG, primary=R, decision=decide(R))
    rep = {}
    hi = G['m'] >= 1e13
    rep['groups_M_ge_1e13'] = test(S, S['d'], keep, {k: v[hi] for k, v in G.items()}, 300, CFG['seed'] + 1)
    for lab, m in (('north', S['b'] > 0), ('south', S['b'] < 0)):
        rep[lab] = test(S, S['d'], keep & m, G, 300, CFG['seed'] + 2)
    # Anderson-style foreground: median of the nearest 40 others beyond 0.4 deg (all high-latitude sources as neighbours)
    tr = cKDTree(c.gal_unit(S['l'], S['b'])); dd, ii = tr.query(c.gal_unit(S['l'], S['b']), k=200)
    sep = np.degrees(2 * np.arcsin(np.clip(dd / 2, 0, 1)))
    fg = np.array([np.median(S['rm'][ii[k][sep[k] > 0.4][:40]]) if (sep[k] > 0.4).sum() >= 40 else np.nan for k in range(len(S['rm']))])
    d2 = S['rm'] - fg; k2 = keep & np.isfinite(d2)
    rep['anderson_foreground'] = test(S, d2, k2, G, 300, CFG['seed'] + 3)
    out['reported'] = rep
    json.dump(out, open(os.path.join(HERE, 'results.json'), 'w'), indent=1)
    print(json.dumps(dict(primary=R, decision=out['decision']), indent=1))


if __name__ == '__main__':
    {'sample': sample, 'synthetic': synthetic, 'run': run}[sys.argv[1]]()
