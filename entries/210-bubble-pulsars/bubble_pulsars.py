"""Workbench Entry 210: a current through the Fermi bubbles, measured beyond the pulsars.

Entries 197 and 209 could neither see nor exclude the 2.6e17 A a Bennett pinch holding the bubbles needs: the Galaxy's own
rotation structure scatters the statistic by 1.4-2.2e17 A, and removing what Halpha predicts did not help.  A current near the
Galactic centre rotates only the stretch of each sight line that passes within a few kpc of the axis, 5-12 kpc from the Sun at
these latitudes.  A pulsar at distance d measures the rotation between it and us; the median rotation of extragalactic sources
beside it measures the whole sight line.  Their difference D = RM(sources) - RM(pulsar) keeps only the rotation beyond the
pulsar, so everything nearer cancels, and a current at the centre survives in full for pulsars nearer than about 5 kpc.

Pulsars: ATNF Pulsar Catalogue v2.9.0, with an RM and a distance (DIST_A if given, else DIST_DM), in Entry 197's region
(|l| < 60, 15 <= |b| < 60, Magellanic Clouds masked); pulsars in one globular cluster merged (median RM, mean position and
distance).  Sources: Entry 197's SPICE-RACS sources within 1.5 deg of the pulsar, at least 10; their median RM.
Template: T_d(l, b) = Entry 197's pinch (a = 3 kpc, n_e = 1e-3 in the column, 1e17 A), integrated from the pulsar's distance
outward.  Fit (least squares): D = A T_d + twelve smooth terms of every symmetry in (l, b) (even-even: 1, 1/sin|b|,
cos l/sin|b|; odd-even: sin l, sin l/sin|b|, sin 2l/sin|b|, sin 2l; odd-odd: s_b sin l, s_b sin l/sin|b|; even-odd: s_b,
s_b/sin|b|, s_b cos l; s_b = sign b) for the rotation beyond the pulsars.
Error: sd = the largest of (i) the formal error with the residual scatter, (ii) a jackknife over Entry 197's 15 x 15 deg sky
blocks, each times the coverage factor c that synthetic skies give for that error (frozen below), so sd covers the spread of A.
Decision (Entry 197's): t = A/sd.  |t| >= 3: a current is seen.  |t| < 2 and (|A| + 2 sd) x 1e17 < 2.6e17 A: no Bennett
current.  Otherwise unresolved.  Fewer than 25 points with |T_d| > 1 rad/m^2: not tested.
Reported: pulsars nearer than 4 kpc only; without globular-cluster pulsars; the residual scatter; the robust (Huber) fit.

Data: data/atnf-psrcat/psrcat_tar/psrcat.db (ATNF Pulsar Catalogue v2.9.0, Manchester et al. 2005; see Entry 198's log note
      and the README); SPICE-RACS DR2 as Entry 197.
Run from the repository root:
  .venv/bin/python -I entries/210-bubble-pulsars/bubble_pulsars.py synthetic   # synthetic D at the real points; no RM read
  .venv/bin/python -I entries/210-bubble-pulsars/bubble_pulsars.py run
"""
import json, os, sys, time
import numpy as np
from scipy.spatial import cKDTree
HERE = os.path.dirname(os.path.abspath(__file__)); ROOT = os.path.abspath(os.path.join(HERE, '..', '..'))
sys.path.insert(0, HERE); sys.path.insert(0, os.path.join(ROOT, 'entries', '197-bubble-current'))
import pulsars as pu                                     # noqa: E402
import bubble_current as bc                              # noqa: E402
CFG = dict(seed=20261210, r_match=1.5, min_src=10, min_T=1.0, min_strong=25, nsyn=40, coverage=dict(formal=1.7, jackknife=1.5), d_near=4.0)   # coverage: worst factors on synthetic skies (synthetic.json)


def unitv(l, b):
    l, b = np.radians(l), np.radians(b)
    return np.stack([np.cos(b) * np.cos(l), np.cos(b) * np.sin(l), np.sin(b)], -1)


def points(read_rm):
    P = pu.read(); rows = []
    for p in P:
        if 'RM' not in p or 'RAJ' not in p or 'DECJ' not in p:
            continue
        try:
            ra, dec = pu.sexa(p['RAJ'], True), pu.sexa(p['DECJ'], False)
            d = float(p['DIST_A']) if 'DIST_A' in p and p['DIST_A'] != '*' else float(p.get('DIST_DM', 'nan'))
            rm = float(p['RM']) if read_rm else 0.0
        except ValueError:
            continue
        a = p.get('ASSOC', '')
        rows.append((ra, dec, d, rm, a.split('GC:')[1].split('[')[0].split(',')[0] if 'GC:' in a else None))
    A = np.array([r[:4] for r in rows]); l, b = pu.gal(A[:, 0], A[:, 1]); lc = (l + 180) % 360 - 180
    reg = (np.abs(lc) < bc.CFG['lmax']) & (np.abs(b) >= bc.CFG['bmin']) & (np.abs(b) < bc.CFG['bmax']) & np.isfinite(A[:, 2]) & ~bc.masked(l, b)
    idx = np.nonzero(reg)[0]
    groups = {}
    for i in idx:
        groups.setdefault(rows[i][4] or ('psr%d' % i), []).append(i)
    pts = []
    for k, g in groups.items():
        g = np.array(g)
        pts.append(dict(l=float(np.mean(lc[g])), b=float(np.mean(b[g])), d=float(np.mean(A[g, 2])), rm=float(np.median(A[g, 3])),
                        n=int(len(g)), gc=not k.startswith('psr')))
    return pts


def t_beyond(l, b, d, ns=1500, smax=40.0):
    out = np.empty(len(l))
    for k in range(len(l)):
        n = unitv(l[k], b[k])
        s = d[k] + (np.arange(ns) + 0.5) * (smax - d[k]) / ns
        P = np.array([-bc.CFG['R0'], 0, 0]) + s[:, None] * n
        B = bc.bfield_uG(P, bc.CFG['I_unit'], bc.CFG['a'], bc.CFG['H'])
        out[k] = 0.812 * np.sum(bc.ne_model(P, bc.CFG['a'], bc.CFG['H']) * (-(B @ n))) * ((smax - d[k]) / ns) * 1000.0
    return out


def nuisance(l, b):
    sl, cl = np.sin(np.radians(l)), np.cos(np.radians(l)); s2 = np.sin(np.radians(2 * l))
    ib = 1 / np.abs(np.sin(np.radians(b))); sb = np.sign(b)
    return np.c_[np.ones(len(l)), ib, cl * ib, sl, sl * ib, s2 * ib, s2, sb * sl, sb * sl * ib, sb, sb * ib, sb * cl]


def blocks(l, b):
    return (np.abs(l) // 15).astype(int) * 10 + ((np.abs(b) - 15) // 15).astype(int)


def fit(D, T, l, b, w=None):
    X = np.c_[T, nuisance(l, b)]
    beta = np.linalg.lstsq(X, D, rcond=None)[0]
    r = D - X @ beta
    s2 = np.sum(r ** 2) / max(len(D) - X.shape[1], 1)
    formal = float(np.sqrt(s2 * np.linalg.inv(X.T @ X)[0, 0]))
    bl = blocks(l, b); jk = []
    for g in np.unique(bl):
        m = bl != g
        jk.append(np.linalg.lstsq(X[m], D[m], rcond=None)[0][0])
    jk = np.array(jk); n = len(jk)
    jsd = float(np.sqrt((n - 1) / n * np.sum((jk - jk.mean()) ** 2)))
    return dict(A=float(beta[0]), formal=formal, jackknife=jsd, resid_rms=float(np.sqrt(np.mean(r ** 2))), n=int(len(D)))


def decide(F):
    if F['n_strong'] < CFG['min_strong']:
        return 'not tested'
    t = F['A'] / F['sd']
    if abs(t) >= 3:
        return 'a current threading the centre is seen (%s z)' % ('+' if F['A'] > 0 else '-')
    if abs(t) < 2 and (abs(F['A']) + 2 * F['sd']) * bc.CFG['I_unit'] < bc.CFG['I_bennett']:
        return 'no Bennett current: the 2.6e17 A a pinch needs is excluded at 2 sd'
    return 'unresolved'


def assemble(read_rm):
    pts = points(read_rm)
    src = bc.sources()
    tree = cKDTree(unitv(src['l'] % 360, src['b']))
    l = np.array([p['l'] for p in pts]); b = np.array([p['b'] for p in pts]); d = np.array([p['d'] for p in pts])
    lists = tree.query_ball_point(unitv(l, b), 2 * np.sin(np.radians(CFG['r_match']) / 2))
    nsrc = np.array([len(L) for L in lists])
    med = np.array([np.median(src['rm'][L]) if (read_rm and len(L)) else 0.0 for L in lists])
    ok = nsrc >= CFG['min_src']
    psr_rm = np.array([p['rm'] for p in pts])
    gc = np.array([p['gc'] for p in pts])
    T = t_beyond(l, b, d)
    return dict(l=l[ok], b=b[ok], d=d[ok], T=T[ok], D=(med - psr_rm)[ok], gc=gc[ok], nsrc=nsrc[ok], n_points_region=int(len(pts)))


def main(mode):
    t0 = time.time()
    rng = np.random.default_rng(CFG['seed'])
    S = assemble(read_rm=(mode == 'run'))
    out = dict(config=CFG, n_points=int(len(S['D'])), n_points_region=S['n_points_region'], n_strong=int((np.abs(S['T']) > CFG['min_T']).sum()),
               n_gc_points=int(S['gc'].sum()), d_quantiles=[float(q) for q in np.quantile(S['d'], [0.1, 0.5, 0.9])])
    if mode == 'synthetic':
        import healpy as hp
        ell = np.arange(3 * 64).astype(float); cl = np.zeros_like(ell); cl[2:] = ell[2:] ** -2.5
        res = {}
        for amp in (10.0, 20.0):
            for inj in (0.0, 2.6):
                A, fo, jk = [], [], []
                for k in range(CFG['nsyn']):
                    m = hp.synfast(cl, 64); m = m / m.std() * amp
                    pix = hp.ang2pix(64, S['l'] % 360, S['b'], lonlat=True)
                    lr, br = np.radians(S['l']), np.radians(S['b'])
                    halo = 25 * np.sign(S['b']) * np.sin(lr) * np.cos(br) + 6 * np.cos(lr) / np.abs(np.sin(br))
                    D = halo + m[pix] + 6 * rng.standard_normal(len(S['D'])) + inj * S['T']
                    F = fit(D, S['T'], S['l'], S['b'])
                    A.append(F['A']); fo.append(F['formal']); jk.append(F['jackknife'])
                A = np.array(A); fo = np.array(fo); jk = np.array(jk)
                sd_true = float(A.std(ddof=1))
                res['amp%g_inj%g' % (amp, inj)] = dict(A_mean=float(A.mean()), A_sd_across=sd_true, formal_median=float(np.median(fo)),
                                                       jackknife_median=float(np.median(jk)), cover_formal=sd_true / float(np.median(fo)),
                                                       cover_jackknife=sd_true / float(np.median(jk)))
                print(amp, inj, {q: round(v, 3) for q, v in res['amp%g_inj%g' % (amp, inj)].items()}, flush=True)
        out['synthetic'] = res
        json.dump(out, open(os.path.join(HERE, 'synthetic.json'), 'w'), indent=1, default=float)
    else:
        c = CFG['coverage']
        F = fit(S['D'], S['T'], S['l'], S['b'])
        F['sd'] = max(F['formal'] * c['formal'], F['jackknife'] * c['jackknife'])
        F['t'] = F['A'] / F['sd']; F['n_strong'] = out['n_strong']
        F['I_A'] = F['A'] * bc.CFG['I_unit']; F['bound95_A'] = (abs(F['A']) + 1.96 * F['sd']) * bc.CFG['I_unit']
        out['primary'] = F; out['decision'] = decide(F)
        rep = {}
        for name, m in (('near_lt_4kpc', S['d'] < CFG['d_near']), ('no_globular_clusters', ~S['gc'])):
            G = fit(S['D'][m], S['T'][m], S['l'][m], S['b'][m]); G['sd'] = max(G['formal'] * c['formal'], G['jackknife'] * c['jackknife'])
            G['t'] = G['A'] / G['sd']; rep[name] = G
        rep['D_quantiles'] = [float(q) for q in np.quantile(S['D'], [0.1, 0.25, 0.5, 0.75, 0.9])]
        out['reported'] = rep
        out['points'] = dict(l=S['l'].round(2).tolist(), b=S['b'].round(2).tolist(), d=S['d'].round(2).tolist(), T=S['T'].round(3).tolist(), D=S['D'].round(2).tolist())
        json.dump(out, open(os.path.join(HERE, 'results.json'), 'w'), indent=1, default=float)
    out['seconds'] = round(time.time() - t0)
    print(json.dumps({k: v for k, v in out.items() if k not in ('synthetic', 'points', 'config')}, default=float)[:2500])


if __name__ == '__main__':
    main(sys.argv[1] if len(sys.argv) > 1 else 'synthetic')
