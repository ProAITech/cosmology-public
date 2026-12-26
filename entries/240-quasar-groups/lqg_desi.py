# -*- coding: utf-8 -*-
"""Workbench Entry 240: are the large quasar groups of SDSS DR7 (Clowes et al. 2012, 2013; the Huge-LQG among them) real
overdensities?  Independent DESI DR1 quasars counted in each group's padded hull, against the same hull turned elsewhere.

Groups: chm.py's 89 groups of >= 20 members (DR7QSO, i <= 19.1, 1.0 <= z <= 1.8, single linkage 100 Mpc, Omega_m 0.27, h 0.70),
which reproduce the Huge-LQG (73 members, z 1.269), the Clowes-Campusano LQG (34, z 1.282) and U1.11 (38, z 1.111) exactly.
Volume of a group: the convex hull of its members with each face pushed out by r = half the group's mean spanning-tree link
(Clowes et al.'s padded hull; pushing faces out approximates the rounded padding at edges and corners), same comoving coordinates.
DESI: DR1 LSS v1.5 QSO clustering catalogues and first random files, NGC and SGC (data/desi-dr1-qso-lss/; README), weights WEIGHT,
0.8 <= z <= 2.1, less every DESI quasar within 2" of a quasar of the DR7 selection, so nothing that defined a group is counted again.
Expected count E = alpha x (weighted randoms inside the volume, counted directly), alpha = (weighted data) / (weighted randoms)
after the removal below.  (A Monte Carlo estimate from a completeness map, E_desi_approx in footprint.json, agrees to 0.2% on the
stack but scatters 5.5% per group, so it is not used.)
Coverage: the share of 2,000 uniform points in the volume whose HEALPix (nside 64) pixel holds at least half the median random count
of occupied pixels (DESI), or at least one DR7 quasar of any redshift and magnitude (DR7).  A group is used if its DESI coverage is
at least 0.3 and its DR7 coverage at least 0.8 (partial DESI coverage is handled by the randoms).
SDSS contrast: delta_SDSS = (DR7 selection quasars inside the volume) / E_SDSS - 1, E_SDSS = the DR7 selection's density n(r)
(its distance distribution over 9,380 deg^2) integrated over the volume's DR7-covered points.
Statistic: Delta = sum N / sum E - 1 over the used groups.  Null: each group's hull turned rigidly about the observer by uniform
random rotations (distances, so redshifts, kept) until 300 placements land with DESI coverage >= 0.3; the stack summed placement
by placement; t = (Delta - null mean) / null sd.  rho = (Delta - null mean) / Delta_SDSS, with Delta_SDSS = sum m / sum E_SDSS - 1
over the same groups: about 1 if the groups are structures traced alike by both quasar samples, near the standard model's
regression value (lcdm_expect.py) if the SDSS contrast is mostly sampling noise.
Standard-model expectation: Delta_LCDM, the regression of the true contrast on the SDSS one (lcdm_expect.py: +0.048 for the stack,
rho_LCDM = 0.027), approximate, so twice it is used as the ceiling of what the standard model gives.
Decision (stack), in this order: t >= 3 and rho >= 0.5: real structures at the SDSS contrast; (Delta - null mean - 2 Delta_LCDM) /
null sd >= 3: overdense beyond the standard model's expectation, weaker than SDSS shows; rho's 95% upper bound below 0.3: as the
standard model expects, the SDSS contrast is mostly sampling noise; otherwise unresolved.
The Huge-LQG, the CCLQG and U1.11 are reported each with its own null and the same wording.
Modes (from the repository root):
  footprint  coverages, volumes, SDSS contrasts and expected DESI counts, from randoms and totals only (no DESI quasar placed)
  synthetic  mock data drawn from the randoms, with and without injected contrast (no DESI quasar read) -> synthetic.json
  run        the frozen test (Workbench section 240) -> results.json
"""
import json, os, sys, time
import numpy as np, healpy as hp
from astropy.io import fits
from scipy.spatial import cKDTree, ConvexHull
HERE = os.path.dirname(os.path.abspath(__file__)); ROOT = os.path.abspath(os.path.join(HERE, '..', '..'))
sys.path.insert(0, HERE)
import chm  # noqa: E402
CFG = dict(nside=64, cov_desi=0.3, cov_dr7=0.8, nmc=2000, nplace=300, seed=20261240, zmin=0.8, zmax=2.1, match_arcsec=2.0,
           dr7_area_deg2=9380.0)
DD = os.path.join(ROOT, 'data', 'desi-dr1-qso-lss')
KEY = (('HugeLQG', 73, 1.269), ('CCLQG', 34, 1.282), ('U1.11', 38, 1.111))


def unitv(ra, dec):
    a, d = np.radians(ra), np.radians(dec)
    return np.stack([np.cos(d) * np.cos(a), np.cos(d) * np.sin(a), np.sin(d)], -1)


def groups():
    G = json.load(open(os.path.join(HERE, 'groups_all.json')))['groups']
    Q = chm.load('all'); X = chm.xyz(Q['ra'], Q['dec'], Q['z'])
    for g in G:
        g['X'] = X[g['members']]; g['r'] = 0.5 * g['mean_link']
        H = ConvexHull(g['X']); g['A'] = H.equations[:, :3]; g['c'] = H.equations[:, 3]
        g['C'] = g['X'].mean(0); g['R'] = float(np.linalg.norm(g['X'] - g['C'], axis=1).max() + 2 * g['r'])
    return G, Q, X


def inside(P, A, c, r):
    return np.all(P @ A.T + c <= r, axis=1)


def mc_points(g, rng, n):
    lo, hi = g['X'].min(0) - 2 * g['r'], g['X'].max(0) + 2 * g['r']; pts = []
    while sum(len(p) for p in pts) < n:
        P = rng.uniform(lo, hi, (n * 4, 3)); pts.append(P[inside(P, g['A'], g['c'], g['r'])])
    return np.concatenate(pts)[:n]


def volume(g, rng, n=40000):
    lo, hi = g['X'].min(0) - 2 * g['r'], g['X'].max(0) + 2 * g['r']; P = rng.uniform(lo, hi, (n, 3))
    return float(np.prod(hi - lo) * np.mean(inside(P, g['A'], g['c'], g['r'])))


def count_in(tree, w, A, c, r, centre, R):
    idx = np.asarray(tree.query_ball_point(centre, R), int)
    if not len(idx):
        return 0.0
    return float(w[idx[inside(tree.data[idx], A, c, r)]].sum())


def read(kind):
    out = []
    for cap in ('NGC', 'SGC'):
        fn = f'QSO_{cap}_clustering.dat.fits' if kind == 'dat' else f'QSO_{cap}_0_clustering.ran.fits'
        d = fits.open(os.path.join(DD, fn), memmap=True)[1].data
        z = np.asarray(d['Z'], float); ok = (z >= CFG['zmin']) & (z <= CFG['zmax'])
        out.append((np.asarray(d['RA'], float)[ok], np.asarray(d['DEC'], float)[ok], z[ok], np.asarray(d['WEIGHT'], float)[ok]))
    return [np.concatenate([o[k] for o in out]) for k in range(4)]


def masks(rra, rdec):
    npix = hp.nside2npix(CFG['nside'])
    cnt = np.bincount(hp.ang2pix(CFG['nside'], rra, rdec, lonlat=True), minlength=npix)
    desi = cnt >= 0.5 * np.median(cnt[cnt > 0])
    rows = [l.split('\t') for l in open(os.path.join(ROOT, 'data', 'sdss-dr7qso', 'dr7qso.tsv'), encoding='utf-8') if l[:1].isdigit()]
    dra = np.array([float(r[0]) for r in rows]); ddec = np.array([float(r[1]) for r in rows])
    dr7 = np.bincount(hp.ang2pix(CFG['nside'], dra, ddec, lonlat=True), minlength=npix) >= 1
    return desi, dr7


def cov(P, M):
    r = np.linalg.norm(P, axis=1); ra = np.degrees(np.arctan2(P[:, 1], P[:, 0])) % 360; dec = np.degrees(np.arcsin(P[:, 2] / r))
    return M[hp.ang2pix(CFG['nside'], ra, dec, lonlat=True)]


def sdss_density(X):
    r = np.linalg.norm(X, axis=1); edges = np.linspace(r.min(), r.max(), 41); h, _ = np.histogram(r, edges)
    om = CFG['dr7_area_deg2'] * (np.pi / 180) ** 2; shell = om / 3 * (edges[1:] ** 3 - edges[:-1] ** 3)
    return lambda rr: np.where((rr >= edges[0]) & (rr <= edges[-1]), np.interp(rr, 0.5 * (edges[1:] + edges[:-1]), h / shell), 0.0)


def to_xyz(ra, dec, z):
    return chm.xyz(ra, dec, np.clip(z, 0, 2.99))


def rand_rot(rng):
    q = rng.normal(size=4); q /= np.linalg.norm(q); a, b, c, d = q
    return np.array([[a*a+b*b-c*c-d*d, 2*(b*c-a*d), 2*(b*d+a*c)], [2*(b*c+a*d), a*a-b*b+c*c-d*d, 2*(c*d-a*b)], [2*(b*d-a*c), 2*(c*d+a*b), a*a-b*b-c*c+d*d]])


def setup(rng):
    G, Q, X = groups(); nS = sdss_density(X); tq = cKDTree(X)
    rra, rdec, rz, rw = read('ran'); mdesi, mdr7 = masks(rra, rdec)
    tr = cKDTree(to_xyz(rra, rdec, rz))
    npix = hp.nside2npix(CFG['nside']); pix = hp.ang2pix(CFG['nside'], rra, rdec, lonlat=True)
    wpix = np.bincount(pix, weights=rw, minlength=npix); comp = wpix / np.median(wpix[mdesi])
    rr = np.linalg.norm(tr.data, axis=1); edges = np.linspace(rr.min(), rr.max(), 121); h, _ = np.histogram(rr, edges, weights=rw)
    om = comp.sum() * hp.nside2pixarea(CFG['nside']); nr = h / (om / 3 * (edges[1:] ** 3 - edges[:-1] ** 3)); mid = 0.5 * (edges[1:] + edges[:-1])
    def E_ran(P, V):
        r = np.linalg.norm(P, axis=1); ra = np.degrees(np.arctan2(P[:, 1], P[:, 0])) % 360; dec = np.degrees(np.arcsin(P[:, 2] / r))
        return V * float(np.mean(np.interp(r, mid, nr, left=0, right=0) * comp[hp.ang2pix(CFG['nside'], ra, dec, lonlat=True)]))
    for g in G:
        P = mc_points(g, rng, CFG['nmc']); g['P'] = P
        g['cov_desi'] = float(cov(P, mdesi).mean()); cd = cov(P, mdr7); g['cov_dr7'] = float(cd.mean())
        g['V'] = volume(g, rng)
        g['E_sdss'] = g['V'] * float(np.mean(nS(np.linalg.norm(P, axis=1)) * cd))
        cand = np.asarray(tq.query_ball_point(g['C'], g['R']), int)
        g['m_in'] = int(inside(X[cand], g['A'], g['c'], g['r']).sum())
        g['delta_sdss'] = g['m_in'] / g['E_sdss'] - 1
        g['Ran'] = count_in(tr, rw, g['A'], g['c'], g['r'], g['C'], g['R'])
        g['Ran_mc'] = E_ran(P, g['V'])
    return G, Q, X, (rra, rdec, rz, rw), tr, mdesi, E_ran


def used(g):
    return g['cov_desi'] >= CFG['cov_desi'] and g['cov_dr7'] >= CFG['cov_dr7']


def footprint():
    rng = np.random.default_rng(CFG['seed']); G, Q, X, (rra, rdec, rz, rw), tr, mdesi, E_ran = setup(rng)
    _, _, _, dw = read('dat'); alpha = float(dw.sum() / rw.sum())          # totals only: no DESI quasar is placed
    rows = [dict(n=g['n'], ra=g['ra'], dec=g['dec'], z=g['z'], r=g['r'], V=g['V'], cov_desi=g['cov_desi'], cov_dr7=g['cov_dr7'],
                 m_in=g['m_in'], E_sdss=g['E_sdss'], delta_sdss=g['delta_sdss'], E_desi_approx=alpha * g['Ran_mc'],
                 E_desi_count=alpha * g['Ran']) for g in G]
    U = [r for r in rows if r['cov_desi'] >= CFG['cov_desi'] and r['cov_dr7'] >= CFG['cov_dr7']]
    key = {k: [r for r in rows if r['n'] == n and abs(r['z'] - z) < 0.002][0] for k, n, z in KEY}
    out = dict(groups=len(rows), used=len(U), members_used=sum(r['n'] for r in U), key=key,
               stack_delta_sdss=float(sum(r['m_in'] for r in U) / sum(r['E_sdss'] for r in U) - 1),
               stack_E_desi=float(sum(r['E_desi_count'] for r in U)), poisson_sd_stack=float(1 / np.sqrt(sum(r['E_desi_count'] for r in U))),
               alpha_before_removal=alpha, desi_area_deg2=float(mdesi.sum() * hp.nside2pixarea(CFG['nside'], degrees=True)), rows=rows)
    json.dump(out, open(os.path.join(HERE, 'footprint.json'), 'w'), indent=1)
    print(json.dumps({k: v for k, v in out.items() if k != 'rows'}, indent=1))


def analyse(G, td, dw, alpha, tr, rw, mdesi, rng2, nplace, verbose=True):
    t0 = time.time(); rows = []
    for gi, g in enumerate(G):
        row = dict(n=g['n'], ra=g['ra'], dec=g['dec'], z=g['z'], V=g['V'], cov_desi=g['cov_desi'], cov_dr7=g['cov_dr7'], m_in=g['m_in'],
                   E_sdss=g['E_sdss'], delta_sdss=g['delta_sdss'], N=count_in(td, dw, g['A'], g['c'], g['r'], g['C'], g['R']),
                   E=alpha * g['Ran'], null_N=[], null_E=[])
        if used(g):
            tries = 0
            while len(row['null_N']) < nplace and tries < 30 * nplace:
                tries += 1; Rm = rand_rot(rng2)
                if cov(g['P'] @ Rm.T, mdesi).mean() < CFG['cov_desi']:
                    continue
                A2 = g['A'] @ Rm.T; C2 = Rm @ g['C']
                row['null_N'].append(count_in(td, dw, A2, g['c'], g['r'], C2, g['R']))
                row['null_E'].append(alpha * count_in(tr, rw, A2, g['c'], g['r'], C2, g['R']))
        rows.append(row)
        if verbose and gi % 10 == 0:
            print(gi, g['n'], round(g['cov_desi'], 2), len(row['null_N']), round(time.time() - t0), flush=True)
    U = [r for r in rows if r['cov_desi'] >= CFG['cov_desi'] and r['cov_dr7'] >= CFG['cov_dr7'] and len(r['null_N']) == nplace]
    LC = {(o['n'], round(o['z'], 3)): o for o in json.load(open(os.path.join(HERE, 'lcdm_expect.json')))['rows']}

    def stack(sel):
        N = sum(r['N'] for r in sel); E = sum(r['E'] for r in sel)
        Es = sum(r['E_sdss'] for r in sel); D_lc = sum(LC[(r['n'], round(r['z'], 3))]['expected_delta_desi'] * r['E_sdss'] for r in sel) / Es
        nd = np.sum([r['null_N'] for r in sel], 0) / np.sum([r['null_E'] for r in sel], 0) - 1
        dS = sum(r['m_in'] for r in sel) / Es - 1
        D = N / E - 1; mu, sd = float(nd.mean()), float(nd.std(ddof=1))
        S = dict(groups=len(sel), N=N, E=E, Delta=D, null_mean=mu, null_sd=sd, t=(D - mu) / sd, delta_sdss=dS,
                 rho=(D - mu) / dS, rho_upper95=(D - mu + 1.645 * sd) / dS, rho_lower95=(D - mu - 1.645 * sd) / dS,
                 Delta_LCDM=D_lc, rho_LCDM=D_lc / dS, t_beyond_2LCDM=(D - mu - 2 * D_lc) / sd)
        S['decision'] = ('real structures at the SDSS contrast' if S['t'] >= 3 and S['rho'] >= 0.5 else
                         'overdense beyond the standard model, weaker than SDSS shows' if S['t_beyond_2LCDM'] >= 3 else
                         'as the standard model expects: the SDSS contrast is mostly sampling noise' if S['rho_upper95'] < 0.3 else 'unresolved')
        return S
    key = {}
    for name, n, z in KEY:
        r = [r for r in rows if r['n'] == n and abs(r['z'] - z) < 0.002][0]
        key[name] = stack([r]) if r in U else dict(cov_desi=r['cov_desi'], cov_dr7=r['cov_dr7'], note='not used')
    return dict(stack=stack(U), key=key, reported=dict(large_ge30=stack([r for r in U if r['n'] >= 30]), small_20_29=stack([r for r in U if r['n'] < 30])),
                groups=[dict({k: v for k, v in r.items() if k not in ('null_N', 'null_E')},
                             **({'null_mean': float(np.mean(np.array(r['null_N']) / np.array(r['null_E']) - 1)),
                                 'null_sd': float(np.std(np.array(r['null_N']) / np.array(r['null_E']) - 1, ddof=1))} if len(r['null_N']) > 1 else {}))
                        for r in rows], seconds=round(time.time() - t0, 1))


def run():
    rng = np.random.default_rng(CFG['seed']); G, Q, X, (rra, rdec, rz, rw), tr, mdesi, E_ran = setup(rng)
    dra, ddec, dz, dw = read('dat')
    dist, _ = cKDTree(unitv(Q['ra'], Q['dec'])).query(unitv(dra, ddec))
    keep = dist > 2 * np.sin(np.radians(CFG['match_arcsec'] / 3600) / 2); n_removed = int((~keep).sum())
    dra, ddec, dz, dw = dra[keep], ddec[keep], dz[keep], dw[keep]
    alpha = dw.sum() / rw.sum(); td = cKDTree(to_xyz(dra, ddec, dz))
    res = analyse(G, td, dw, alpha, tr, rw, mdesi, np.random.default_rng(CFG['seed'] + 1), CFG['nplace'])
    out = dict(rule='Workbench section 240 (lqgdesi), frozen before any DESI quasar was counted in a group volume', config=CFG,
               desi_removed=n_removed, alpha=float(alpha), **res)
    json.dump(out, open(os.path.join(HERE, 'results.json'), 'w'), indent=1)
    print(json.dumps({k: v for k, v in out.items() if k != 'groups'}, indent=1))


def synthetic():
    """mock data drawn from the randoms (no DESI quasar read); injections of a fraction rho of each group's SDSS contrast"""
    rng = np.random.default_rng(CFG['seed']); G, Q, X, (rra, rdec, rz, rw), tr, mdesi, E_ran = setup(rng)
    _, _, _, dw_true = read('dat'); a0 = float(dw_true.sum() / rw.sum())          # totals only
    out = {}
    for rho_inj in (0.0, 0.1, 0.5):
        res_list = []
        for rep in range(3):
            g_rng = np.random.default_rng(1000 * rep + int(rho_inj * 100) + 7)
            sel = g_rng.uniform(size=len(rw)) < a0
            P = tr.data[sel]; w = rw[sel]
            add_P, add_w = [], []
            if rho_inj:
                for g in G:
                    if used(g):
                        k = g_rng.poisson(max(rho_inj * g['delta_sdss'] * a0 * g['Ran'] / w.mean(), 0))
                        if k:
                            Pg = mc_points(g, g_rng, k); add_P.append(Pg); add_w.append(np.full(k, w.mean()))
            if add_P:
                P = np.vstack([P] + add_P); w = np.concatenate([w] + add_w)
            td = cKDTree(P); alpha = w.sum() / rw.sum()
            res = analyse(G, td, w, alpha, tr, rw, mdesi, np.random.default_rng(rep + 99), 60, verbose=False)
            S = res['stack']; res_list.append({k: S[k] for k in ('Delta', 'null_mean', 'null_sd', 't', 'rho', 'rho_upper95', 'decision')})
            print(rho_inj, rep, json.dumps({k: (round(v, 4) if isinstance(v, float) else v) for k, v in res_list[-1].items()}), flush=True)
        out[str(rho_inj)] = res_list
    json.dump(out, open(os.path.join(HERE, 'synthetic.json'), 'w'), indent=1)


if __name__ == '__main__':
    {'footprint': footprint, 'run': run, 'synthetic': synthetic}[sys.argv[1]]()
