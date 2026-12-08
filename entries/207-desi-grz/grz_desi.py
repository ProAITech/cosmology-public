"""Workbench Entry 207: how deep are cluster wells?  A gravitational-redshift stack from DESI DR1.

Light from galaxies in a cluster's outskirts climbs less far out of its gravity than light from the central galaxy, so it
arrives bluer: about 10 km/s for 1e14 Msun.  Only the depth of the gravitational potential does this (Entry 122).  A dark-matter
halo gives depth factor f = 1; plasma and stars alone give f = 0.157.  Entries 150 and 153 ran the stack on 2,779 SDSS groups:
selection by apparent brightness moves the centre by more than gravity, through the clusters' neighbours (their distance enters
any luminosity cut), and reading the centre at even velocity wings removes it; the result (+1.5 +- 3.4 to +10.3 +- 7.7 km/s)
could not tell f = 1 from 0.157.  Entry 153 named the decider: DESI, clusters above 1e14 Msun, about five times the clusters.

Data.  DESI DR1 BGS_BRIGHT clustering catalogues (NGC, SGC): RA, DEC, Z, flux_r_dered (r = 22.5 - 2.5 log10 flux; r < 19.5).
Clusters: Wen & Han (2024) with M500 >= 1e14 Msun and catalogue z 0.05-0.30; the catalogue position is the brightest cluster
galaxy (BCG).  The central is the BGS galaxy within 2" of it with |z - zCl| < 0.04; its DESI redshift is z_c.
Pairs.  Every other BGS galaxy within projected R < 4.5 Mpc (at z_c) and |v| < 4,000 km/s, v = c (z - z_c)/(1 + z_c).
M_c = r - DM(z_c), the satellite's luminosity at the central's distance.
Statistic (Entry 153's, with the window mean): in a subsample, the wing asymmetry A = (N+ - N-)/(N+ + N-) over 2,000 < |v| <
4,000 and the member mean m_V = (sum_{|v|<V} v - s 2V^3/3) / (n - 2Va), a and s the linear background from the wings; V = 1,500.
Eight subsamples, two halves of z_c x the four quarters of M_c within each half; weighted regression of m_V on A (weights 1/sd^2 from the
jackknife); the intercept c0 is the centre at even wings.  Errors: jackknife over 20 zones of central RA (quantiles).
Model (Entry 122's NFW, c = 5, Planck 2018; M200 from M500 by the same profile).  For each pair: gravitational shift g(R, M) and
line-of-sight dispersion sigma(R, M); members are weighted by the member fraction p of their ring (0-0.5, 0.5-1, 1-2, 2-3,
3-4.5 Mpc; p = 1 - 2Va/n from the counts) and the window's truncation T(V/sigma) of a Gaussian's mean.
G = sum p T g / sum p (dark matter); K = sum p T 2.5 sigma^2/c / sum p + 2.2 (M/2e14)^(2/3) (transverse Doppler, light cone,
central-galaxy terms; the same in both readings).  Depth factor f = (c0 - K) / G, sd_f = sd_c0 / |G|.
Decision: fewer than 3,000 clusters: not tested.  (f - 0.157)/sd_f >= 3 and (1 - f)/sd_f < 3: plasma and stars alone excluded,
dark-matter depth allowed.  (1 - f)/sd_f >= 3 and (f - 0.157)/sd_f < 3: dark-matter depth excluded.  Both >= 3: neither.
Otherwise: not decided.
Reported: V = 1,000 and 500; the plain stack (all pairs, no regression); clusters above and below the median mass; NGC and SGC.

Data files: data/desi-dr1-bgs/BGS_BRIGHT_{NGC,SGC}_clustering.dat.fits (DESI DR1, Iron, LSS v1.5,
  https://data.desi.lbl.gov/public/dr1/survey/catalogs/dr1/LSS/iron/LSScats/v1.5/; sizes and checksums in the README);
  data/wen-han-2024/table2_dec_lt50.tsv and table2_dec_ge50.tsv (VizieR J/ApJS/272/39/table2; README).
Run from the repository root:
  .venv/bin/python -I entries/207-desi-grz/grz_desi.py count       # clusters, centrals and pair counts; no velocity statistic
  .venv/bin/python -I entries/207-desi-grz/grz_desi.py synthetic   # mock velocities at the real pairs
  .venv/bin/python -I entries/207-desi-grz/grz_desi.py run
"""
import json, math, os, sys, time
import numpy as np
from scipy.spatial import cKDTree
from scipy.stats import norm
HERE = os.path.dirname(os.path.abspath(__file__)); ROOT = os.path.abspath(os.path.join(HERE, '..', '..'))
sys.path.insert(0, os.path.join(ROOT, 'code'))
C = 299792.458; H0 = 67.4; OM = 0.315; G_N = 4.30091e-9; FB = 0.157
CFG = dict(seed=20261207, m500_min=1.0, z_lo=0.05, z_hi=0.30, match_arcsec=2.0, dz_match=0.04, Rmax=4.5, vmax=4000.0,
           wing=(2000.0, 4000.0), V=1500.0, V_rep=(1000.0, 500.0), rings=[0, 0.5, 1, 2, 3, 4.5], njk=20, min_clusters=3000,
           conc=5.0, r_lim=19.5, nsyn=6)
BGS = [os.path.join(ROOT, 'data', 'desi-dr1-bgs', 'BGS_BRIGHT_%s_clustering.dat.fits' % k) for k in ('NGC', 'SGC')]
WH = [os.path.join(ROOT, 'data', 'wen-han-2024', f) for f in ('table2_dec_lt50.tsv', 'table2_dec_ge50.tsv')]


# ------------------------------------------------------------------ cosmology
_zg = np.linspace(0, 0.6, 6001)
_dc = np.concatenate([[0], np.cumsum(np.diff(_zg) * 0.5 * (1 / np.sqrt(OM * (1 + _zg[1:]) ** 3 + 1 - OM) + 1 / np.sqrt(OM * (1 + _zg[:-1]) ** 3 + 1 - OM)))]) * C / H0


def DA(z):
    return np.interp(z, _zg, _dc) / (1 + z)


def DM_mod(z):
    return 5 * np.log10(np.interp(z, _zg, _dc) * (1 + z) * 1e6 / 10)


def unit(ra, dec):
    r, d = np.radians(ra), np.radians(dec)
    return np.c_[np.cos(d) * np.cos(r), np.cos(d) * np.sin(r), np.sin(d)]


# ------------------------------------------------------------------ data
def load_bgs():
    from astropy.io import fits
    out = {k: [] for k in ('ra', 'dec', 'z', 'r', 'cap')}
    for cap, p in enumerate(BGS):
        with fits.open(p, memmap=True) as h:
            d = h[1].data
            f = np.asarray(d['flux_r_dered'], float)
            ok = f > 0
            out['ra'].append(np.asarray(d['RA'], float)[ok]); out['dec'].append(np.asarray(d['DEC'], float)[ok])
            out['z'].append(np.asarray(d['Z'], float)[ok]); out['r'].append(22.5 - 2.5 * np.log10(f[ok]))
            out['cap'].append(np.full(int(ok.sum()), cap))
    return {k: np.concatenate(v) for k, v in out.items()}


def load_clusters():
    cols = ('RAJ2000', 'DEJ2000', 'zCl', 'M500')
    A = []
    for p in WH:
        with open(p, encoding='utf-8') as f:
            lines = [l.rstrip('\n') for l in f if l.strip() and not l.startswith('#')]
        H = [h.strip() for h in lines[0].split('\t')]; ix = [H.index(k) for k in cols]
        for l in lines[3:]:
            v = l.split('\t')
            try:
                A.append([float(v[i]) for i in ix])
            except ValueError:
                pass
    A = np.array(A)
    ok = (A[:, 3] >= CFG['m500_min']) & (A[:, 2] >= CFG['z_lo']) & (A[:, 2] <= CFG['z_hi'])
    return dict(ra=A[ok, 0], dec=A[ok, 1], zcl=A[ok, 2], m500=A[ok, 3] * 1e14), dict(rows=int(len(A)), selected=int(ok.sum()))


def build_pairs(B, Cl):
    tree = cKDTree(unit(B['ra'], B['dec']))
    d, j = tree.query(unit(Cl['ra'], Cl['dec']), distance_upper_bound=2 * math.sin(math.radians(CFG['match_arcsec'] / 3600) / 2))
    hit = np.isfinite(d)
    jj = np.where(hit, j, 0)
    good = hit & (np.abs(B['z'][jj] - Cl['zcl']) < CFG['dz_match'])
    cen = np.nonzero(good)[0]; cj = j[cen]
    zc = B['z'][cj]
    keep = (zc >= CFG['z_lo']) & (zc <= CFG['z_hi'])
    cen, cj, zc = cen[keep], cj[keep], zc[keep]
    da = DA(zc)
    th = CFG['Rmax'] / da                                       # radians
    lists = tree.query_ball_point(unit(B['ra'][cj], B['dec'][cj]), 2 * np.sin(th / 2))
    P = {k: [] for k in ('c', 'R', 'v', 'r')}
    vc = unit(B['ra'][cj], B['dec'][cj])
    for k, L in enumerate(lists):
        L = np.asarray([m for m in L if m != cj[k]], int)
        if not len(L):
            continue
        v = C * (B['z'][L] - zc[k]) / (1 + zc[k])
        m = np.abs(v) < CFG['vmax']
        L, v = L[m], v[m]
        if not len(L):
            continue
        sep = 2 * np.arcsin(np.clip(np.linalg.norm(tree.data[L] - vc[k], axis=1) / 2, 0, 1))
        R = sep * da[k]
        m = R < CFG['Rmax']
        P['c'].append(np.full(int(m.sum()), k)); P['R'].append(R[m]); P['v'].append(v[m]); P['r'].append(B['r'][L[m]])
    P = {k: np.concatenate(v) for k, v in P.items()}
    cl = dict(idx=cen, ra=B['ra'][cj], dec=B['dec'][cj], z=zc, m500=Cl['m500'][cen], cap=B['cap'][cj])
    P['Mc'] = P['r'] - DM_mod(cl['z'][P['c']])
    return P, cl


# ------------------------------------------------------------------ statistics
def wing_counts(v):
    a, b = CFG['wing']
    av = np.abs(v)
    w = (av > a) & (av < b)
    return int((w & (v > 0)).sum()), int((w & (v < 0)).sum())


def asym(v):
    Np, Nm = wing_counts(v)
    return (Np - Nm) / max(Np + Nm, 1)


def win_mean(v, V):
    Np, Nm = wing_counts(v)
    a = (Np + Nm) / (2 * (CFG['wing'][1] - CFG['wing'][0])); s = (Np - Nm) / (CFG['wing'][1] ** 2 - CFG['wing'][0] ** 2)
    inn = np.abs(v) < V
    n = inn.sum()
    return float((v[inn].sum() - s * 2 * V ** 3 / 3) / (n - 2 * V * a))


def subsamples(P, cl):
    """Eight subsamples: two halves of z_c, and within each the four quarters of M_c (so that none is empty)."""
    zc = cl['z'][P['c']]
    zh = (zc >= float(np.median(cl['z']))).astype(int)
    lq = np.zeros(len(zc), int)
    for h in (0, 1):
        m = zh == h
        lq[m] = np.searchsorted(np.quantile(P['Mc'][m], [0.25, 0.5, 0.75]), P['Mc'][m])
    return lq * 2 + zh


def zones(cl):
    e = np.quantile(cl['ra'], np.linspace(0, 1, CFG['njk'] + 1)); e[-1] += 1
    return np.clip(np.searchsorted(e, cl['ra'], side='right') - 1, 0, CFG['njk'] - 1)


def wls(x, y, w):
    S, Sx, Sy, Sxx, Sxy = w.sum(), (w * x).sum(), (w * y).sum(), (w * x * x).sum(), (w * x * y).sum()
    D = S * Sxx - Sx * Sx
    return (Sxx * Sy - Sx * Sxy) / D, (S * Sxy - Sx * Sy) / D


def even_wing(P, cl, v, V, sub=None, zone=None):
    """Intercept of m_V on A over the eight subsamples, its jackknife error, and the plain stack."""
    sub = subsamples(P, cl) if sub is None else sub
    zone = zones(cl)[P['c']] if zone is None else zone
    def fit(mask):
        A = np.array([asym(v[mask & (sub == s)]) for s in range(8)])
        M = np.array([win_mean(v[mask & (sub == s)], V) for s in range(8)])
        return A, M
    A, M = fit(np.ones(len(v), bool))
    jA, jM, jP = [], [], []
    for k in range(CFG['njk']):
        m = zone != k
        a, mm = fit(m); jA.append(a); jM.append(mm); jP.append(win_mean(v[m], V))
    jA, jM = np.array(jA), np.array(jM)
    n = CFG['njk']; jsd = lambda x: np.sqrt((n - 1) / n * np.sum((x - x.mean(0)) ** 2, axis=0))
    w = 1 / jsd(jM) ** 2
    c0, sl = wls(A, M, w)
    jc = np.array([wls(jA[k], jM[k], w) for k in range(n)])
    plain = win_mean(v, V)
    return dict(c0=float(c0), sd_c0=float(jsd(jc[:, 0])), slope=float(sl), sd_slope=float(jsd(jc[:, 1])), A=A.tolist(), m=M.tolist(),
                sd_m=jsd(jM).tolist(), chi2=float(np.sum(w * (M - c0 - sl * A) ** 2)), plain=float(plain), sd_plain=float(jsd(np.array(jP))))


# ------------------------------------------------------------------ model
def nfw_table():
    """g(R) and sigma^2(R) on a grid of M200 at z = 0.15 (Entry 122's functions, rho_c at that z)."""
    import grz
    Ms = np.geomspace(5e13, 3e15, 14); Rg = np.linspace(0.05, CFG['Rmax'], 46)
    g, s2 = np.zeros((len(Ms), len(Rg))), np.zeros((len(Ms), len(Rg)))
    for i, M in enumerate(Ms):
        Hh = grz.nfw(M, c=CFG['conc'], rmax=6.0)
        for j, R in enumerate(Rg):
            pb, s = grz.project(Hh, R); g[i, j] = -(pb - Hh['Phi0']) / C; s2[i, j] = s
    return Ms, Rg, g, s2


def m200_from_m500(m500, c=None):
    """NFW with concentration c (of M200): M200/M500 from the mean-density condition."""
    c = CFG['conc'] if c is None else c
    mu = lambda x: np.log(1 + x) - x / (1 + x)
    # x500 = r500/rs solves mu(x)/x^3 = (500/200) mu(c)/c^3
    target = 2.5 * mu(c) / c ** 3
    lo, hi = 0.1, c
    for _ in range(60):
        mid = 0.5 * (lo + hi)
        if mu(mid) / mid ** 3 > target: lo = mid
        else: hi = mid
    return m500 * mu(c) / mu(0.5 * (lo + hi))


def predict(P, cl, V, v_for_p=None, table=None):
    Ms, Rg, g, s2 = table
    M200 = m200_from_m500(cl['m500'])[P['c']]
    lm = np.log(M200); i = np.clip(np.searchsorted(np.log(Ms), lm) - 1, 0, len(Ms) - 2)
    t = (lm - np.log(Ms[i])) / (np.log(Ms[i + 1]) - np.log(Ms[i]))
    gi = lambda tab: (1 - t) * np.array([np.interp(R, Rg, tab[k]) for k, R in zip(i, P['R'])]) + \
        t * np.array([np.interp(R, Rg, tab[k + 1]) for k, R in zip(i, P['R'])])
    gR, sR = gi(g), np.sqrt(gi(s2))
    T = 1 - (2 * V / sR) * norm.pdf(V / sR) / (2 * norm.cdf(V / sR) - 1)
    v = P['v'] if v_for_p is None else v_for_p
    p = np.zeros(len(v))
    for lo, hi in zip(CFG['rings'][:-1], CFG['rings'][1:]):
        m = (P['R'] >= lo) & (P['R'] < hi)
        Np, Nm = wing_counts(v[m]); a = (Np + Nm) / (2 * (CFG['wing'][1] - CFG['wing'][0]))
        n = (np.abs(v[m]) < V).sum()
        p[m] = max(1 - 2 * V * a / max(n, 1), 0.0)
    inn = np.abs(v) < V
    w = p * inn
    G = float(np.sum(w * T * gR) / w.sum())
    K = float(np.sum(w * T * 2.5 * sR ** 2 / C) / w.sum() + np.sum(w * 2.2 * (M200 / 2e14) ** (2 / 3)) / w.sum())
    return dict(G=G, K=K, member_fraction_by_ring=[float(p[(P['R'] >= lo) & (P['R'] < hi)].mean()) if ((P['R'] >= lo) & (P['R'] < hi)).any() else None
                                                for lo, hi in zip(CFG['rings'][:-1], CFG['rings'][1:])],
                gR=gR, sR=sR, T=T, M200=M200)


def depth(E, Pr):
    f = (E['c0'] - Pr['K']) / Pr['G']; sd = E['sd_c0'] / abs(Pr['G'])
    return dict(f=float(f), sd_f=float(sd), z_plasma=float((f - FB) / sd), z_dm=float((1 - f) / sd))


def decide(D, ncl):
    if ncl < CFG['min_clusters']:
        return 'not tested'
    zp, zd = D['z_plasma'], D['z_dm']
    if zp >= 3 and zd < 3:
        return 'plasma and stars alone excluded; dark-matter depth allowed'
    if zd >= 3 and zp < 3:
        return 'dark-matter depth excluded'
    if zd >= 3 and zp >= 3:
        return 'neither: the well is deeper or shallower than both'
    return 'not decided'


# ------------------------------------------------------------------ synthetic velocities
def mock_v(P, cl, Pr, f_true, rng, lop=0.25):
    """Members: f_true g + kinematic terms + N(0, sigma); neighbours: a broad component (sd 1,500 km/s) whose front/back balance
    depends on the luminosity quarter (lopsidedness from -lop to +lop, faint quarters toward the back, as Entry 153 found);
    background: uniform.  Shares by ring from the real member fractions."""
    n = len(P['R'])
    sub = subsamples(P, cl); lq = sub // 2
    pm = np.zeros(n)
    for (lo, hi), fr in zip(zip(CFG['rings'][:-1], CFG['rings'][1:]), Pr['member_fraction_by_ring']):
        m = (P['R'] >= lo) & (P['R'] < hi); pm[m] = fr or 0.0
    u = rng.random(n)
    mem = u < pm * 0.8
    neigh = (~mem) & (u < pm * 0.8 + (1 - pm * 0.8) * 0.5)
    v = rng.uniform(-CFG['vmax'], CFG['vmax'], n)
    shift = f_true * Pr['gR'] + 2.5 * Pr['sR'] ** 2 / C + 2.2 * (Pr['M200'] / 2e14) ** (2 / 3)
    v[mem] = shift[mem] + Pr['sR'][mem] * rng.standard_normal(mem.sum())
    side = np.where(rng.random(n) < 0.5 + np.array([-lop, -lop / 3, lop / 3, lop])[lq] / 2, 1.0, -1.0)
    v[neigh] = side[neigh] * np.abs(1500 * rng.standard_normal(neigh.sum()))
    out = np.abs(v) >= CFG['vmax']
    v[out] = rng.uniform(-CFG['vmax'], CFG['vmax'], out.sum())
    return v


def main(mode):
    t0 = time.time()
    rng = np.random.default_rng(CFG['seed'])
    B = load_bgs(); Cl, info = load_clusters()
    P, cl = build_pairs(B, Cl)
    out = dict(config=CFG, bgs=int(len(B['z'])), clusters=info, centrals=int(len(cl['z'])), pairs=int(len(P['R'])),
               centrals_by_cap=[int((cl['cap'] == k).sum()) for k in (0, 1)], m500_median=float(np.median(cl['m500'])),
               z_median=float(np.median(cl['z'])), pairs_within_1Mpc=int((P['R'] < 1).sum()))
    print(json.dumps({k: v for k, v in out.items() if k != 'config'}), flush=True)
    if mode == 'count':
        json.dump(out, open(os.path.join(HERE, 'count.json'), 'w'), indent=1, default=float); return
    table = nfw_table()
    if mode == 'synthetic':
        # member fractions from a first mock, so that no real velocity is used
        Pr0 = predict(P, cl, CFG['V'], v_for_p=rng.uniform(-CFG['vmax'], CFG['vmax'], len(P['R'])), table=table)
        Pr0['member_fraction_by_ring'] = [0.6, 0.45, 0.25, 0.12, 0.06]
        res = {}
        for f_true in (1.0, FB):
            rows = []
            for k in range(CFG['nsyn']):
                v = mock_v(P, cl, Pr0, f_true, rng)
                E = even_wing(P, cl, v, CFG['V']); Pr = predict(P, cl, CFG['V'], v_for_p=v, table=table); D = depth(E, Pr)
                plain_f = (E['plain'] - Pr['K']) / Pr['G']
                rows.append(dict(f=D['f'], sd_f=D['sd_f'], z_plasma=D['z_plasma'], z_dm=D['z_dm'], plain_f=plain_f, slope=E['slope'],
                                 decision=decide(D, len(cl['z']))))
                print(f_true, {kk: (round(vv, 3) if isinstance(vv, float) else vv) for kk, vv in rows[-1].items()}, flush=True)
            res['f=%.3f' % f_true] = rows
        out['synthetic'] = res; out['G_K'] = [Pr['G'], Pr['K']]
        json.dump(out, open(os.path.join(HERE, 'synthetic.json'), 'w'), indent=1, default=float)
    else:
        E = even_wing(P, cl, P['v'], CFG['V']); Pr = predict(P, cl, CFG['V'], table=table); D = depth(E, Pr)
        out['primary'] = dict(even_wing=E, G=Pr['G'], K=Pr['K'], member_fraction_by_ring=Pr['member_fraction_by_ring'], depth=D)
        out['decision'] = decide(D, len(cl['z']))
        rep = {}
        for V in CFG['V_rep']:
            Ev = even_wing(P, cl, P['v'], V); Pv = predict(P, cl, V, table=table)
            rep['V%d' % V] = dict(even_wing=Ev, G=Pv['G'], K=Pv['K'], depth=depth(Ev, Pv))
        rep['plain_stack_f'] = float((E['plain'] - Pr['K']) / Pr['G']); rep['plain_stack_sd_f'] = float(E['sd_plain'] / abs(Pr['G']))
        mmed = np.median(cl['m500'])
        for name, sel in (('mass_high', cl['m500'] >= mmed), ('mass_low', cl['m500'] < mmed), ('NGC', cl['cap'] == 0), ('SGC', cl['cap'] == 1)):
            keep = np.nonzero(sel)[0]; remap = -np.ones(len(cl['z']), int); remap[keep] = np.arange(len(keep))
            m = sel[P['c']]
            Ps = {k: v[m] for k, v in P.items()}; Ps['c'] = remap[Ps['c']]
            cls = {k: v[keep] for k, v in cl.items()}
            Es = even_wing(Ps, cls, Ps['v'], CFG['V']); Ps_pr = predict(Ps, cls, CFG['V'], table=table)
            rep[name] = dict(clusters=int(len(keep)), pairs=int(m.sum()), even_wing=Es, G=Ps_pr['G'], K=Ps_pr['K'], depth=depth(Es, Ps_pr))
        out['reported'] = rep
        json.dump(out, open(os.path.join(HERE, 'results.json'), 'w'), indent=1, default=float)
    out['seconds'] = round(time.time() - t0)
    print('seconds', out['seconds'])


if __name__ == '__main__':
    main(sys.argv[1] if len(sys.argv) > 1 else 'count')
