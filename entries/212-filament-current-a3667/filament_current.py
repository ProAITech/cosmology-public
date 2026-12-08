"""Workbench Entry 212: is there a current along the Abell 3667 - Abell 3651 filament?  The sign of rotation across its axis.

Peratt's plasma universe puts currents of 10^17-10^19 A along cosmic filaments.  A current along a filament winds the field
around it, so the Faraday rotation of background sources changes sign from one side of the filament's axis to the other.  A field
stretched along the filament, as structure-formation simulations predict, gives the same sign on both sides.  Stuardi et al.
(2026) measured the first X-ray-detected single intercluster filament with a dense POSSUM grid: a coherent median residual
rotation of +6.3 +- 1.3 rad/m^2 over the filament, and a marginal excess scatter.  They did not split the sight lines by side.

Geometry.  The axis is the great circle from A3667 (303.12708, -56.83194; z 0.0556) to A3651 (298.06875, -55.06167; z 0.0600)
(MCXC centres, the paper's Table 1).  A3651 lies farther, so the filament runs away from us from A3667 to A3651 (inclined about
60 deg to the sky plane, Dietl et al. 2024).  The window runs along the axis from A3667's R200 (0.4745 deg) to A3651's R200
(0.2907 deg before it) and 0.3 deg to either side, as the paper's 0.6 deg wide filament rectangle.  x is the offset across the
axis along q = r x p (r: line of sight away from us, p: on the sky from A3667 toward A3651); s the offset along it.
Template.  A current I along the filament (from A3667 toward A3651 for I > 0) in a uniform cylinder of radius a = 1 Mpc
(0.25 deg at z = 0.058) with n_e = 5e-5 cm^-3 (the paper's model, from Dietl et al. 2024) gives, observed,
  T(x) = -RM0 (2/pi) arccos(min(|x|/a, 1)) sign(x),  RM0 = 0.812 n_e (mu0 I / 2) / (1+z)^2 = 0.7385 rad/m^2 per 1e17 A
(the inclination cancels: the field's line-of-sight share and the path through the cylinder scale inversely).
Fit.  Huber regression (k = 1.345, scale from the MAD), RRM = c0 + A T(x) + c_s s, over sources in the window, with the two
foreground galaxies the paper removed (ESO 185-31 and 2MASX J19582676-5535048, z = 0.016) dropped within 30".  A is in 1e17 A.
Null.  The same window (same length and width) placed at random centres and position angles in the same POSSUM field: a placement
is used if every point of a 0.15 deg lattice inside it has a catalogue source within 0.2 deg (inside the footprint), it holds at
least 30 sources, it shares no source with the real window, and no source within R200 of either cluster is used (in any window).
Up to 400 placements from 20,000 draws (seed fixed).  mu: the mean of A over them; sd: 1.3 times their standard deviation
(synthetic skies at the real positions showed the placements understate the true scatter by up to 1.27 times).
Decision.  n (real window) < 30, or fewer than 50 placements: not tested.  t = (A - mu)/sd.  |t| >= 3: a current along the
filament is seen (its direction by the sign).  |t| < 2 and |A - mu| + 2 sd < 10 (1e18 A): no current of 1e18 A along this
filament.  Otherwise unresolved.
Reported, not deciding: the same with the catalogue's RM minus our own foreground (median RM of sources 0.75-1.5 deg away);
the symmetric part c0 against the placements' c0 (the paper's coherent excess, against many controls instead of one); A in each
half of the window along the axis; the empirical share of placements with |A - mu| at least the real one.

Data: data/possum-a3667/catalog.tsv (Stuardi et al. 2026, A&A 714, A336; VizieR J/A+A/714/A336/catalog via the CfA mirror,
      https://vizier.cfa.harvard.edu/viz-bin/asu-tsv?-source=J/A+A/714/A336/catalog ; size and sha256 in the README), fetched only
      after the rule was frozen; the synthetic mode reads data/possum-a3667/positions_only.tsv (Name, RA, Dec only).
Run from the repository root:
  .venv/bin/python -I entries/212-filament-current-a3667/filament_current.py synthetic
  .venv/bin/python -I entries/212-filament-current-a3667/filament_current.py run
"""
import json, os, sys, time
import numpy as np
from scipy.spatial import cKDTree
HERE = os.path.dirname(os.path.abspath(__file__)); ROOT = os.path.abspath(os.path.join(HERE, '..', '..'))
D2R = np.pi / 180
CFG = dict(seed=20261212, a_deg=0.25, half_width=0.3, ne=5e-5, z=0.058, r200_a3667=0.4745, r200_a3651=0.2907,
           c1=(303.12708, -56.83194), c2=(298.06875, -55.06167), fg=[(299.342459, -55.137174), (299.611511, -55.584694)],
           fg_arcsec=30.0, lattice=0.15, cover=0.2, min_n=30, min_place=50, n_place=400, n_draw=20000, huber_k=1.345,
           own_fg=(0.75, 1.5), bennett_scale=10.0, nsyn=200, coverage=1.3)   # coverage: worst ratio of true to placement scatter on synthetic skies (1.27)
MU0 = 4e-7 * np.pi
RM0 = 0.812 * CFG['ne'] * (MU0 * 1e17 / 2) * 1e10 * 3.2408e-17 / (1 + CFG['z']) ** 2     # rad/m^2 per 1e17 A


def unit(ra, dec):
    a, d = np.asarray(ra, float) * D2R, np.asarray(dec, float) * D2R
    return np.stack([np.cos(d) * np.cos(a), np.cos(d) * np.sin(a), np.sin(d)], -1)


def frame(c, pdir):
    """Tangent frame at unit vector c: p along pdir (projected), q = r x p with r = c (away from us)."""
    p = pdir - (pdir @ c) * c; p /= np.linalg.norm(p)
    q = np.cross(c, p)
    return p, q


def coords(v, c, p, q):
    """Gnomonic offsets (deg) of unit vectors v about c along p and q."""
    w = v @ c
    return np.degrees((v @ p) / w), np.degrees((v @ q) / w)


def template(x):
    return -RM0 * (2 / np.pi) * np.arccos(np.minimum(np.abs(x) / CFG['a_deg'], 1.0)) * np.sign(x)


def huber(X, y, k=None, it=50):
    k = CFG['huber_k'] if k is None else k
    beta = np.linalg.lstsq(X, y, rcond=None)[0]
    for _ in range(it):
        r = y - X @ beta
        s = 1.4826 * np.median(np.abs(r - np.median(r))) or 1.0
        u = np.abs(r) / (k * s)
        w = np.where(u <= 1, 1.0, 1.0 / u)
        Wx = X * w[:, None]
        nb = np.linalg.solve(X.T @ Wx, Wx.T @ y)
        if np.max(np.abs(nb - beta)) < 1e-8:
            beta = nb; break
        beta = nb
    r = y - X @ beta
    s = 1.4826 * np.median(np.abs(r - np.median(r)))
    cov = s ** 2 * np.linalg.inv(X.T @ X)
    return beta, np.sqrt(np.diag(cov)), s


def window_fit(y, s, x):
    X = np.c_[np.ones(len(y)), template(x), s]
    beta, se, sc = huber(X, y)
    return dict(c0=float(beta[0]), A=float(beta[1]), cs=float(beta[2]), A_formal=float(se[1]), c0_formal=float(se[0]),
                scale=float(sc), n=int(len(y)))


class Field:
    def __init__(self, ra, dec):
        self.v = unit(ra, dec); self.tree = cKDTree(self.v); self.ra, self.dec = np.asarray(ra), np.asarray(dec)
        c1, c2 = unit(*CFG['c1']), unit(*CFG['c2'])
        L = np.degrees(np.arccos(np.clip(c1 @ c2, -1, 1)))
        s_lo, s_hi = CFG['r200_a3667'], L - CFG['r200_a3651']
        self.L, self.half_len = L, (s_hi - s_lo) / 2
        # window centre: on the great circle at the middle of [s_lo, s_hi] from c1 toward c2
        axis = np.cross(c1, c2); axis /= np.linalg.norm(axis)
        mid = np.radians((s_lo + s_hi) / 2)
        t1 = np.cross(axis, c1)
        self.c0 = np.cos(mid) * c1 + np.sin(mid) * t1
        self.p0, self.q0 = frame(self.c0, c2 - c1)
        near = (np.degrees(np.arccos(np.clip(self.v @ c1, -1, 1))) < CFG['r200_a3667']) | \
               (np.degrees(np.arccos(np.clip(self.v @ c2, -1, 1))) < CFG['r200_a3651'])
        fgm = np.zeros(len(ra), bool)
        for g in CFG['fg']:
            fgm |= np.degrees(np.arccos(np.clip(self.v @ unit(*g), -1, 1))) * 3600 < CFG['fg_arcsec']
        self.usable = ~near & ~fgm
        self.n_near, self.n_fg = int(near.sum()), int(fgm.sum())
        s, x = coords(self.v, self.c0, self.p0, self.q0)
        self.real = self.usable & (np.abs(s) <= self.half_len) & (np.abs(x) <= CFG['half_width']) & (self.v @ self.c0 > 0)
        self.s_real, self.x_real = s, x

    def placements(self, rng):
        cen = self.v.mean(0); cen /= np.linalg.norm(cen)
        span = np.degrees(np.arccos(np.clip(self.v @ cen, -1, 1))).max()
        out, tries = [], 0
        ref = np.cross(cen, [0, 0, 1.0]); ref /= np.linalg.norm(ref)
        while len(out) < CFG['n_place'] and tries < CFG['n_draw']:
            tries += 1
            # random centre within the field's radius, random position angle
            rr = span * np.sqrt(rng.random()); ph = 2 * np.pi * rng.random()
            e1 = ref; e2 = np.cross(cen, e1)
            c = np.cos(np.radians(rr)) * cen + np.sin(np.radians(rr)) * (np.cos(ph) * e1 + np.sin(ph) * e2)
            psi = 2 * np.pi * rng.random()
            d1 = np.cross(c, [0, 0, 1.0]); d1 /= np.linalg.norm(d1); d2 = np.cross(c, d1)
            p, q = frame(c, np.cos(psi) * d1 + np.sin(psi) * d2)
            s, x = coords(self.v, c, p, q)
            inw = (np.abs(s) <= self.half_len) & (np.abs(x) <= CFG['half_width']) & (self.v @ c > 0)
            if (inw & self.real).any():
                continue
            sel = inw & self.usable
            if sel.sum() < CFG['min_n']:
                continue
            gs = np.arange(-self.half_len, self.half_len + 1e-9, CFG['lattice'])
            gx = np.arange(-CFG['half_width'], CFG['half_width'] + 1e-9, CFG['lattice'])
            S, X = np.meshgrid(gs, gx); S, X = np.radians(S.ravel()), np.radians(X.ravel())
            pts = c[None, :] + np.tan(S)[:, None] * p[None, :] + np.tan(X)[:, None] * q[None, :]
            pts /= np.linalg.norm(pts, axis=1)[:, None]
            dd, _ = self.tree.query(pts)
            if np.degrees(2 * np.arcsin(dd / 2)).max() > CFG['cover']:
                continue
            out.append((sel, s, x))
        return out, tries


def own_foreground(F, rm):
    lo, hi = CFG['own_fg']
    out = np.full(len(rm), np.nan)
    Lhi = F.tree.query_ball_point(F.v, 2 * np.sin(np.radians(hi) / 2))
    for i, L in enumerate(Lhi):
        L = np.array(L)
        if len(L) == 0:
            continue
        d = np.degrees(np.arccos(np.clip(F.v[L] @ F.v[i], -1, 1)))
        m = L[d >= lo]
        if len(m) >= 10:
            out[i] = np.median(rm[m])
    return rm - out


def analyse(F, y, places, label):
    ok = np.isfinite(y)
    R = F.real & ok
    real = window_fit(y[R], F.s_real[R], F.x_real[R])
    A, C = [], []
    for sel, s, x in places:
        m = sel & ok
        if m.sum() < CFG['min_n']:
            continue
        f = window_fit(y[m], s[m], x[m]); A.append(f['A']); C.append(f['c0'])
    A, C = np.array(A), np.array(C)
    mu, sd_raw = float(A.mean()), float(A.std(ddof=1))
    sd = CFG['coverage'] * sd_raw
    t = (real['A'] - mu) / sd
    out = dict(label=label, real=real, n_place=int(len(A)), null_mean=mu, null_sd=sd, null_sd_raw=sd_raw, t=float(t),
               p_two_sided=float((1 + (np.abs(A - mu) >= abs(real['A'] - mu)).sum()) / (1 + len(A))),
               bound95_1e17A=float(abs(real['A'] - mu) + 1.96 * sd),
               sym=dict(c0=real['c0'], null_mean=float(C.mean()), null_sd=float(C.std(ddof=1)),
                        t=float((real['c0'] - C.mean()) / C.std(ddof=1))))
    return out, A


def decide(o):
    if o['real']['n'] < CFG['min_n'] or o['n_place'] < CFG['min_place']:
        return 'not tested'
    t, d, sd = o['t'], abs(o['real']['A'] - o['null_mean']), o['null_sd']
    if abs(t) >= 3:
        return 'a current along the filament is seen (%s)' % ('from A3667 toward A3651' if t > 0 else 'from A3651 toward A3667')
    if abs(t) < 2 and d + 2 * sd < CFG['bennett_scale']:
        return 'no current of 1e18 A along this filament (excluded at 2 sd)'
    return 'unresolved'


def read_tsv(path, cols):
    rows = [l.rstrip('\n').split('\t') for l in open(path, encoding='utf-8') if l.strip() and not l.startswith('#')]
    head = [h.strip() for h in rows[0]]
    data = [r for r in rows[3:] if len(r) == len(head)]
    return {c: np.array([r[head.index(c)].strip() for r in data]) for c in cols}


def synthetic():
    P = read_tsv(os.path.join(ROOT, 'data', 'possum-a3667', 'positions_only.tsv'), ['RAJ2000', 'DEJ2000'])
    F = Field(P['RAJ2000'].astype(float), P['DEJ2000'].astype(float))
    rng = np.random.default_rng(CFG['seed'])
    places, tries = F.placements(rng)
    info = dict(n_sources=int(len(F.ra)), n_real_window=int(F.real.sum()), half_len_deg=F.half_len, axis_len_deg=F.L,
                n_near_clusters=F.n_near, n_foreground_galaxies=F.n_fg, n_place=len(places), draws=tries, RM0=RM0,
                real_left=int((F.real & (F.x_real < 0)).sum()), real_right=int((F.real & (F.x_real > 0)).sum()))
    print(json.dumps(info), flush=True)
    # synthetic skies: correlated residual (Fourier modes, 0.3-3 deg) + heavy-tailed scatter + optional current
    cen = F.v.mean(0); cen /= np.linalg.norm(cen)
    pp, qq = frame(cen, np.array([0, 0, 1.0]))
    gs, gx = coords(F.v, cen, pp, qq)
    res = {}
    for corr_amp in (3.0, 6.0):
        for inj in (0.0, 5.0, 10.0):
            A, T, D = [], [], []
            for k in range(CFG['nsyn']):
                y = np.zeros(len(F.ra))
                for _ in range(40):
                    lam = 0.3 * 10 ** rng.uniform(0, 1); th = rng.uniform(0, np.pi); ph = rng.uniform(0, 2 * np.pi)
                    y += np.cos(2 * np.pi * (gs * np.cos(th) + gx * np.sin(th)) / lam + ph)
                y = y / y.std() * corr_amp + 7.0 * rng.standard_t(4, len(y)) / np.sqrt(2)
                y += np.where(F.real, inj * template(F.x_real), 0.0)
                o, _ = analyse(F, y, places, 'syn')
                A.append(o['real']['A'] - o['null_mean']); T.append(o['null_sd']); D.append(decide(o))
            A, T = np.array(A), np.array(T)
            key = 'corr%g_inj%g' % (corr_amp, inj)
            res[key] = dict(A_mean=float(A.mean()), A_sd_across=float(A.std(ddof=1)), null_sd_median=float(np.median(T)),
                            coverage_ratio=float(A.std(ddof=1) / np.median(T)),
                            decisions={d: D.count(d) for d in sorted(set(D))})
            print(key, json.dumps(res[key]), flush=True)
    json.dump(dict(config=CFG, info=info, synthetic=res), open(os.path.join(HERE, 'synthetic.json'), 'w'), indent=1)


def run():
    t0 = time.time()
    C = read_tsv(os.path.join(ROOT, 'data', 'possum-a3667', 'catalog.tsv'), ['Name', 'RAJ2000', 'DEJ2000', 'RM', 'e_RM', 'RRM'])
    F = Field(C['RAJ2000'].astype(float), C['DEJ2000'].astype(float))
    rng = np.random.default_rng(CFG['seed'])
    places, tries = F.placements(rng)
    rrm = np.array([float(v) if v else np.nan for v in C['RRM']]); rm = C['RM'].astype(float)
    prim, Aprim = analyse(F, rrm, places, 'RRM (the paper\'s foreground)')
    out = dict(config=CFG, RM0_per_1e17A=RM0, n_sources=int(len(rm)), n_real_window=int(F.real.sum()),
               left=int((F.real & (F.x_real < 0)).sum()), right=int((F.real & (F.x_real > 0)).sum()),
               n_near_clusters=F.n_near, n_foreground_galaxies=F.n_fg, placements=len(places), draws=tries,
               primary=prim, decision=decide(prim))
    rep = {}
    rep['own_foreground'], _ = analyse(F, own_foreground(F, rm), places, 'RM minus own 0.75-1.5 deg foreground')
    for name, m in (('half_near_A3667', F.s_real < 0), ('half_near_A3651', F.s_real >= 0)):
        R = F.real & m & np.isfinite(rrm)
        rep[name] = window_fit(rrm[R], F.s_real[R], F.x_real[R])
    R = F.real & np.isfinite(rrm)
    rep['median_by_side'] = dict(left=float(np.median(rrm[R & (F.x_real < 0)])), right=float(np.median(rrm[R & (F.x_real > 0)])),
                                 all=float(np.median(rrm[R])))
    rep['null_A_quantiles'] = [float(q) for q in np.quantile(Aprim, [0.025, 0.16, 0.5, 0.84, 0.975])]
    rep['points'] = dict(x=F.x_real[R].round(4).tolist(), s=F.s_real[R].round(4).tolist(), rrm=rrm[R].round(3).tolist())
    out['reported'] = rep
    out['seconds'] = round(time.time() - t0)
    json.dump(out, open(os.path.join(HERE, 'results.json'), 'w'), indent=1)
    print(json.dumps({k: v for k, v in out.items() if k not in ('config', 'reported')}, default=float))
    print(json.dumps({k: v for k, v in rep.items() if k != 'points'}, default=float))


if __name__ == '__main__':
    (run if len(sys.argv) > 1 and sys.argv[1] == 'run' else synthetic)()
