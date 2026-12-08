"""Workbench Entry 197: does one current thread the Galactic centre through the Fermi bubbles?

Entry 123 found that a Bennett pinch holding the bubbles' plasma (n_e ~ 1e-3 cm^-3, 4-5 MK) needs about 2.6e17 A along the
Galaxy's axis, and named the deciding observation: rotation measures across the bubbles whose sign flips east to west of the
axis and stays the same north and south.  A current along the axis wraps an azimuthal field around it with the same sense
above and below the plane, so its rotation is odd in Galactic longitude and even in latitude.  An outflow that winds the
Galaxy's own (dipolar) field gives a sense that flips across the plane, odd in both, and so does the Galaxy's halo field.

Method.  SPICE-RACS DR2 sources (Entry 171's cache, merged per source as Entry 174) in |l| <= 60 deg, 15 <= |b| <= 60 deg.
Cells of 3 x 3 deg in (|l|, |b|); in each cell the median RM of each of the four quadrants (sign l, sign b), at least 3
sources each.  E = [m(+,+) - m(-,+) + m(+,-) - m(-,-)] / 4 is the part odd in l and even in b; O, odd in both, is reported.
E is fitted by weighted least squares with a pinch template T (the rotation a current of 1e17 A makes, below) and four smooth
terms that vanish on the axis (sin|l|/sin|b|, sin|l|, sin 2|l|/sin|b|, sin 2|l|): the local disc field and the halo's even
part.  The current is I = A x 1e17 A.  Its error is a jackknife over 12 blocks of 15 x 15 deg (5 x 5 cells).

Template.  Galactic centre at the origin, Sun at x = -8.2 kpc.  A uniform current I along +z in a column of radius a = 3 kpc
and |z| < 10 kpc, returning on the column's wall (so the field is confined: B = mu0 I rho / (2 pi a^2) inside, zero outside),
filled with n_e = 1e-3 cm^-3.  RM = 0.812 int n_e B_par dl (rad/m^2; cm^-3, uG, pc), B_par toward the observer.  Reported: a = 2
and 4 kpc; the open variant whose field falls as 1/rho outside the column, with the Miller-Bregman halo n_e = 1.35e-2 r^-1.5
(kpc) capped at 3e-3.

Data: data/spice-racs-dr2/spice-racs.dr2.fits.gz (Thomson et al. 2026), through Entry 171's row cache
      entries/171-spice-faraday-redshift/work/spice_rm.npz (see entries/174-quaia-replication/quaia_growth.py).
Run from the repository root:
  .venv/bin/python -I entries/197-bubble-current/bubble_current.py template    # templates only; no RM read
  .venv/bin/python -I entries/197-bubble-current/bubble_current.py synthetic   # synthetic RMs at the real positions
  .venv/bin/python -I entries/197-bubble-current/bubble_current.py run         # the frozen test
"""
import json, os, sys, time
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); ROOT = os.path.abspath(os.path.join(HERE, '..', '..'))
sys.path.insert(0, os.path.join(ROOT, 'entries', '174-quaia-replication'))
import quaia_growth as q                                # noqa: E402

CFG = dict(R0=8.2, a=3.0, H=10.0, ne_col=1e-3, lmax=60.0, bmin=15.0, bmax=60.0, cell=3.0, min_per_quad=3, block=5,
           I_unit=1e17, I_bennett=2.6e17, seed=20261197, nsyn=20,
           null_centres=[75.0 + 7.5 * k for k in range(29)], min_cells=60, min_inner=30,
           mask=[(280.47, -32.75, 8.0), (302.80, -44.30, 4.0)])     # LMC and SMC (l, b, radius deg)
MU0_OVER_2PI = 2e-7                                     # T m / A
KPC = 3.0857e19                                         # m


def bfield_uG(P, I, a, H, open_field=False):
    """Azimuthal field (uG, as a 3-vector) of current I (A) along +z in a column of radius a (kpc), |z| < H."""
    x, y, z = P[..., 0], P[..., 1], P[..., 2]
    rho = np.hypot(x, y)
    inside = rho < a
    Bmag = np.where(inside, MU0_OVER_2PI * I * rho / (a * a * KPC), (MU0_OVER_2PI * I / np.maximum(rho, 1e-6) / KPC) if open_field else 0.0)
    Bmag = np.where(np.abs(z) < H, Bmag, 0.0) * 1e10        # tesla -> microgauss
    rs = np.maximum(rho, 1e-9)
    return np.stack([-y / rs * Bmag, x / rs * Bmag, 0 * Bmag], axis=-1)   # phi-hat = z-hat x rho-hat


def ne_model(P, a, H, open_field=False):
    x, y, z = P[..., 0], P[..., 1], P[..., 2]
    rho = np.hypot(x, y); r = np.sqrt(x * x + y * y + z * z)
    col = (rho < a) & (np.abs(z) < H)
    if not open_field:
        return np.where(col, CFG['ne_col'], 0.0)
    halo = np.minimum(1.35e-2 / np.maximum(r, 0.1) ** 1.5, 3e-3)
    return np.where(col, CFG['ne_col'], halo)


def template(l, b, a=None, H=None, open_field=False, I=None, smax=40.0, ns=4000):
    """RM (rad/m^2) of the pinch at Galactic (l, b) in degrees (arrays)."""
    a = CFG['a'] if a is None else a; H = CFG['H'] if H is None else H; I = CFG['I_unit'] if I is None else I
    l = np.radians(np.atleast_1d(l)); b = np.radians(np.atleast_1d(b))
    n = np.stack([np.cos(b) * np.cos(l), np.cos(b) * np.sin(l), np.sin(b)], axis=-1)
    s = (np.arange(ns) + 0.5) * smax / ns                     # kpc
    sun = np.array([-CFG['R0'], 0.0, 0.0])
    out = np.empty(len(l))
    for k in range(len(l)):
        P = sun + s[:, None] * n[k]
        B = bfield_uG(P, I, a, H, open_field)
        Bpar = -(B @ n[k])                                    # toward the observer
        out[k] = 0.812 * np.sum(ne_model(P, a, H, open_field) * Bpar) * (smax / ns) * 1000.0
    return out


def grid():
    c = CFG['cell']
    lc = np.arange(0, CFG['lmax'], c) + c / 2
    bc = np.arange(CFG['bmin'], CFG['bmax'], c) + c / 2
    L, B = np.meshgrid(lc, bc, indexing='ij')
    return L.ravel(), B.ravel()


def basis(L, B):
    sl, sb = np.sin(np.radians(L)), np.sin(np.radians(B))
    s2 = np.sin(np.radians(2 * L))
    return np.vstack([sl / sb, sl, s2 / sb, s2]).T


def cell_components(l, b, rm):
    """E (odd l, even b) and O (odd l, odd b) per cell, with a bootstrap-free error from the quadrant MADs."""
    c = CFG['cell']
    al, ab = np.abs(l), np.abs(b)
    sel = (al < CFG['lmax']) & (ab >= CFG['bmin']) & (ab < CFG['bmax'])
    il = (al[sel] // c).astype(int); ib = ((ab[sel] - CFG['bmin']) // c).astype(int)
    quad = (l[sel] >= 0).astype(int) * 2 + (b[sel] >= 0).astype(int)   # 0: (-,-) 1: (-,+) 2: (+,-) 3: (+,+)
    nl, nb = int(CFG['lmax'] // c), int((CFG['bmax'] - CFG['bmin']) // c)
    key = (il * nb + ib) * 4 + quad
    order = np.argsort(key); ks = key[order]; v = rm[sel][order]
    bounds = np.searchsorted(ks, np.arange(nl * nb * 4 + 1))
    med = np.full(nl * nb * 4, np.nan); err = np.full(nl * nb * 4, np.nan); cnt = np.diff(bounds)
    for k in np.nonzero(cnt >= CFG['min_per_quad'])[0]:
        x = v[bounds[k]:bounds[k + 1]]
        med[k] = np.median(x)
        err[k] = 1.2533 * 1.4826 * np.median(np.abs(x - med[k])) / np.sqrt(len(x))
    med = med.reshape(-1, 4); err = err.reshape(-1, 4)
    E = (med[:, 3] - med[:, 1] + med[:, 2] - med[:, 0]) / 4
    O = (med[:, 3] - med[:, 1] - med[:, 2] + med[:, 0]) / 4
    sE = np.sqrt(np.sum(err ** 2, axis=1)) / 4
    return E, O, sE, cnt.reshape(-1, 4)


def fit(E, sE, T, L, B, blocks):
    ok = np.isfinite(E) & np.isfinite(sE) & (sE > 0)
    if ok.sum() < 10:
        return dict(n_inner=int((ok & (T > 0.5)).sum()), A=np.nan, sd=np.nan, t=np.nan, n_cells=int(ok.sum()), n_blocks=0,
                    nuisance=[], resid_rms=np.nan)
    X = np.c_[T, basis(L, B)]
    w = 1.0 / np.hypot(sE, 3.0)                     # floor: 3 rad/m^2 of cell-to-cell sky structure in E
    def solve(m):
        return np.linalg.lstsq(X[m] * w[m, None], E[m] * w[m], rcond=None)[0]
    beta = solve(ok)
    ub = np.unique(blocks[ok]); jk = []
    for g in ub:
        jk.append(solve(ok & (blocks != g))[0])
    jk = np.array(jk); n = len(jk)
    sd = float(np.sqrt((n - 1) / n * np.sum((jk - jk.mean()) ** 2)))
    resid = (E - X @ beta)[ok]
    return dict(n_inner=int((ok & (T > 0.5)).sum()), A=float(beta[0]), sd=sd, t=float(beta[0] / sd) if sd > 0 else np.nan, n_cells=int(ok.sum()), n_blocks=int(n),
                nuisance=[float(v) for v in beta[1:]], resid_rms=float(np.sqrt(np.mean(resid ** 2))))


def blocks_of(L, B):
    c, k = CFG['cell'], CFG['block']
    return (L // (c * k)).astype(int) * 10 + ((B - CFG['bmin']) // (c * k)).astype(int)


def decide(F):
    """Section 197's decision: t and the error from the false centres."""
    if F['n_cells'] < CFG['min_cells'] or F['n_inner'] < CFG['min_inner'] or F.get('null_n', 0) < 12:
        return 'not tested'
    ex, sd = F['A'] - F['null_mean'], F['null_sd']
    t = ex / sd
    if abs(t) >= 3:
        return 'a current threading the centre is seen (%s z)' % ('+' if ex > 0 else '-')
    if abs(t) < 2 and (abs(ex) + 2 * sd) * CFG['I_unit'] < CFG['I_bennett']:
        return 'no Bennett current: the 2.6e17 A a pinch needs is excluded at 2 sd'
    return 'unresolved'


def masked(l, b):
    """True for sources inside the Magellanic Cloud circles (l in 0-360)."""
    m = np.zeros(len(l), bool)
    for l0, b0, r in CFG['mask']:
        cosd = (np.sin(np.radians(b)) * np.sin(np.radians(b0))
                + np.cos(np.radians(b)) * np.cos(np.radians(b0)) * np.cos(np.radians(l - l0)))
        m |= cosd > np.cos(np.radians(r))
    return m


def measure(l360, b, rm, l0, T, L, B, blocks):
    """A about the centre l0 (deg): longitudes taken relative to l0, folded to (-180, 180]."""
    lr = (l360 - l0 + 180.0) % 360.0 - 180.0
    E, O, sE, cnt = cell_components(lr, b, rm)
    return fit(E, sE, T, L, B, blocks), (E, O, sE)


def with_null(l360, b, rm, T, L, B, blocks):
    F, comps = measure(l360, b, rm, 0.0, T, L, B, blocks)
    nulls = []
    for l0 in CFG['null_centres']:
        G, _ = measure(l360, b, rm, l0, T, L, B, blocks)
        if G['n_cells'] >= CFG['min_cells'] and G['n_inner'] >= CFG['min_inner']:
            nulls.append(G['A'])
    nulls = np.array(nulls)
    mu, sd = float(nulls.mean()), float(nulls.std(ddof=1))
    F = dict(F, null_n=int(len(nulls)), null_mean=mu, null_sd=sd, t_null=float((F['A'] - mu) / sd), null_values=[round(float(v), 3) for v in nulls])
    return F, comps


def sources():
    rows, src, _ = q.load_spice()
    return src


def main(mode):
    t0 = time.time()
    L, B = grid()
    blocks = blocks_of(L, B)
    T = template(L, B)
    out = dict(config=CFG, template=dict(max=float(np.max(np.abs(T))), mean_inner=float(np.mean(T[L < 21])),
                                         by_l=[round(float(np.mean(T[np.abs(L - lc) < 0.1])), 2) for lc in np.unique(L)],
                                         by_b=[round(float(np.mean(T[(np.abs(B - bc) < 0.1) & (L < 21)])), 2) for bc in np.unique(B)]))
    if mode == 'template':
        Xb = basis(L, B)
        cc = [float(np.corrcoef(T, Xb[:, k])[0, 1]) for k in range(4)]
        out['template']['corr_with_nuisance'] = cc
        X = np.c_[T, Xb]
        G = np.linalg.inv(X.T @ X)
        out['template']['variance_inflation_A'] = float(G[0, 0] * (T @ T))
        for lab, kw in (('a2', dict(a=2.0)), ('a4', dict(a=4.0)), ('open', dict(open_field=True))):
            Tv = template(L, B, **kw)
            out['template'][lab] = dict(max=float(np.max(np.abs(Tv))), mean_inner=float(np.mean(Tv[L < 21])))
    elif mode in ('synthetic', 'run'):
        src = sources()
        l360, b = src['l'] % 360.0, src['b']
        keep = (np.abs(b) >= CFG['bmin']) & (np.abs(b) < CFG['bmax']) & ~masked(l360, b)
        l360, b, rm, e = l360[keep], b[keep], src['rm'][keep], src['e'][keep]
        lc = (l360 + 180.0) % 360.0 - 180.0
        out['n_sources_region'] = int((np.abs(lc) < CFG['lmax']).sum())
        out['n_sources_used_with_null'] = int(len(l360))
        if mode == 'synthetic':
            import healpy as hp
            rng = np.random.default_rng(CFG['seed'])
            inner = np.abs(lc) < 25
            Tsrc = np.zeros(len(l360)); Tsrc[inner] = template(lc[inner], b[inner], ns=800)   # the pinch, computed once
            ell = np.arange(3 * 64).astype(float)
            cl = np.zeros_like(ell); cl[2:] = ell[2:] ** -2.5
            res = {}
            for amp in (12.0, 24.0):
                for inj in (0.0, 2.6):
                    rows = []
                    for k in range(CFG['nsyn']):
                        m = hp.synfast(cl, 64); m = m / m.std() * amp
                        pix = hp.ang2pix(64, l360, b, lonlat=True)
                        lr, br = np.radians(l360), np.radians(b)
                        halo = 40 * np.sign(b) * np.sin(lr) * np.cos(br)
                        disc = 10 * np.cos(lr - np.radians(80)) * np.cos(br) / np.abs(np.sin(br))
                        rms = halo + disc + m[pix] + 7 * rng.standard_normal(len(b)) + e * rng.standard_normal(len(b)) + inj * Tsrc
                        F, _ = with_null(l360, b, rms, T, L, B, blocks)
                        rows.append((F['A'], F['null_sd'], F['null_mean'], F['sd'], decide(F)))
                    A = np.array([r[0] for r in rows])
                    dec = [r[4] for r in rows]
                    res['field_%g_inject_%g' % (amp, inj)] = dict(A_mean=float(A.mean()), A_sd_across=float(A.std()),
                        null_sd_median=float(np.median([r[1] for r in rows])), jk_sd_median=float(np.median([r[3] for r in rows])),
                        decisions={d: dec.count(d) for d in set(dec)})
                    print('field', amp, 'inject', inj, res['field_%g_inject_%g' % (amp, inj)], flush=True)
            out['synthetic'] = res
        else:
            F, (E, O, sE) = with_null(l360, b, rm, T, L, B, blocks)
            out['primary'] = F; out['decision'] = decide(F)
            ex = F['A'] - F['null_mean']
            out['I_A'] = ex * CFG['I_unit']; out['I_sd_A'] = F['null_sd'] * CFG['I_unit']
            out['I_bound95_A'] = (abs(ex) + 1.96 * F['null_sd']) * CFG['I_unit']
            rep = {}
            for lab, kw in (('a2', dict(a=2.0)), ('a4', dict(a=4.0)), ('open', dict(open_field=True))):
                Tv = template(L, B, **kw)
                rep[lab], _ = with_null(l360, b, rm, Tv, L, B, blocks)
            mb = B >= 20
            rep['b_ge_20'] = fit(np.where(mb, E, np.nan), sE, T, L, B, blocks)
            nps = ~((L >= 20) & (L < 45))
            rep['no_loop1_longitudes'] = fit(np.where(nps, E, np.nan), sE, T, L, B, blocks)
            rep['wound_odd'] = fit(O, sE, T, L, B, blocks)
            out['reported'] = rep
            out['cells'] = dict(L=L.tolist(), B=B.tolist(), E=[None if not np.isfinite(v) else round(float(v), 3) for v in E],
                                O=[None if not np.isfinite(v) else round(float(v), 3) for v in O], T=[round(float(v), 3) for v in T])
    out['seconds'] = round(time.time() - t0)
    fn = {'template': 'template.json', 'synthetic': 'synthetic.json', 'run': 'results.json'}[mode]
    json.dump(out, open(os.path.join(HERE, fn), 'w'), indent=1, default=float)
    print(json.dumps({k: v for k, v in out.items() if k != 'cells'}, default=float)[:3000])


if __name__ == '__main__':
    main(sys.argv[1] if len(sys.argv) > 1 else 'template')
