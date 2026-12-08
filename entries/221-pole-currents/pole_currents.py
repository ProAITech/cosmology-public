# -*- coding: utf-8 -*-
"""Workbench Entry 221: do nearby galaxies drive currents out along their poles?  Entry 64's pole-pattern fit on SPICE-RACS DR2.

The Milky Way's halo rings reverse across the disc: current flows out along both poles and back through the disc (Entry 18), about
9e16 A in each half, closing within about 10-20 kpc (Entry 107).  A galaxy whose current runs on out along its poles into
intergalactic space, as galaxy-scale circuits in plasma cosmology would need, leaves a four-quadrant pattern of rotation measure
around it that needs only the major axis, not the spin (Entry 64: twelve galaxies, +0.07 +- 0.13 x 1e18 A).  This script fits that
pattern, jointly with the two-lobe through pattern (a nuisance here, its sign arbitrary without the spin), around every tilted
galaxy in the Updated Nearby Galaxy Catalog that SPICE-RACS DR2 covers well, with errors from the same fit at blank places.

Template (Entry 64, code/pole_currents.js, ported): with x along the major axis (position angle PA, north through east), y a
quarter turn on, i the inclination and the standard halo n_e = N0 (r/kpc)^-1.5 (N0 = 3.68e-2 cm^-3, core 10 kpc),
  t_through = K N0 b^-1.5 F_even(theta, i) sign(x),   t_pole = K N0 b^-1.5 F_odd(theta, i) sign(x) sign(y)
F_odd is Entry 57's integral with the integrand times the sign of the height along the spin axis.  Units 1e18 A; positive Q is
current out along both poles, the Milky Way's sense.  Fit: raw RM = quadratic foreground - A t_through - Q t_pole, sources 30-200
kpc from the galaxy, 6-MAD start and 3-sigma clipping (Entry 61's).

Data: SPICE-RACS DR2 sources as extracted by Entry 172 (entries/172-spice-galaxy-currents/work/spice_rm.npz; source table
data/spice-racs-dr2/spice-racs.dr2.fits.gz, CSIRO DAP csiro:64891, sha256 a1a2f3c1...).  Galaxies and position angles from
sample.py (UNGC, VizieR J/AJ/145/101/catalog; HyperLEDA, VizieR VII/237/pgc), saved in data/pole-currents/.
Run from the repository root:
  .venv/bin/python -I entries/221-pole-currents/pole_currents.py synthetic   # injection and leakage tests on a synthetic sky
  .venv/bin/python -I entries/221-pole-currents/pole_currents.py run         # the frozen test; writes results.json
"""
import json, os, sys, time
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); ROOT = os.path.abspath(os.path.join(HERE, '..', '..'))
sys.path.insert(0, os.path.join(ROOT, 'entries', '172-spice-galaxy-currents'))
import galaxy_currents as GC
DEG, KRM, N0, BCORE = GC.DEG, GC.KRM, GC.N0, GC.BCORE
O = dict(bin=30.0, bout=200.0, order=2, clip=3.0, scale=100.0)
NULL = dict(frac=0.5, nang=6, max_places=400, bmin=20.0, seed=2211)
STACK = dict(ndraw=200000, seed=2213)
MW = 0.09                 # the Milky Way's pole current, 9e16 A in each half (Entry 18), in units of 1e18 A
P3 = 0.00135              # one-sided 3 sigma
_T = {}


def tabs(i_deg):
    key = int(max(1, min(90, round(i_deg))))
    if key in _T:
        return _T[key]
    si, ci = np.sin(key * DEG), np.cos(key * DEG)
    ev, od = np.empty(180), np.empty(180)
    for a in range(180):
        th = (a + 0.5) * 0.5 * DEG
        ct, st = np.cos(th), np.sin(th)
        n = 40000 if a >= 170 else 4000
        h = np.pi / n
        ph = -np.pi / 2 + (np.arange(n) + 0.5) * h
        cp, sp = np.cos(ph), np.sin(ph)
        q = st * ci * cp - sp * si
        t = cp ** 1.5 * ct * si / (ct * ct * cp * cp + q * q)
        ev[a] = np.sum(t) * h
        od[a] = np.sum(t * np.where(st * si * cp + sp * ci >= 0, 1.0, -1.0)) * h
    _T[key] = (ev, od)
    return _T[key]


def templates(i, x, y):
    ev, od = tabs(i)
    k = np.minimum(179, np.floor(np.arctan2(np.abs(y), np.abs(x)) / DEG * 2).astype(int))
    amp = KRM * N0 * np.maximum(BCORE, np.hypot(x, y)) ** -1.5
    sx, sy = np.where(x >= 0, 1.0, -1.0), np.where(y >= 0, 1.0, -1.0)
    return amp * sx * ev[k], amp * sx * sy * od[k]


def fit(e, n, rm, i, PA, o=None, injA=0.0, injQ=0.0, pole_turn=0.0):
    """Joint fit; returns Q (pole) and A (through, sign arbitrary).  pole_turn turns only the pole template (a control)."""
    o = dict(O, **(o or {}))
    b = np.hypot(e, n)
    m = (b >= o['bin']) & (b < o['bout'])
    e, n, r = e[m], n[m], rm[m].copy()
    nall = int(m.sum())
    x, y = GC.rot(PA, e, n)
    tA, tQ = templates(i, x, y)
    if pole_turn:
        x2, y2 = GC.rot(PA + pole_turn, e, n)
        tQ = templates(i, x2, y2)[1]
    r = r - injA * tA - injQ * tQ
    u, v = e / o['scale'], n / o['scale']
    cols = [u ** a * v ** c for a in range(o['order'] + 1) for c in range(o['order'] + 1 - a)] + [-tA, -tQ]
    A = np.stack(cols, axis=1)
    k = A.shape[1]
    if nall < k + 12:
        return dict(n=0, nAll=nall, Q=np.nan, A=np.nan, eQ=np.nan)
    med = np.median(r)
    mad = 1.4826 * np.median(np.abs(r - med))
    keep = np.abs(r - med) < 6 * mad
    for _ in range(8):
        Ak, rk = A[keep], r[keep]
        ATA = Ak.T @ Ak
        sol = np.linalg.solve(ATA, Ak.T @ rk)
        cov = np.linalg.inv(ATA)
        res = r - A @ sol
        rms = np.sqrt(np.sum(res[keep] ** 2) / (keep.sum() - k))
        k2 = keep & (np.abs(res) < o['clip'] * rms)
        if k2.sum() == keep.sum():
            break
        keep = k2
    return dict(n=int(keep.sum()), nAll=nall, Q=float(sol[-1]), A=float(sol[-2]), eQ=float(rms * np.sqrt(cov[-1, -1])),
                rho=float(cov[-1, -2] / np.sqrt(cov[-1, -1] * cov[-2, -2])), rms=float(rms))


def places(sky, g, nref, G_all, o=None, rng=None):
    """Blank places as Entry 172's: a grid with spacing tied to the ring's radius, |b| >= 20 deg, Dec < +49 deg, 1.5 ring radii from
    every listed galaxy, at least half the galaxy's sight lines and every sky quadrant >= 10%; at most 400 places, 6 angles each."""
    o = dict(O, **(o or {}))
    rd = o['bout'] / (g['D'] * 1000.0) / DEG
    step = 0.45 if rd > 3 else (0.7 if rd > 1.5 else 1.2)
    rng = rng or np.random.default_rng(NULL['seed'])
    cand, de = [], -90.0 + 0.5 * step * rd
    while de <= 49.0:
        c = max(np.cos(de * DEG), 1e-3)
        cand += [(ra, de) for ra in np.arange(0.0, 360.0, step * rd / c)]
        de += step * rd
    cand = np.array(cand)
    ok = np.abs(GC.gal_b(cand[:, 0], cand[:, 1])) >= NULL['bmin']
    vc = GC.unit(cand[:, 0], cand[:, 1])
    for h in G_all:
        rh = max(rd, o['bout'] / (h['D'] * 1000.0) / DEG)
        ok &= (vc @ GC.unit(h['ra'], h['de'])) < np.cos(1.5 * rh * DEG)
    cand = cand[ok]
    out, used = [], 0
    for j in rng.permutation(len(cand)):
        ra, de = cand[j]
        e, n, rm = sky.around(ra, de, g['D'], o['bout'] * 1.02)
        b = np.hypot(e, n)
        m = (b >= o['bin']) & (b < o['bout'])
        nin = int(m.sum())
        if nin < NULL['frac'] * nref:
            continue
        qd = np.bincount((e[m] > 0).astype(int) + 2 * (n[m] > 0).astype(int), minlength=4)
        if qd.min() < 0.1 * nin:
            continue
        for _ in range(NULL['nang']):
            f = fit(e, n, rm, g['i'], rng.uniform(0, 360), o)
            if np.isfinite(f['Q']):
                out.append(f['Q'])
        used += 1
        if used >= NULL['max_places']:
            break
    return np.array(out), used


def rob(a):
    m = np.median(a)
    return float(1.4826 * np.median(np.abs(a - m)))


def stack(R, seed=None, ndraw=None):
    """Weighted mean of Q (weights 1/rob^2) against draws of every galaxy's blank-sky values; also the sign-free power
    S = sum (Q/rob)^2 against the same draws."""
    seed = STACK['seed'] if seed is None else seed
    ndraw = ndraw or STACK['ndraw']
    w = np.array([1 / r['rob'] ** 2 for r in R]); W = w.sum()
    q = np.array([r['Q'] for r in R]); rb = np.array([r['rob'] for r in R])
    obs = float(np.sum(w * q) / W); S = float(np.sum((q / rb) ** 2))
    g = np.random.default_rng(seed)
    tot, Sn = np.zeros(ndraw), np.zeros(ndraw)
    for wi, r in zip(w, R):
        d = r['nulls'][g.integers(0, len(r['nulls']), ndraw)]
        tot += wi * d
        Sn += (d / r['rob']) ** 2
    s = tot / W
    ss = np.sort(s)
    return dict(n=len(R), Q=obs, sd=float(s.std()), mean_null=float(s.mean()), p_upper=float((s >= obs).mean()),
                p_lower=float((s <= obs).mean()), upper95=float(obs - ss[int(0.05 * ndraw)]), lower95=float(obs - ss[int(0.95 * ndraw)]),
                S=S, S_null_mean=float(Sn.mean()), S_null_sd=float(Sn.std()), p_S=float((Sn >= S).mean()),
                n_positive=int((q > 0).sum()), names=[r['name'] for r in R])


def load_sample():
    S = json.load(open(os.path.join(HERE, 'sample.json')))
    return S['kept'], [g for g in S['all'] if g.get('status') == 'ok']


def analyse(sky, g, G_all, o=None, with_null=True, log=print):
    o = dict(O, **(o or {}))
    e, n, rm = sky.around(g['ra'], g['de'], g['D'], o['bout'] * 1.02)
    f = fit(e, n, rm, g['i'], g['PA'], o)
    out = dict(name=g['name'], D=g['D'], i=g['i'], PA=g['PA'], b=round(g['b'], 1), KLum=g.get('KLum'), n=f['nAll'], n_fit=f['n'],
               Q=f['Q'], A_unsigned=abs(f['A']) if np.isfinite(f['A']) else None, formal=f['eQ'], rho=f.get('rho'))
    if with_null and np.isfinite(f['Q']):
        t0 = time.time()
        nulls, used = places(sky, g, f['nAll'], G_all, o, np.random.default_rng(NULL['seed']))
        out.update(places=used, n_null=int(len(nulls)), rob=rob(nulls) if len(nulls) > 10 else np.nan,
                   pct=float((nulls < f['Q']).mean()) if len(nulls) else np.nan)
        out['nulls'] = nulls
        log('%-14s D %5.2f i %4.1f b %+5.1f n %4d Q %+.3f formal %.3f rob %.3f places %d (%.0f s)' %
            (g['name'], g['D'], g['i'], g['b'], f['nAll'], f['Q'], f['eQ'], out['rob'], used, time.time() - t0))
    return out


def decide(P):
    if P is None or P['n'] < 20:
        return 'not tested (fewer than 20 galaxies with blank-sky errors)'
    if P['p_upper'] <= P3:
        return 'pole currents found, flowing outward (the Milky Way\'s sense)'
    if P['p_lower'] <= P3:
        return 'pole currents found, flowing inward'
    if P['p_S'] <= P3:
        return 'pole currents of both senses (sign-free power above blank sky; no common sense)'
    if P['upper95'] < MW and P['lower95'] > -MW and P['p_S'] > 0.05:
        return 'no pole currents: a common pole current as large as the Milky Way\'s (0.09 x 1e18 A) is excluded beyond 30 kpc'
    return 'unresolved'


def synthetic():
    """Injection (Q and A) on the real source positions with synthetic rotation measures: a smooth sky plus white noise.  Checks
    that Q comes back as Q, that an injected through-current does not leak into Q, and that the turned control stays near zero."""
    kept, allok = load_sample()
    src = dict(np.load(os.path.join(ROOT, 'entries', '172-spice-galaxy-currents', 'work', 'spice_rm.npz')))
    ra, dec = src['ra'], src['dec']
    g0 = np.random.default_rng(11)
    bb = GC.gal_b(ra, dec)
    base = 20 * np.sin(2 * ra * DEG + 0.3) * np.cos(dec * DEG) + 10 / (np.abs(np.sin(bb * DEG)) + 0.3) + g0.normal(0, 10, len(ra))
    out = {}
    test = kept[:12]
    for label, injA, injQ in (('none', 0.0, 0.0), ('Q+0.30', 0.0, 0.30), ('A+0.30', 0.30, 0.0), ('Q-0.30', 0.0, -0.30)):
        rm = base.copy()
        if injA or injQ:
            sky0 = GC.Sky(dict(ra=ra, dec=dec, rm=rm))
            for g in kept:
                rd = 1000.0 / (g['D'] * 1000) / DEG
                idx = np.array(sky0.tree.query_ball_point(GC.unit(g['ra'], g['de']), GC.chord(rd)), dtype=int)
                e, n, _ = sky0.around(g['ra'], g['de'], g['D'], 1000.0)
                x, y = GC.rot(g['PA'], e, n)
                tA, tQ = templates(g['i'], x, y)
                rm[idx] += -injA * tA - injQ * tQ
        sky = GC.Sky(dict(ra=ra, dec=dec, rm=rm))
        vals = []
        for g in test:
            e, n, r = sky.around(g['ra'], g['de'], g['D'], 204.0)
            f = fit(e, n, r, g['i'], g['PA'])
            fc = fit(e, n, r, g['i'], g['PA'], pole_turn=45.0)
            vals.append((f['Q'], f['eQ'], fc['Q']))
        v = np.array(vals)
        out[label] = dict(Q_mean=float(v[:, 0].mean()), Q_sd=float(v[:, 0].std()), formal_median=float(np.median(v[:, 1])),
                          turned45_mean=float(v[:, 2].mean()))
        print(label, json.dumps(out[label]), flush=True)
    json.dump(out, open(os.path.join(HERE, 'synthetic.json'), 'w'), indent=1)


def run():
    t0 = time.time()
    kept, allok = load_sample()
    src = dict(np.load(os.path.join(ROOT, 'entries', '172-spice-galaxy-currents', 'work', 'spice_rm.npz')))
    sky = GC.Sky(dict(ra=src['ra'], dec=src['dec'], rm=src['rm']))
    res = dict(generated=time.strftime('%Y-%m-%dT%H:%M:%SZ', time.gmtime()), fit=O, null=NULL, stack=STACK, MW=MW,
               sources=int(len(src['rm'])), galaxies=len(kept))
    R = [analyse(sky, g, allok, log=lambda s: print(s, flush=True)) for g in kept]
    good = [r for r in R if np.isfinite(r.get('rob', np.nan)) and np.isfinite(r['Q'])]
    P = stack(good) if good else None
    res['primary'] = P
    res['decision'] = decide(P)
    print('decision:', res['decision'], json.dumps({k: P[k] for k in ('n', 'Q', 'sd', 'p_upper', 'p_lower', 'upper95', 'lower95', 'S', 'S_null_mean', 'p_S')}), flush=True)
    # reported only
    big = [r for r in good if r.get('KLum') is not None and r['KLum'] >= 9.0]
    res['reported'] = dict(KLum_ge_9=stack(big) if len(big) >= 5 else None)
    w = {r['name']: 1 / r['rob'] ** 2 for r in good}
    byname = {g['name']: g for g in kept}
    other = {}
    for label, o2, turn in (('order1', {'order': 1}, 0.0), ('order3', {'order': 3}, 0.0), ('from50', {'bin': 50.0}, 0.0),
                            ('to300', {'bout': 300.0}, 0.0), ('pole_template_turned45', None, 45.0)):
        vals, ws = [], []
        for r in good:
            g = byname[r['name']]
            oo = dict(O, **(o2 or {}))
            e, n, rm = sky.around(g['ra'], g['de'], g['D'], oo['bout'] * 1.02)
            f = fit(e, n, rm, g['i'], g['PA'], oo, pole_turn=turn)
            if np.isfinite(f['Q']):
                vals.append(f['Q']); ws.append(w[r['name']])
        vals, ws = np.array(vals), np.array(ws)
        other[label] = dict(Q=float(np.sum(ws * vals) / ws.sum()), n=int(len(vals)), n_positive=int((vals > 0).sum()))
    res['reported']['other_settings_weighted_as_primary'] = other
    res['galaxies'] = [{k: (round(v, 4) if isinstance(v, float) else v) for k, v in r.items() if k != 'nulls'} for r in R]
    res['seconds'] = round(time.time() - t0)
    json.dump(res, open(os.path.join(HERE, 'results.json'), 'w'), indent=1, default=float)
    print('written results.json, %d s' % res['seconds'], flush=True)


if __name__ == '__main__':
    {'synthetic': synthetic, 'run': run}.get(sys.argv[1] if len(sys.argv) > 1 else '', lambda: print(__doc__))()
