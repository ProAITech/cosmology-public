# -*- coding: utf-8 -*-
"""Workbench Entry 218: do the published line-of-sight field reversals across Orion A, California and Perseus follow the Galaxy's own
rotation-measure gradient?

Tahani et al. (2018; MC-BLOS) take the cloud's rotation measure as RM_mc = RM_on - RM_ref, with one reference value per cloud (the mean
of hand-picked off-cloud points: 1.4 rad/m^2 for Orion A, 4.0 for California, 31.1 for Perseus), and divide by the cloud's electron
column to get B_los.  The 2024 MC-BLOS software keeps one averaged reference per cloud.  A Galactic gradient across a cloud then leaves
RM_mc of opposite sign on the cloud's two sides, read as a field reversal.  Entry 217 found exactly such a gradient, and no step, across
western Perseus on a dense VLA grid.  Here the gradient around each cloud is measured from SPICE-RACS DR2 alone, off the cloud, and set
against the published RM_mc.
ON points: VizieR J/A+A/614/A100 tables 1 (Orion A), 4 (California), 6 (Perseus), all rows; RMmc as published (NVSS-based).
Gradient: SPICE-RACS DR2 sources (Entry 171's cache, merged as in Entry 176) within 6 deg of the ON centroid, SFD E(B-V) < 0.35 and more
  than 0.5 deg from every ON point; RM within 5 MAD (unscaled) of their median; plane RM = p0 + p1 x + p2 y in a gnomonic Galactic frame
  at the centroid, weighted least squares with weights 1/(e^2 + s^2), s iterated (6 passes).  P(on) = p1 x + p2 y.
Spines: Orion A and Perseus as in Entry 166 (chord from first to last vertex: Orion A (208.60, -19.10) to (214.50, -19.60); Perseus
  (158.35, -20.50) to (160.57, -16.80)); California, never given a spine, the principal axis of its ON points through their centroid
  (positions only).  d = signed distance from the line, positive toward higher latitude.
Model: RMmc = alpha + beta P(on) + s sgn(d), ordinary least squares; errors from the residual scatter.
Decision, per cloud:
  beta > 0 with beta >= 2 e_beta, and |s| < 2 e_s: the reversal follows the Galactic gradient.
  |s| >= 3 e_s with the sign of s0 (s0 from RMmc = alpha + s0 sgn(d)): a reversal beyond the gradient.
  Otherwise: unresolved.
Reported, not deciding: s0 and the share of it the gradient removes, 1 - s/s0; the Spearman correlation of RMmc with P(on) and its rank
  among the same with the gradient direction turned by 10, 20, ... 350 deg; the gradient's size and direction; a quadratic surface
  in place of the plane; the fixed-direction subsets (tables 2, 5, 7).
Mode 'synthetic' (no published RM read): the real ON positions with RMmc = P(on) + noise (gradient only) or s_true sgn(d) + noise
  (reversal only), P from a synthetic plane of 5 rad/m^2 per degree in a random direction, noise 10 rad/m^2; 500 trials each.
Data: VizieR J/A+A/614/A100 tables 1-7, fetched in 'run' to data/tahani2018/; SPICE-RACS DR2 through Entry 171's cache;
  data/sfd-ebv/lambda_sfd_ebv.fits (Entry 217).
Run from the repository root:  .venv/bin/python -I entries/218-mcblos-gradient/mcblos_gradient.py synthetic | run
"""
import hashlib, json, math, os, sys, urllib.request
import numpy as np
import healpy as hp
from scipy.spatial import cKDTree
from scipy.stats import spearmanr
HERE = os.path.dirname(os.path.abspath(__file__)); ROOT = os.path.abspath(os.path.join(HERE, '..', '..'))
sys.path.insert(0, os.path.join(ROOT, 'entries', '217-perseus-vla'))
import positions as PO                                                     # noqa: E402
CLOUDS = dict(orionA=dict(table='table1', fixed='table2', spine=((208.60, -19.10), (214.50, -19.60))),
              california=dict(table='table4', fixed='table5', spine=None),
              perseus=dict(table='table6', fixed='table7', spine=((158.35, -20.50), (160.57, -16.80))))
CFG = dict(radius=6.0, ebv_cut=0.35, min_sep=0.5, clip=5.0, passes=6, rot_step=10, beta_t=2.0, s_null=2.0, s_seen=3.0, nsyn=500,
           seed=20261218, syn_grad=5.0, syn_noise=10.0, syn_step=10.0)
URL = 'https://vizier.cfa.harvard.edu/viz-bin/asu-tsv?-source=J/A+A/614/A100/{t}&-out.all&-out.max=unlimited'
DDIR = os.path.join(ROOT, 'data', 'tahani2018')


def fetch(t, cols=None):
    os.makedirs(DDIR, exist_ok=True); path = os.path.join(DDIR, t + '.tsv')
    if cols is not None:                                                   # positions only, not saved
        raw = urllib.request.urlopen(URL.format(t=t).replace('-out.all', '-out=' + ','.join(cols)), timeout=120).read()
    else:
        if not os.path.exists(path):
            open(path, 'wb').write(urllib.request.urlopen(URL.format(t=t), timeout=120).read())
        raw = open(path, 'rb').read()
    rows = [r.split('\t') for r in raw.decode('utf-8', 'replace').splitlines() if r and not r.startswith('#')]
    hdr = [h.strip() for h in rows[0]]; out = {h: [] for h in hdr}
    for r in rows[2:]:
        if len(r) < len(hdr):
            continue
        try:
            float(r[hdr.index('RAJ2000')])
        except ValueError:
            continue
        for h, v in zip(hdr, r):
            try:
                out[h].append(float(v))
            except ValueError:
                out[h].append(np.nan)
    info = None if cols is not None else dict(path=os.path.relpath(path, ROOT), bytes=len(raw), sha256=hashlib.sha256(raw).hexdigest())
    return {h: np.array(v) for h, v in out.items()}, info


def frame(ra, dec):
    v = hp.ang2vec(ra, dec, lonlat=True); c = v.mean(0); c /= np.linalg.norm(c); cra, cdec = hp.vec2ang(c, lonlat=True)
    cl, cb = PO.gal(cra, cdec)
    return float(cl[0]), float(cb[0]), c


def line_d(cloud, l, b, l0, b0, onxy):
    x, y = PO.gnomonic(l, b, l0, b0)
    if CLOUDS[cloud]['spine'] is not None:
        (la, ba), (lb, bb) = CLOUDS[cloud]['spine']
        xa, ya = PO.gnomonic(np.array([la]), np.array([ba]), l0, b0); xb, yb = PO.gnomonic(np.array([lb]), np.array([bb]), l0, b0)
        e = np.array([xb[0] - xa[0], yb[0] - ya[0]]); e /= np.linalg.norm(e); p0 = np.array([xa[0], ya[0]])
    else:
        X = onxy - onxy.mean(0); w, U = np.linalg.eigh(X.T @ X); e = U[:, 1]; p0 = onxy.mean(0)
    nv = np.array([-e[1], e[0]])
    if nv[1] < 0:
        nv = -nv                                                            # positive toward higher latitude
    return (np.stack([x, y], -1) - p0) @ nv


def wls(X, y, e, passes):
    s2 = 0.0
    for _ in range(passes):
        w = 1.0 / (e ** 2 + s2); XtW = X.T * w; cov = np.linalg.inv(XtW @ X); beta = cov @ (XtW @ y); r = y - X @ beta
        s2 = max(0.0, float(np.sum(r ** 2) / (len(y) - X.shape[1]) - np.mean(e ** 2)))
    return beta, np.sqrt(np.diag(cov)), math.sqrt(s2)


def ols(X, y):
    beta, res, rk, sv = np.linalg.lstsq(X, y, rcond=None); r = y - X @ beta
    s2 = float(r @ r) / (len(y) - X.shape[1]); cov = s2 * np.linalg.inv(X.T @ X)
    return beta, np.sqrt(np.diag(cov)), math.sqrt(s2)


def gradient(src, ebvmap, onv, c, l0, b0, quadratic=False):
    sv = hp.ang2vec(src['ra'], src['dec'], lonlat=True)
    near = np.array(cKDTree(sv).query_ball_point(c, 2 * math.sin(math.radians(CFG['radius']) / 2)), int)
    dmin = cKDTree(onv).query(sv[near])[0]; far = 2 * np.degrees(np.arcsin(dmin / 2)) > CFG['min_sep']
    ebv = hp.get_interp_val(ebvmap, src['l'][near], src['b'][near], lonlat=True)
    k = near[far & (ebv < CFG['ebv_cut'])]
    rm, e = src['rm'][k], src['e'][k]; med = np.median(rm); mad = np.median(np.abs(rm - med)); k = k[np.abs(rm - med) <= CFG['clip'] * mad]
    x, y = PO.gnomonic(src['l'][k], src['b'][k], l0, b0)
    cols = [np.ones_like(x), x, y] + ([x * x, x * y, y * y] if quadratic else [])
    beta, err, s = wls(np.stack(cols, 1), src['rm'][k], src['e'][k], CFG['passes'])
    return dict(n=int(len(k)), coef=beta.tolist(), err=err.tolist(), s=s)


def predict(g, x, y, quadratic=False):
    c = g['coef']; p = c[1] * x + c[2] * y
    if quadratic:
        p = p + c[3] * x * x + c[4] * x * y + c[5] * y * y
    return p


def model(RMmc, P, d):
    sg = np.sign(d); one = np.ones_like(P)
    b3, e3, s3 = ols(np.stack([one, P, sg], 1), RMmc)
    b0, e0, s0 = ols(np.stack([one, sg], 1), RMmc)
    return dict(alpha=float(b3[0]), beta=float(b3[1]), e_beta=float(e3[1]), s=float(b3[2]), e_s=float(e3[2]), sigma=s3,
                s0=float(b0[1]), e_s0=float(e0[1]), share_removed=float(1 - b3[2] / b0[1]) if b0[1] != 0 else None)


def decide(m):
    if m['beta'] > 0 and m['beta'] >= CFG['beta_t'] * m['e_beta'] and abs(m['s']) < CFG['s_null'] * m['e_s']:
        return 'the reversal follows the Galactic gradient'
    if abs(m['s']) >= CFG['s_seen'] * m['e_s'] and np.sign(m['s']) == np.sign(m['s0']):
        return 'a reversal beyond the gradient'
    return 'unresolved'


def rotation_rank(RMmc, g, x, y):
    c = g['coef']; gx, gy = c[1], c[2]; real = spearmanr(RMmc, gx * x + gy * y).correlation; vals = []
    for th in range(CFG['rot_step'], 360, CFG['rot_step']):
        t = math.radians(th); rx, ry = gx * math.cos(t) - gy * math.sin(t), gx * math.sin(t) + gy * math.cos(t)
        vals.append(spearmanr(RMmc, rx * x + ry * y).correlation)
    return dict(rho=float(real), rank_from_top=int(1 + sum(v >= real for v in vals)), of=len(vals) + 1)


def synthetic():
    g = np.random.default_rng(CFG['seed']); out = {}
    for cloud, C in CLOUDS.items():
        T, _ = fetch(C['table'], cols=['Point', 'RAJ2000', 'DEJ2000']); l, b = PO.gal(T['RAJ2000'], T['DEJ2000'])
        l0, b0, c = frame(T['RAJ2000'], T['DEJ2000']); x, y = PO.gnomonic(l, b, l0, b0); d = line_d(cloud, l, b, l0, b0, np.stack([x, y], 1))
        res = {}
        for kind in ('gradient', 'reversal', 'neither'):
            dec = []
            for _ in range(CFG['nsyn']):
                th = g.uniform(0, 2 * math.pi); gx, gy = CFG['syn_grad'] * math.cos(th), CFG['syn_grad'] * math.sin(th)
                P = gx * x + gy * y; noise = g.normal(0, CFG['syn_noise'], len(x))
                Pm = P + g.normal(0, 0.3 * CFG['syn_grad'], 2) @ np.stack([x, y])     # measured gradient with error
                RM = 3 + (P if kind == 'gradient' else 0) + (CFG['syn_step'] * np.sign(d) if kind == 'reversal' else 0) + noise
                dec.append(decide(model(RM, Pm, d)))
            res[kind] = {k: dec.count(k) / len(dec) for k in set(dec)}
        out[cloud] = dict(n_on=int(len(x)), results=res); print(cloud, json.dumps(out[cloud]), flush=True)
    json.dump(dict(cfg=CFG, note='syn_step multiplies sgn(d) (half the jump); gradient in rad/m^2 per degree; noise per point', results=out),
              open(os.path.join(HERE, 'synthetic.json'), 'w'), indent=1)


def run():
    sys.path.insert(0, os.path.join(ROOT, 'entries', '176-cluster-faraday-profile'))
    import cluster_rm as CR
    src = CR.load_spice()[1]; ebvmap = hp.read_map(os.path.join(ROOT, 'data', 'sfd-ebv', 'lambda_sfd_ebv.fits'))
    out = dict(cfg=CFG, clouds={})
    for cloud, C in CLOUDS.items():
        T, info = fetch(C['table']); l, b = PO.gal(T['RAJ2000'], T['DEJ2000'])
        l0, b0, c = frame(T['RAJ2000'], T['DEJ2000']); x, y = PO.gnomonic(l, b, l0, b0); d = line_d(cloud, l, b, l0, b0, np.stack([x, y], 1))
        onv = hp.ang2vec(T['RAJ2000'], T['DEJ2000'], lonlat=True)
        G = gradient(src, ebvmap, onv, c, l0, b0); P = predict(G, x, y); m = model(T['RMmc'], P, d)
        Gq = gradient(src, ebvmap, onv, c, l0, b0, quadratic=True); mq = model(T['RMmc'], predict(Gq, x, y, True), d)
        F, finfo = fetch(C['fixed']); lf, bf = PO.gal(F['RAJ2000'], F['DEJ2000']); xf, yf = PO.gnomonic(lf, bf, l0, b0)
        df = line_d(cloud, lf, bf, l0, b0, np.stack([x, y], 1)) if C['spine'] is not None else None
        if df is None:                                                     # California: same axis as the full table
            X = np.stack([x, y], 1); Xc = X - X.mean(0); w, U = np.linalg.eigh(Xc.T @ Xc); e = U[:, 1]; nv = np.array([-e[1], e[0]])
            nv = -nv if nv[1] < 0 else nv; df = (np.stack([xf, yf], 1) - X.mean(0)) @ nv
        mf = model(F['RMmc'], predict(G, xf, yf), df) if len(xf) >= 6 else None
        gx, gy = G['coef'][1], G['coef'][2]
        res = dict(data=info, data_fixed=finfo, n_on=int(len(x)), n_fixed=int(len(xf)), frame_lb=[l0, b0], gradient=G,
                   gradient_size=math.hypot(gx, gy), gradient_dir_deg_from_plus_b_toward_plus_l=math.degrees(math.atan2(gx, gy)),
                   model=m, decision=decide(m), quadratic=dict(gradient=Gq, model=mq), fixed=mf, rotation=rotation_rank(T['RMmc'], G, x, y),
                   n_side=[int((d > 0).sum()), int((d < 0).sum())])
        out['clouds'][cloud] = res
        print(cloud, res['decision'], json.dumps(m), 'grad', round(res['gradient_size'], 2), 'n_off', G['n'], 'rot', res['rotation'], flush=True)
        print('   quadratic', json.dumps(mq), '| fixed', json.dumps(mf), flush=True)
    json.dump(out, open(os.path.join(HERE, 'results.json'), 'w'), indent=1)


if __name__ == '__main__':
    {'synthetic': synthetic, 'run': run}[sys.argv[1] if len(sys.argv) > 1 else 'synthetic']()
