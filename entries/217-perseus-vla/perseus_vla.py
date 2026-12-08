# -*- coding: utf-8 -*-
"""Workbench Entry 217: is the Faraday-rotation reversal across Perseus a sharp step on the cloud's spine, and is it confined to the
cloud's own column?  VLA L-band rotation measures behind Perseus (Hajizadeh et al. 2026), about 14 per square degree.

Entries 161, 162 and 166 found the rotation measure higher on the high-latitude side of Perseus (NVSS, SPICE-RACS DR2) with the
strongest step near the spine (Entry 166: three of four segments within 1 deg, p = 0.063).  A current along the cloud and a field
bent around it both put a reversal there; Entry 73 asked for the profile across the spine.  This grid is four times denser than
SPICE-RACS over the western half of the cloud, so it resolves the profile within 2 deg (10 pc at 300 pc).
Spine: the polyline through L1448 (RA 51.41, Dec +30.74), NGC 1333 (52.26, +31.31), B1 (53.33, +31.13) and IC 348 (56.14, +32.16),
  in a gnomonic Galactic frame at the midpoint of the L1448-IC 348 chord; t along the chord toward IC 348, n across it, positive toward
  higher latitude; d = n - h(t), h piecewise linear through the vertices and constant beyond the ends (Entry 166, amendment 1).
  The SFD dust ridge passes within 0.05 deg of NGC 1333 and B1 (positions.json).
Sight lines: all 205 rows of the catalogue (its "true Faraday rotation detections"), 0.05 < |d| <= 2 deg, -1.5 <= t <= chord + 0.5,
  RM within 5 MAD (unscaled) of the window median.
Model Z (decides): weighted least squares, weights 1/(e^2 + s^2), s iterated from the residuals in 6 passes (Entry 166):
  RM = c0 + c1 t + c2 d + a1 sgn(d)[|d| <= 0.5] + a2 sgn(d)[0.5 < |d| <= 1] + a3 sgn(d)[1 < |d| <= 2].
  a1 is the sharp step across the spine relative to the window's gradients.  Expected sign (NVSS and SPICE-RACS): positive.
Null (the sky's own structure, this grid): the same spine rotated about the frame point (t, n) = (0.8, 0) [the middle of the grid's
  t range] by 45, 60, ..., 135 deg, and that rotation centre moved to t = -0.2, 0.8 and 1.8 along the chord: 21 placements, each
  refitted by Model Z on its own window.  Inflation k = max(1, rms of a1/e1 over the placements); t1 = a1 / (k e1).
Decision:  a1 > 0 and t1 >= 3: a sharp step on the spine (seen).
  t1 < 2 and a1 + 1.645 k e1 < 10 rad/m^2 (half the NVSS inner step): no sharp step on the spine (not seen).
  Otherwise: unresolved.
Shape, read only if seen.  Model C: RM = c0 + c1 t + c2 d + A sgn(d) + K sgn(d) (E - E_bg), E the SFD E(B-V) at the sight line,
  E_bg the median E over the grid's sight lines at 1 < |d| <= 2; inflation for A and K from the same 21 placements.
  Confined to the cloud's column: K/(kK eK) >= 2 and |A/(kA eA)| < 2.  Extends beyond it: A/(kA eA) >= 2 and |K/(kK eK)| < 2.
  Otherwise undecided.
Reported, not deciding: the best step position d0 (scan -1.8 to +1.8 deg in 0.1, Model Z's zones replaced by one step at d0);
  Model Z without Faraday-complex sources (F2 = 1) and without sources in diffuse polarized emission (F1 > 0); SPICE-RACS DR2 sight
  lines in the same windows (Entry 171's cache, merged as in Entry 176) with Model Z; VLA minus SPICE-RACS RM for sources within
  15 arcsec of each other.
Mode 'synthetic' (no rotation measure read): the real positions with synthetic RMs (a plane, a random field of rms 12 rad/m^2 with
  structure function ~ theta^(2/3) at 0.1-5 deg, errors drawn log-normally about 0.8 rad/m^2) and A0 sgn(d) at the spine, A0 = 0, 10
  or 20 rad/m^2 (A0, like a1 and Entries 161-166's A, is half the jump); 200 skies each.
Data: VizieR J/ApJS/283/54/table2 (Hajizadeh, Stil, Plume, Tahani & Jagannathan 2026, ApJS 283, 54), fetched in 'run' to
  data/perseus-vla/table2.tsv; data/sfd-ebv/lambda_sfd_ebv.fits (positions.py); SPICE-RACS DR2 through
  entries/171-spice-faraday-redshift/work/spice_rm.npz.
Run from the repository root:  .venv/bin/python -I entries/217-perseus-vla/perseus_vla.py synthetic | run
"""
import hashlib, json, math, os, sys, time, urllib.request
import numpy as np
import healpy as hp
HERE = os.path.dirname(os.path.abspath(__file__)); ROOT = os.path.abspath(os.path.join(HERE, '..', '..'))
sys.path.insert(0, HERE)
import positions as PO                                                     # noqa: E402

SITES = dict(L1448=(51.41, 30.74), NGC1333=(52.26, 31.31), B1=(53.33, 31.13), IC348=(56.14, 32.16))
CFG = dict(dmin=0.05, dmax=2.0, tmin=-1.5, tpad=0.5, zones=[(0.05, 0.5), (0.5, 1.0), (1.0, 2.0)], clip=5.0, passes=6,
           rot_deg=[45, 60, 75, 90, 105, 120, 135], rot_t=[-0.2, 0.8, 1.8], scan=(-1.8, 1.8, 0.1), seen=3.0, notseen=2.0,
           half=10.0, nsyn=200, seed=20261217, rms_syn=12.0)
URL = 'https://vizier.cfa.harvard.edu/viz-bin/asu-tsv?-source=J/ApJS/283/54/table2&-out.all&-out.max=unlimited'
DATA = os.path.join(ROOT, 'data', 'perseus-vla', 'table2.tsv')


def geometry():
    l0, b0 = PO.frame(); A, e, nv, L = PO.chord_axes(l0, b0)
    verts = []
    for k in ('L1448', 'NGC1333', 'B1', 'IC348'):
        l, b = PO.gal(*SITES[k]); x, y = PO.gnomonic(l, b, l0, b0); p = np.array([x[0], y[0]]) - A
        verts.append((float(p @ e), float(p @ nv)))
    return dict(l0=l0, b0=b0, A=A, e=e, nv=nv, L=L, verts=np.array(verts))


def tn(G, l, b):
    x, y = PO.gnomonic(l, b, G['l0'], G['b0']); P = np.stack([x, y], -1) - G['A']
    return P @ G['e'], P @ G['nv']


def spine_d(G, t, n, rot=0.0, tc=0.8):
    """t', d' of points (t, n) for the spine rotated by rot deg about (tc, 0)."""
    if rot:
        c, s = math.cos(math.radians(rot)), math.sin(math.radians(rot))
        u, v = t - tc, n
        t, n = c * u + s * v + tc, -s * u + c * v                   # coordinates in the rotated spine's frame
    V = G['verts']; h = np.interp(t, V[:, 0], V[:, 1])
    return t, n - h


def wls(X, y, e, passes):
    s2 = 0.0
    for _ in range(passes):
        w = 1.0 / (e ** 2 + s2); XtW = X.T * w
        cov = np.linalg.inv(XtW @ X); beta = cov @ (XtW @ y); r = y - X @ beta
        s2 = max(0.0, float(np.sum(r ** 2) / (len(y) - X.shape[1]) - np.mean(e ** 2)))
    return beta, np.sqrt(np.diag(cov)), math.sqrt(s2)


def window(G, t, d):
    return (np.abs(d) > CFG['dmin']) & (np.abs(d) <= CFG['dmax']) & (t >= CFG['tmin']) & (t <= G['L'] + CFG['tpad'])


def clip(rm, m):
    med = np.median(rm[m]); mad = np.median(np.abs(rm[m] - med))
    return m & (np.abs(rm - med) <= CFG['clip'] * mad)


def model_z(t, d, rm, e, m):
    sg = np.sign(d); cols = [np.ones(m.sum()), t[m], d[m]]
    for a, c in CFG['zones']:
        cols.append((sg * ((np.abs(d) > a) & (np.abs(d) <= c)))[m])
    X = np.stack(cols, 1); beta, err, s = wls(X, rm[m], e[m], CFG['passes'])
    return dict(n=int(m.sum()), a=beta[3:].tolist(), e=err[3:].tolist(), c=beta[:3].tolist(), s=s)


def model_c(t, d, rm, e, m, E, Ebg):
    sg = np.sign(d)
    X = np.stack([np.ones(m.sum()), t[m], d[m], sg[m], (sg * (E - Ebg))[m]], 1)
    beta, err, s = wls(X, rm[m], e[m], CFG['passes'])
    return dict(n=int(m.sum()), A=float(beta[3]), eA=float(err[3]), K=float(beta[4]), eK=float(err[4]), s=s)


def scan(t, d, rm, e, m):
    out = []
    for d0 in np.round(np.arange(CFG['scan'][0], CFG['scan'][1] + 1e-9, CFG['scan'][2]), 2):
        st = np.sign(d - d0); st[st == 0] = 1
        X = np.stack([np.ones(m.sum()), t[m], d[m], st[m]], 1)
        if min((st[m] > 0).sum(), (st[m] < 0).sum()) < 5:
            continue
        beta, err, s = wls(X, rm[m], e[m], CFG['passes']); r = rm[m] - X @ beta
        out.append((float(d0), float(beta[3]), float(np.sum(r ** 2 / (e[m] ** 2 + s ** 2)))))
    best = min(out, key=lambda z: z[2])
    return dict(best_d0=best[0], best_amp=best[1], profile=out)


def analyse(G, l, b, rm, e, E=None, with_null=True, with_c=False):
    t, d = spine_d(G, *tn(G, l, b)); m = clip(rm, window(G, t, d))
    out = dict(Z=model_z(t, d, rm, e, m))
    if with_c:
        mo = m & (np.abs(d) > 1.0); Ebg = float(np.median(E[mo])); out['C'] = model_c(t, d, rm, e, m, E, Ebg); out['C']['E_bg'] = Ebg
    if with_null:
        T0, N0 = tn(G, l, b); nz, nc = [], []
        for tc in CFG['rot_t']:
            for rot in CFG['rot_deg']:
                tr, dr = spine_d(G, T0, N0, rot, tc); mr = clip(rm, window(G, tr, dr))
                if min((dr[mr] > 0).sum(), (dr[mr] < 0).sum()) < 10:
                    continue
                z = model_z(tr, dr, rm, e, mr); nz.append([z['a'][0] / z['e'][0], z['n']])
                if with_c:
                    c = model_c(tr, dr, rm, e, mr, E, out['C']['E_bg']); nc.append([c['A'] / c['eA'], c['K'] / c['eK']])
        nz = np.array(nz); k1 = max(1.0, float(np.sqrt(np.mean(nz[:, 0] ** 2))))
        out['null'] = dict(n_placements=len(nz), t1_values=nz[:, 0].round(3).tolist(), n_values=nz[:, 1].astype(int).tolist(), k1=k1)
        a1, e1 = out['Z']['a'][0], out['Z']['e'][0]; out['t1'] = a1 / (k1 * e1); out['a1_95'] = a1 + 1.645 * k1 * e1
        if with_c:
            nc = np.array(nc); kA = max(1.0, float(np.sqrt(np.mean(nc[:, 0] ** 2)))); kK = max(1.0, float(np.sqrt(np.mean(nc[:, 1] ** 2))))
            out['null'].update(kA=kA, kK=kK, tA_values=nc[:, 0].round(3).tolist(), tK_values=nc[:, 1].round(3).tolist())
            out['C'].update(tA=out['C']['A'] / (kA * out['C']['eA']), tK=out['C']['K'] / (kK * out['C']['eK']))
    return out, t, d, m


def decide(o):
    a1 = o['Z']['a'][0]
    if a1 > 0 and o['t1'] >= CFG['seen']:
        return 'a sharp step on the spine (seen)'
    if o['t1'] < CFG['notseen'] and o['a1_95'] < CFG['half']:
        return 'no sharp step on the spine (not seen)'
    return 'unresolved'


def shape(o):
    c = o['C']
    if c['tK'] >= 2 and abs(c['tA']) < 2:
        return 'confined to the cloud\'s column'
    if c['tA'] >= 2 and abs(c['tK']) < 2:
        return 'extends beyond the cloud\'s column'
    return 'undecided'


def sfd(l, b):
    m = hp.read_map(os.path.join(ROOT, 'data', 'sfd-ebv', 'lambda_sfd_ebv.fits'))
    return hp.get_interp_val(m, l, b, lonlat=True)


def vla_positions():
    raw = urllib.request.urlopen(PO.URL, timeout=120).read().decode('utf-8', 'replace')
    rows = [r.split('\t') for r in raw.splitlines() if r and not r.startswith('#')]
    hdr = rows[0]; data = [r for r in rows[2:] if len(r) >= 3 and r[0].strip().startswith('J')]
    ra = np.array([float(r[hdr.index('RAJ2000')]) for r in data]); de = np.array([float(r[hdr.index('DEJ2000')]) for r in data])
    return ra, de


def synth_field(G, t, n, g, rms):
    """Kolmogorov-like random field on the frame from random plane waves (scales 0.1-5 deg), scaled to rms."""
    nk = 400; kmin, kmax = 2 * math.pi / 5.0, 2 * math.pi / 0.1
    u = g.uniform(0, 1, nk); k = kmin * (kmax / kmin) ** u                  # log-uniform k
    amp = k ** (-1.0 / 3.0)                                                  # variance per ln k ~ k^-2/3: structure function ~ theta^(2/3)
    ph = g.uniform(0, 2 * math.pi, nk); th = g.uniform(0, math.pi, nk)
    f = np.zeros_like(t)
    for kk, aa, pp, tt in zip(k, amp, ph, th):
        f += aa * np.cos(kk * (t * math.cos(tt) + n * math.sin(tt)) + pp)
    return f * rms / f.std()


def synthetic():
    t0 = time.time(); G = geometry(); ra, de = vla_positions(); l, b = PO.gal(ra, de); T, N = tn(G, l, b)
    g = np.random.default_rng(CFG['seed']); res = {}
    t_, d_ = spine_d(G, T, N)
    for A0 in (0.0, 10.0, 20.0):
        rows = []
        for k in range(CFG['nsyn']):
            e = np.exp(g.normal(math.log(0.8), 0.8, len(ra)))
            rm = 38 + g.normal(0, 3) * T + g.normal(0, 3) * N + synth_field(G, T, N, g, CFG['rms_syn']) + g.normal(0, e) + A0 * np.sign(d_)
            o, *_ = analyse(G, l, b, rm, e)
            rows.append([o['Z']['a'][0], o['Z']['e'][0], o['null']['k1'], o['t1'], o['a1_95'], decide(o)])
        a = np.array([r[:5] for r in rows], float); dec = [r[5] for r in rows]
        res['A%d' % A0] = dict(a1_median=float(np.median(a[:, 0])), a1_sd=float(a[:, 0].std()), e1_median=float(np.median(a[:, 1])),
                               k1_median=float(np.median(a[:, 2])), t1_median=float(np.median(a[:, 3])),
                               frac={s: dec.count(s) / len(dec) for s in set(dec)})
        print('A0', A0, json.dumps(res['A%d' % A0]), flush=True)
    note = 'A0 multiplies sgn(d) (half the jump across the spine), as A does in Entries 161-166; a1 estimates A0.'
    E = sfd(l, b); sh = synthetic_shape(G, l, b, T, N, E, g)
    out = dict(cfg=CFG, note=note, vertices_td=G['verts'].round(4).tolist(), results=res, shape=sh, seconds=round(time.time() - t0))
    json.dump(out, open(os.path.join(HERE, 'synthetic.json'), 'w'), indent=1)


def synthetic_shape(G, l, b, T, N, E, g, n=100):
    """Model C on synthetic skies: a flat step (A0 = 20) or a column-tracking reversal (K0 sgn(d) (E - E_bg), mean 20 within 0.5 deg)."""
    t_, d_ = spine_d(G, T, N); mo = (np.abs(d_) > 1.0) & (np.abs(d_) <= 2.0); Ebg = float(np.median(E[mo]))
    inner = (np.abs(d_) > 0.05) & (np.abs(d_) <= 0.5); K0 = 20.0 / max(1e-3, float(np.mean(E[inner] - Ebg)))
    out = {}
    for name in ('flat', 'column'):
        dec = []
        for k in range(n):
            e = np.exp(g.normal(math.log(0.8), 0.8, len(T)))
            sig = 20.0 * np.sign(d_) if name == 'flat' else K0 * np.sign(d_) * (E - Ebg)
            rm = 38 + g.normal(0, 3) * T + g.normal(0, 3) * N + synth_field(G, T, N, g, CFG['rms_syn']) + g.normal(0, e) + sig
            o, *_ = analyse(G, l, b, rm, e, E=E, with_c=True)
            dec.append(shape(o) if decide(o).startswith('a sharp') else 'not seen: ' + decide(o))
        out[name] = {s: dec.count(s) / len(dec) for s in set(dec)}
        print('shape', name, json.dumps(out[name]), flush=True)
    return dict(K0=K0, E_bg=Ebg, results=out)


def fetch():
    os.makedirs(os.path.dirname(DATA), exist_ok=True)
    if not os.path.exists(DATA):
        raw = urllib.request.urlopen(URL, timeout=180).read()
        open(DATA, 'wb').write(raw)
    raw = open(DATA, 'rb').read()
    info = dict(path=os.path.relpath(DATA, ROOT), url=URL, bytes=len(raw), sha256=hashlib.sha256(raw).hexdigest())
    rows = [r.split('\t') for r in raw.decode('utf-8', 'replace').splitlines() if r and not r.startswith('#')]
    hdr = [h.strip() for h in rows[0]]; data = [r for r in rows[2:] if len(r) >= len(hdr) - 1 and r[hdr.index('VCPMC')].strip().startswith('J')]
    col = lambda k, f=float: np.array([f(r[hdr.index(k)]) if r[hdr.index(k)].strip() != '' else np.nan for r in data])
    T = dict(id=[r[hdr.index('VCPMC')].strip() for r in data], ra=col('RAJ2000'), dec=col('DEJ2000'), rm=col('RM'), e=col('e_RM'),
             F1=col('F1'), F2=col('F2'))
    return T, info


def run():
    t0 = time.time(); G = geometry(); T, info = fetch(); l, b = PO.gal(T['ra'], T['dec']); E = sfd(l, b)
    out = dict(cfg=CFG, data=info, n_rows=len(T['rm']), vertices_td=G['verts'].round(4).tolist())
    o, t, d, m = analyse(G, l, b, T['rm'], T['e'], E=E, with_c=True)
    out['primary'] = o; out['decision'] = decide(o)
    out['shape'] = shape(o) if out['decision'].startswith('a sharp') else 'not read (step not seen)'
    print('primary', json.dumps(o['Z']), 't1', o['t1'], 'k1', o['null']['k1'], out['decision'], flush=True)
    print('C', json.dumps(o['C']), out['shape'], flush=True)
    rep = {}
    rep['scan'] = scan(t, d, T['rm'], T['e'], m)
    for name, keep in (('no_F2', T['F2'] != 1), ('F1_zero', T['F1'] == 0)):
        oo, *_ = analyse(G, l[keep], b[keep], T['rm'][keep], T['e'][keep])
        rep[name] = dict(Z=oo['Z'], k1=oo['null']['k1'], t1=oo['t1'], a1_95=oo['a1_95'])
    # zone profile in the window, binned (for the figure): median residual from the plane fit without zones, per 0.25 deg of d
    X = np.stack([np.ones(m.sum()), t[m], d[m]], 1); beta, err, s = wls(X, T['rm'][m], T['e'][m], CFG['passes'])
    r = T['rm'][m] - X @ beta; dm = d[m]; edges = np.arange(-2.0, 2.0001, 0.25)
    rep['profile'] = [[float(a), float(c), int(((dm > a) & (dm <= c)).sum()), float(np.median(r[(dm > a) & (dm <= c)])) if ((dm > a) & (dm <= c)).sum() >= 3 else None]
                      for a, c in zip(edges[:-1], edges[1:])]
    # SPICE-RACS DR2 in the same windows, within the VLA grid's t range
    sys.path.insert(0, os.path.join(ROOT, 'entries', '176-cluster-faraday-profile'))
    import cluster_rm as CR
    src = CR.load_spice()[1]
    ts_, ns_ = tn(G, src['l'], src['b']); tmax = float(t.max()) + 0.25
    near = (ts_ >= CFG['tmin']) & (ts_ <= tmax) & (np.abs(ns_) <= 3.5)
    oo, ts2, ds2, ms2 = analyse(G, src['l'][near], src['b'][near], src['rm'][near], src['e'][near])
    rep['spice'] = dict(t_max=tmax, Z=oo['Z'], k1=oo['null']['k1'], t1=oo['t1'], a1_95=oo['a1_95'])
    # common sources within 15 arcsec
    from scipy.spatial import cKDTree
    vv = hp.ang2vec(T['ra'], T['dec'], lonlat=True); sv = hp.ang2vec(src['ra'][near], src['dec'][near], lonlat=True)
    dist, j = cKDTree(sv).query(vv); sep = 2 * np.degrees(np.arcsin(np.clip(dist / 2, 0, 1))) * 3600
    mm = sep <= 15; D = T['rm'][mm] - src['rm'][near][j[mm]]; eD = np.hypot(T['e'][mm], src['e'][near][j[mm]])
    rep['vla_minus_spice'] = dict(n=int(mm.sum()), median=float(np.median(D)) if mm.any() else None,
                                  mad_scaled=float(1.4826 * np.median(np.abs(D - np.median(D)))) if mm.any() else None,
                                  median_err=float(np.median(eD)) if mm.any() else None, pairs=[[T['id'][i], float(x)] for i, x in zip(np.nonzero(mm)[0], D)])
    for k, v in rep.items():
        if k not in ('scan', 'profile'):
            print(k, json.dumps(v)[:400], flush=True)
    print('scan best', rep['scan']['best_d0'], rep['scan']['best_amp'], flush=True)
    out['reported'] = rep; out['seconds'] = round(time.time() - t0)
    json.dump(out, open(os.path.join(HERE, 'results.json'), 'w'), indent=1)


if __name__ == '__main__':
    {'synthetic': synthetic, 'run': run}[sys.argv[1] if len(sys.argv) > 1 else 'synthetic']()
