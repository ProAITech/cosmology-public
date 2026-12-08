# -*- coding: utf-8 -*-
"""Workbench Entry 215: do the bridges between pairs of galaxy clusters carry Faraday rotation?  SPICE-RACS DR2 sight lines
between physical pairs of eRASS1 clusters, beyond the clusters themselves, against the same geometry turned in Galactic longitude.

One inter-cluster filament has a measured field: the X-ray bridge between Abell 3667 and Abell 3651, with an RM dispersion excess
of 6.9 +- 3.6 rad/m^2 (about 48 rad^2/m^4; Stuardi et al. 2026; Entry 212).  Three nearby superclusters give 2.5 +- 0.5 rad^2/m^4
in filaments at 144 MHz and 1.4 GHz (Pignataro et al. 2025).  Is the A3667-A3651 bridge typical?
Clusters: eRASS1 (Bulbul et al. 2024), PCONT < 0.5, z >= 0.03, R500 from the catalogue.
Pairs: projected separation 3-15 Mpc (proper, at the mean redshift); physical if |dz| <= 0.005 (1 + z), projected (unrelated, a
  control) if |dz| >= 0.05.
Sight lines: SPICE-RACS DR2 sources merged as in Entry 176, |b| >= 20 deg, dRM = RM minus the median RM of other sources within 3 deg
  (at least 10); a bridge sight line lies within 1 Mpc of the segment joining the two centres, between them, and beyond 2 theta500
  of every kept cluster (real or, in a rotation, turned).
Statistic: V = (1.4826 MAD of dRM)^2 - mean(e^2) over the bridge sight lines (Entry 176's).  Null: the cluster list turned in
  Galactic longitude by 500 random angles in [10, 350] deg, pairs kept, the same exclusions; E = V - mean(V_rot), t = E / sd(V_rot).
Decision (frozen in Workbench section 215):  t >= 3: bridges carry Faraday rotation (seen).
  t < 2 and E + 1.645 sd < 24 rad^2/m^4: not seen; the mean bridge carries under half the A3667-A3651 excess.
  otherwise: unresolved.
Reported, not deciding: the projected pairs (same geometry, no physical filament) and physical minus projected; pairs at z < 0.1;
  pairs with both M500 >= 1e14 Msun; bridge half-width 0.5 Mpc; pairs with both redshifts spectroscopic; a 1 deg foreground; field
  strengths for given density, path and reversal length.
Mode 'synthetic' (run before the rule; no rotation measure used): dRM replaced by a heavy-tailed synthetic sky with the real errors
  (Student t, 3 degrees of freedom, scaled to V = 70 rad^2/m^4 in the field), extra Gaussian variance A in the real-geometry
  bridges (A = 0, 24, 48), 100 skies each, against 200 rotations: false-positive rate and power.
Data: SPICE-RACS DR2 via Entry 171's cache (entries/171-spice-faraday-redshift/work/spice_rm.npz; source and checksum in Entry 171's
  README); data/erass1-clusters/erass1cl_primary_v3.2.fits (Entry 176's README).
Run from the repository root:  .venv/bin/python -I entries/215-bridge-faraday/bridge_rm.py synthetic | run
"""
import json, math, os, sys, time
import numpy as np
from scipy.spatial import cKDTree
HERE = os.path.dirname(os.path.abspath(__file__)); ROOT = os.path.abspath(os.path.join(HERE, '..', '..'))
sys.path.insert(0, os.path.join(ROOT, 'entries', '176-cluster-faraday-profile'))
import cluster_rm as C
from astropy.io import fits

D2R = math.pi / 180
CFG = dict(pcont=0.5, zmin=0.03, smin=3.0, smax=15.0, dz_phys=0.005, dz_proj=0.05, width=1.0, excl=2.0, bcut=20.0, fg=3.0, min_neigh=10,
           nrot=500, seed=20261215, half=24.0, nsyn=100, nrot_syn=200, Vfield=70.0)


def unitv(l, b):
    l, b = np.radians(l), np.radians(b)
    return np.stack([np.cos(b) * np.cos(l), np.cos(b) * np.sin(l), np.sin(b)], -1)


def clusters():
    with fits.open(os.path.join(ROOT, 'data', 'erass1-clusters', 'erass1cl_primary_v3.2.fits'), memmap=True) as h:
        d = h[1].data
        ra, dec, z = (np.asarray(d[k], float) for k in ('RA', 'DEC', 'BEST_Z'))
        pc, r500, m500 = (np.asarray(d[k], float) for k in ('PCONT', 'R500', 'M500'))
        zt = np.char.strip(np.asarray(d['BEST_Z_TYPE']).astype(str))
    ok = np.isfinite(ra) & np.isfinite(z) & np.isfinite(r500) & (pc < CFG['pcont']) & (z >= CFG['zmin']) & (r500 > 0)
    z = z[ok]; DA = C.ang_diam_Mpc(z); l, b = C.galactic(ra[ok], dec[ok])
    return dict(l=l, b=b, z=z, DA=DA, th=r500[ok] / 1000.0 / DA / D2R, m500=m500[ok], spec=np.array([t != 'photo_z' for t in zt[ok]]))


def pairs(cl):
    V = unitv(cl['l'], cl['b']); tree = cKDTree(V); out = []
    for i in range(len(cl['z'])):
        rad = CFG['smax'] / cl['DA'][i] / D2R * 1.5
        for j in tree.query_ball_point(V[i], 2 * math.sin(min(rad, 60) * D2R / 2)):
            if j <= i:
                continue
            zm = 0.5 * (cl['z'][i] + cl['z'][j]); dam = float(C.ang_diam_Mpc(zm)[0])
            s = 2 * math.asin(min(1, np.linalg.norm(V[i] - V[j]) / 2)) * dam
            if not (CFG['smin'] <= s <= CFG['smax']):
                continue
            dz = abs(cl['z'][i] - cl['z'][j])
            kind = 'physical' if dz <= CFG['dz_phys'] * (1 + zm) else ('projected' if dz >= CFG['dz_proj'] else None)
            if kind:
                out.append(dict(i=i, j=j, zm=zm, s=s, dam=dam, kind=kind))
    return out


def bridge_index(S, stree, cl, P, shift=0.0, width=None, excl_extra=None):
    """Indices into S of sight lines in the bridges of pairs P, for the cluster list turned by `shift` in longitude."""
    width = width or CFG['width']
    V = unitv(np.mod(cl['l'] + shift, 360), cl['b'])
    SV = stree.data
    excl = np.zeros(len(S['d']), bool)
    for k, L in enumerate(stree.query_ball_point(V, 2 * np.sin(np.minimum(CFG['excl'] * cl['th'], 60) * D2R / 2))):
        excl[L] = True
    if excl_extra is not None:
        excl |= excl_extra
    hit = np.zeros(len(S['d']), bool)
    for p in P:
        a, c = V[p['i']], V[p['j']]
        mid = a + c; mid /= np.linalg.norm(mid)
        half = 2 * math.asin(min(1, np.linalg.norm(a - c) / 2)) / 2 + width / p['dam']
        L = np.asarray(stree.query_ball_point(mid, 2 * math.sin(half / 2)), int)
        if len(L) == 0:
            continue
        P3 = SV[L]; n = np.cross(a, c); n /= np.linalg.norm(n)
        dperp = np.abs(np.arcsin(np.clip(P3 @ n, -1, 1))) * p['dam']
        proj = P3 - np.outer(P3 @ n, n); proj /= np.linalg.norm(proj, axis=1)[:, None]
        tot = math.acos(np.clip(a @ c, -1, 1))
        between = np.abs(np.arccos(np.clip(proj @ a, -1, 1)) + np.arccos(np.clip(proj @ c, -1, 1)) - tot) < 1e-6
        sel = (dperp <= width) & between & ~excl[L]
        hit[L[sel]] = True
    return np.nonzero(hit)[0], excl


def test(S, stree, cl, P, nrot, seed, width=None, d=None, excl_real=None):
    d = S['d'] if d is None else d
    idx, ex_real = bridge_index(S, stree, cl, P, 0.0, width)
    V = C.V_of(d[idx], S['e'][idx])
    g = np.random.default_rng(seed); nv, nn = [], []
    for _ in range(nrot):
        ir, _ = bridge_index(S, stree, cl, P, g.uniform(10, 350), width, excl_extra=ex_real)
        nv.append(C.V_of(d[ir], S['e'][ir])); nn.append(len(ir))
    nv = np.array(nv); mu, sd = float(nv.mean()), float(nv.std(ddof=1))
    E = V - mu
    return dict(n=int(len(idx)), V=float(V), null_mean=mu, null_sd=sd, null_n=float(np.mean(nn)), E=float(E), t=float(E / sd), E95=float(E + 1.645 * sd))


def decide(r):
    if r['t'] >= 3:
        return 'bridges carry Faraday rotation (seen)'
    if r['t'] < 2 and r['E95'] < CFG['half']:
        return 'not seen: the mean bridge carries under half the A3667-A3651 excess'
    return 'unresolved'


def field_bounds(E95, deltas=(50, 100, 200), L_kpc=2000.0, lams=(100.0, 1000.0), z=0.1):
    """B (uG) at which a random single-scale field gives RM variance E95: sigma = 812/sqrt3 n_e B sqrt(L Lambda) / (1+z)^2."""
    out = {}
    for dl in deltas:
        ne = dl * 2.2e-7 * (1 + z) ** 3
        for lam in lams:
            s_per_uG = 812 / math.sqrt(3) * ne * math.sqrt(L_kpc * lam) / (1 + z) ** 2
            out['delta%d_Lambda%dkpc' % (dl, lam)] = (math.sqrt(max(E95, 0)) / s_per_uG) if s_per_uG > 0 else None
    return out


def load():
    src = C.load_spice()[1]
    S, info = C.sample(src, CFG['fg'], CFG['min_neigh'])
    stree = cKDTree(unitv(S['l'], S['b']))
    return src, S, stree


def synthetic():
    t0 = time.time()
    src, S, stree = load(); cl = clusters(); P = [p for p in pairs(cl) if p['kind'] == 'physical']
    idx, ex_real = bridge_index(S, stree, cl, P)
    g = np.random.default_rng(CFG['seed'] + 1)
    rot = [bridge_index(S, stree, cl, P, g.uniform(10, 350), excl_extra=ex_real)[0] for _ in range(CFG['nrot_syn'])]
    # scale of a t3 sky so that V (median-based) is Vfield
    tt = g.standard_t(3, 200000); scale = math.sqrt(CFG['Vfield']) / (1.4826 * np.median(np.abs(tt - np.median(tt))))
    res = {}
    for A in (0.0, 24.0, 48.0):
        ts, Es = [], []
        for k in range(CFG['nsyn']):
            d = scale * g.standard_t(3, len(S['d'])) + g.normal(0, S['e'])
            d[idx] += g.normal(0, math.sqrt(A), len(idx)) if A > 0 else 0
            V = C.V_of(d[idx], S['e'][idx]); nv = np.array([C.V_of(d[r], S['e'][r]) for r in rot])
            E = V - nv.mean(); sd = nv.std(ddof=1); ts.append(E / sd); Es.append(E)
        ts, Es = np.array(ts), np.array(Es)
        res['A%d' % A] = dict(t_median=float(np.median(ts)), frac_t_ge_3=float(np.mean(ts >= 3)), frac_t_ge_2=float(np.mean(ts >= 2)),
                              E_median=float(np.median(Es)), E_sd=float(np.std(Es)))
        print('A', A, json.dumps(res['A%d' % A]), flush=True)
    out = dict(cfg=CFG, n_pairs=len(P), n_bridge=int(len(idx)), rot_n_mean=float(np.mean([len(r) for r in rot])), results=res, seconds=round(time.time() - t0))
    json.dump(out, open(os.path.join(HERE, 'synthetic.json'), 'w'), indent=1)


def run():
    t0 = time.time()
    src, S, stree = load(); cl = clusters(); allp = pairs(cl)
    P = [p for p in allp if p['kind'] == 'physical']; Q = [p for p in allp if p['kind'] == 'projected']
    out = dict(cfg=CFG, n_clusters=int(len(cl['z'])), n_physical=len(P), n_projected=len(Q),
               physical_z_median=float(np.median([p['zm'] for p in P])), physical_sep_median=float(np.median([p['s'] for p in P])))
    r = test(S, stree, cl, P, CFG['nrot'], CFG['seed'])
    out['primary'] = r; out['decision'] = decide(r); out['field_bounds_uG'] = field_bounds(r['E95'])
    print('primary', json.dumps(r), out['decision'], flush=True)
    rep = {}
    rep['projected'] = test(S, stree, cl, Q, 200, CFG['seed'] + 2)
    rep['physical_minus_projected'] = dict(E=r['E'] - rep['projected']['E'], sd=math.hypot(r['null_sd'], rep['projected']['null_sd']))
    rep['z_lt_0.1'] = test(S, stree, cl, [p for p in P if p['zm'] < 0.1], 200, CFG['seed'] + 3)
    rep['massive'] = test(S, stree, cl, [p for p in P if cl['m500'][p['i']] >= 10 and cl['m500'][p['j']] >= 10], 200, CFG['seed'] + 4)
    rep['width_0.5'] = test(S, stree, cl, P, 200, CFG['seed'] + 5, width=0.5)
    rep['spec_both'] = test(S, stree, cl, [p for p in P if cl['spec'][p['i']] and cl['spec'][p['j']]], 200, CFG['seed'] + 6)
    S1, _ = C.sample(src, 1.0, 5); t1 = cKDTree(unitv(S1['l'], S1['b']))
    rep['foreground_1deg'] = test(S1, t1, cl, P, 200, CFG['seed'] + 7)
    for k, v in rep.items():
        print(k, json.dumps(v), flush=True)
    out['reported'] = rep; out['seconds'] = round(time.time() - t0)
    json.dump(out, open(os.path.join(HERE, 'results.json'), 'w'), indent=1)


if __name__ == '__main__':
    {'synthetic': synthetic, 'run': run}[sys.argv[1] if len(sys.argv) > 1 else 'synthetic']()
