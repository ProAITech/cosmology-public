"""Workbench Entry 195: currents along cosmic-web filaments, the sign-step test of Entries 13, 15 and 68, on SPICE-RACS DR2.

A straight current I along a filament spine wraps a field around it; behind the filament's gas the rotation measure steps
from -S to +S across the spine.  Rest frame: S = 0.1652 rad/m^2 per 1e17 A at n_e = 1e-5 cm^-3 (Entry 68's AMP18 / 10); the
observed step is S g / (1+z)^2, with g the share of the sight line's path inside the filament (Entry 68's geometry).  In
rotation units the gas density cancels against the field LOFAR inferred with the same density (Entry 69), so every result is
also quoted as a share of the 0.71 rad/m^2 of extra rotation per filament (Carretti et al. 2022).

Data (nothing else is read):
  SPICE-RACS DR2 (Thomson et al. 2026): data/spice-racs-dr2/spice-racs.dr2.fits.gz through Entry 171's row cache
      entries/171-spice-faraday-redshift/work/spice_rm.npz (four flags clear, finite RM and error), merged per source_id
      by Entry 166's inverse-variance mean (entries/176-cluster-faraday-profile/cluster_rm.py: merge_sources).
  Tempel et al. (2014) filament points: VizieR J/MNRAS/438/3465/table2 (ID, IDpt, Npts, Len, x, y, z, D, dx, dy, dz, vmap,
      fden, fori; x, y, z, D in Mpc/h in the SDSS survey frame), saved at data/tempel-filaments/table2.tsv from
      https://vizier.cfa.harvard.edu/viz-bin/asu-tsv?-source=J/MNRAS/438/3465/table2&-out.all&-out.max=unlimited

Method: Entry 68's code (code/filament_spice.js) ported line by line: the SDSS survey-frame unit vectors, the association of
sources with spine points within 1.6 Rh and then |p| < Rh, the orientation toward the denser end from fden at the ends,
endpoints and near-line-of-sight segments skipped (|t x n| < 0.2), the leave-one-out median foreground within Rfg degrees
(at least 4 neighbours) with |residual| < 20 rad/m^2, the statistics B (single sources, oriented), P (pairs across the
spine within thetaMax, raw RM) and Q (orientation-free), the null from random flips (filament orientation for B and P,
single-source sides for Q), eight shifted-sky controls, and injection through the whole chain with the foreground rebuilt.

Usage, from the repository root:
  .venv/bin/python -I entries/195-filament-currents-dr2/filaments_dr2.py validate    the port against Entry 68's JavaScript
  .venv/bin/python -I entries/195-filament-currents-dr2/filaments_dr2.py geometry    positions only: crossings, pairs
  .venv/bin/python -I entries/195-filament-currents-dr2/filaments_dr2.py synthetic   power on synthetic RMs (no real RM)
  .venv/bin/python -I entries/195-filament-currents-dr2/filaments_dr2.py run         the frozen test (Workbench 195)
"""
import json
import math
import os
import sys
import time

import numpy as np
from scipy.spatial import cKDTree

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.abspath(os.path.join(HERE, '..', '..'))
CACHE = os.path.join(ROOT, 'entries', '171-spice-faraday-redshift', 'work', 'spice_rm.npz')
FILS = os.path.join(ROOT, 'data', 'tempel-filaments', 'table2.tsv')
D2R = math.pi / 180
NODE, INCL = 95 * D2R, 32.5 * D2R
H = 2997.9                     # c/H0 in Mpc/h
AMP17 = 0.1652                 # rest-frame step, rad/m^2 per 1e17 A at n_e = 1e-5 cm^-3
FIL_ROT = 0.71                 # rad/m^2 of extra rotation per filament (Carretti et al. 2022)
CFG = dict(Rh=0.7, thetaMax=1.0, Rfg=1.0, minN=4, clip=20.0, bmin=25.0, nnull=1000, seed=20261195,
           shifts=[-50, -38, -26, -14, 14, 26, 38, 50])


def nvec(ra, dec):
    """Unit vectors in the SDSS survey frame (Entry 68's nvec)."""
    r, d = (np.asarray(ra) * D2R - NODE), np.asarray(dec) * D2R
    x, y, z = np.cos(r) * np.cos(d), np.sin(r) * np.cos(d), np.sin(d)
    lam, eta = -np.arcsin(np.clip(x, -1, 1)), np.arctan2(z, y) - INCL
    return np.stack([-np.sin(lam), np.cos(lam) * np.cos(eta), np.cos(lam) * np.sin(eta)], -1)


def eq_unit(ra, dec):
    r, d = np.asarray(ra) * D2R, np.asarray(dec) * D2R
    return np.stack([np.cos(d) * np.cos(r), np.cos(d) * np.sin(r), np.sin(d)], -1)


def galactic_b(ra, dec):
    ngp = eq_unit(192.85948, 27.12825)
    return np.degrees(np.arcsin(np.clip(eq_unit(ra, dec) @ ngp, -1, 1)))


def load_sources(read_rm):
    """DR2 merged per source_id (Entry 166's merge).  With read_rm False the RM column is not touched."""
    z = np.load(CACHE)
    sid = z['source_id']
    u, inv = np.unique(sid, return_inverse=True)
    first = np.zeros(len(u), dtype=int); first[inv[::-1]] = np.arange(len(sid))[::-1]
    ra, dec = z['ra'][first], z['dec'][first]
    src = dict(ra=ra, dec=dec, b=galactic_b(ra, dec))
    if read_rm:
        w = 1.0 / z['rm_err'] ** 2
        sw = np.bincount(inv, weights=w)
        src['rm'] = np.bincount(inv, weights=w * z['rm']) / sw
        src['e'] = 1.0 / np.sqrt(sw)
    keep = np.abs(src['b']) > CFG['bmin']
    return {k: v[keep] for k, v in src.items()}, dict(rows=int(len(sid)), sources=int(len(u)), kept_b=int(keep.sum()))


def load_filaments():
    """Filament points grouped by ID, sorted by IDpt: arrays x, y, z, D, dx, dy, dz, fden."""
    cols, rows = None, []
    with open(FILS, encoding='utf-8') as f:
        lines = [l.rstrip('\n') for l in f if l.strip() and not l.startswith('#')]
    cols = [c.strip() for c in lines[0].split('\t')]
    data = np.array([[float(v) for v in l.split('\t')] for l in lines[3:]])
    ix = {c: i for i, c in enumerate(cols)}
    order = np.lexsort((data[:, ix['IDpt']], data[:, ix['ID']]))
    data = data[order]
    fid = data[:, ix['ID']].astype(int)
    starts = np.r_[0, np.nonzero(np.diff(fid))[0] + 1]
    ends = np.r_[starts[1:], len(fid)]
    F = dict(fid=fid, P=data[:, [ix['x'], ix['y'], ix['z']]], D=data[:, ix['D']], T=data[:, [ix['dx'], ix['dy'], ix['dz']]],
             fden=data[:, ix['fden']], starts=starts, ends=ends)
    return F


def associate(F, n, Rh):
    """Entry 68's assoc(): for each (filament, source) the spine point nearest the sight line, then side, g and z."""
    tree = cKDTree(n)
    P, D = F['P'], F['D']
    # angular search radius of each point; chord for the KD-tree on unit vectors
    a = np.minimum(1.6 * Rh / D, math.pi)
    Pu = P / D[:, None]
    lists = tree.query_ball_point(Pu, 2 * np.sin(a / 2))
    out = []
    for f, (s, e) in enumerate(zip(F['starts'], F['ends'])):
        npt = e - s
        if npt < 3:
            continue
        k = min(3, npt // 2)
        fa, fb = F['fden'][s:s + k].sum(), F['fden'][e - k:e].sum()
        ev = P[e - 1] - P[s]
        if fa > fb:
            ev = -ev
        best = {}
        for j in range(s, e):
            L = lists[j]
            if not L:
                continue
            Pj = P[j]
            nn = n[L]
            dot = nn @ Pj
            dd = np.linalg.norm(Pj[None, :] - dot[:, None] * nn, axis=1)
            for si, dt, d_ in zip(L, dot, dd):
                if dt <= 0 or d_ >= 1.6 * Rh:
                    continue
                b = best.get(si)
                if b is None or d_ < b[0]:
                    best[si] = (d_, j)
        for si, (d_, j) in best.items():
            if j == s or j == e - 1:
                continue
            t = F['T'][j]
            if t @ ev < 0:
                t = -t
            c = np.cross(t, n[si])
            cn = np.linalg.norm(c)
            if cn < 0.2:
                continue
            p = P[j] @ c / cn
            if abs(p) >= Rh:
                continue
            g = math.atan(math.sqrt(Rh * Rh - p * p) / max(abs(p), 1e-6)) * 2 / math.pi
            out.append((f, si, 1.0 if p > 0 else -1.0, g, D[j] / H))
    A = np.array(out, dtype=float).reshape(-1, 5)
    return dict(fi=A[:, 0].astype(int), si=A[:, 1].astype(int), side=A[:, 2], g=A[:, 3], zf=A[:, 4])


def neighbours(n_eq, rad):
    tree = cKDTree(n_eq)
    L = tree.query_ball_point(n_eq, 2 * np.sin(rad * D2R / 2))
    return [np.array([j for j in l if j != i], dtype=int) for i, l in enumerate(L)]


def resid(x, L, minN, clip):
    r = np.full(len(x), np.nan)
    for i, l in enumerate(L):
        if len(l) >= minN:
            r[i] = x[i] - np.median(x[l])
    r[~(np.abs(r) < clip)] = np.nan
    return r


def statB(A, x, flip=None):
    v = x[A['si']]
    ok = np.isfinite(v)
    o = flip[A['fi']] if flip is not None else np.ones(len(v))
    return np.sum((o * A['side'] * A['g'] * v)[ok]) / np.sum(A['g'][ok] ** 2)


def pairs_of(A, n_eq, thetaMax):
    cm = math.cos(thetaMax * D2R)
    out = []
    by = {}
    for k in range(len(A['fi'])):
        by.setdefault(A['fi'][k], ([], []))[0 if A['side'][k] > 0 else 1].append(k)
    for f, (p, m) in by.items():
        for a in p:
            for b in m:
                i, j = A['si'][a], A['si'][b]
                if n_eq[i] @ n_eq[j] >= cm:
                    out.append((f, i, j, A['g'][a] + A['g'][b]))
    Pr = np.array(out, dtype=float).reshape(-1, 4)
    return dict(fi=Pr[:, 0].astype(int), i=Pr[:, 1].astype(int), j=Pr[:, 2].astype(int), w=Pr[:, 3])


def statP(Pr, x, flip=None):
    if len(Pr['fi']) == 0:
        return float('nan')
    o = flip[Pr['fi']] if flip is not None else 1.0
    return np.sum(o * Pr['w'] * (x[Pr['i']] - x[Pr['j']])) / np.sum(Pr['w'] ** 2)


def statQ(A, x, sides=None):
    v = x[A['si']]
    ok = np.isfinite(v)
    s = sides if sides is not None else 1.0
    term = (s * A['side'] * A['g'] * np.where(ok, v, 0.0))
    diag = (A['g'] * np.where(ok, v, 0.0)) ** 2
    nf = A['fi'].max() + 1 if len(A['fi']) else 1
    sf = np.bincount(A['fi'], weights=term, minlength=nf)
    df = np.bincount(A['fi'], weights=diag, minlength=nf)
    return float(np.sum(sf ** 2 - df) / np.sum((A['g'] ** 2)[ok]))


def inject(raw, A, I17, dirs=None):
    d = np.zeros(len(raw))
    o = dirs[A['fi']] if dirs is not None else 1.0
    np.add.at(d, A['si'], o * AMP17 * I17 * A['side'] * A['g'] / (1 + A['zf']) ** 2)
    return raw + d


def summary_geometry(A, Pr, nsrc):
    return dict(sources=int(nsrc), crossings=int(len(A['fi'])), cross_sources=int(len(np.unique(A['si']))),
                filaments=int(len(np.unique(A['fi']))), pairs=int(len(Pr['fi'])), pair_filaments=int(len(np.unique(Pr['fi']))),
                median_z=float(np.median(A['zf'])) if len(A['zf']) else None, median_g=float(np.median(A['g'])) if len(A['g']) else None)


def analyse(F, src, raw, rng, nnull):
    """Entry 68's analyse() on one sky.  raw: the RMs (real or synthetic)."""
    c = CFG
    n = nvec(src['ra'], src['dec']); n_eq = eq_unit(src['ra'], src['dec'])
    A = associate(F, n, c['Rh'])
    L = neighbours(n_eq, c['Rfg'])
    rrm = resid(raw, L, c['minN'], c['clip'])
    Pr = pairs_of(A, n_eq, c['thetaMax'])
    nf = len(F['starts'])
    res = summary_geometry(A, Pr, len(raw))
    res['with_resid'] = int(np.isfinite(rrm).sum())
    flips = rng.choice([-1.0, 1.0], size=(nnull, nf))
    sfl = rng.choice([-1.0, 1.0], size=(nnull, len(A['fi'])))
    res['B'] = float(statB(A, rrm)); res['B_sd'] = float(np.std([statB(A, rrm, f) for f in flips]))
    res['P'] = float(statP(Pr, raw)); res['P_sd'] = float(np.std([statP(Pr, raw, f) for f in flips]))
    res['Q'] = statQ(A, rrm)
    qn = np.array([statQ(A, rrm, s) for s in sfl])
    res['Q_mean0'], res['Q_sd'], res['Q_p'] = float(qn.mean()), float(qn.std()), float(np.mean(qn >= res['Q']))
    keep = np.isfinite(rrm)
    for I17 in (3, 10):
        # Amended before the rule was frozen (section 195): the response is measured as the data are analysed, with the
        # +-20 rad/m^2 clip applied to the injected sky.  Entry 68 kept the clipped set fixed, which ignores the truncation of
        # residuals that a current pushes past the clip and overstates the response (by ~25% on the synthetic skies).
        rw = inject(raw, A, I17)
        rr = resid(rw, L, c['minN'], c['clip'])
        rf = resid(rw, L, c['minN'], 1e9); rf[~keep] = np.nan
        dirs = rng.choice([-1.0, 1.0], size=nf)
        rw2 = inject(raw, A, I17, dirs)
        rr2 = resid(rw2, L, c['minN'], c['clip'])
        rf2 = resid(rw2, L, c['minN'], 1e9); rf2[~keep] = np.nan
        res['inj%d' % I17] = dict(dB=float(statB(A, rr) - res['B']), dP=float(statP(Pr, rw) - res['P']),
                                  dQ_random_dirs=float(statQ(A, rr2) - res['Q']),
                                  dB_fixed_mask=float(statB(A, rf) - res['B']), dQ_random_dirs_fixed_mask=float(statQ(A, rf2) - res['Q']))
    res['respB'] = res['inj10']['dB'] / 10; res['respP'] = res['inj10']['dP'] / 10
    return res, A, Pr, L, rrm


def controls(F, src, raw):
    c = CFG
    n_eq = eq_unit(src['ra'], src['dec'])
    L = neighbours(n_eq, c['Rfg'])
    rrm = resid(raw, L, c['minN'], c['clip'])
    out = []
    for sh in c['shifts']:
        A = associate(F, nvec(src['ra'] + sh, src['dec']), c['Rh'])
        n_sh = eq_unit(src['ra'] + sh, src['dec'])
        Pr = pairs_of(A, n_sh, c['thetaMax'])
        out.append(dict(shift=sh, crossings=int(len(A['fi'])), pairs=int(len(Pr['fi'])), B=float(statB(A, rrm)),
                        P=float(statP(Pr, raw)), Q=float(statQ(A, rrm))))
    return out


def readings(res, ctrl):
    """Currents in 1e17 A and rest-frame steps; the error is the larger of the flips and the controls' rms (Entry 68)."""
    rmsB = float(np.sqrt(np.mean([c_['B'] ** 2 for c_ in ctrl]))) if ctrl else 0.0
    sdB = max(res['B_sd'], rmsB)
    I, sI = res['B'] / res['respB'], sdB / res['respB']
    lim = max(I, 0) + 2 * sI
    q10 = res['inj10']['dQ_random_dirs']
    limQ = 10 * math.sqrt(max(res['Q'] - res['Q_mean0'] + 2 * res['Q_sd'], 2 * res['Q_sd']) / max(q10, 1e-9))
    return dict(B_sd_used=sdB, B_ctrl_rms=rmsB, I17=I, I17_sd=sI, t=I / sI, lim17=lim, step_rf=lim * AMP17, share=lim * AMP17 / FIL_ROT,
                Q_t=(res['Q'] - res['Q_mean0']) / res['Q_sd'], Q_p=res['Q_p'], limQ17=limQ, stepQ_rf=limQ * AMP17, shareQ=limQ * AMP17 / FIL_ROT)


def subset_reading(A, L, raw, rrm, sel, rng, nnull=300):
    """The node-oriented current from the crossings in sel only: flips error, response with the clip (as in analyse)."""
    S = {k: v[sel] for k, v in A.items()}
    if len(S['fi']) == 0:
        return None
    nf = A['fi'].max() + 1
    B = statB(S, rrm)
    sd = float(np.std([statB(S, rrm, f) for f in rng.choice([-1.0, 1.0], size=(nnull, nf))]))
    rr = resid(inject(raw, A, 10), L, CFG['minN'], CFG['clip'])
    resp = (statB(S, rr) - B) / 10
    I, sI = B / resp, sd / resp
    return dict(crossings=int(len(S['fi'])), I17=float(I), I17_sd=float(sI), lim17=float(max(I, 0) + 2 * sI),
                share=float((max(I, 0) + 2 * sI) * AMP17 / FIL_ROT), resp=float(resp))


def reported(F, src, raw, A, L, rrm, rng):
    """Reported only, not deciding (section 195, rule 6)."""
    rep = {}
    edges = np.quantile(A['zf'], [1 / 3, 2 / 3])
    rep['z_edges'] = [float(e) for e in edges]
    for name, sel in (('near_third', A['zf'] < edges[0]), ('mid_third', (A['zf'] >= edges[0]) & (A['zf'] < edges[1])),
                      ('far_third', A['zf'] >= edges[1]), ('dec_ge_15', src['dec'][A['si']] >= 15), ('dec_lt_15', src['dec'][A['si']] < 15)):
        rep[name] = subset_reading(A, L, raw, rrm, sel, rng)
    for Rh in (0.5, 1.0):
        A2 = associate(F, nvec(src['ra'], src['dec']), Rh)
        save = CFG['Rh']; CFG['Rh'] = Rh
        rep['Rh_%.1f' % Rh] = subset_reading(A2, L, raw, rrm, np.ones(len(A2['fi']), bool), rng)
        CFG['Rh'] = save
    for Rfg in (0.7, 1.5):
        L2 = neighbours(eq_unit(src['ra'], src['dec']), Rfg)
        r2 = resid(raw, L2, CFG['minN'], CFG['clip'])
        rep['Rfg_%.1f' % Rfg] = subset_reading(A, L2, raw, r2, np.ones(len(A['fi']), bool), rng)
    return rep


def synthetic(F, src, rng, sigma=8.2, dof=4):
    """No real RM is read.  Student-t residual field (Entry 193's recipe, 1.4826 MAD = sigma) plus a smooth foreground."""
    t = rng.standard_t(dof, size=len(src['ra']))
    t = t / (1.4826 * np.median(np.abs(t - np.median(t)))) * sigma
    lon = np.radians(src['ra']); lat = np.radians(src['dec'])
    fg = 15 * np.sin(2 * lon) * np.cos(lat) + 10 * np.sin(lat)          # a smooth large-scale foreground, rad/m^2
    return t + fg


def main(mode):
    t0 = time.time()
    rng = np.random.default_rng(CFG['seed'])
    F = load_filaments()
    out = dict(config=CFG, filaments_total=int(len(F['starts'])), points=int(len(F['fid'])))
    if mode == 'validate':
        # Entry 68's JavaScript (filament_spice.js, sha256 5dd6312a...) run on 3 December 2026 in a browser tab on the same
        # VizieR table and this deterministic lattice gave the reference below.  The port must reproduce it exactly.
        ref = dict(kept=25410, crossings=55511, sources=19016, fil=6920, sumG=35412.9205, sumSG=-146.3954, sumZ=2376.81595,
                   pairs=93271, sumW=130224.5654)
        phi, phi2 = (math.sqrt(5) - 1) / 2, math.sqrt(2) - 1
        i = np.arange(30000)
        ra = np.round(105 + 165 * ((i * phi) % 1), 6); dec = np.round(-12 + 62 * ((i * phi2) % 1), 6)
        ngp = np.array([-0.8676660, -0.1980764, 0.4559840])
        b = np.degrees(np.arcsin(eq_unit(ra, dec) @ ngp))
        k = np.abs(b) > 25
        ra, dec = ra[k], dec[k]
        A = associate(F, nvec(ra, dec), 0.7)
        Pr = pairs_of(A, eq_unit(ra, dec), 1.0)
        got = dict(kept=int(k.sum()), crossings=int(len(A['fi'])), sources=int(len(np.unique(A['si']))), fil=int(len(np.unique(A['fi']))),
                   sumG=round(float(A['g'].sum()), 4), sumSG=round(float((A['side'] * A['g']).sum()), 4), sumZ=round(float(A['zf'].sum()), 5),
                   pairs=int(len(Pr['fi'])), sumW=round(float(Pr['w'].sum()), 4))
        out.update(reference=ref, port=got, match={kk: (abs(got[kk] - ref[kk]) <= 1e-3 * max(1, abs(ref[kk]))) for kk in ref})
    elif mode == 'geometry':
        src, info = load_sources(read_rm=False)
        n = nvec(src['ra'], src['dec']); n_eq = eq_unit(src['ra'], src['dec'])
        A = associate(F, n, CFG['Rh']); Pr = pairs_of(A, n_eq, CFG['thetaMax'])
        out.update(info=info, geometry=summary_geometry(A, Pr, len(src['ra'])))
    elif mode == 'synthetic':
        src, info = load_sources(read_rm=False)
        cases = {}
        for label, I17, dirs_random in (('none', 0, False), ('node_1e17', 1, False), ('node_2e17', 2, False), ('random_dirs_3e17', 3, True)):
            runs = []
            for k in range(3):
                raw = synthetic(F, src, rng)
                if I17:
                    n = nvec(src['ra'], src['dec'])
                    A = associate(F, n, CFG['Rh'])
                    dirs = rng.choice([-1.0, 1.0], size=len(F['starts'])) if dirs_random else None
                    raw = inject(raw, A, I17, dirs)
                res, *_ = analyse(F, src, raw, rng, 200)
                r = readings(res, [])
                runs.append(dict(B=res['B'], B_sd=res['B_sd'], respB=res['respB'], I17=r['I17'], I17_sd=r['I17_sd'], lim17=r['lim17'],
                                 share=r['share'], Q_t=r['Q_t'], limQ17=r['limQ17'], shareQ=r['shareQ'], crossings=res['crossings']))
            cases[label] = runs
        out.update(info=info, synthetic=cases)
    elif mode == 'run':
        src, info = load_sources(read_rm=True)
        res, A, Pr, L, rrm = analyse(F, src, src['rm'], rng, CFG['nnull'])
        ctrl = controls(F, src, src['rm'])
        out.update(info=info, result=res, controls=ctrl, readings=readings(res, ctrl))
        out['reported'] = reported(F, src, src['rm'], A, L, rrm, rng)
    out['seconds'] = round(time.time() - t0)
    path = os.path.join(HERE, {'validate': 'validate.json', 'geometry': 'geometry.json', 'synthetic': 'synthetic.json', 'run': 'results.json'}[mode])
    json.dump(out, open(path, 'w'), indent=1, default=float)
    print(json.dumps(out, default=float)[:3000])


if __name__ == '__main__':
    main(sys.argv[1] if len(sys.argv) > 1 else 'geometry')
