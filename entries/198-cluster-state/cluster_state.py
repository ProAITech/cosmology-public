"""Workbench Entry 198: do disturbed galaxy clusters hold more Faraday rotation than relaxed ones?

Entry 176 found the rotation-measure scatter of SPICE-RACS DR2 sources raised inside R500 of 9,050 eRASS1 clusters (t = +9.8),
a field of about 2 uG at 0.75 R500.  If cluster fields are amplified by the turbulence that mergers drive, disturbed clusters
should hold more of it.  The literature leans that way, tentatively: a hint of more depolarization beyond 0.2 R500 in disturbed
Planck clusters (Osinga et al. 2022), a steeper RM-scatter profile in non-cool-core ones (Osinga et al. 2025), and larger RM
dispersion in unrelaxed clusters (Stasyszyn & de los Rios 2019).

Dynamical state: the offset between the X-ray position and the brightest cluster galaxy (eROMaPPer, Kluge et al. 2024), in
units of theta500.  Within cells of M500 tercile x redshift tercile, clusters at or above the cell's median offset are
'disturbed', the rest 'relaxed'.

Statistic: every source is assigned, as in Entry 176, to the cluster that is nearest in units of its theta500.  V_in(H) is
Entry 176's variance, (1.4826 MAD)^2 - <e^2>, of the sources within R500 of the clusters in half H.  Delta = V_in(disturbed) -
V_in(relaxed).  Null: 1,000 random half-splits of the clusters within the same cells (positions and sources unchanged).
Reported: each half's excess over its own rotated-cluster null (Entry 176's profile_test, 200 rotations).

Data (raw files are git-ignored under data/):
  data/erass1-clusters/erass1cl_primary_v3.2.fits    as Entry 176 (Bulbul et al. 2024).
  data/erass1-optical/eRASS1_clusters_optical.fits   eRASS1 optical cluster properties (Kluge et al. 2024), from
      https://erosita.mpe.mpg.de/dr1/AllSkySurveyData_dr1/Catalogues_dr1/KlugeM_DR1/eRASS1_clusters_optical.fits.tgz,
      1,633,062 bytes (tgz, sha256 b09a9431...), FITS 5,178,240 bytes (sha256 a7cfa311...), fetched 7 December 2026.
      Joined to the primary catalogue by DETUID (12,247 of 12,247).  Columns used: DETUID, RA, DEC, RADEC_ERR, RA_BCG, DEC_BCG,
      RA_OPT, DEC_OPT.
  data/spice-racs-dr2/spice-racs.dr2.fits.gz         through Entry 176's reader and cache.
Run from the repository root:
  .venv/bin/python -I entries/198-cluster-state/cluster_state.py synthetic   # synthetic RMs at the real positions
  .venv/bin/python -I entries/198-cluster-state/cluster_state.py run         # the frozen test
"""
import json, os, sys, time
import numpy as np
from scipy.spatial import cKDTree
HERE = os.path.dirname(os.path.abspath(__file__)); ROOT = os.path.abspath(os.path.join(HERE, '..', '..'))
sys.path.insert(0, os.path.join(ROOT, 'entries', '176-cluster-faraday-profile'))
import cluster_rm as c176                               # noqa: E402

OPT = os.path.join(ROOT, 'data', 'erass1-optical', 'eRASS1_clusters_optical.fits')
CFG = dict(seed=20261198, nshuf=1000, nrot=200, ranges=dict(A=[0.0, 1.0], A_out=[0.5, 1.0], A_in=[0.0, 0.5], B=[1.0, 2.0]),
           min_in=200, ncell=3, excess_all=105.5)     # Entry 176's excess inside R500, rad^2/m^4


def load_clusters():
    """Entry 176's cluster cuts, plus the X-ray-to-BCG and X-ray-to-optical-centre offsets in units of theta500."""
    from astropy.io import fits
    with fits.open(c176.CLUSTERS, memmap=True) as h:
        d = h[1].data
        det = np.asarray(d['DETUID']).astype(str)
        ra, dec, z = np.asarray(d['RA'], float), np.asarray(d['DEC'], float), np.asarray(d['BEST_Z'], float)
        pc, r500, m500 = np.asarray(d['PCONT'], float), np.asarray(d['R500'], float), np.asarray(d['M500'], float)
    with fits.open(OPT, memmap=True) as h:
        o = h[1].data
        odet = np.asarray(o['DETUID']).astype(str)
        pos = {k: v for v, k in enumerate(odet)}
        j = np.array([pos.get(k, -1) for k in det])
        g = lambda c: np.where(j >= 0, np.asarray(o[c], float)[np.maximum(j, 0)], np.nan)
        rab, deb, rao, deo, rerr = g('RA_BCG'), g('DEC_BCG'), g('RA_OPT'), g('DEC_OPT'), g('RADEC_ERR')
    ok = np.isfinite(ra) & np.isfinite(dec) & np.isfinite(z) & np.isfinite(r500) & (pc < c176.CFG['pcont_max']) & (z >= c176.CFG['zmin']) & (r500 > 0)
    th = r500[ok] / 1000.0 / c176.ang_diam_Mpc(z[ok]) / c176.D2R
    l, b = c176.galactic(ra[ok], dec[ok])
    def sep(ra2, de2):
        a = c176.unit(ra[ok], dec[ok]); bb = c176.unit(ra2[ok], de2[ok])
        return np.degrees(2 * np.arcsin(np.clip(np.linalg.norm(a - bb, axis=1) / 2, 0, 1)))
    off_bcg = sep(rab, deb) / th
    off_opt = sep(rao, deo) / th
    cl = dict(l=l, b=b, th=th, z=z[ok], m500=m500[ok], off=off_bcg, off_opt=off_opt, err_th=rerr[ok] / 3600.0 / th)
    info = dict(kept=int(ok.sum()), with_bcg=int(np.isfinite(off_bcg).sum()), off_median=float(np.nanmedian(off_bcg)),
                off_quartiles=[float(v) for v in np.nanpercentile(off_bcg, [25, 75])], err_th_median=float(np.nanmedian(rerr[ok] / 3600.0 / th)))
    return cl, info


def cells_of(cl):
    m, z = cl['m500'], cl['z']
    mt = np.searchsorted(np.nanquantile(m, [1 / 3, 2 / 3]), m, side='right')
    zt = np.searchsorted(np.quantile(z, [1 / 3, 2 / 3]), z, side='right')
    return mt * 3 + zt


def split_by(x, cells, rng=None):
    """True = at or above the cell's median of x ('disturbed'); with rng, a random half of each cell instead."""
    out = np.zeros(len(x), bool)
    for c in np.unique(cells):
        g = np.nonzero(cells == c)[0]
        if rng is None:
            out[g] = x[g] >= np.median(x[g])
        else:
            pick = rng.permutation(len(g))[: int(np.sum(x[g] >= np.median(x[g])))]
            out[g[pick]] = True
    return out


def assign(S, cl):
    tree = cKDTree(c176.gal_unit(S['l'], S['b']))
    return c176.scaled_distance(tree, len(S['d']), cl)


def delta_test(S, x, which, lab, cells, rng, rngs, nshuf):
    """Delta = V_in(disturbed) - V_in(relaxed) in each range, with label shuffles within cells."""
    out = {}
    valid = which >= 0
    for name, (lo, hi) in rngs.items():
        m = valid & (x >= lo) & (x < hi)
        wl = which[m]
        def dv(labels):
            dsel = labels[wl]
            if dsel.sum() < 20 or (~dsel).sum() < 20:
                return np.nan, int(dsel.sum()), int((~dsel).sum())
            return (c176.V_of(S['d'][m][dsel], S['e'][m][dsel]) - c176.V_of(S['d'][m][~dsel], S['e'][m][~dsel]),
                    int(dsel.sum()), int((~dsel).sum()))
        D, nd, nr = dv(lab)
        nulls = np.array([dv(shuffle_labels(lab, cells, rng))[0] for _ in range(nshuf)])
        nulls = nulls[np.isfinite(nulls)]
        mu, sd = float(nulls.mean()), float(nulls.std(ddof=1))
        Vd = c176.V_of(S['d'][m][lab[wl]], S['e'][m][lab[wl]]); Vr = c176.V_of(S['d'][m][~lab[wl]], S['e'][m][~lab[wl]])
        out[name] = dict(lo=lo, hi=hi, n_disturbed=nd, n_relaxed=nr, V_disturbed=Vd, V_relaxed=Vr, delta=float(D), null_mean=mu, null_sd=sd,
                         t=float((D - mu) / sd), upper95=float(D - mu + 1.645 * sd), lower95=float(D - mu - 1.645 * sd))
    return out


def shuffle_labels(lab, cells, rng):
    out = np.zeros(len(lab), bool)
    for c in np.unique(cells):
        g = np.nonzero(cells == c)[0]
        out[g[rng.permutation(len(g))[: int(lab[g].sum())]]] = True
    return out


def decide(R):
    A = R['A']
    if min(A['n_disturbed'], A['n_relaxed']) < CFG['min_in']:
        return 'not tested'
    if A['t'] >= 3:
        return 'disturbed clusters hold more Faraday rotation'
    if A['t'] <= -3:
        return 'relaxed clusters hold more Faraday rotation'
    big = CFG['excess_all']                     # a 3:1 split of Entry 176's excess: 1.5 x and 0.5 x the mean
    ex, sd = A['delta'] - A['null_mean'], A['null_sd']
    if abs(A['t']) < 2 and ex + 2 * sd < big and ex - 2 * sd > -big:
        return 'no large difference: a 3:1 split either way is excluded at 2 sd'
    if abs(A['t']) < 2:
        return 'no difference detected, but a 3:1 split is not excluded'
    return 'unresolved'


def main(mode):
    t0 = time.time()
    rng = np.random.default_rng(CFG['seed'])
    cl_all, info = load_clusters()
    have = np.isfinite(cl_all['off'])
    cl = {k: v[have] for k, v in cl_all.items()}
    cells = cells_of(cl)
    lab = split_by(cl['off'], cells)
    _, src, sinfo = c176.load_spice()
    S, cnt = c176.sample(src, c176.CFG['fg_radius'], c176.CFG['min_neigh'])
    x, which = assign(S, cl)
    out = dict(config=CFG, clusters=info, clusters_used=int(len(cl['z'])), disturbed=int(lab.sum()), sources=cnt,
               offset_median_by_half=dict(disturbed=float(np.median(cl['off'][lab])), relaxed=float(np.median(cl['off'][~lab]))),
               n_within_R500=int(((x < 1) & (which >= 0)).sum()))
    if mode == 'synthetic':
        # synthetic RMs: field Student-t (4 dof, 1.4826 MAD = 9 rad/m^2) + noise e; inside R500 an extra Gaussian of variance
        # 105 x (M500/median)^0.86 x f, with f = 1 for every cluster ('equal') or 1.5 / 0.5 for disturbed / relaxed ('split')
        res = {}
        mmed = np.nanmedian(cl['m500'])
        for case, (fd, fr) in (('equal', (1.0, 1.0)), ('split_1.5_0.5', (1.5, 0.5)), ('split_1.25_0.75', (1.25, 0.75))):
            rows_ = []
            for k in range(20):
                t = rng.standard_t(4, len(S['d'])); t = t / (1.4826 * np.median(np.abs(t))) * 9.0
                d = t + S['e'] * rng.standard_normal(len(S['d']))
                inn = (which >= 0) & (x < 1)
                w = which[inn]
                v = 105.0 * (np.nan_to_num(cl['m500'][w], nan=mmed) / mmed) ** 0.86 * np.where(lab[w], fd, fr)
                d[inn] += np.sqrt(v) * rng.standard_normal(inn.sum())
                Sx = dict(S, d=d)
                R = delta_test(Sx, x, which, lab, cells, rng, {'A': CFG['ranges']['A']}, 200)
                rows_.append(dict(delta=R['A']['delta'], null_sd=R['A']['null_sd'], t=R['A']['t'], decision=decide(R)))
            res[case] = rows_
            print(case, [(round(r['t'], 2), r['decision']) for r in rows_], flush=True)
        out['synthetic'] = res
    else:
        R = delta_test(S, x, which, lab, cells, rng, CFG['ranges'], CFG['nshuf'])
        out['delta'] = R; out['decision'] = decide(R)
        halves = {}
        for name, sel in (('disturbed', lab), ('relaxed', ~lab)):
            r, _, _ = c176.profile_test(S, {k: v[sel] for k, v in cl.items()}, [CFG['ranges']['A'], CFG['ranges']['A_out']], CFG['nrot'],
                                         CFG['seed'] + 5, log=lambda s: None, label=name)
            halves[name] = dict(A=r[0], A_out=r[1])
        out['halves_vs_rotations'] = halves
        rep = {}
        lab_opt = split_by(np.nan_to_num(cl['off_opt'], nan=np.nanmedian(cl['off_opt'])), cells)
        rep['optical_centre_offset'] = delta_test(S, x, which, lab_opt, cells, rng, {'A': CFG['ranges']['A']}, 300)['A']
        good = cl['err_th'] < 0.1
        cg = cells.copy(); cg[~good] = -1
        lab_g = lab & good
        sel_src = (which >= 0) & good[np.maximum(which, 0)]
        Sg = {k: v[sel_src] for k, v in S.items()}
        rep['precise_xray_centres'] = delta_test(Sg, x[sel_src], which[sel_src], lab, cells, rng, {'A': CFG['ranges']['A']}, 300)['A']
        rep['precise_xray_centres']['clusters'] = int(good.sum())
        lab_fixed = cl['off'] > 0.1
        rep['fixed_threshold_0.1'] = delta_test(S, x, which, lab_fixed, cells, rng, {'A': CFG['ranges']['A']}, 300)['A']
        rep['fixed_threshold_0.1']['disturbed'] = int(lab_fixed.sum())
        lowz = cl['z'] < 0.3
        sel_src = (which >= 0) & lowz[np.maximum(which, 0)]
        rep['z_below_0.3'] = delta_test({k: v[sel_src] for k, v in S.items()}, x[sel_src], which[sel_src], lab, cells, rng, {'A': CFG['ranges']['A']}, 300)['A']
        out['reported'] = rep
    out['seconds'] = round(time.time() - t0)
    json.dump(out, open(os.path.join(HERE, {'synthetic': 'synthetic.json', 'run': 'results.json'}[mode]), 'w'), indent=1, default=float)
    print(json.dumps({k: v for k, v in out.items() if k not in ('synthetic',)}, default=float)[:3000])


if __name__ == '__main__':
    main(sys.argv[1] if len(sys.argv) > 1 else 'synthetic')
