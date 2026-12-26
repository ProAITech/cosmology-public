"""Workbench Entry 250: do galaxy clusters depolarize background radio sources at 144 MHz, and how far out?

Rule frozen in Workbench section 250 (id `lofardepol`), 9 December 2026, before any LoTSS RM-grid position was set beside a cluster.
Data:
  data/lotss-dr2-vac/combined-release-v1.2-LM_opt_mass.fits  LoTSS DR2 value-added catalogue v1.2 (Hardcastle et al. 2023),
      https://lofar-surveys.org/public/DR2/catalogues/, 3,934,056,960 bytes, sha256 70573335a486832f47c4f6fbd48975df8cd36341e65057335752ebaf28bfcad7;
      columns Source_Name, RA, DEC, Peak_flux, z_best, z_source, zphot_err.
  data/lotss-dr2-rm/rmcat.tsv  LoTSS DR2 RM grid (O'Sullivan et al. 2023), VizieR J/MNRAS/519/5723, 541,193 bytes,
      sha256 fadda6dedea1c5105ffb792d7b7ccc36e5c5bb1b6e4857656c2ccf992fe51210; column LDR2 (LoTSS DR2 source name).
  data/wen-han-2024/table2_dec_lt50.tsv and table2_dec_ge50.tsv  Wen & Han (2024) clusters (see entries/204-cluster-field-evolution).
  Entry 180's 10,151 X-ray and SZ clusters (reported only).
Sample: VAC sources with Peak_flux >= 3 mJy/beam and a redshift z_best >= 0.02 (spectroscopic, or photometric with
zphot_err <= 0.1(1+z)). Polarized: the source's name appears in the RM grid. Clusters: Wen & Han, M500 >= 1e14 Msun.
Background: z - 2 sigma_z > z_cluster + 0.1 for the cluster of smallest theta/theta500. Ranges A x < 1, B 1-2, C 2-4.
Statistic: the number of polarized background sources in each range against 1,000 shuffles of the polarized flag within cells of
region (0h/13h) x Dec band x peak flux x redshift over every sample source, positions fixed.
Run from the repository root:  .venv/bin/python -I entries/250-lofar-depolarization/lofar_depol.py synthetic|run
"""
import json, os, sys, time
import numpy as np
from scipy.spatial import cKDTree
HERE = os.path.dirname(os.path.abspath(__file__)); ROOT = os.path.dirname(os.path.dirname(HERE))
sys.path.insert(0, HERE); sys.path.insert(0, os.path.join(ROOT, 'entries', '204-cluster-field-evolution'))
import power as P            # noqa: E402  (readers)
import clusters as WH        # noqa: E402  (Entry 204's Wen-Han reader)
c, bg = P.c, P.bg
CFG = dict(peak_min=3.0, zmin=0.02, phot_err=0.10, nsig=2.0, dz=0.1, m500_min_1e13=10.0, xmax=4.0,
           ranges=dict(A=[0.0, 1.0], B=[1.0, 2.0], C=[2.0, 4.0]), flux_edges=[3, 10, 30, 100, 300, 1e9],
           z_edges=[0.02, 0.3, 0.6, 1.0, 99.0], dec_edges=[35.0, 50.0], nperm=1000, nrot=50, seed=20261250, min_expected=10.0,
           t_seen=-3.0, t_not=-2.0)


def sources():
    V = P.read_vac()
    pk = V['Peak_flux'].astype(float)
    spec = np.isin(V['z_source'], P.SPEC); z = V['z_best'].astype(float); ze = np.where(spec, 0.0, V['zphot_err'].astype(float))
    ok = (pk >= CFG['peak_min']) & np.isfinite(z) & (z >= CFG['zmin']) & (spec | (ze <= CFG['phot_err'] * (1 + z)))
    S = dict(name=V['Source_Name'][ok], ra=V['RA'][ok].astype(float), dec=V['DEC'][ok].astype(float), pk=pk[ok], z=z[ok], ze=ze[ok])
    S['l'], S['b'] = c.galactic(S['ra'], S['dec'])
    region = ((S['ra'] > 300) | (S['ra'] < 60)).astype(int)
    dband = np.digitize(S['dec'], CFG['dec_edges'])
    fb = np.digitize(S['pk'], CFG['flux_edges'][1:-1]); zb = np.digitize(S['z'], CFG['z_edges'][1:-1])
    S['cell'] = ((region * 3 + dband) * 5 + fb) * 4 + zb
    return S


def polarized(S):
    return np.isin(S['name'], P.rm_names())


def wen_han():
    cls = []
    for t in ('table2_dec_lt50.tsv', 'table2_dec_ge50.tsv'):
        WH.TAB = os.path.join(ROOT, 'data', 'wen-han-2024', t)
        cl, _ = WH.load(bmin=0.0); cls.append(cl)
    cl = {k: np.concatenate([q[k] for q in cls]) for k in ('l', 'b', 'th', 'z', 'm500')}
    s = cl['m500'] >= CFG['m500_min_1e13']
    return {k: v[s] for k, v in cl.items()}


def scaled(src_vec, cl, shift=0.0):
    """smallest theta/theta500 (inf beyond xmax) and that cluster, for every source; matched from the clusters' side"""
    tree = cKDTree(src_vec); v = c.gal_unit(np.mod(cl['l'] + shift, 360.0), cl['b'])
    x = np.full(len(src_vec), np.inf); w = np.full(len(src_vec), -1)
    lists = tree.query_ball_point(v, c.chord(np.minimum(CFG['xmax'] * cl['th'], 60.0)))
    lens = np.fromiter((len(L) for L in lists), int, len(lists))
    if lens.sum() == 0:
        return x, w
    ci = np.repeat(np.arange(len(v)), lens); si = np.fromiter((j for L in lists for j in L), int, lens.sum())
    xs = 2 * np.arcsin(np.clip(np.linalg.norm(src_vec[si] - v[ci], axis=1) / 2, 0, 1)) / c.D2R / cl['th'][ci]
    o = np.lexsort((xs, si)); si, ci, xs = si[o], ci[o], xs[o]; f = np.r_[True, si[1:] != si[:-1]]
    x[si[f]] = xs[f]; w[si[f]] = ci[f]
    return x, w


def behind(S, x, w, cl):
    zc = cl['z'][np.maximum(w, 0)]
    return (w >= 0) & (S['z'] - CFG['nsig'] * S['ze'] > zc + CFG['dz'])


def perm_test(pol, cell, masks, nperm, seed):
    """observed polarized counts in each mask against shuffles of the flag within cells (positions fixed)"""
    g = np.random.default_rng(seed)
    groups = [np.nonzero(cell == k)[0] for k in np.unique(cell)]
    obs = np.array([int(pol[m].sum()) for m in masks])
    M = np.array(masks, dtype=float)
    null = np.empty((nperm, len(masks)))
    for i in range(nperm):
        p = pol.copy()
        for gr in groups:
            p[gr] = pol[gr[g.permutation(len(gr))]]
        null[i] = M @ p.astype(float)
    mu, sd = null.mean(0), null.std(0, ddof=1)
    return obs, mu, sd


def summarise(names, obs, mu, sd, ns):
    R = {}
    for k, o, m, s, n in zip(names, obs, mu, sd, ns):
        t = float((o - m) / s) if s > 0 else float('nan')
        R[k] = dict(n=int(n), polarized=int(o), expected=float(m), null_sd=float(s), t=t, deficit=float(1 - o / m) if m > 0 else float('nan'),
                    deficit_95_low=float(1 - (o + 1.645 * s) / m) if m > 0 else float('nan'))
    return R


def decide(R):
    out = {}
    for k, name in (('A', 'inside R500'), ('B', 'at 1-2 R500'), ('C', 'at 2-4 R500')):
        r = R[k]
        out[k] = ('not tested: fewer than %g polarized sources expected' % CFG['min_expected'] if r['expected'] < CFG['min_expected'] else
                  'depolarized %s: background sources lose their 144 MHz polarization (t <= -3)' % name if r['t'] <= CFG['t_seen'] else
                  'no deficit %s (t > -2)' % name if r['t'] > CFG['t_not'] else 'unresolved %s (-3 < t <= -2)' % name)
    return out


def synthetic():
    """flags drawn from the global share per flux bin (no real flag used): no effect, and every background source in A lost"""
    S = sources(); cl = wen_han(); vec = c.gal_unit(S['l'], S['b'])
    x, w = scaled(vec, cl); bk = behind(S, x, w, cl)
    g = np.random.default_rng(7)
    share = json.load(open(os.path.join(HERE, 'power.json')))['global_share']
    p = np.zeros(len(S['pk']))
    for key, (n, k, s) in share.items():
        lo, hi = map(float, key.split('-')); p[(S['pk'] >= lo) & (S['pk'] < hi)] = s
    out = {}
    names = list(CFG['ranges'])
    masks = [bk & (x >= CFG['ranges'][k][0]) & (x < CFG['ranges'][k][1]) for k in names]
    for case in ('none', 'full_A', 'half_B'):
        ts = []
        for rep in range(5):
            pol = g.uniform(size=len(p)) < p
            if case == 'full_A':
                pol[masks[0]] = False
            if case == 'half_B':
                pol[masks[1] & (g.uniform(size=len(p)) < 0.5)] = False
            obs, mu, sd = perm_test(pol, S['cell'], masks, 200, 100 + rep)
            ts.append([float((o - m) / s) for o, m, s in zip(obs, mu, sd)])
        out[case] = dict(t_mean=np.mean(ts, 0).tolist(), t_runs=ts)
        print(case, np.round(np.mean(ts, 0), 2), flush=True)
    out['counts'] = {k: int(m.sum()) for k, m in zip(names, masks)}
    json.dump(out, open(os.path.join(HERE, 'synthetic.json'), 'w'), indent=1)


def run():
    t0 = time.time(); log = lambda s: print(s, flush=True)
    S = sources(); pol = polarized(S); cl = wen_han(); vec = c.gal_unit(S['l'], S['b'])
    log('sources %d polarized %d clusters %d' % (len(S['z']), pol.sum(), len(cl['z'])))
    x, w = scaled(vec, cl); bk = behind(S, x, w, cl)
    names = list(CFG['ranges'])
    rng_mask = lambda xx, k: (xx >= CFG['ranges'][k][0]) & (xx < CFG['ranges'][k][1])
    masks = [bk & rng_mask(x, k) for k in names]
    obs, mu, sd = perm_test(pol, S['cell'], masks, CFG['nperm'], CFG['seed'])
    R = summarise(names, obs, mu, sd, [m.sum() for m in masks])
    for k in names:
        log('background %s: n %d polarized %d expected %.1f +- %.1f t %+.2f deficit %.2f' % (k, R[k]['n'], R[k]['polarized'], R[k]['expected'], R[k]['null_sd'], R[k]['t'], R[k]['deficit']))
    dec = decide(R); log('decision ' + json.dumps(dec))
    rep = {}
    # reported: all sources (members and foreground included); foreground and members alone; Entry 180's clusters
    zc = cl['z'][np.maximum(w, 0)]
    member = (w >= 0) & (np.abs(S['z'] - zc) <= 0.02 + CFG['nsig'] * S['ze'])
    front = (w >= 0) & (S['z'] + CFG['nsig'] * S['ze'] < zc - 0.02)
    for lab, sel in (('all_sources', w >= 0), ('members', member), ('foreground', front)):
        mm = [sel & rng_mask(x, k) for k in names]
        o, m_, s_ = perm_test(pol, S['cell'], mm, 500, CFG['seed'] + 1)
        rep[lab] = summarise(names, o, m_, s_, [q.sum() for q in mm])
        log('%s: ' % lab + '; '.join('%s n %d pol %d exp %.1f t %+.2f' % (k, rep[lab][k]['n'], rep[lab][k]['polarized'], rep[lab][k]['expected'], rep[lab][k]['t']) for k in names))
    cx, cinfo = bg.all_clusters()
    x2, w2 = scaled(vec, cx); bk2 = behind(S, x2, w2, cx)
    for lab, sel in (('xray_sz_background', bk2), ('xray_sz_all', w2 >= 0)):
        mm = [sel & rng_mask(x2, k) for k in names]
        o, m_, s_ = perm_test(pol, S['cell'], mm, 500, CFG['seed'] + 2)
        rep[lab] = summarise(names, o, m_, s_, [q.sum() for q in mm])
        log('%s: ' % lab + '; '.join('%s n %d pol %d exp %.1f t %+.2f' % (k, rep[lab][k]['n'], rep[lab][k]['polarized'], rep[lab][k]['expected'], rep[lab][k]['t']) for k in names))
    # reported: rotation null (cluster list turned in Galactic longitude; same sources, same background rule)
    g = np.random.default_rng(CFG['seed'] + 3); rot = []
    for i in range(CFG['nrot']):
        xr, wr = scaled(vec, cl, shift=g.uniform(20, 340)); br = behind(S, xr, wr, cl)
        rot.append([[int((br & rng_mask(xr, k) & pol).sum()), int((br & rng_mask(xr, k)).sum())] for k in names])
    rot = np.array(rot, float)
    share_rot = rot[:, :, 0] / np.maximum(rot[:, :, 1], 1)
    rep['rotation_null'] = {k: dict(share_obs=float(obs[j] / max(R[k]['n'], 1)), share_null_mean=float(share_rot[:, j].mean()),
                                    share_null_sd=float(share_rot[:, j].std(ddof=1)),
                                    t=float((obs[j] / max(R[k]['n'], 1) - share_rot[:, j].mean()) / share_rot[:, j].std(ddof=1)))
                            for j, k in enumerate(names)}
    log('rotation null: ' + json.dumps(rep['rotation_null']))
    res = dict(generated=time.strftime('%Y-%m-%dT%H:%M:%SZ', time.gmtime()), config=CFG, n_sources=int(len(S['z'])), n_polarized=int(pol.sum()),
               n_clusters=int(len(cl['z'])), ranges=R, decision=dec, reported_only=rep, seconds=round(time.time() - t0))
    json.dump(res, open(os.path.join(HERE, 'results.json'), 'w'), indent=1)
    log('written results.json %d s' % res['seconds'])


if __name__ == '__main__':
    {'synthetic': synthetic, 'run': run}[sys.argv[1]]()
