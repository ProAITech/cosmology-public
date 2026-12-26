"""Workbench Entry 249: the cluster signal on POSSUM pilot sight lines whose source lies behind the cluster.

Rule frozen in Workbench section 249 (id `possumbehind`), 9 December 2026, before any POSSUM rotation measure was set beside a source
redshift. Sight lines: Entry 224's 16,673 POSSUM pilot sources with no SPICE-RACS DR2 row within 10" (Anderson et al. 2024;
data/possum-anderson2024/table.tsv), dRM = peakRM minus the median of POSSUM neighbours within 1 deg. Redshifts: a quasar within 10"
(Milliquas classes Q, A, B, K, N, then DESI DR1, then Quaia; Entry 180's loaders), else the nearest non-point Legacy Survey DR10
object within 3" with z_spec, or a photometric redshift with z_phot_std <= 0.1(1 + z) (work/lsmatch.jsonl from hostmatch.py; Entry
244's selection). Clusters: Entry 180's 10,151. Background: z - 2 sigma_z > z_cluster + 0.1, sigma_z = 0 for quasars and spectra.
Statistic and nulls: Entry 224's analyse (primary: dRM shuffled within |b| band x error tercile over all sight lines; rotation reported).
Run from the repository root:  .venv/bin/python -I entries/249-possum-hosts-behind/possum_behind.py count|run
"""
import json, os, sys, time
import numpy as np
from scipy.spatial import cKDTree
HERE = os.path.dirname(os.path.abspath(__file__)); ROOT = os.path.dirname(os.path.dirname(HERE))
sys.path.insert(0, os.path.join(ROOT, 'entries', '224-possum-clusters'))
import possum_clusters as PC   # noqa: E402
c, bg = PC.c, PC.bg
CFG = dict(nsig=2.0, dz=0.1, min_A=30, ls_radius=3.0, ls_bad=('PSF', 'DUP'), ls_err=0.10, zmin=0.02, seed=20261249,
           nrot=500, nperm=1000, member_halfwidth=0.02)
LSJ = os.path.join(HERE, 'work', 'lsmatch.jsonl')


def redshifts(S, idx):
    """Per new POSSUM sight line: z, sigma_z, kind (0 none, 1 quasar, 2 spectroscopic host, 3 photometric host)."""
    n = len(idx)
    rows = dict(row_ra=S['ra'][idx], row_dec=S['dec'][idx], row_src=np.arange(n))
    zq, _ = bg.source_redshifts(rows, n, [bg.load_milliquas(), bg.load_desi(), bg.load_quaia()])
    z = zq.copy(); zerr = np.where(np.isfinite(zq), 0.0, np.nan); kind = np.where(np.isfinite(zq), 1, 0)
    pos = {int(s): i for i, s in enumerate(idx)}
    best = {}
    for line in open(LSJ):
        B = json.loads(line)
        sids = np.array(B['src']); v = c.unit(S['ra'][sids], S['dec'][sids])
        for r in B['rows']:
            if r['type'] in CFG['ls_bad']:
                continue
            zsp, zph, zsd = float(r['z_spec']), float(r['z_phot_median']), float(r['z_phot_std'])
            spec = zsp > 0; zz = zsp if spec else zph
            if not np.isfinite(zz) or zz < CFG['zmin'] or (not spec and not (zsd <= CFG['ls_err'] * (1 + zph))):
                continue
            w = c.unit(np.array([float(r['ra'])]), np.array([float(r['dec'])]))[0]
            sep = 2 * np.degrees(np.arcsin(np.clip(np.linalg.norm(v - w, axis=1) / 2, 0, 1))) * 3600
            k = int(np.argmin(sep))
            if sep[k] > CFG['ls_radius'] + 0.05:
                continue
            s_ = int(sids[k])
            if s_ not in best or sep[k] < best[s_][0]:
                best[s_] = (sep[k], zz, 0.0 if spec else zsd, 2 if spec else 3)
    for s_, (_, zz, ze, kk) in best.items():
        i = pos[s_]
        if kind[i] == 0:
            z[i], zerr[i], kind[i] = zz, ze, kk
    return z, zerr, kind


def build(values):
    S = PC.merge(PC.read_table(values), values); new = PC.new_flag(S)
    idx = np.nonzero(new)[0]
    z, zerr, kind = redshifts(S, idx)
    l, b = c.galactic(S['ra'][idx], S['dec'][idx])
    D = dict(l=l, b=b, e=S['e'][idx])
    if values:
        D['d'] = PC.prepare({k: v[idx] for k, v in S.items()}, 'peakRM')
    return D, z, zerr, kind


def background_mask(x, which, z, zerr, cl, plain=False):
    m = np.isfinite(z) & (which >= 0)
    zlo = z if plain else z - CFG['nsig'] * np.nan_to_num(zerr)
    m[m] = zlo[m] > cl['z'][which[m]] + CFG['dz']
    return m


def count():
    D, z, zerr, kind = build(False)
    cl, _ = bg.all_clusters()
    x, which = c.scaled_distance(cKDTree(c.gal_unit(D['l'], D['b'])), len(D['l']), cl)
    bgm = background_mask(x, which, z, zerr, cl)
    out = dict(sight_lines=int(len(z)), with_z=int(np.isfinite(z).sum()), quasars=int((kind == 1).sum()), spec_hosts=int((kind == 2).sum()),
               phot_hosts=int((kind == 3).sum()))
    for lo, hi in ((0, 1), (1, 2), (2, 4)):
        r = (x >= lo) & (x < hi)
        out[f'{lo}-{hi}'] = dict(all=int(r.sum()), with_z=int((r & np.isfinite(z)).sum()), background=int((r & bgm).sum()),
                                 background_quasars=int((r & bgm & (kind == 1)).sum()))
    print(json.dumps(out, indent=1))
    json.dump(out, open(os.path.join(HERE, 'count.json'), 'w'), indent=1)


def run():
    t0 = time.time(); log = lambda s: print(s, flush=True)
    D, z, zerr, kind = build(True)
    ok = np.isfinite(D['d']); D = {k: v[ok] for k, v in D.items()}; z, zerr, kind = z[ok], zerr[ok], kind[ok]
    cl, _ = bg.all_clusters()
    x, which = c.scaled_distance(cKDTree(c.gal_unit(D['l'], D['b'])), len(D['l']), cl)

    def test(mask, label, nperm=None, nrot=None):
        # only the selected sight lines enter the ranges; every sight line stays in the shuffle pool
        names = list(PC.CFG['ranges'])
        xx = np.where(mask, x, np.inf)
        rr = []
        g = np.random.default_rng(CFG['seed'])
        pp = c.permutation_test(D, xx, [PC.CFG['ranges'][k] for k in names], nperm or CFG['nperm'], CFG['seed'] + 1)
        real = c.stats_in(xx, D['d'], D['e'], [PC.CFG['ranges'][k] for k in names])
        R = {}
        for k, (V, n), q in zip(names, real, pp):
            R[k] = dict(n=int(n), V=float(V), perm_null_mean=q['null_mean'], perm_null_sd=q['null_sd'], t=q['t'],
                        excess_variance=float(V - q['null_mean']))
            log('%s %s: n %d V %.1f null %.1f +- %.1f t %+.2f' % (label, k, n, V, q['null_mean'], q['null_sd'], q['t']))
        return R
    bgm = background_mask(x, which, z, zerr, cl)
    R = test(bgm, 'background')
    dec = dict(A=('not tested: fewer than %d background sight lines inside R500' % CFG['min_A'] if R['A']['n'] < CFG['min_A'] else
                  'seen: background sources inside R500 scatter more (t >= +3); the gas lies in front' if R['A']['t'] >= 3 else
                  'not seen (t < +2)' if R['A']['t'] < 2 else 'unresolved (2 <= t < 3)'))
    for k, name in (('B', '1 to 2 R500'), ('C', '2 to 4 R500')):
        t = R[k]['t']
        dec[k] = ('excess at %s (t >= +3)' % name if t >= 3 else 'no excess at %s (|t| < 2)' % name if abs(t) < 2 else 'unresolved at %s' % name)
    log('decision %s' % json.dumps(dec))
    rep = {}
    # reported: rotation null for the background selection (Entry 180's machinery: background condition per rotated cluster)
    zlo = z - CFG['nsig'] * np.nan_to_num(zerr)
    Rr, _, _ = bg.analyse(D, np.where(np.isfinite(z), zlo, np.nan), cl, 300, CFG['seed'] + 2, log=log, label='background rotation null')
    rep['rotation_null'] = {k: Rr[k] for k in ('A', 'B', 'C')}
    rep['quasars_only'] = test(bgm & (kind == 1), 'quasars', nperm=500)
    rep['hosts_only'] = test(bgm & (kind >= 2), 'hosts', nperm=500)
    rep['plain_margin'] = test(background_mask(x, which, z, zerr, cl, plain=True), 'plain', nperm=500)
    mem = np.isfinite(z) & (which >= 0)
    mem[mem] = np.abs(z[mem] - cl['z'][which[mem]]) <= CFG['member_halfwidth'] + CFG['nsig'] * np.nan_to_num(zerr[mem])
    rep['members'] = test(mem, 'members', nperm=500)
    res = dict(generated=time.strftime('%Y-%m-%dT%H:%M:%SZ', time.gmtime()), config=CFG, n_sight_lines=int(len(z)),
               with_z=int(np.isfinite(z).sum()), ranges=R, decision=dec, reported_only=rep, seconds=round(time.time() - t0))
    json.dump(res, open(os.path.join(HERE, 'results.json'), 'w'), indent=1, default=float)
    log('written results.json %d s' % res['seconds'])


if __name__ == '__main__':
    {'count': count, 'run': run}[sys.argv[1]]()
