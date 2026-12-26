"""Workbench Entry 248: Entry 180's cluster test on radio sources whose host galaxies lie behind the cluster.

Rule frozen in Workbench section 248 (id `hostsbehind`), 9 December 2026, before any rotation measure was set beside a host
redshift near a cluster. Sources: Entry 176's SPICE-RACS DR2 sample (|b| >= 20 deg, Delta RM against the median of neighbours
within 3 deg; entries/176-cluster-faraday-profile/, data/spice-racs-dr2/). Host redshifts: Entry 244's combined hosts (LoTSS DR2
value-added catalogue v1.2 where it has one, else the nearest non-point Legacy Survey DR10 object within 3" with z_spec or
z_phot_std <= 0.1(1 + z); data/lotss-dr2-vac/, entries/244-photoz-growth/work/lsmatch.jsonl). Union-catalogue quasars are not
in that host list, so no Entry 180 sight line is reused. Clusters: Entry 180's 10,151 (eRASS1, MCXC, PSZ2).
Background: z_host - 2 z_err > z_cluster + 0.1 (z_err = 0 for spectroscopic hosts), for the cluster that defines x.
Statistic, null (500 rotations in Galactic longitude) and decision: Entry 180's own code (background.analyse, decide_180).
Run from the repository root:  .venv/bin/python -I entries/248-cluster-hosts-behind/hosts_behind.py run   -> results.json
"""
import json, os, sys, time
import numpy as np
from scipy.spatial import cKDTree
HERE = os.path.dirname(os.path.abspath(__file__)); ROOT = os.path.dirname(os.path.dirname(HERE))
sys.path.insert(0, os.path.join(ROOT, 'entries', '244-photoz-growth')); sys.path.insert(0, os.path.join(ROOT, 'entries', '180-cluster-faraday-background'))
import photoz_growth as P      # noqa: E402
import background as B180      # noqa: E402
C = P.C
CFG = dict(nsig=2.0, dz=0.1, nrot=500, seed=20261248, member_halfwidth=0.02)


def hosts_on_sample():
    H, _, src, _ = P.combined(return_all=True)
    S, k = B180.sample_with_index(src)
    pos = {int(s): i for i, s in enumerate(H['src'])}
    z = np.full(len(k), np.nan); zerr = np.full(len(k), np.nan); spec = np.zeros(len(k), bool); cat = np.full(len(k), -1)
    for i, s in enumerate(k):
        j = pos.get(int(s))
        if j is not None:
            z[i] = H['z'][j]; spec[i] = H['spec'][j]; cat[i] = H['cat'][j]; zerr[i] = 0.0 if H['spec'][j] else H['zerr'][j]
    return S, k, z, zerr, spec, cat


def run():
    t0 = time.time(); log = lambda s: print(s, flush=True)
    S, k, z, zerr, spec, cat = hosts_on_sample()
    cl, cinfo = B180.all_clusters()
    zlo = z - CFG['nsig'] * zerr                       # background needs zlo > z_cl + 0.1 (Entry 180's margin)
    info = dict(sources=int(len(k)), with_host=int(np.isfinite(z).sum()), spectroscopic=int((np.isfinite(z) & spec).sum()),
                lotss=int((cat == 1).sum()), legacy=int((cat == 0).sum()), clusters=cinfo)
    log('sample %s' % json.dumps(info))
    R, x, which = B180.analyse(S, zlo, cl, CFG['nrot'], CFG['seed'], log=log, label='background hosts')
    res = dict(generated=time.strftime('%Y-%m-%dT%H:%M:%SZ', time.gmtime()), config=CFG, info=info, ranges=R, decision=B180.decide_180(R))
    log('decision %s' % json.dumps(res['decision']))
    rep = {}
    # reported: background hosts with the plain 0.1 margin (no photometric allowance)
    Rp, _, _ = B180.analyse(S, z, cl, 200, CFG['seed'] + 1, log=log, label='plain margin')
    rep['plain_margin'] = {a: Rp[a] for a in ('A', 'B', 'C')}
    # reported: spectroscopic hosts only, and photometric only
    Rs, _, _ = B180.analyse(S, np.where(spec, zlo, np.nan), cl, 200, CFG['seed'] + 2, log=log, label='spectroscopic hosts')
    rep['spectroscopic_only'] = {a: Rs[a] for a in ('A', 'B', 'C')}
    # reported: hosts at the cluster's redshift (members): |z - z_cl| <= 0.02 + 2 z_err; nulls rotate the clusters as above
    g = np.random.default_rng(CFG['seed'] + 3); tree = cKDTree(C.gal_unit(S['l'], S['b'])); n = len(S['d'])

    def member_V(xx, ww):
        ok = np.isfinite(z) & (ww >= 0) & (xx < 1)
        ok[ok] = np.abs(z[ok] - cl['z'][ww[ok]]) <= CFG['member_halfwidth'] + CFG['nsig'] * zerr[ok]
        return (C.V_of(S['d'][ok], S['e'][ok]) if ok.sum() >= 15 else np.nan), int(ok.sum())
    Vm, nm = member_V(x, which)
    nul = []
    for _ in range(200):
        xr, wr = C.scaled_distance(tree, n, cl, shift=g.uniform(10.0, 350.0)); nul.append(member_V(xr, wr)[0])
    nul = np.array([v for v in nul if np.isfinite(v)])
    rep['members_inside_R500'] = dict(n=nm, V=Vm, null_mean=float(nul.mean()), null_sd=float(nul.std(ddof=1)),
                                      t=float((Vm - nul.mean()) / nul.std(ddof=1)), excess_variance=float(Vm - nul.mean()))
    log('members inside R500: %s' % json.dumps(rep['members_inside_R500']))
    # reported: hosts in front of their cluster inside R500 (count only, and V if >= 15)
    fr = np.isfinite(z) & (which >= 0) & (x < 1)
    fr[fr] = z[fr] + CFG['nsig'] * zerr[fr] < cl['z'][which[fr]] - CFG['dz']
    rep['front_inside_R500'] = dict(n=int(fr.sum()))
    # reported: combined with Entry 180's background quasars (its redshifts; quasar sight lines carry no host here)
    import background as BB
    rows, src, _ = C.load_spice()
    _, k2 = B180.sample_with_index(src)
    assert np.array_equal(k, k2)
    zs, _ = BB.source_redshifts(rows, len(src['rm']), [BB.load_milliquas(), BB.load_desi(), BB.load_quaia()])
    zq = zs[k]
    both = np.where(np.isfinite(zq), zq, zlo)
    Rb, _, _ = B180.analyse(S, both, cl, 500, CFG['seed'] + 4, log=log, label='hosts + Entry 180 quasars')
    rep['with_entry180_quasars'] = {a: Rb[a] for a in ('A', 'B', 'C')}
    res['reported_only'] = rep
    res['seconds'] = round(time.time() - t0)
    json.dump(res, open(os.path.join(HERE, 'results.json'), 'w'), indent=1, default=float)
    log('written results.json %d s' % res['seconds'])


if __name__ == '__main__':
    {'run': run}[sys.argv[1]]()
