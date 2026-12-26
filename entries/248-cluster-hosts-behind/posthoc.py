"""Workbench Entry 248, post hoc (after the frozen result, 9 December 2026).
(1) Hosts at their cluster's redshift inside R500: the frozen 'reported' null was empty (fewer than 15 such hosts fall inside R500
    of a rotated cluster), so the null here pools the member-selected sight lines of 200 rotations and draws subsets of the real size.
(2) Background hosts inside R500 split by source size (largest deconvolved major axis over the source's components, Entry 199's
    definition; Entry 176's components.npz), compact = at or below the median size of all background hosts, each against 300
    rotations with the same condition (Entry 180's analyse). Radio galaxies are more extended than quasars; a cluster RM structure
    smaller than the source averages down across it.
(3) The quasar-host difference inside R500. Run from the repository root; writes posthoc.json."""
import json, os, sys
import numpy as np
from scipy.spatial import cKDTree
HERE = os.path.dirname(os.path.abspath(__file__)); ROOT = os.path.dirname(os.path.dirname(HERE))
sys.path.insert(0, HERE)
import hosts_behind as HB      # noqa: E402
B180, C, CFG = HB.B180, HB.C, HB.CFG
COMP = os.path.join(ROOT, 'entries', '176-cluster-faraday-profile', 'work', 'components.npz')


def main():
    S, k, z, zerr, spec, cat = HB.hosts_on_sample()
    cl, _ = B180.all_clusters()
    tree = cKDTree(C.gal_unit(S['l'], S['b'])); n = len(S['d'])
    x, w = C.scaled_distance(tree, n, cl)
    g = np.random.default_rng(20261249)
    out = {}

    def members(xx, ww):
        ok = np.isfinite(z) & (ww >= 0) & (xx < 1)
        ok[ok] = np.abs(z[ok] - cl['z'][ww[ok]]) <= CFG['member_halfwidth'] + CFG['nsig'] * zerr[ok]
        return np.nonzero(ok)[0]
    real = members(x, w)
    pool = np.concatenate([members(*C.scaled_distance(tree, n, cl, shift=g.uniform(10.0, 350.0))) for _ in range(200)])
    Vr = C.V_of(S['d'][real], S['e'][real])
    sub = np.array([C.V_of(S['d'][s], S['e'][s]) for s in (g.choice(pool, len(real), replace=False) for _ in range(1000))])
    out['members_inside_R500'] = dict(n=int(len(real)), V=float(Vr), pooled_rotations=200, pooled_n=int(len(pool)),
                                      null_mean=float(sub.mean()), null_sd=float(sub.std(ddof=1)),
                                      t=float((Vr - sub.mean()) / sub.std(ddof=1)), excess_variance=float(Vr - sub.mean()))
    print('members', json.dumps(out['members_inside_R500']), flush=True)
    # (2) size split
    rows, src, _ = C.load_spice()
    rs = rows['row_src']; Cc = np.load(COMP)
    size_all = np.zeros(len(src['e'])); np.maximum.at(size_all, rs, np.nan_to_num(Cc['dc_maj'], nan=0.0))
    size = size_all[k]
    zlo = z - CFG['nsig'] * zerr
    bgany = np.isfinite(zlo) & (w >= 0)
    bgany[bgany] = zlo[bgany] > cl['z'][w[bgany]] + CFG['dz']
    med = float(np.median(size[np.isfinite(zlo)]))
    out['size_median_arcsec_all_hosts'] = med
    for name, sel in (('compact', size <= med), ('extended', size > med)):
        zz = np.where(sel, zlo, np.nan)
        R, _, _ = B180.analyse(S, zz, cl, 300, 20261250 + (name == 'extended'), log=lambda s: print(s, flush=True), label=name)
        out['size_' + name] = {a: R[a] for a in ('A', 'B', 'C')}
        out['size_' + name]['median_size_arcsec_inside_R500'] = float(np.median(size[bgany & sel & (x < 1)])) if (bgany & sel & (x < 1)).any() else None
    # (3) the difference from Entry 180's quasars
    Q = json.load(open(os.path.join(ROOT, 'entries', '180-cluster-faraday-background', 'results.json')))['ranges']['A']
    R0 = json.load(open(os.path.join(HERE, 'results.json')))['ranges']['A']
    d = Q['excess_variance'] - R0['excess_variance']; sd = float(np.hypot(Q['null_sd'], R0['null_sd']))
    out['quasars_minus_hosts_inside_R500'] = dict(difference=float(d), sd=sd, sigma=float(d / sd))
    json.dump(out, open(os.path.join(HERE, 'posthoc.json'), 'w'), indent=1, default=float)
    print(json.dumps(out['quasars_minus_hosts_inside_R500']), 'written posthoc.json', flush=True)


if __name__ == '__main__':
    main()
