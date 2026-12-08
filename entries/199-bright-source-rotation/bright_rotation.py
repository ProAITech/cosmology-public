"""Workbench Entry 199: why do bright polarized sources show more Faraday rotation?  Cores against lobes.

Entry 193 (post hoc) found that, far from catalogued clusters, SPICE-RACS sources of 0.3-1 Jy scatter about 65 rad^2/m^4 above
the field and sources of 1 Jy or more about 125, while faint sources of equal error do not.  The log (item 104) asked whether that
rotation is made in the sources or around them.  Two readings make opposite predictions.
  Cores: flat-spectrum, compact sources are dominated by parsec-scale jets, whose own Faraday rotation is large (often hundreds of
         rad/m^2 in the rest frame).  The excess would sit in flat-spectrum and compact sources.
  Lobes in gas: steep-spectrum, extended lobes sit in the gas of the host's group; Laing-Garrington-type depolarization and
         rotation follow that gas.  The excess would sit in steep-spectrum, extended sources.
Entry 196 (post hoc) found the Faraday growth's bright half concentrated in sources depolarized within the band, so the answer also
bears on how much of the growth is made at the sources.

Sample: Entry 193's: Entry 176's SPICE-RACS sample (|b| >= 20 deg, RM minus the median of >= 10 sources within 3 deg), sources
with no catalogued cluster (eRASS1, MCXC, PSZ2; 10,151) within 8 theta500; bright = total Stokes I >= 0.3 Jy (largest row).
Excess X(m) = V(m) - V(field), with V Entry 176's (1.4826 MAD)^2 - <e^2> and V(field) over all field sources.
Splits, within cells of flux bin (0.3-1 Jy, >= 1 Jy) x RM-error tercile of the bright sources:
  Spectrum  flat: spectral_index > -0.5 (of the source's most polarized component); steep otherwise.  Delta_S = X(flat) - X(steep).
  Size      compact: largest deconvolved major axis over the source's components below the cell's median; Delta_Z = X(compact) -
            X(extended).
Null for each: 1,000 relabellings within the same cells keeping the group sizes; t = (Delta - mean)/sd.

Data: Entry 193's (data/spice-racs-dr2/spice-racs.dr2.fits.gz through Entry 171's caches spice_rm.npz and extra.npz, and
      Entry 176's components.npz for the deconvolved sizes; the eRASS1, MCXC and PSZ2 catalogues as Entries 176 and 179).
Run from the repository root:
  .venv/bin/python -I entries/199-bright-source-rotation/bright_rotation.py synthetic
  .venv/bin/python -I entries/199-bright-source-rotation/bright_rotation.py run
"""
import json, os, sys, time
import numpy as np
from scipy.spatial import cKDTree
HERE = os.path.dirname(os.path.abspath(__file__)); ROOT = os.path.abspath(os.path.join(HERE, '..', '..'))
sys.path.insert(0, os.path.join(ROOT, 'entries', '193-bright-sources'))
import bright as br                                     # noqa: E402
c = br.c
COMP = os.path.join(ROOT, 'entries', '176-cluster-faraday-profile', 'work', 'components.npz')
CFG = dict(seed=20261199, nshuf=1000, s_bright=0.3, s_strong=1.0, alpha_flat=-0.5, min_group=200)


def source_props(src):
    rows, _, _ = c.load_spice()
    rs = rows['row_src']
    X = np.load(br.EXTRA); C = np.load(COMP)
    n = len(src['e'])
    pol = np.nan_to_num(X['polint'], nan=-1.0)
    order = np.lexsort((-pol, rs)); first = np.full(n, -1); first[rs[order][::-1]] = order[::-1]
    alpha = X['spectral_index'][first].astype(float)
    sig = X['sigma_add'][first].astype(float); fp = X['fracpol'][first].astype(float)
    size = np.zeros(n); np.maximum.at(size, rs, np.nan_to_num(C['dc_maj'], nan=0.0))
    nrow = np.bincount(rs, minlength=n)
    return dict(alpha=alpha, size=size, nrow=nrow, sigma_add=sig, fracpol=fp)


def field_sample(synthetic=False):
    src, F, PI, info = br.load(synthetic=synthetic)          # synthetic: rotation measures set to zero, never read
    k, D = br.sample_idx(src)
    cl, _, cinfo = br.all_clusters()
    tree = cKDTree(c.gal_unit(src['l'][k], src['b'][k]))
    x, _ = c.scaled_distance(tree, len(k), cl)
    far = ~np.isfinite(x)
    P = source_props(src)
    return dict(D=D[far], E=src['e'][k][far], F=F[k][far], **{key: v[k][far] for key, v in P.items()}), dict(info, clusters=cinfo)


def cells_for(S, m):
    fb = (S['F'][m] >= CFG['s_strong']).astype(int)
    e = S['E'][m]; et = np.searchsorted(np.quantile(e, [1 / 3, 2 / 3]), e, side='right')
    return fb * 3 + et


def split_test(S, bright, lab, rng, nshuf, Vf):
    """lab: boolean over the bright sources (True = flat or compact).  Delta = X(True) - X(False), relabelled within cells."""
    D, E = S['D'][bright], S['E'][bright]
    cells = cells_for(S, bright)
    groups = [np.nonzero(cells == g)[0] for g in np.unique(cells)]
    def delta(L):
        return c.V_of(D[L], E[L]) - c.V_of(D[~L], E[~L])
    d0 = delta(lab)
    null = np.empty(nshuf)
    for s in range(nshuf):
        L = np.zeros(len(lab), bool)
        for g in groups:
            L[g[rng.permutation(len(g))[: int(lab[g].sum())]]] = True
        null[s] = delta(L)
    mu, sd = float(null.mean()), float(null.std(ddof=1))
    return dict(n_true=int(lab.sum()), n_false=int((~lab).sum()), X_true=c.V_of(D[lab], E[lab]) - Vf, X_false=c.V_of(D[~lab], E[~lab]) - Vf,
                delta=float(d0), null_mean=mu, null_sd=sd, t=float((d0 - mu) / sd))


def decide(T, name):
    if min(T['n_true'], T['n_false']) < CFG['min_group']:
        return 'not tested'
    if T['t'] >= 3:
        return {'spectrum': 'the excess sits in flat-spectrum sources (cores)', 'size': 'the excess sits in compact sources'}[name]
    if T['t'] <= -3:
        return {'spectrum': 'the excess sits in steep-spectrum sources (lobes)', 'size': 'the excess sits in extended sources'}[name]
    if abs(T['t']) < 2:
        return 'no difference detected'
    return 'unresolved'


def labels(S, bright):
    a = S['alpha'][bright]
    flat = np.isfinite(a) & (a > CFG['alpha_flat'])
    sz = S['size'][bright]
    cells = cells_for(S, bright)
    compact = np.zeros(len(sz), bool)
    for g in np.unique(cells):
        m = cells == g
        compact[m] = sz[m] < np.median(sz[m])
    return flat, compact


def main(mode):
    t0 = time.time()
    rng = np.random.default_rng(CFG['seed'])
    S, info = field_sample(synthetic=(mode == 'synthetic'))
    bright = S['F'] >= CFG['s_bright']
    flat, compact = labels(S, bright)
    out = dict(config=CFG, info=info, n_field=int(len(S['D'])), n_bright=int(bright.sum()), n_flat=int(flat.sum()), n_compact=int(compact.sum()),
               flat_and_compact=int((flat & compact).sum()),
               size_arcsec_median_bright=float(np.median(S['size'][bright])), alpha_median_bright=float(np.nanmedian(S['alpha'][bright])))
    if mode == 'synthetic':
        # synthetic residuals: Student-t field (4 dof, 1.4826 MAD = 8.4, V near the real field's 70) + noise e; bright sources get an
        # extra Gaussian variance of 75 rad^2/m^4 spread evenly, or all in the flat (or compact) group at the same mean
        res = {}
        for case in ('even', 'flat_only', 'compact_only', 'flat_2x'):
            rows_ = []
            for k in range(10):
                t = rng.standard_t(4, len(S['D'])); t = t / (1.4826 * np.median(np.abs(t))) * 8.4
                d = t + S['E'] * rng.standard_normal(len(S['D']))
                b_idx = np.nonzero(bright)[0]
                if case == 'even':
                    v = np.full(len(b_idx), 75.0)
                elif case == 'flat_only':
                    v = np.where(flat, 75.0 * len(flat) / max(flat.sum(), 1), 0.0)
                elif case == 'compact_only':
                    v = np.where(compact, 150.0, 0.0)
                else:
                    v = np.where(flat, 100.0, 50.0)
                d[b_idx] += np.sqrt(v) * rng.standard_normal(len(b_idx))
                Sx = dict(S, D=d)
                Vf = c.V_of(Sx['D'], Sx['E'])
                A = split_test(Sx, bright, flat, rng, 200, Vf); Z = split_test(Sx, bright, compact, rng, 200, Vf)
                rows_.append(dict(spectrum=dict(t=A['t'], delta=A['delta'], sd=A['null_sd'], decision=decide(A, 'spectrum')),
                                  size=dict(t=Z['t'], delta=Z['delta'], sd=Z['null_sd'], decision=decide(Z, 'size'))))
            res[case] = rows_
            print(case, [(round(r['spectrum']['t'], 1), round(r['size']['t'], 1)) for r in rows_], flush=True)
        out['synthetic'] = res
    else:
        Vf = c.V_of(S['D'], S['E'])
        out['V_field'] = Vf
        out['X_bright'] = c.V_of(S['D'][bright], S['E'][bright]) - Vf
        A = split_test(S, bright, flat, rng, CFG['nshuf'], Vf); Z = split_test(S, bright, compact, rng, CFG['nshuf'], Vf)
        out['spectrum'] = A; out['size'] = Z
        out['decision'] = dict(spectrum=decide(A, 'spectrum'), size=decide(Z, 'size'))
        rep = {}
        # the four combinations
        for name, m in (('flat_compact', flat & compact), ('flat_extended', flat & ~compact), ('steep_compact', ~flat & compact),
                        ('steep_extended', ~flat & ~compact)):
            D, E = S['D'][bright][m], S['E'][bright][m]
            rep[name] = dict(n=int(m.sum()), X=c.V_of(D, E) - Vf if m.sum() >= 20 else None)
        # by flux bin
        for fb, sel in (('0.3_1Jy', S['F'][bright] < CFG['s_strong']), ('ge_1Jy', S['F'][bright] >= CFG['s_strong'])):
            sub = np.zeros(len(S['D']), bool); sub[np.nonzero(bright)[0][sel]] = True
            f2, c2 = flat[sel], compact[sel]
            rep['spectrum_' + fb] = split_test(S, sub, f2, rng, 300, Vf)
            rep['size_' + fb] = split_test(S, sub, c2, rng, 300, Vf)
        # in-band depolarization and fractional polarization, split at the cell median
        for name, key in (('sigma_add_high_minus_low', 'sigma_add'), ('fracpol_low_minus_high', 'fracpol')):
            v = S[key][bright]; cells = cells_for(S, bright); L = np.zeros(len(v), bool)
            for g in np.unique(cells):
                m = cells == g
                L[m] = (v[m] >= np.nanmedian(v[m])) if key == 'sigma_add' else (v[m] < np.nanmedian(v[m]))
            rep[name] = split_test(S, bright, L, rng, 300, Vf)
        # single-component against multi-component sources
        rep['single_minus_multi_component'] = split_test(S, bright, S['nrow'][bright] == 1, rng, 300, Vf)
        out['reported'] = rep
    out['seconds'] = round(time.time() - t0)
    json.dump(out, open(os.path.join(HERE, {'synthetic': 'synthetic.json', 'run': 'results.json'}[mode]), 'w'), indent=1, default=float)
    print(json.dumps({k: v for k, v in out.items() if k != 'synthetic'}, default=float)[:3000])


if __name__ == '__main__':
    main(sys.argv[1] if len(sys.argv) > 1 else 'synthetic')
