"""Workbench Entry 200: does the Faraday growth with redshift sit in flat-spectrum (core-dominated) quasars?

The rotation-measure scatter of quasars at 0.9 GHz grows with redshift (Entries 171-174; on the union of 10,449 sight lines,
62.8 rad^2/m^4 of variance per unit log10(1+z), Entries 188 and 196).  Entry 199 found that the extra rotation of bright sources
is made at the sources, in compact sources depolarized within the band, with a lean (t = +2.2) toward flat spectra.  Jet cores
give one route by which a source-local rotation could grow with redshift: at a fixed observed 0.9 GHz a quasar at redshift z is
seen at a rest frequency 0.9(1+z) GHz, closer to its core, where parsec-scale rotation rises roughly as the rest frequency
squared or faster; with the (1+z)^-2 of the observed frame, the observed scatter is flat (exponent 2) or grows (above 2).  If
that is the growth, it sits in flat-spectrum, core-dominated quasars.  Intervening plasma does not know the source's spectrum.

Split: spectral index of the source's most polarized component (SPICE-RACS spectral_index, 0.8-1.1 GHz); flat if alpha > -0.5,
as Entry 199.  Within Entry 196's cells (8 equal-count redshift bins x RM-error tercile), Delta = s_V(flat) - s_V(steep), with
s_V Entry 188's variance slope (8 equal-count z bins within each group).  Null: 1,000 relabellings within the cells keeping each
cell's count of flat sources.  The flat share of the growth, if flat sources (fraction f) have slope g_f and steep ones g_s with
f g_f + (1 - f) g_s = G:  phi = f + f (1 - f) (Delta - null mean) / G,  G = 62.8 (Entry 196's constant).

Data: as entries/196-depolarization-growth/sample.py (the union of Entry 174; Entry 171's row cache spice_rm.npz and its
      extra.npz, row-aligned), and Entry 176's components.npz for the reported size split.  No new download.
Run from the repository root:
  .venv/bin/python -I entries/200-cores-growth/cores_growth.py synthetic   # synthetic RMs; no real RM is read
  .venv/bin/python -I entries/200-cores-growth/cores_growth.py run         # the frozen test
"""
import json, os, sys, time
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); ROOT = os.path.abspath(os.path.join(HERE, '..', '..'))
sys.path.insert(0, os.path.join(ROOT, 'entries', '196-depolarization-growth'))
import sample as smp                                   # noqa: E402
import depol_growth as dg                              # noqa: E402
EXTRA = dg.EXTRA
COMP = os.path.join(ROOT, 'entries', '176-cluster-faraday-profile', 'work', 'components.npz')
CFG = dict(nbins=8, nshuf=1000, seed=20261200, G=62.8, alpha_flat=-0.5, share_cut=0.5, bulk_cut=0.75, min_n=200, z_syn=10, nsyn_shuf=200)


def per_source(src, rows_src):
    """Spectral index of each source's most polarized row; largest deconvolved major axis over its rows."""
    X = np.load(EXTRA); C = np.load(COMP)
    assert len(C['dc_maj']) == len(rows_src), 'components.npz does not match the row cache'
    pol = np.nan_to_num(X['polint'], nan=-1.0)
    order = np.lexsort((-pol, rows_src))
    first = np.full(rows_src.max() + 1, -1); s_sorted = rows_src[order]; first[s_sorted[::-1]] = order[::-1]
    size = np.zeros(rows_src.max() + 1); np.maximum.at(size, rows_src, np.nan_to_num(C['dc_maj'], nan=0.0))
    return dict(alpha=X['spectral_index'][first].astype(float), size=size)


def relabel(lab, cells, rng):
    L = np.zeros(len(lab), bool)
    for c in np.unique(cells):
        g = np.nonzero(cells == c)[0]
        L[g[rng.permutation(len(g))[: int(lab[g].sum())]]] = True
    return L


def split_test(z, d, e, lab, nbins, nshuf, rng, G):
    cells = dg.cells_of(z, e, nbins)
    sv = lambda L: dg.vslope(z[L], d[L], e[L], nbins)
    D = sv(lab) - sv(~lab)
    null = np.array([(lambda L: sv(L) - sv(~L))(relabel(lab, cells, rng)) for _ in range(nshuf)])
    mu, sd = float(null.mean()), float(null.std())
    f = float(lab.mean()); k = f * (1 - f) / G
    return dict(n=int(len(z)), n_true=int(lab.sum()), f=f, delta=float(D), null_mean=mu, null_sd=sd, t=float((D - mu) / sd),
                phi=float(f + k * (D - mu)), phi_lo95=float(f + k * (D - mu - 1.645 * sd)), phi_up95=float(f + k * (D - mu + 1.645 * sd)),
                s_V_all=dg.vslope(z, d, e, nbins), s_V_true=sv(lab), s_V_false=sv(~lab),
                true_share_by_zbin=[float(lab[cells // 3 == b].mean()) for b in range(nbins)])


def decide(T):
    if min(T['n_true'], T['n'] - T['n_true']) < CFG['min_n']:
        return 'not tested'
    if T['phi_lo95'] > CFG['share_cut']:
        return 'flat-spectrum sources carry most of the growth (cores)'
    if T['phi_up95'] < CFG['share_cut']:
        return 'flat-spectrum sources carry less than half of the growth'
    if T['phi_up95'] < CFG['bulk_cut']:
        return 'flat-spectrum sources carry less than three quarters of the growth'
    return 'unresolved'


def synthetic_d(z, e, lab, rng, phi, G):
    """Student-t scatter (4 dof, 1.4826 MAD = 7.8 rad/m^2) plus noise e, plus growth in variance: a share phi of G carried by the
    flat sources (slope phi G / f), the rest by the steep ones; phi = None for no growth."""
    t = rng.standard_t(4, size=len(z)); t = t / (1.4826 * np.median(np.abs(t))) * 7.8
    xz = np.log10(1 + z); x0 = xz.min(); f = lab.mean()
    if phi is None:
        extra = np.zeros(len(z))
    else:
        extra = np.where(lab, phi * G / f, (1 - phi) * G / (1 - f)) * (xz - x0)
    return t * np.sqrt(1 + extra / 7.8 ** 2) + e * rng.standard_normal(len(z))


def main(mode):
    t0 = time.time()
    rng = np.random.default_rng(CFG['seed'])
    U, src, rows = smp.union()
    P = per_source(src, rows['row_src'])
    s = U['src']
    al = P['alpha'][s]
    ok = np.isfinite(al)
    z, e = U['z'][ok], U['e'][ok]
    flat = al[ok] > CFG['alpha_flat']
    out = dict(config=CFG, n_union=int(len(s)), n_alpha=int(ok.sum()), n_flat=int(flat.sum()), f_flat=float(flat.mean()),
               alpha_median=float(np.median(al[ok])), flat_share_by_zbin=[float(flat[dg.cells_of(z, e, CFG['nbins']) // 3 == b].mean())
                                                                          for b in range(CFG['nbins'])])
    if mode == 'synthetic':
        cases = {}
        for label, phi in (('no_growth', None), ('even', float(flat.mean())), ('half', 0.5), ('all_flat', 1.0)):
            runs = []
            for _ in range(CFG['z_syn']):
                d = synthetic_d(z, e, flat, rng, phi, CFG['G'])
                T = split_test(z, d, e, flat, CFG['nbins'], CFG['nsyn_shuf'], rng, CFG['G'])
                runs.append(dict(phi=T['phi'], phi_lo95=T['phi_lo95'], phi_up95=T['phi_up95'], t=T['t'], null_sd=T['null_sd'],
                                 s_V_all=T['s_V_all'], decision=decide(T)))
            cases[label] = runs
            print(label, [(round(r['phi'], 2), round(r['phi_lo95'], 2), round(r['phi_up95'], 2), round(r['t'], 1)) for r in runs], flush=True)
        out['synthetic'] = cases
    elif mode == 'run':
        d = U['d'][ok]
        T = split_test(z, d, e, flat, CFG['nbins'], CFG['nshuf'], rng, CFG['G'])
        out['primary_spectrum'] = T
        out['decision'] = decide(T)
        rep = {}
        # phi with G taken from the same sight lines instead of 62.8
        Gm = T['s_V_all']; f = T['f']
        rep['phi_with_measured_G'] = dict(G=Gm, phi=f + f * (1 - f) * (T['delta'] - T['null_mean']) / Gm)
        # size: compact (largest deconvolved major axis below the cell median) against extended
        sz = P['size'][s][ok]; cells = dg.cells_of(z, e, CFG['nbins'])
        compact = np.zeros(len(sz), bool)
        for c in np.unique(cells):
            m = cells == c
            compact[m] = sz[m] < np.median(sz[m])
        rep['size_compact'] = split_test(z, d, e, compact, CFG['nbins'], 300, rng, CFG['G'])
        # flat and compact together, against the rest
        rep['flat_and_compact'] = split_test(z, d, e, flat & compact, CFG['nbins'], 300, rng, CFG['G'])
        # each sample of the union
        smpl = U['sample'][ok]
        for name, k in (('milliquas', 0), ('desi_only', 1), ('quaia_new', 2)):
            m = smpl == k
            rep['spectrum_' + name] = split_test(z[m], d[m], e[m], flat[m], CFG['nbins'], 300, rng, CFG['G'])
        # a stricter line: alpha > -0.3
        rep['spectrum_alpha_gt_m0p3'] = split_test(z, d, e, al[ok] > -0.3, CFG['nbins'], 300, rng, CFG['G'])
        out['reported'] = rep
    out['seconds'] = round(time.time() - t0)
    json.dump(out, open(os.path.join(HERE, {'synthetic': 'synthetic.json', 'run': 'results.json'}[mode]), 'w'), indent=1, default=float)
    print(json.dumps({k: v for k, v in out.items() if k != 'synthetic'}, default=float)[:2500])


if __name__ == '__main__':
    main(sys.argv[1] if len(sys.argv) > 1 else 'synthetic')
