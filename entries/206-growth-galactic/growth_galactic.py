"""Workbench Entry 206: is the Faraday growth with redshift Galactic?

The rotation-measure scatter of quasars at 0.9 GHz grows with redshift (Entries 171-174; 10,449 sight lines).  Entry 202 showed
it is on the sky, not in the SPICE-RACS catalogue; but the Milky Way is on the sky too.  If the growth were a residual of the
Galactic foreground (left after subtracting the median of neighbours within 3 deg), it would sit where the Galaxy's ionized gas
is bright.  Before this rule (tracer.json, no RM read): Galactic Halpha at the sight lines is flat with redshift (median
0.91-0.96 R in every z octile, Spearman -0.01), so sky position cannot carry a foreground into a redshift trend; a Galactic
origin would need the growth concentrated on Halpha-bright sight lines at equal z and RM error.

Test (Entry 196's machinery, unchanged): within cells of 8 z bins x 3 RM-error terciles, sight lines with Halpha above the cell
median are 'bright'.  Delta = s_V(bright) - s_V(faint) (Entry 188's variance slope), against 1,000 random half splits within
the same cells; t = (Delta - mean)/sd; eps = (Delta - mean)/(2 G), G = 62.8, the share of the growth beyond an even split.
Decision: n < 200: not tested; t >= 3: the growth sits where Galactic ionized gas is bright (Galactic); t <= -3: it sits where
Halpha is faint; |t| < 2 and eps_up95 < 0.5: not concentrated where Galactic ionized gas is bright; otherwise unresolved.
Reported: the same split by neighbour roughness (1.4826 MAD of the RMs of the >= 10 neighbours within 3 deg, the foreground's
own structure) and by latitude (lower |b| as 'high'); each sample alone.

Data: data/halpha-finkbeiner2003/lambda_halpha_fwhm06_0512.fits (see entries/205-axial-feature-halpha/halpha_feature.py),
      and the union of Entry 174 (entries/196-depolarization-growth/sample.py and the files it cites).
Run from the repository root:
  .venv/bin/python -I entries/206-growth-galactic/growth_galactic.py synthetic   # synthetic RMs; no real RM is read
  .venv/bin/python -I entries/206-growth-galactic/growth_galactic.py run
"""
import json, os, sys, time
import numpy as np
from scipy.spatial import cKDTree
HERE = os.path.dirname(os.path.abspath(__file__)); ROOT = os.path.abspath(os.path.join(HERE, '..', '..'))
sys.path.insert(0, HERE); sys.path.insert(0, os.path.join(ROOT, 'entries', '196-depolarization-growth'))
import depol_growth as dg                               # noqa: E402
import tracer                                           # noqa: E402
smp, q = dg.smp, dg.q
CFG = dict(nbins=8, nshuf=1000, seed=20261206, G=62.8, share_cut=0.5, min_n=200, nsyn=5, nshuf_syn=200, nshuf_rep=300)
dg.CFG['G'] = CFG['G']


def decide(T):
    if T['n'] < CFG['min_n']:
        return 'not tested'
    if T['t'] >= 3:
        return 'the growth sits where Galactic ionized gas is bright (Galactic)'
    if T['t'] <= -3:
        return 'the growth sits where Galactic Halpha is faint'
    if abs(T['t']) < 2 and T['eps_up95'] < CFG['share_cut']:
        return 'not concentrated where Galactic ionized gas is bright'
    return 'unresolved'


def roughness(U, src):
    """1.4826 MAD of the RMs of the neighbours (within 3 deg, excluding the source) used for each sight line's foreground."""
    tree = cKDTree(q.unit(src['ra'], src['dec']))
    s = U['src']
    lists = tree.query_ball_point(q.unit(src['ra'][s], src['dec'][s]), q.chord(q.CFG['fg_radius']))
    out = np.full(len(s), np.nan)
    for k, (i, L) in enumerate(zip(s, lists)):
        L = [m for m in L if m != i]
        if len(L) >= q.CFG['min_neigh']:
            r = src['rm'][L]; out[k] = 1.4826 * np.median(np.abs(r - np.median(r)))
    return out


def main(mode):
    t0 = time.time()
    rng = np.random.default_rng(CFG['seed'])
    U, src, rows = smp.union()
    I = tracer.halpha_at(U['l'], U['b'])
    out = dict(config=CFG, n_union=int(len(U['z'])))
    if mode == 'synthetic':
        cases = {}
        for label in ('none', 'uniform', 'in_high'):
            runs = []
            for k in range(CFG['nsyn']):
                d = dg.synthetic_d(U['z'], U['e'], I, rng, label, CFG['G'])
                T = dg.delta_test(U['z'], d, U['e'], I, CFG['nbins'], CFG['nshuf_syn'], rng)
                runs.append(dict(t=T['t'], eps=T['eps'], eps_up95=T['eps_up95'], null_sd=T['null_sd'], s_V_all=T['s_V_all'], decision=decide(T)))
            cases[label] = runs
            print(label, [(round(r['t'], 2), round(r['eps'], 2), round(r['eps_up95'], 2), r['decision'][:24]) for r in runs], flush=True)
        out['synthetic'] = cases
    else:
        out['primary_halpha'] = T = dg.delta_test(U['z'], U['d'], U['e'], I, CFG['nbins'], CFG['nshuf'], rng)
        out['decision'] = decide(T)
        rep = {}
        R = roughness(U, src)
        rep['neighbour_roughness'] = dg.delta_test(U['z'], U['d'], U['e'], R, CFG['nbins'], CFG['nshuf_rep'], rng)
        rep['low_latitude'] = dg.delta_test(U['z'], U['d'], U['e'], -np.abs(U['b']), CFG['nbins'], CFG['nshuf_rep'], rng)
        for name, k in (('milliquas', 0), ('desi_only', 1), ('quaia_new', 2)):
            m = U['sample'] == k
            rep['halpha_sample_' + name] = dg.delta_test(U['z'][m], U['d'][m], U['e'][m], I[m], CFG['nbins'], CFG['nshuf_rep'], rng)
        out['reported'] = rep
    out['seconds'] = round(time.time() - t0)
    json.dump(out, open(os.path.join(HERE, {'synthetic': 'synthetic.json', 'run': 'results.json'}[mode]), 'w'), indent=1, default=float)
    print(json.dumps({k: v for k, v in out.items() if k not in ('synthetic', 'reported', 'config')}, default=float)[:2500])


if __name__ == '__main__':
    main(sys.argv[1] if len(sys.argv) > 1 else 'synthetic')
