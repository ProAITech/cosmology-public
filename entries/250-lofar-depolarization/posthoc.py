"""Workbench Entry 250, post hoc (after the frozen result).
1. Field expectation: the frozen shuffle pool contains the depleted sources inside R500, so every cell share is lowered and sources
   elsewhere look in excess (zero-sum). Here the expected count uses cell shares from field sources only (x >= 4 R500 of every
   Wen-Han cluster), with binomial errors.
2. Source size: background sources inside 2 R500 split at the median largest angular size (LAS) of the class.
3. Cluster mass: background sources inside R500 split at the median M500 of their clusters.
Writes posthoc.json. Run from the repository root."""
import json, os, sys
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); ROOT = os.path.dirname(os.path.dirname(HERE))
sys.path.insert(0, HERE)
import lofar_depol as L   # noqa: E402
from astropy.io import fits
S = L.sources(); pol = L.polarized(S); cl = L.wen_han(); c = L.c
vec = c.gal_unit(S['l'], S['b'])
x, w = L.scaled(vec, cl); bk = L.behind(S, x, w, cl)
zc = cl['z'][np.maximum(w, 0)]
member = (w >= 0) & (np.abs(S['z'] - zc) <= 0.02 + 2 * S['ze']); front = (w >= 0) & (S['z'] + 2 * S['ze'] < zc - 0.02)
field = ~np.isfinite(x)
cells = np.unique(S['cell'])
share = np.zeros(cells.max() + 1); nf = np.zeros(cells.max() + 1)
for k in cells:
    m = field & (S['cell'] == k); nf[k] = m.sum(); share[k] = pol[m].sum() / m.sum() if m.sum() else np.nan
p = share[S['cell']]
def expect(sel):
    sel = sel & np.isfinite(p)
    e = p[sel].sum(); v = (p[sel] * (1 - p[sel])).sum()
    o = int(pol[sel].sum()); n = int(sel.sum())
    return dict(n=n, polarized=o, expected=float(e), sd=float(np.sqrt(v)), ratio=float(o / e) if e else None, t=float((o - e) / np.sqrt(v)) if v else None)
out = dict(field_sources=int(field.sum()), field_polarized=int(pol[field].sum()), field_share=float(pol[field].sum() / field.sum()))
rng = lambda k: (x >= L.CFG['ranges'][k][0]) & (x < L.CFG['ranges'][k][1])
for lab, sel in (('background', bk), ('members', member), ('foreground', front), ('all', w >= 0)):
    out[lab] = {k: expect(sel & rng(k)) for k in 'ABC'}
    print(lab, {k: (v['polarized'], round(v['expected'], 1), round(v['ratio'], 2), round(v['t'], 2)) for k, v in out[lab].items()}, flush=True)
# combined background A+B
out['background_AB'] = expect(bk & (x < 2))
# size split
V = fits.open(L.P.VAC, memmap=True)[1].data
names = np.char.strip(np.asarray(V['Source_Name']).astype(str))
idx = {n: i for i, n in enumerate(names)}
las = np.array([float(V['LAS'][idx[n]]) for n in S['name']])
def expect_cls(sel, cls):
    # expected from field cell shares of the same size class (compact sources are less often polarized everywhere)
    sh = np.full(cells.max() + 1, np.nan)
    for k in cells:
        m = field & cls & (S['cell'] == k)
        if m.sum():
            sh[k] = pol[m].sum() / m.sum()
    pp = sh[S['cell']]; sel = sel & cls & np.isfinite(pp)
    e = pp[sel].sum(); v = (pp[sel] * (1 - pp[sel])).sum(); o = int(pol[sel].sum())
    return dict(n=int(sel.sum()), polarized=o, expected=float(e), sd=float(np.sqrt(v)), ratio=float(o / e) if e else None, t=float((o - e) / np.sqrt(v)) if v else None)
med_all = float(np.median(las[bk & (x < 2) & np.isfinite(las)]))
fcomp = field & np.isfinite(las) & (las <= med_all); fext = field & np.isfinite(las) & (las > med_all)
out['field_share_compact'] = float(pol[fcomp].sum() / fcomp.sum()); out['field_share_extended'] = float(pol[fext].sum() / fext.sum())
for k in ('A', 'B'):
    sel = bk & rng(k) & np.isfinite(las)
    out[f'size_{k}'] = dict(median_las_arcsec=med_all, compact=expect_cls(sel, las <= med_all), extended=expect_cls(sel, las > med_all))
    print('size', k, round(med_all, 1), out[f'size_{k}']['compact'], out[f'size_{k}']['extended'], flush=True)
print('field share compact %.5f extended %.5f' % (out['field_share_compact'], out['field_share_extended']))
m5 = cl['m500'][np.maximum(w, 0)]
sel = bk & rng('A'); med = float(np.median(m5[sel]))
out['mass_A'] = dict(median_m500_1e13=med, low=expect(sel & (m5 <= med)), high=expect(sel & (m5 > med)))
sel = bk & rng('B'); medb = float(np.median(m5[sel]))
out['mass_B'] = dict(median_m500_1e13=medb, low=expect(sel & (m5 <= medb)), high=expect(sel & (m5 > medb)))
print('mass A', med, out['mass_A']['low']['ratio'], out['mass_A']['high']['ratio'], '| B', out['mass_B']['low']['ratio'], out['mass_B']['high']['ratio'])
json.dump(out, open(os.path.join(HERE, 'posthoc.json'), 'w'), indent=1)
print(json.dumps(out['background_AB']))
