"""Entry 193, after the frozen result (post hoc; changes nothing in the decision of section 193).

Removing the sight lines within 8 arcmin of a bright source took Entry 176's excess inside R500 from +105.5 to +90.1 rad^2/m^4.
Which sight lines went?  For the real eRASS1 clusters (Entry 176's list): the scaled distance x of the sight lines inside R500
that were removed and kept, how many of the removed are bright themselves, and V of each group with the field V subtracted.
Also the share of bright sources among the 10,449 union sight lines of Entries 171-174 by redshift.  Writes posthoc.json.  Run from the repository root:  .venv/bin/python -I entries/193-bright-sources/posthoc.py
"""
import json, os, sys
import numpy as np
from scipy.spatial import cKDTree
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import bright as br  # noqa: E402
c = br.c
src, F, PI, info = br.load()
k, D = br.sample_idx(src)
E = src['e'][k]
cl, _ = c.load_clusters()
tree = cKDTree(c.gal_unit(src['l'][k], src['b'][k]))
x, _ = c.scaled_distance(tree, len(k), cl)
y, _ = br.nearest_bright(c.gal_unit(src['l'][k], src['b'][k]), src['l'][br.np.nonzero(F >= 0.3)[0]], src['b'][br.np.nonzero(F >= 0.3)[0]])
selfb = F[k] >= 0.3
removed = selfb | (y < 8.0)
far = ~np.isfinite(x)
Vf = c.V_of(D[far], E[far])
out = dict(field_V=Vf)
for name, m in (('inside_R500_kept', (x < 1) & ~removed), ('inside_R500_removed', (x < 1) & removed),
                ('inside_R500_removed_bright_themselves', (x < 1) & selfb), ('inside_R500_removed_neighbours', (x < 1) & removed & ~selfb),
                ('inside_0.5R500_kept', (x < 0.5) & ~removed), ('inside_0.5R500_removed', (x < 0.5) & removed),
                ('field_removed', far & removed), ('field_kept', far & ~removed)):
    out[name] = dict(n=int(m.sum()), median_x=float(np.median(x[m])) if np.isfinite(x[m]).any() else None,
                     V_minus_field=float(c.V_of(D[m], E[m]) - Vf) if m.sum() >= 20 else None)
# the field split further: bright sources themselves by flux, and faint neighbours within 8'; with a rotated-list null for the
# neighbours only (bright sources themselves have no rotated counterpart; their V is compared with field sources of the same
# error, since bright sources are better measured)
X = np.load(br.EXTRA); rows, _, _ = c.load_spice()
cplx = np.zeros(len(F), bool); np.logical_or.at(cplx, rows['row_src'], X['complex_sigma_add_flag'] == b'T')
for name, m in (('field_bright_0.3_1Jy', far & (F[k] >= 0.3) & (F[k] < 1)), ('field_bright_ge_1Jy', far & (F[k] >= 1)),
                ('field_faint_within_8arcmin', far & ~selfb & (y < 8.0)),
                ('field_bright_faraday_simple', far & selfb & ~cplx[k]), ('field_bright_faraday_complex', far & selfb & cplx[k])):
    out[name] = dict(n=int(m.sum()), median_e=float(np.median(E[m])), V_minus_field=float(c.V_of(D[m], E[m]) - Vf))
# field sources matched in error to the bright ones: those with e below the bright sources' 75th percentile of e
eb = E[far & selfb]
for q in (0.25, 0.5, 0.75):
    m = far & ~selfb & (E <= np.quantile(eb, q))
    out['field_faint_e_le_bright_q%d' % int(q * 100)] = dict(n=int(m.sum()), e_cut=float(np.quantile(eb, q)), V_minus_field=float(c.V_of(D[m], E[m]) - Vf))
# the share of bright sources among the union's quasar sight lines (Entries 171-174), by redshift octile; positions and fluxes only
u = np.load(os.path.join(c.ROOT, 'entries', '174-quaia-replication', 'work', 'union.npz'))
dd, jj = cKDTree(c.gal_unit(src['l'], src['b'])).query(c.gal_unit(u['l'], u['b']))
assert dd.max() < 1e-9
Fu, zu = F[jj], u['z']
qs = np.quantile(zu, np.linspace(0, 1, 9))
out['union_bright_share_by_z_octile'] = [dict(z_lo=float(qs[i]), z_hi=float(qs[i + 1]),
                                              share_ge_0p3Jy=float((Fu[(zu >= qs[i]) & (zu <= qs[i + 1])] >= 0.3).mean()))
                                         for i in range(8)]
json.dump(out, open(os.path.join(HERE, 'posthoc.json'), 'w'), indent=1)
print(json.dumps(out, indent=1))
