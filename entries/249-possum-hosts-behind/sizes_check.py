"""Workbench Entry 249, dated check (after the result): are the background radio galaxies of Entry 248 more extended than Entry 180's
background quasars, as the averaging reading of their smaller excess needs? Largest deconvolved major axis over a source's SPICE-RACS
components (Entry 199's definition; Entry 176's components.npz). No rotation measure is used. Writes sizes_check.json."""
import json, os, sys
import numpy as np
from scipy.spatial import cKDTree
HERE = os.path.dirname(os.path.abspath(__file__)); ROOT = os.path.dirname(os.path.dirname(HERE))
sys.path.insert(0, os.path.join(ROOT, 'entries', '248-cluster-hosts-behind'))
import hosts_behind as HB  # noqa: E402
B180, C = HB.B180, HB.C
S, k, z, zerr, spec, cat = HB.hosts_on_sample()
rows, src, _ = C.load_spice()
Cc = np.load(os.path.join(ROOT, 'entries', '176-cluster-faraday-profile', 'work', 'components.npz'))
size_all = np.zeros(len(src['e'])); np.maximum.at(size_all, rows['row_src'], np.nan_to_num(Cc['dc_maj'], nan=0.0)); size = size_all[k]
zs, _ = B180.source_redshifts(rows, len(src['rm']), [B180.load_milliquas(), B180.load_desi(), B180.load_quaia()]); zq = zs[k]
cl, _ = B180.all_clusters()
x, w = C.scaled_distance(cKDTree(C.gal_unit(S['l'], S['b'])), len(k), cl); zc = cl['z'][np.maximum(w, 0)]
bq = np.isfinite(zq) & (w >= 0) & (zq > zc + 0.1) & (x < 1); bh = np.isfinite(z) & (w >= 0) & (z - 2 * zerr > zc + 0.1) & (x < 1)
out = {}
for name, m in (('quasars_behind_R500', bq), ('hosts_behind_R500', bh), ('all_quasars', np.isfinite(zq)), ('all_hosts', np.isfinite(z))):
    s = size[m]
    out[name] = dict(n=int(m.sum()), median_arcsec=float(np.median(s)), q75_arcsec=float(np.quantile(s, 0.75)), unresolved_share=float(np.mean(s == 0)))
out['median_z'] = dict(quasars_behind=float(np.median(zq[bq])), hosts_behind=float(np.median(z[bh])))
json.dump(out, open(os.path.join(HERE, 'sizes_check.json'), 'w'), indent=1); print(json.dumps(out, indent=1))
