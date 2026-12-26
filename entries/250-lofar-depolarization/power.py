"""Workbench Entry 250, power study before the rule (no RM-grid position is set beside a cluster here).

Question: do galaxy clusters depolarize background radio sources at 144 MHz (LoTSS), and how far out? Denominator: LoTSS DR2
value-added catalogue sources (data/lotss-dr2-vac/combined-release-v1.2-LM_opt_mass.fits, Hardcastle et al. 2023) with host
redshifts; numerator: those in the LoTSS DR2 RM grid (data/lotss-dr2-rm/rmcat.tsv, O'Sullivan et al. 2023, VizieR
J/MNRAS/519/5723; 541,193 bytes, sha256 fadda6de...). Clusters: Entry 180's 10,151 (eRASS1, MCXC, PSZ2).
Read here: VAC positions, fluxes and redshifts against the clusters; the RM grid only as a global polarized share per peak-flux
bin (matched by LoTSS DR2 source name), never by position relative to a cluster.
Run from the repository root:  .venv/bin/python -I entries/250-lofar-depolarization/power.py
"""
import json, os, sys
import numpy as np
from astropy.io import fits
from scipy.spatial import cKDTree
HERE = os.path.dirname(os.path.abspath(__file__)); ROOT = os.path.dirname(os.path.dirname(HERE))
sys.path.insert(0, os.path.join(ROOT, 'entries', '224-possum-clusters'))
import possum_clusters as PC   # noqa: E402
c, bg = PC.c, PC.bg
VAC = os.path.join(ROOT, 'data', 'lotss-dr2-vac', 'combined-release-v1.2-LM_opt_mass.fits')
RMG = os.path.join(ROOT, 'data', 'lotss-dr2-rm', 'rmcat.tsv')
SPEC = ('SDSS', 'DESI', 'HETDEX')


def read_vac():
    d = fits.open(VAC, memmap=True)[1].data
    out = {k: np.asarray(d[k]) for k in ('Source_Name', 'RA', 'DEC', 'Peak_flux', 'Total_flux', 'z_best', 'z_source', 'zphot_err', 'LAS')}
    out['Source_Name'] = np.char.strip(out['Source_Name'].astype(str)); out['z_source'] = np.char.strip(out['z_source'].astype(str))
    return out


def rm_names():
    lines = [l.rstrip('\n') for l in open(RMG, encoding='utf-8') if l.strip() and not l.startswith('#')]
    H = [h.strip() for h in lines[0].split('\t')]; k = H.index('LDR2')
    return np.array([l.split('\t')[k].strip() for l in lines[3:]])


def main():
    V = read_vac(); names = rm_names()
    pol = np.isin(V['Source_Name'], names)
    print('RM grid rows', len(names), 'matched by name', int(pol.sum()))
    pk = V['Peak_flux'].astype(float)
    edges = [1, 3, 10, 30, 100, 300, 1e6]
    share = {}
    for lo, hi in zip(edges[:-1], edges[1:]):
        m = (pk >= lo) & (pk < hi); share[f'{lo}-{hi}'] = [int(m.sum()), int((m & pol).sum()), float((m & pol).sum() / max(m.sum(), 1))]
    print('global polarized share by peak flux (mJy/beam):', json.dumps(share))
    spec = np.isin(V['z_source'], SPEC)
    z = V['z_best'].astype(float); ze = np.where(spec, 0.0, V['zphot_err'].astype(float))
    good = np.isfinite(z) & (z > 0.02) & (spec | (ze <= 0.1 * (1 + z)))
    l, b = c.galactic(V['RA'].astype(float), V['DEC'].astype(float))
    cl, info = bg.all_clusters()
    x, which = c.scaled_distance(cKDTree(c.gal_unit(l, b)), len(l), cl)
    zc = cl['z'][np.maximum(which, 0)]
    behind = good & (which >= 0) & (z - 2 * ze > zc + 0.1)
    p_of = np.zeros(len(pk))
    for lo, hi in zip(edges[:-1], edges[1:]):
        m = (pk >= lo) & (pk < hi); p_of[m] = share[f'{lo}-{hi}'][2]
    out = dict(global_share=share, rm_rows=int(len(names)), matched=int(pol.sum()), vac_rows=int(len(pk)), with_good_z=int(good.sum()),
               clusters_with_vac_source_inside=int(len(np.unique(which[(x < 1)]))), ranges={})
    for lo, hi in ((0, 1), (1, 2), (2, 4)):
        r = (x >= lo) & (x < hi)
        for name, sel in (('all', r & (pk >= 1)), ('behind', r & behind & (pk >= 1)), ('behind_peak_ge_30', r & behind & (pk >= 30))):
            n = int(sel.sum()); expct = float(p_of[sel].sum())
            out['ranges'].setdefault(f'{lo}-{hi}', {})[name] = dict(n=n, expected_polarized=expct,
                                                                    sigma_full_deficit=float(expct / np.sqrt(max(expct, 1e-9))),
                                                                    sigma_half_deficit=float(0.5 * expct / np.sqrt(max(expct, 1e-9))))
    print(json.dumps(out['ranges'], indent=1))
    json.dump(out, open(os.path.join(HERE, 'power.json'), 'w'), indent=1)


if __name__ == '__main__':
    main()
