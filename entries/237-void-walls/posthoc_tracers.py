# -*- coding: utf-8 -*-
"""Entry 237, post hoc: is the interior deficit of RM scatter tied to the Galaxy?  The same pairs and 300 turns as posthoc.py, with
Galactic tracers in place of the rotation measures: Finkbeiner (2003) H-alpha (data/halpha-finkbeiner2003/lambda_halpha_fwhm06_0512.fits,
Entry 205's README) and SFD E(B-V) (data/sfd-ebv/lambda_sfd_ebv.fits, Entry 217's README), each as its median at the interior
(rho < 0.7) and limb sight lines minus that at the reference (1.3-2.0).  Run from the repository root.
"""
import json, os, sys
import numpy as np, healpy as hp
from scipy.spatial import cKDTree
HERE = os.path.dirname(os.path.abspath(__file__)); ROOT = os.path.abspath(os.path.join(HERE, '..', '..')); sys.path.insert(0, HERE)
import void_walls as W  # noqa: E402
C = W.C


def mapval(path, l, b):
    m = hp.read_map(path, verbose=False) if 'verbose' in hp.read_map.__code__.co_varnames else hp.read_map(path)
    nest = False
    return m[hp.ang2pix(hp.get_nside(m), l, b, lonlat=True, nest=nest)]


def main():
    _, src, _ = C.load_spice()
    S, _ = C.sample(src, C.CFG['fg_radius'], C.CFG['min_neigh'])
    m = W.cluster_mask(S['l'], S['b']); V = W.voids(); S = {k: v[m] for k, v in S.items()}
    T = dict(halpha=np.log10(np.clip(mapval(os.path.join(ROOT, 'data', 'halpha-finkbeiner2003', 'lambda_halpha_fwhm06_0512.fits'), S['l'], S['b']), 0.05, None)),
             ebv=np.log10(np.clip(mapval(os.path.join(ROOT, 'data', 'sfd-ebv', 'lambda_sfd_ebv.fits'), S['l'], S['b']), 1e-3, None)),
             abs_b=np.abs(S['b']))
    tree = cKDTree(C.gal_unit(S['l'], S['b']))
    def st(si, rho):
        ref = (rho >= 1.3) & (rho < 2.0); inn = rho < 0.7; lim = (rho >= 0.85) & (rho < 1.15); o = {}
        for k, x in T.items():
            o[k + '_interior'] = float(np.median(x[si][inn]) - np.median(x[si][ref]))
            o[k + '_limb'] = float(np.median(x[si][lim]) - np.median(x[si][ref]))
        return o
    si, vi, rho = W.pairs(tree, V); obs = st(si, rho)
    rng = np.random.default_rng(20261239); nul = {k: [] for k in obs}
    for s in rng.uniform(10, 350, 300):
        a, _, r = W.pairs(tree, V, s); o = st(a, r)
        for k in obs:
            nul[k].append(o[k])
    out = {}
    for k in obs:
        nv = np.array(nul[k]); out[k] = dict(obs=obs[k], null_mean=float(nv.mean()), sd=float(nv.std(ddof=1)), t=float((obs[k] - nv.mean()) / nv.std(ddof=1)))
        print(k, json.dumps({a: round(b, 4) for a, b in out[k].items()}), flush=True)
    json.dump(out, open(os.path.join(HERE, 'posthoc_tracers.json'), 'w'), indent=1)


if __name__ == '__main__':
    main()
