# -*- coding: utf-8 -*-
"""Workbench Entry 199, a check on data already seen (7 December 2026, after Entry 225's lesson that a relabelling or near-versus-far
contrast must keep the sky fixed).  Entry 199's null relabelled compact/extended (and flat/steep) within flux x RM-error cells only.
Deconvolved size depends on the beam, which changes with declination, so the compact class may sit in other parts of the sky, where
the 3-deg-median residual of the Galactic foreground is rougher.  This script asks:
  1. where the classes sit: median |b|, declination, and the local roughness R = V of the faint field sources (< 0.1 Jy) within 1.5 deg
     of each bright source (bright sources themselves excluded);
  2. the frozen Delta with relabelling within flux x error x declination tercile x |b| tercile cells;
  3. Delta with relabelling within flux x error x roughness tercile cells;
  4. the same splits on faint field sources at the bright sources' positions: for each bright source the faint source nearest to it
     (within 1 deg) takes its label; a Delta there is sky, not source.
Run from the repository root:  .venv/bin/python -I entries/199-bright-source-rotation/audit_sky.py
"""
import json, os, sys
import numpy as np
from scipy.spatial import cKDTree
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import bright_rotation as BR   # noqa: E402
c = BR.c; br = BR.br


def field_sample_pos():
    src, F, PI, info = br.load()
    k, D = br.sample_idx(src)
    cl, _, cinfo = br.all_clusters()
    tree = cKDTree(c.gal_unit(src['l'][k], src['b'][k]))
    x, _ = c.scaled_distance(tree, len(k), cl)
    far = ~np.isfinite(x)
    P = BR.source_props(src)
    ra, dec = src['ra'][k][far], src['dec'][k][far]
    return dict(D=D[far], E=src['e'][k][far], F=F[k][far], l=src['l'][k][far], b=src['b'][k][far], ra=ra, dec=dec,
                **{key: v[k][far] for key, v in P.items()})


def tercile(v):
    return np.searchsorted(np.nanquantile(v, [1 / 3, 2 / 3]), v, side='right')


def split_cells(D, E, lab, cells, rng, nshuf):
    groups = [np.nonzero(cells == g)[0] for g in np.unique(cells)]
    delta = lambda L: c.V_of(D[L], E[L]) - c.V_of(D[~L], E[~L])
    d0 = delta(lab); null = np.empty(nshuf)
    for s in range(nshuf):
        L = np.zeros(len(lab), bool)
        for g in groups:
            L[g[rng.permutation(len(g))[: int(lab[g].sum())]]] = True
        null[s] = delta(L)
    mu, sd = float(null.mean()), float(null.std(ddof=1))
    return dict(delta=float(d0), null_mean=mu, null_sd=sd, t=float((d0 - mu) / sd), n_true=int(lab.sum()), n_false=int((~lab).sum()))


def main():
    rng = np.random.default_rng(1991)
    S = field_sample_pos()
    bright = S['F'] >= BR.CFG['s_bright']; faint = S['F'] < 0.1
    flat, compact = BR.labels(S, bright)
    ib = np.nonzero(bright)[0]; jf = np.nonzero(faint)[0]
    ub = c.gal_unit(S['l'][ib], S['b'][ib]); tf = cKDTree(c.gal_unit(S['l'][jf], S['b'][jf]))
    R = np.full(len(ib), np.nan)
    for i, L in enumerate(tf.query_ball_point(ub, c.chord(1.5))):
        if len(L) >= 20:
            R[i] = c.V_of(S['D'][jf][L], S['E'][jf][L])
    out = {}
    for name, lab in (('size', compact), ('spectrum', flat)):
        out[name] = dict(where={cls: dict(abs_b=float(np.median(np.abs(S['b'][ib][m]))), dec=float(np.median(S['dec'][ib][m])),
                                          roughness=float(np.nanmedian(R[m])), size_arcsec=float(np.median(S['size'][ib][m])))
                                for cls, m in (('true', lab), ('false', ~lab))})
    D, E = S['D'][ib], S['E'][ib]
    base = BR.cells_for(S, bright)
    cells_pos = base * 9 + tercile(S['dec'][ib]) * 3 + tercile(np.abs(S['b'][ib]))
    okR = np.isfinite(R)
    cells_R = base * 3 + tercile(np.where(okR, R, np.nanmedian(R)))
    for name, lab in (('size', compact), ('spectrum', flat)):
        out[name]['frozen_cells'] = split_cells(D, E, lab, base, rng, 1000)
        out[name]['dec_b_cells'] = split_cells(D, E, lab, cells_pos, rng, 1000)
        out[name]['roughness_cells'] = split_cells(D, E, lab, cells_R, rng, 1000)
        # faint stand-ins at the bright sources' positions
        dd, jj = tf.query(ub, k=1)
        near = np.degrees(2 * np.arcsin(np.clip(dd / 2, 0, 1))) < 1.0
        jn = jf[jj[near]]
        out[name]['faint_standins'] = split_cells(S['D'][jn], S['E'][jn], lab[near], base[near], rng, 1000)
        # beam dependence of the size label: compact share by declination tercile
        dt = tercile(S['dec'][ib])
        out[name]['true_share_by_dec_tercile'] = [float(lab[dt == q].mean()) for q in range(3)]
    out['roughness_vs_size'] = dict(spearman_R_size=float(__import__('scipy.stats', fromlist=['spearmanr']).spearmanr(R[okR], S['size'][ib][okR])[0]))
    json.dump(out, open(os.path.join(HERE, 'audit_sky.json'), 'w'), indent=1)
    print(json.dumps(out, indent=1))


if __name__ == '__main__':
    main()
