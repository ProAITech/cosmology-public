"""Workbench Entry 209: a current through the Fermi bubbles, with the rotation of nearby ionized gas removed.

Entry 197 fitted the rotation that one current along the Galaxy's axis would make (odd in longitude, even in latitude) to
SPICE-RACS DR2 and found I = -0.67 +- 1.38 x 1e17 A: 1e18 A excluded, the Bennett pinch's 2.6e17 A neither seen nor excluded,
because the Galaxy's own rotation structure scatters the statistic by 1.38e17 A.  Entry 205 (post hoc) found that, at the
bubbles' base, rotation follows nearby ionized gas: rotation measures track sqrt(Halpha) in every quadrant, with slopes of
opposite sign on either side of the axis.  If much of the structure that limits Entry 197 is nearby ionized gas, removing the
rotation Halpha predicts should narrow the null.  A current near the Galactic centre has no Halpha counterpart (an emission
measure of about 0.02 pc cm^-6), and it is smooth on the sky, so it survives the cleaning below.

Cleaning.  Entry 197's sources and region (|l| < 60, 15 <= |b| < 60, Magellanic Clouds masked), longitudes folded about the
centre.  Blocks of 15 x 15 deg in (|l|, |b|) (Entry 197's jackknife blocks), split into the four quadrants (sign l, sign b): 48
block-quadrants.  In each with at least 20 sources, a robust (Huber) fit RM = a + b dl + c db + k sqrt(I), dl and db the offsets
from the block-quadrant's mean position, I the Halpha intensity (Finkbeiner 2003, R): k is set by Halpha's small-scale
variation at fixed smooth position.  The cleaned rotation is RM' = RM - k sqrt(I) (k = 0 where fewer than 20 sources).
Statistic and decision: Entry 197's, unchanged, on RM' (cells, the pinch template with four smooth terms, the 29 false
centres, each cleaned the same way about its own centre): |t| >= 3 a current is seen; |t| < 2 and (|I| + 2 sd) < 2.6e17 A no
Bennett current; otherwise unresolved.
Reported: the null sd against Entry 197's 1.38 (the same code on uncleaned RMs is rerun here); the k values by quadrant; the
cleaned and uncleaned A about the centre.

Data: Entry 197's (SPICE-RACS DR2 through Entry 171's cache) and data/halpha-finkbeiner2003/lambda_halpha_fwhm06_0512.fits
      (see entries/205-axial-feature-halpha/README.md).
Run from the repository root:
  .venv/bin/python -I entries/209-bubble-current-clean/bubble_clean.py synthetic   # synthetic RMs; the real Halpha map
  .venv/bin/python -I entries/209-bubble-current-clean/bubble_clean.py run
"""
import json, os, sys, time
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); ROOT = os.path.abspath(os.path.join(HERE, '..', '..'))
sys.path.insert(0, os.path.join(ROOT, 'entries', '197-bubble-current'))
import bubble_current as bc                              # noqa: E402
CFG = dict(seed=20261209, block=15.0, min_bq=20, nsyn=6, wim_amp=10.0)
MAP = os.path.join(ROOT, 'data', 'halpha-finkbeiner2003', 'lambda_halpha_fwhm06_0512.fits')


def huber(X, y, c=1.345, it=50):
    beta = np.linalg.lstsq(X, y, rcond=None)[0]
    for _ in range(it):
        r = y - X @ beta; s = 1.4826 * np.median(np.abs(r - np.median(r))) or 1.0
        u = np.abs(r) / (c * s); w = np.where(u <= 1, 1.0, 1.0 / u)
        nb = np.linalg.lstsq(X * np.sqrt(w)[:, None], y * np.sqrt(w), rcond=None)[0]
        if np.allclose(nb, beta, atol=1e-7):
            break
        beta = nb
    return beta


def clean(lr, b, rm, x):
    """RM - k sqrt(I) per block-quadrant about the folded centre; returns cleaned RM and the k table."""
    al, ab = np.abs(lr), np.abs(b)
    sel = (al < bc.CFG['lmax']) & (ab >= bc.CFG['bmin']) & (ab < bc.CFG['bmax'])
    out = rm.copy(); ks = {}
    bl = (al // CFG['block']).astype(int); bb = ((ab - bc.CFG['bmin']) // CFG['block']).astype(int)
    q = (lr >= 0).astype(int) * 2 + (b >= 0).astype(int)
    key = np.where(sel, (bl * 10 + bb) * 4 + q, -1)
    for kk in np.unique(key[key >= 0]):
        m = key == kk
        if m.sum() < CFG['min_bq']:
            continue
        X = np.c_[np.ones(m.sum()), lr[m] - lr[m].mean(), b[m] - b[m].mean(), x[m]]
        k = huber(X, rm[m])[3]
        out[m] = rm[m] - k * x[m]; ks[int(kk)] = float(k)
    return out, ks


def measure(l360, b, rm, x, l0, T, L, B, blocks, do_clean=True):
    lr = (l360 - l0 + 180.0) % 360.0 - 180.0
    r, ks = clean(lr, b, rm, x) if do_clean else (rm, {})
    E, O, sE, cnt = bc.cell_components(lr, b, r)
    return bc.fit(E, sE, T, L, B, blocks), ks


def with_null(l360, b, rm, x, T, L, B, blocks, do_clean=True):
    F, ks = measure(l360, b, rm, x, 0.0, T, L, B, blocks, do_clean)
    nulls = []
    for l0 in bc.CFG['null_centres']:
        G, _ = measure(l360, b, rm, x, l0, T, L, B, blocks, do_clean)
        if G['n_cells'] >= bc.CFG['min_cells'] and G['n_inner'] >= bc.CFG['min_inner']:
            nulls.append(G['A'])
    nulls = np.array(nulls)
    F = dict(F, null_n=int(len(nulls)), null_mean=float(nulls.mean()), null_sd=float(nulls.std(ddof=1)),
             t_null=float((F['A'] - nulls.mean()) / nulls.std(ddof=1)), null_values=[round(float(v), 3) for v in nulls])
    return F, ks


def load():
    import healpy as hp
    src = bc.sources()
    l360, b = src['l'] % 360.0, src['b']
    keep = (np.abs(b) >= bc.CFG['bmin']) & (np.abs(b) < bc.CFG['bmax']) & ~bc.masked(l360, b)
    l360, b, rm, e = l360[keep], b[keep], src['rm'][keep], src['e'][keep]
    I = hp.read_map(MAP, nest=True)[hp.ang2pix(512, l360, b, lonlat=True, nest=True)]
    return l360, b, rm, e, np.sqrt(np.clip(I, 0, None))


def main(mode):
    t0 = time.time()
    rng = np.random.default_rng(CFG['seed'])
    L, B = bc.grid(); blocks = bc.blocks_of(L, B); T = bc.template(L, B)
    l360, b, rm, e, x = load()
    out = dict(config=CFG, n_sources=int(len(rm)))
    if mode == 'synthetic':
        import healpy as hp
        lc = (l360 + 180.0) % 360.0 - 180.0
        inner = np.abs(lc) < 25
        Tsrc = np.zeros(len(l360)); Tsrc[inner] = bc.template(lc[inner], b[inner], ns=800)
        ell = np.arange(3 * 64).astype(float); cl = np.zeros_like(ell); cl[2:] = ell[2:] ** -2.5
        res = {}
        for inj in (0.0, 2.6):
            rows = []
            for k in range(CFG['nsyn']):
                m = hp.synfast(cl, 64); m = m / m.std() * 12.0
                pix = hp.ang2pix(64, l360, b, lonlat=True)
                lr, br = np.radians(l360), np.radians(b)
                halo = 40 * np.sign(b) * np.sin(lr) * np.cos(br)
                disc = 10 * np.cos(lr - np.radians(80)) * np.cos(br) / np.abs(np.sin(br))
                # nearby ionized gas: rotation proportional to sqrt(Halpha), its slope odd in l and varying smoothly
                kw = -CFG['wim_amp'] * np.tanh(lc / 10.0) - 3.0 * np.sign(b)
                r = halo + disc + m[pix] + kw * x + 7 * rng.standard_normal(len(b)) + e * rng.standard_normal(len(b)) + inj * Tsrc
                Fc, _ = with_null(l360, b, r, x, T, L, B, blocks, True)
                Fu, _ = with_null(l360, b, r, x, T, L, B, blocks, False)
                rows.append(dict(A_clean=Fc['A'], null_sd_clean=Fc['null_sd'], t_clean=Fc['t_null'], dec_clean=bc.decide(Fc),
                                 A_raw=Fu['A'], null_sd_raw=Fu['null_sd'], t_raw=Fu['t_null'], dec_raw=bc.decide(Fu)))
                print(inj, {q: (round(v, 2) if isinstance(v, float) else v) for q, v in rows[-1].items()}, flush=True)
            res['inject_%g' % inj] = rows
        out['synthetic'] = res
        json.dump(out, open(os.path.join(HERE, 'synthetic.json'), 'w'), indent=1, default=float)
    else:
        F, ks = with_null(l360, b, rm, x, T, L, B, blocks, True)
        out['primary'] = F; out['decision'] = bc.decide(F)
        ex = F['A'] - F['null_mean']
        out['I_A'] = ex * bc.CFG['I_unit']; out['I_sd_A'] = F['null_sd'] * bc.CFG['I_unit']
        out['I_bound95_A'] = (abs(ex) + 1.96 * F['null_sd']) * bc.CFG['I_unit']
        Fu, _ = with_null(l360, b, rm, x, T, L, B, blocks, False)
        kq = {}
        for kk, v in ks.items():
            kq.setdefault(['l-,b-', 'l-,b+', 'l+,b-', 'l+,b+'][kk % 4], []).append(v)
        out['reported'] = dict(uncleaned=dict(A=Fu['A'], null_mean=Fu['null_mean'], null_sd=Fu['null_sd'], t=Fu['t_null'], decision=bc.decide(Fu)),
                               k_by_quadrant={q: dict(median=float(np.median(v)), n=len(v), values=[round(u, 2) for u in v]) for q, v in kq.items()},
                               n_block_quadrants_cleaned=len(ks))
        json.dump(out, open(os.path.join(HERE, 'results.json'), 'w'), indent=1, default=float)
    out['seconds'] = round(time.time() - t0)
    print(json.dumps({k: v for k, v in out.items() if k not in ('synthetic', 'config')}, default=float)[:2500])


if __name__ == '__main__':
    main(sys.argv[1] if len(sys.argv) > 1 else 'synthetic')
