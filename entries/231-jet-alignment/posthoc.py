# -*- coding: utf-8 -*-
"""Entry 231, after the frozen result.  Checks chosen after the run:
1. Each survey's global position-angle preference, <cos 2PA> and <sin 2PA>, overall and in declination bands (a beam elongated
   along a fixed direction shows as a preference that changes with declination).
2. Osinga et al. 2020 found their LoTSS DR1 signal in the brightest sources: the same-survey and cross statistics for the
   brighter and fainter halves of each catalogue (split at the median total flux of the selected sources), against the same
   cell-shuffled nulls (300 shuffles).
Run from the repository root:  .venv/bin/python -I entries/231-jet-alignment/posthoc.py
"""
import json, os, sys
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
import jet_alignment as J


def fluxes():
    from astropy.io import fits
    with fits.open(J.LOTSS, memmap=True) as h:
        d = h[1].data
        ra, dec = np.asarray(d['RA'], float), np.asarray(d['DEC'], float)
        dmaj, dmin, epa = np.asarray(d['DC_Maj'], float), np.asarray(d['DC_Min'], float), np.asarray(d['E_DC_PA'], float)
        fl = np.asarray(d['Total_flux'], float)
    c = J.CFG['lotss']
    ok = np.isfinite(ra) & np.isfinite(dec) & (dmaj >= c['dc_maj_min']) & (dmin <= c['axis_ratio_max'] * dmaj) & np.isfinite(epa) & (epa <= c['e_pa_max'])
    fL = fl[ok]
    lines = [l.rstrip('\n') for l in open(J.FIRST, encoding='utf-8') if l.strip() and not l.startswith('#')]
    H = [x.strip() for x in lines[0].split('\t')]; rows = [l.split('\t') for l in lines[3:]]
    col = lambda k: np.array([float(r[H.index(k)]) if r[H.index(k)].strip() else np.nan for r in rows])
    ps, fp, mj, mn, fi = col('p(S)'), col('Fpeak'), col('Maj'), col('Min'), col('Fint')
    cf = J.CFG['first']
    okf = (ps < cf['ps_max']) & (fp >= cf['fpeak_min']) & (mj >= cf['maj_min']) & (mn <= cf['axis_ratio_max'] * mj)
    return fL, fi[okf]


def global_pref(cat):
    z = np.exp(2j * np.radians(cat['pa'])); out = dict(all=[float(z.real.mean()), float(z.imag.mean()), int(len(z))])
    for a, b in ((-15, 10), (10, 30), (30, 45), (45, 60), (60, 90)):
        m = (cat['dec'] >= a) & (cat['dec'] < b)
        if m.sum() > 100:
            out[f'dec {a} to {b}'] = [float(z[m].real.mean()), float(z[m].imag.mean()), int(m.sum())]
    return out


def sub(cat, m):
    return {k: (v[m] if isinstance(v, np.ndarray) and len(v) == len(m) else v) for k, v in cat.items()}


def main():
    L = J.load_lotss(True); F = J.load_first(True); fL, fF = fluxes()
    assert len(fL) == len(L['pa']) and len(fF) == len(F['pa'])
    out = dict(global_preference=dict(lotss=global_pref(L), first=global_pref(F)), halves={})
    for name, mL, mF in (('bright', fL >= np.median(fL), fF >= np.median(fF)), ('faint', fL < np.median(fL), fF < np.median(fF))):
        Ls, Fs = sub(L, mL), sub(F, mF); S = J.setup(Ls, Fs)
        R = J.null_test(S, Ls, Fs, Ls['pa'], Fs['pa'], 300, J.CFG['seed'] + (11 if name == 'bright' else 13))
        out['halves'][name] = dict(n_lotss=int(mL.sum()), n_first=int(mF.sum()), flux_split_mJy=[float(np.median(fL)), float(np.median(fF))],
                                   **{k: R[k]['primary'] for k in ('LF', 'LL', 'FF')})
        print(name, json.dumps(out['halves'][name]), flush=True)
    json.dump(out, open(os.path.join(HERE, 'posthoc.json'), 'w'), indent=1)
    print(json.dumps(out['global_preference'], indent=1))


if __name__ == '__main__':
    main()
