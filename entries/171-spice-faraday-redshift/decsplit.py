"""Entry 171, after the fact (30 November 2026): does the Faraday growth with redshift hold in each equatorial half?

Post hoc; it changes no decision.  Entry 190 found that SPICE-RACS sight lines near bright galaxies north of the equator carry
extra |RRM|, concentrated in the less-well-measured sources, and none in the south: a possible systematic of the northern sky,
which ASKAP sees at low elevation.  Entry 171's own halves were Galactic (b > 0 and b < 0) and agreed (slopes 5.64 and 5.66);
its smaller-error half agreed too (5.65).  This repeats the primary analysis, unchanged, on the quasars with Dec >= 0 and
Dec < 0, on Dec >= +20, and on the southern half split by RM error, with 300 shuffles each as for Entry 171's checks.

Data: as Entry 171 (work/spice_rm.npz from data/spice-racs-dr2/spice-racs.dr2.fits.gz; data/milliquas-v8/milliquas.zip).
Run from the repository root:  .venv/bin/python -I entries/171-spice-faraday-redshift/decsplit.py   (writes decsplit.json)
"""
import importlib.util
import json
import os
import time

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
spec = importlib.util.spec_from_file_location('sfz', os.path.join(HERE, 'spice_faraday_z.py'))
M = importlib.util.module_from_spec(spec)
spec.loader.exec_module(M)


def build_dec(m, src, mq, radius, min_neigh, tree=None):
    """Entry 171's build(), line for line, keeping the source declination as well."""
    idx = m['src']
    lat = np.abs(src['b'][idx]) >= M.CFG['bcut']
    med, nn = M.foreground(src, idx[lat], radius, min_neigh, tree)
    okn = np.isfinite(med)
    k = idx[lat][okn]
    q = m['q'][lat][okn]
    S = dict(z=mq['z'][q], d=src['rm'][k] - med[okn], e=src['e'][k], b=src['b'][k], l=src['l'][k], dec=src['dec'][k],
             simple=src['simple'][k], cls=mq['cls'][q], sep=m['sep'][lat][okn], nneigh=nn[okn])
    cnt = dict(matched=int(len(idx)), dropped_latitude=int((~lat).sum()), dropped_neighbours=int((~okn).sum()), kept=int(len(k)))
    return S, cnt


def main():
    t0 = time.time()
    rows, src, sinfo = M.load_spice()
    mq, minfo = M.load_milliquas()
    tree = None
    mQ = M.match(mq, rows, len(src['rm']), ['Q'])
    SQ, cQ = build_dec(mQ, src, mq, M.CFG['fg_radius'], M.CFG['min_neigh'], tree)
    log = lambda s: print(s, flush=True)
    n = M.CFG['nshuf_check']
    out = dict(generated=time.strftime('%Y-%m-%dT%H:%M:%SZ', time.gmtime()), note=__doc__.strip().split('\n')[0], counts=cQ)
    prim = M.analyse(SQ, n, 'all (as primary, 300 shuffles)', log=log)
    out['all'] = prim
    out['dec_north'] = M.analyse(M.sub(SQ, SQ['dec'] >= 0), n, 'Dec >= 0', log=log)
    out['dec_south'] = M.analyse(M.sub(SQ, SQ['dec'] < 0), n, 'Dec < 0', log=log)
    out['dec_ge20'] = M.analyse(M.sub(SQ, SQ['dec'] >= 20), n, 'Dec >= +20', log=log)
    es = np.median(SQ['e'][SQ['dec'] >= 0])
    out['dec_north_lowE'] = M.analyse(M.sub(SQ, (SQ['dec'] >= 0) & (SQ['e'] <= es)), n, 'Dec >= 0, e <= median', log=log)
    out['dec_north_highE'] = M.analyse(M.sub(SQ, (SQ['dec'] >= 0) & (SQ['e'] > es)), n, 'Dec >= 0, e > median', log=log)
    out['north_e_median'] = float(es)
    out['seconds'] = round(time.time() - t0)
    js = json.dumps(out, indent=1, default=lambda o: o.item() if hasattr(o, 'item') else str(o))
    open(os.path.join(HERE, 'decsplit.json'), 'w').write(js)
    for k in ['all', 'dec_north', 'dec_south', 'dec_ge20', 'dec_north_lowE', 'dec_north_highE']:
        v = out[k]
        print('%-16s n %5d  b %6.2f +- %5.2f  t %+5.2f' % (k, v['n'], v['b'], v['eb_fit'], v['t']), flush=True)


if __name__ == '__main__':
    main()
