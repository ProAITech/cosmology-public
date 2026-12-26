# -*- coding: utf-8 -*-
"""Entry 244: Legacy Survey DR10 objects with photometric redshifts within 3" of SPICE-RACS DR2 sources (positions only).

For every merged SPICE-RACS DR2 source (Entry 176's loader) at |b| >= 20 deg and Dec < +35 deg with no union-catalogue quasar
(Milliquas, DESI DR1 QSO, Quaia) within 10" of any of its components, query NOIRLab Astro Data Lab's TAP service
(https://datalab.noirlab.edu/tap/sync, anonymous; tables ls_dr10.tractor joined to ls_dr10.photo_z, Zhou et al.) for all objects
within 3" of the source position, in batches of q3c radial queries.  No rotation measure is read here.
Writes work/lsmatch.jsonl (one line per batch, resumable) and lsmatch_summary.json.
Run from the repository root:  .venv/bin/python -I entries/244-photoz-growth/lsmatch.py [threads]
"""
import json, os, sys, time, threading, urllib.parse, urllib.request
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
import photoz_growth as P  # noqa: E402

TAP = 'https://datalab.noirlab.edu/tap/sync'
CFG = dict(radius_deg=3.0 / 3600, batch=100, dec_max=35.0)
WORK = os.path.join(HERE, 'work'); os.makedirs(WORK, exist_ok=True)
OUT = os.path.join(WORK, 'lsmatch.jsonl')


def positions():
    rows, src, info = P.C.load_spice()
    qm = P.quasar_marks(rows, src)
    ok = (np.abs(src['b']) >= P.CFG['bcut']) & (src['dec'] < CFG['dec_max']) & ~qm
    idx = np.nonzero(ok)[0]
    return idx, src['ra'][idx], src['dec'][idx], dict(sources=int(len(src['ra'])), queried=int(len(idx)), union_quasar=int(qm.sum()))


def query(ra, dec):
    circ = ' OR '.join(f"q3c_radial_query(t.ra,t.dec,{a:.7f},{d:.7f},{CFG['radius_deg']:.7f}) = 't'" for a, d in zip(ra, dec))
    q = ("SELECT t.ls_id, t.ra, t.dec, t.type, t.flux_z, t.flux_r, t.maskbits, p.z_phot_median, p.z_phot_std, p.z_phot_l68, "
         f"p.z_phot_u68, p.z_spec FROM ls_dr10.tractor AS t JOIN ls_dr10.photo_z AS p ON p.ls_id = t.ls_id WHERE {circ}")
    data = urllib.parse.urlencode(dict(REQUEST='doQuery', LANG='ADQL', FORMAT='csv', QUERY=q)).encode()
    for k in range(6):
        try:
            with urllib.request.urlopen(urllib.request.Request(TAP, data=data, headers={'User-Agent': 'research-client'}), timeout=900) as r:
                txt = r.read().decode()
            if 'QUERY_STATUS' in txt and 'ERROR' in txt:
                raise RuntimeError(txt[txt.find('QUERY_STATUS'):][:400])
            lines = txt.strip().split('\n')
            hdr = lines[0].split(','); return [dict(zip(hdr, l.split(','))) for l in lines[1:]]
        except Exception as e:  # noqa: BLE001
            print('retry', k, str(e).split('QUERY_STATUS')[-1][:300].replace(chr(10), ' '), flush=True); time.sleep(30 * (k + 1))
    raise RuntimeError('batch failed')


def main(threads=3):
    idx, ra, dec, info = positions()
    nb = int(np.ceil(len(idx) / CFG['batch']))
    done = set()
    if os.path.exists(OUT):
        for l in open(OUT):
            done.add(json.loads(l)['batch'])
    todo = [b for b in range(nb) if b not in done]
    print(json.dumps(info), 'batches', nb, 'to do', len(todo), flush=True)
    lock = threading.Lock(); t0 = time.time(); cnt = [0]

    def worker(bs):
        for b in bs:
            s = slice(b * CFG['batch'], (b + 1) * CFG['batch'])
            rows = query(ra[s], dec[s])
            with lock:
                with open(OUT, 'a') as f:
                    f.write(json.dumps(dict(batch=b, src=idx[s].tolist(), rows=rows)) + '\n')
                cnt[0] += 1
                if cnt[0] % 20 == 0:
                    print(time.strftime('%H:%M:%S'), cnt[0], 'of', len(todo), round(time.time() - t0), 's', flush=True)

    ths = [threading.Thread(target=worker, args=(todo[i::threads],)) for i in range(threads)]
    [t.start() for t in ths]; [t.join() for t in ths]
    json.dump(dict(info, batches=nb, radius_arcsec=3.0, finished=time.strftime('%Y-%m-%d %H:%M:%S')),
              open(os.path.join(HERE, 'lsmatch_summary.json'), 'w'), indent=1)
    print('done', flush=True)


if __name__ == '__main__':
    main(int(sys.argv[1]) if len(sys.argv) > 1 else 3)
