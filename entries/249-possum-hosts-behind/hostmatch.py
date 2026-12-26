# -*- coding: utf-8 -*-
"""Entry 249 (positions only, before any rule): Legacy Survey DR10 objects with photometric redshifts within 3" of the POSSUM pilot
sight lines Entry 224 used (16,673 sources with no SPICE-RACS DR2 row within 10"; data/possum-anderson2024/table.tsv, Anderson et
al. 2024). Same query as Entry 244's lsmatch.py (NOIRLab Astro Data Lab anonymous TAP, ls_dr10.tractor joined to ls_dr10.photo_z).
No rotation measure is read here (read_table(values=False)). Writes work/lsmatch.jsonl (resumable).
Run from the repository root:  .venv/bin/python -I entries/249-possum-hosts-behind/hostmatch.py [threads]
"""
import json, os, sys, threading, time
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); ROOT = os.path.dirname(os.path.dirname(HERE))
sys.path.insert(0, os.path.join(ROOT, 'entries', '224-possum-clusters')); sys.path.insert(0, os.path.join(ROOT, 'entries', '244-photoz-growth'))
import possum_clusters as PC   # noqa: E402
import lsmatch as LM           # noqa: E402
OUT = os.path.join(HERE, 'work', 'lsmatch.jsonl')
BATCH = 100


def positions():
    S = PC.merge(PC.read_table(False)); new = PC.new_flag(S)
    idx = np.nonzero(new)[0]
    return idx, S['ra'][idx], S['dec'][idx]


def main(threads=3):
    idx, ra, dec = positions()
    nb = int(np.ceil(len(idx) / BATCH)); done = set()
    if os.path.exists(OUT):
        done = {json.loads(l)['batch'] for l in open(OUT)}
    todo = [b for b in range(nb) if b not in done]
    print('sources', len(idx), 'batches', nb, 'to do', len(todo), flush=True)
    lock = threading.Lock(); cnt = [0]; t0 = time.time()

    def worker(bs):
        for b in bs:
            s = slice(b * BATCH, (b + 1) * BATCH)
            rows = LM.query(ra[s], dec[s])
            with lock:
                with open(OUT, 'a') as f:
                    f.write(json.dumps(dict(batch=b, src=idx[s].tolist(), rows=rows)) + '\n')
                cnt[0] += 1
                if cnt[0] % 20 == 0:
                    print(time.strftime('%H:%M:%S'), cnt[0], 'of', len(todo), round(time.time() - t0), 's', flush=True)
    ths = [threading.Thread(target=worker, args=(todo[i::threads],)) for i in range(threads)]
    [t.start() for t in ths]; [t.join() for t in ths]
    print('done', flush=True)


if __name__ == '__main__':
    main(int(sys.argv[1]) if len(sys.argv) > 1 else 3)
