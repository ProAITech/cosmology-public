# -*- coding: utf-8 -*-
"""Entry 234, after the result: more columns of the same 540 CASDA catalogues, for posthoc_sources.py (the catalogue rounds pol_frac to 0.01, so
the true fraction is pol_peak_fit_debias / flux_I_median).  Rows in the order of work/columns.npz; writes work/extra.npz.  Prints counts.
Run from the repository root: .venv/bin/python -I <this file>"""
import os, sys, time
from multiprocessing import Pool
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
import possum_growth as P
EXTRA = dict(pdeb='pol_peak_fit_debias', rmsQ='rms_Q', rmsU='rms_U', cpx1='complex_1', cpx2='complex_2', edge='flag_edge', rmsf='rmsf_fwhm',
             lref='lambda_ref_sq', co1='co_1', co2='co_2')


def one(job):
    return job[0], P.read_fast(job[1], EXTRA)


if __name__ == '__main__':
    t0 = time.time(); jobs = [(k, os.path.join(P.DATA, r['filename'])) for k, r in enumerate(P.listing())]
    with Pool(12) as pool:
        got = dict(pool.imap_unordered(one, jobs))
    X = {c: np.concatenate([got[k][c] for k in range(len(jobs))]) for c in EXTRA}
    assert len(X['pdeb']) == len(np.load(os.path.join(P.WORK, 'columns.npz'))['fileno'])
    np.savez(os.path.join(P.WORK, 'extra.npz'), **X); print('files %d, rows %d, %.0f s' % (len(jobs), len(X['pdeb']), time.time() - t0))
