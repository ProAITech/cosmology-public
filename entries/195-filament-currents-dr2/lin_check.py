"""Entry 195, before the rule: is the response linear?  One synthetic sky (no real RM), currents of 1-30 x 1e17 A injected, the
response measured two ways: with the +-20 rad/m^2 clip reapplied to the injected sky (as the data are analysed) and with the
kept set fixed (as Entry 68 measured it).  Run: .venv/bin/python -I entries/195-filament-currents-dr2/lin_check.py"""
import os
import sys, numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import filaments_dr2 as f
rng = np.random.default_rng(5)
F = f.load_filaments(); src, _ = f.load_sources(read_rm=False)
n = f.nvec(src['ra'], src['dec']); neq = f.eq_unit(src['ra'], src['dec'])
A = f.associate(F, n, 0.7); L = f.neighbours(neq, 1.0)
t = f.synthetic(F, src, rng)
r0 = f.resid(t, L, 4, 20.0); keep = np.isfinite(r0); B0 = f.statB(A, r0)
for I in (1, 2, 5, 10, 30):
    raw = f.inject(t, A, I)
    rc = f.resid(raw, L, 4, 20.0)          # as the analysis does it: clip applied to the injected sky
    rn = f.resid(raw, L, 4, 1e9); rn[~keep] = np.nan   # as the response does it: original mask
    print(I, 'clip-on-injected', round((f.statB(A, rc) - B0) / I, 4), ' fixed-mask', round((f.statB(A, rn) - B0) / I, 4), ' kept', int(np.isfinite(rc).sum()), int(keep.sum()))
# noise-free response: a sky of zeros plus the signal
z = np.zeros(len(t)); rz = f.resid(f.inject(z, A, 10), L, 4, 1e9); print('noise-free resp per 1e17', round(f.statB(A, rz) / 10, 4))
