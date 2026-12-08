# -*- coding: utf-8 -*-
"""Workbench Entry 222: the rule's reported-only variants and checks made after the frozen result.

Reported only (listed in the frozen rule): f_e in each band (in results.json); |b| >= 15; pulsars with independent distances
(DIST_A); north and south separately; bands of electron-column fraction in place of height.
Post hoc (not in the rule):
  1. The rule's electron model is exp(-|z|/1.673 kpc).  YMW16's thick disc is sech^2(z/1.673 kpc) (0.01132 cm^-3 inside 15 kpc);
     the two predictions recomputed with it.
  2. A mixture: a share a of the odd sky made below 0.3 kpc (local) and the rest by the rings, fo_k = a + (1 - a) p_k, fitted for
     each ring profile.
  3. Amplitude: the rotation made beyond each pulsar, D = F(l, b) - RM_psr, fitted as D = g E + A M, where M is the rotation Xu &
     Han's rings make beyond the pulsar (B0 = 0.73 uG, YMW16 thick-disc electrons, in rad/m^2), its sense set by the sign of the
     correlation of the rings' whole odd rotation with the sky's O (no pulsar RM used for it).  A = 1 is the rings as fitted; the
     same with the rings full at the disc, B0 at z = 0.
  4. f_o in bands of distance (0.1-0.5, 0.5-1, 1-2, 2-4 kpc) for all pulsars at |b| >= 10 outside globular clusters, whatever
     their height: near-Sun gas would show f_o near 1 already for the nearest pulsars.
Run from the repository root:  .venv/bin/python -I entries/222-halo-rings-pulsars/posthoc.py
"""
import json, os, sys
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import rings as R

N1 = 0.01132   # YMW16 thick disc, cm^-3


def subset_fit(S, key, rng):
    out = []
    for lo, hi in R.BINS:
        B = [p for p in S if lo <= p[key] < hi] if key != 'h' else [p for p in S if lo <= abs(p['h']) < hi]
        if len(B) < 8:
            out.append(dict(bin=[lo, hi], n=len(B))); continue
        f = R.fit_bin(np.array([p['E'] for p in B]), np.array([p['O'] for p in B]), np.array([p['rm'] for p in B]), rng)
        f['bin'] = [lo, hi]; out.append(f)
    return out


def los(l, b, d, profile, sech=False, absolute=False, s_inf=40.0, n=4000):
    s = np.linspace(0, s_inf, n + 1)[1:] - 0.5 * s_inf / n; ds = s_inf / n
    lr, br = np.radians(l), np.radians(b)
    x = -R.RSUN + s * np.cos(br) * np.cos(lr); y = s * np.cos(br) * np.sin(lr); z = s * np.sin(br)
    Rr = np.hypot(x, y); az = np.abs(z); X = R.XH
    if profile == 'linear':
        Bp = np.sign(z) * X['B0'] * (az / X['z0']) * np.exp(-(az - X['z0']) / X['z0'])
    else:
        Bp = np.sign(z) * X['B0'] * np.exp(-az / X['z0']) * np.e ** 0    # full at the disc, B0 at z = 0
    Bp = Bp * np.exp(-((Rr - X['R0']) / X['RT']) ** 2)
    ux, uy = np.cos(br) * np.cos(lr), np.cos(br) * np.sin(lr)
    ne = N1 / np.cosh(az / R.H1) ** 2 if sech else N1 * np.exp(-az / R.H1)
    ne = np.where(Rr < 15, ne, ne / np.cosh((Rr - 15) / 2.5) ** 2)
    w = ne * Bp * ((-y / Rr) * ux + (x / Rr) * uy)
    if absolute:
        return float(0.812 * 1000 * w[s > d].sum() * ds)   # rad/m^2 beyond the pulsar (sense: field direction is a free sign)
    tot = w.sum()
    return float(w[s <= d].sum() / tot) if tot != 0 else np.nan


def main():
    S = R.prepare(); rng = np.random.default_rng(2222)
    P = R.pulsars(); idx = {p['name']: p for p in P}
    out = {}
    # ---- reported only ----
    out['b_ge_15'] = subset_fit([p for p in S if abs(p['b']) >= 15], 'h', rng)
    out['independent_distances'] = subset_fit([p for p in S if p['indep']], 'h', rng)
    out['north'] = subset_fit([p for p in S if p['b'] > 0], 'h', rng)
    out['south'] = subset_fit([p for p in S if p['b'] < 0], 'h', rng)
    ub = [(0.15, 0.3), (0.3, 0.5), (0.5, 0.8)]
    old = R.BINS; R.BINS = ub
    out['column_fraction_bins'] = dict(bins=ub, fits=subset_fit(S, 'u', rng))
    R.BINS = old
    # ---- post hoc 1: sech^2 electrons ----
    for p in S:
        p['F_lin_sech'] = los(p['l'], p['b'], p['d'], 'linear', sech=True)
        p['F_step_sech'] = los(p['l'], p['b'], p['d'], 'step', sech=True)
        p['u_sech'] = float(np.tanh(abs(p['h']) / R.H1))
    def pred(key, ukey):
        res = []
        for lo, hi in R.BINS:
            B = [p for p in S if lo <= abs(p['h']) < hi]
            E = np.array([p['E'] for p in B]); O = np.array([p['O'] for p in B])
            rm = np.array([p[ukey] for p in B]) * E + np.array([p[key] for p in B]) * O
            res.append(float(R.huber_fit(np.stack([E, O], 1), rm)[1]))
        return res
    res = json.load(open(os.path.join(HERE, 'results.json')))
    fo = np.array([b['fo'] for b in res['bins']]); sd = np.array([b['sd_fo'] for b in res['bins']])
    psech = dict(linear=pred('F_lin_sech', 'u_sech'), disc=pred('F_step_sech', 'u_sech'), local=[1.0] * 3)
    out['sech2_electrons'] = dict(predictions=psech, chi2={k: float((((fo - np.array(v)) / sd) ** 2).sum()) for k, v in psech.items()})
    # ---- post hoc 2: local share plus rings ----
    mix = {}
    for name, pr in (('linear', res['predictions']['linear']), ('disc', res['predictions']['disc']),
                     ('linear_sech2', psech['linear']), ('disc_sech2', psech['disc'])):
        pr = np.array(pr); grid = np.linspace(0, 1, 2001)
        c2 = np.array([(((fo - (a + (1 - a) * pr)) / sd) ** 2).sum() for a in grid])
        k = int(c2.argmin()); ok = grid[c2 <= c2[k] + 1]
        mix[name] = dict(a=float(grid[k]), a_68=[float(ok.min()), float(ok.max())], chi2=float(c2[k]), dof=2)
    out['mixture'] = mix
    # ---- post hoc 3: amplitude in rad/m^2 ----
    Mt = np.array([los(p['l'], p['b'], 0.0, 'linear', sech=True, absolute=True) for p in S])
    sense = float(np.sign(np.polyfit(Mt, [p['O'] for p in S], 1)[0]))
    amp = {}
    for prof in ('linear', 'step'):
        for sech in (False, True):
            M = sense * np.array([los(p['l'], p['b'], p['d'], prof, sech=sech, absolute=True) for p in S])
            Fp = np.array([p['E'] + p['O'] for p in S]); rm = np.array([p['rm'] for p in S]); E = np.array([p['E'] for p in S])
            D = Fp - rm
            X = np.stack([E, M], 1)
            beta = R.huber_fit(X, D)
            bs = np.array([R.huber_fit(X[k], D[k]) for k in (rng.integers(0, len(D), len(D)) for _ in range(2000))])
            amp[f'{prof}_{"sech2" if sech else "exp"}'] = dict(g=float(beta[0]), A=float(beta[1]), sd_A=float(bs[:, 1].std()),
                rms_M=float(np.std(M)), rms_D=float(np.std(D)), corr_M_O=float(np.corrcoef(M, [p['O'] for p in S])[0, 1]))
    out['amplitude'] = amp
    # odd sky rms and model odd rms at the pulsar positions, for scale
    Mt = sense * Mt
    out['scale'] = dict(rms_O=float(np.std([p['O'] for p in S])), rms_model_total_linear_sech2=float(np.std(Mt)),
                        corr_model_total_with_O=float(np.corrcoef(Mt, [p['O'] for p in S])[0, 1]),
                        slope_O_on_model=float(np.polyfit(Mt, [p['O'] for p in S], 1)[0]))
    # ---- post hoc 4: by distance, any height ----
    F, _ = R.load_map()
    Q = [p for p in P if not p['gc'] and abs(p['b']) >= R.BMIN and np.isfinite(p['d'])]
    ql, qb = np.array([p['l'] for p in Q]), np.array([p['b'] for p in Q])
    for p, a, c in zip(Q, R.mapval(F, ql, qb), R.mapval(F, ql, -qb)):
        p['E'], p['O'] = float(0.5 * (a + c)), float(0.5 * (a - c))
    dist = []
    for lo, hi in ((0.1, 0.5), (0.5, 1.0), (1.0, 2.0), (2.0, 4.0)):
        B = [p for p in Q if lo <= p['d'] < hi]
        f = R.fit_bin(np.array([p['E'] for p in B]), np.array([p['O'] for p in B]), np.array([p['rm'] for p in B]), rng)
        f['bin'] = [lo, hi]; f['median_height'] = float(np.median([abs(p['h']) for p in B])); dist.append(f)
    out['by_distance'] = dist
    json.dump(out, open(os.path.join(HERE, 'posthoc.json'), 'w'), indent=1)
    print(json.dumps(out, indent=1))


if __name__ == '__main__':
    main()
