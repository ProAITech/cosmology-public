# -*- coding: utf-8 -*-
"""filament_field_check.py - a dated note to Workbench Entry 201 (a calculation; no frozen rule, no new data)
Entry 201 found that if the 0.9 GHz Faraday growth with redshift is cosmic-web plasma, the filament field must be 3.55 times the
one LOFAR fits to its 144 MHz growth.  One filament has a measured field: the eROSITA bridge between Abell 3667 and Abell 3651
(Stuardi et al. 2026, arXiv:2608.28758; Entry 212).  Carried into that filament's density by flux freezing, do the two fields
predict the rotation measured there?

Inputs (published, or already in the Workbench):
  LOFAR field with B proportional to rho_g^(2/3):  B10 = 4-10 +- 2 nG at gas overdensity 10, z = 0, evolving as (1+z)^alpha with
      alpha = 2.0-2.7 (Carretti et al. 2025, A&A 693, A208, arXiv:2411.13499, Sect. 5.1 and Table 6).  In their model the field
      direction is random and changes each time a sight line enters a new filament, so each crossing is one coherent cell.
  Entry 201's ratio k = sqrt(V_0.9 / V_144): V_0.9 = 18.9 +- 6.2 rad^2/m^4 (Entry 188), V_144 = 1.5 +- 0.48 (Carretti 2025).
  The filament (Dietl et al. 2024, as used by Stuardi et al.):  central baryon overdensity 215 (+86, -50), n_e = 5.5 (+2.2, -1.3)
      x 10^-5 cm^-3, nearly flat to a radius of about 1 Mpc, z = 0.058.  Stuardi et al. note it may be biased high; another
      bridge gave about 1e-5 cm^-3 (Migkas et al. 2025).  Depth: chord-averaged 2R x pi/4 = 1.57 Mpc for R = 1 Mpc (1.0-2.0 Mpc).
  Measured:  field 0.2-0.3 uG most probable, 0.1-3.5 uG at 95% (Stuardi et al.); coherent residual RM over the filament,
      +6.3 +- 1.3 rad/m^2 against one control (Stuardi et al.); against 227 placements of the same window (Entry 212), the
      window offset is +2.67 +- 2.05 with the paper's foreground and +10.83 +- 3.53 with each source's own foreground.
Method:  B_fil = B10 (delta/10)^(2/3) (1+z)^alpha for LOFAR, times k for Entry 201's reading.  One coherent cell through the
  filament with a random direction gives RM ~ N(0, s), s = 812 n_e (B/sqrt 3) L[kpc] / (1+z)^2.  For each measured offset
  (value +- error e) the likelihood is N(obs; 0, sqrt(s^2 + e^2)); Monte Carlo over all inputs (Gaussian, kept positive).
  The test is one-sided: flux freezing is a floor, since mergers and shocks can amplify a bridge's field further, so a model
  is disfavoured only if it predicts more rotation than is measured (p_as_small: the chance of an offset no larger than the one
  measured).  p_as_large, the chance of one at least as large, is reported: small values mean the model needs amplification
  beyond flux freezing, or a smaller foreground share of the measured offset.
Run from code/:  python3 filament_field_check.py   (numpy only; writes filament_field_check.json)
"""
import json, math, os
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__))
rng = np.random.default_rng(20261213)
N = 400000
Z = 0.058


def pos(mu, sd, n):
    x = rng.normal(mu, sd, n)
    while (x <= 0).any():
        bad = x <= 0; x[bad] = rng.normal(mu, sd, bad.sum())
    return x


def asym(mu, up, lo, n):
    u = rng.normal(0, 1, n)
    x = np.where(u > 0, mu + u * up, mu + u * lo)
    return np.clip(x, 0.05 * mu, None)


B10 = rng.uniform(4.0, 10.0, N) + rng.normal(0, 2.0, N); B10 = np.clip(B10, 0.1, None)      # nG
alpha = rng.uniform(2.0, 2.7, N)
k = np.sqrt(pos(18.9, 6.2, N) / pos(1.5, 1.5 * 0.08 / 0.25, N))
L = rng.uniform(1000.0, 2000.0, N)                                                             # kpc
OBS = {'paper_one_control': (6.3, 1.3), 'placements_paper_fg': (2.67, 2.05), 'placements_own_fg': (10.83, 3.53)}
NE_MEAN0 = 2.2e-7      # mean electron density today, cm^-3 (Omega_b h^2 = 0.0224, X = 0.76, fully ionized)


def run(delta):
    ne = delta * NE_MEAN0 * (1 + Z) ** 3
    Bl = B10 * (delta / 10.0) ** (2 / 3) * (1 + Z) ** alpha / 1000.0                          # uG
    Be = Bl * k
    sl = 812.0 * ne * Bl / math.sqrt(3) * L / (1 + Z) ** 2
    se = 812.0 * ne * Be / math.sqrt(3) * L / (1 + Z) ** 2
    q = lambda x: [round(float(np.percentile(x, p)), 3) for p in (2.5, 16, 50, 84, 97.5)]
    res = dict(delta=float(delta) if np.ndim(delta) == 0 else 'drawn', B_uG=dict(LOFAR=q(Bl), entry201=q(Be)), rm_rms=dict(LOFAR=q(sl), entry201=q(se)),
               frac_B_below_0p1uG=dict(LOFAR=float((Bl < 0.1).mean()), entry201=float((Be < 0.1).mean())), obs={})
    for key, (o, e) in OBS.items():
        ll = lambda s: np.exp(-0.5 * o ** 2 / (s ** 2 + e ** 2)) / np.sqrt(s ** 2 + e ** 2)
        Ll, Le = float(ll(sl).mean()), float(ll(se).mean())
        # one-sided p-value against 'too much rotation': chance that a model's offset (cell plus error) is no larger than measured
        from math import erf
        pv = lambda s: float(np.mean([erf(o / math.sqrt(2 * (x ** 2 + e ** 2))) for x in s[:20000]]))
        # and against 'too little': chance that it is at least as large as measured
        res['obs'][key] = dict(obs=o, err=e, likelihood_ratio_entry201_over_LOFAR=round(Le / Ll, 3),
                               p_as_small=dict(LOFAR=round(pv(sl), 3), entry201=round(pv(se), 3)),
                               p_as_large=dict(LOFAR=round(1 - pv(sl), 4), entry201=round(1 - pv(se), 4)))
    return res


out = dict(note='Workbench Entry 201, dated note 7 December 2026', inputs=dict(B10_nG='4-10 +- 2', alpha='2.0-2.7', V09=[18.9, 6.2], V144=[1.5, 0.48],
           L_kpc=[1000, 2000], z=Z, ne_mean0=NE_MEAN0, obs=OBS), k=[round(float(np.percentile(k, p)), 2) for p in (16, 50, 84)])
out['dietl_215'] = run(215.0)
out['dietl_drawn'] = run(asym(215.0, 86.0, 50.0, N))
out['low_density_1e-5'] = run(1e-5 / (NE_MEAN0 * (1 + Z) ** 3))
out['stuardi_field_uG'] = dict(mode=[0.2, 0.3], ci95=[0.1, 3.5])
json.dump(out, open(os.path.join(HERE, 'filament_field_check.json'), 'w', encoding='utf-8'), indent=1)
for key in ('dietl_215', 'dietl_drawn', 'low_density_1e-5'):
    r = out[key]; print(key, 'delta', r['delta'] if key != 'dietl_drawn' else 'drawn')
    print('  B uG  LOFAR', r['B_uG']['LOFAR'], ' entry201', r['B_uG']['entry201'], ' P(B<0.1)', r['frac_B_below_0p1uG'])
    print('  RM rms LOFAR', r['rm_rms']['LOFAR'], ' entry201', r['rm_rms']['entry201'])
    for kk, v in r['obs'].items(): print('   ', kk, v)
print('k', out['k'])
