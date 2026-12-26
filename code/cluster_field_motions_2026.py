# -*- coding: utf-8 -*-
"""Dated note in Workbench section 219 (8 December 2026): Entry 219's relations with the XRISM results published since.
  Toothbrush cluster (merging; XRISM 2026, arXiv:2610.05351): sigma_1D ~ 215-310 km/s, turbulent pressure 3-6% (f = 0.03-0.06).
  Abell 2029 core (2026, arXiv:2608.14415): sigma <= 150 km/s, non-thermal pressure below about 2.5% (f = 0.025).
  TNG-Cluster comparison (2026, arXiv:2608.04757): XRISM's non-thermal fractions run systematically below simulated ones; projection
  explains part, not A2029 (below the 0th-6th percentile of simulated cool cores at every radius).
Entry 219's relations: M_A = sqrt(1.5 f beta), E_B/E_kin = 1/M_A^2, beta = 10.8 at Lambda = 10 kpc and beta proportional to Lambda
(code/cluster_field_motions.json).  For each f: the reversal length at which the field holds the kinetic energy (ratio 1), half
of it (0.5) and a fifth (0.2, Coma's centre, Entry 219), against Entry 176's bound Lambda < 117 kpc.
Run from code/:  ../.venv/bin/python -I cluster_field_motions_2026.py   (writes cluster_field_motions_2026.json)
"""
import json
E = json.load(open('cluster_field_motions.json')); bpk = E['beta_per_kpc']; lam_hi = E['lambda_upper']
F = {'A2029_core_le': 0.025, 'Toothbrush_lo': 0.03, 'Toothbrush_hi': 0.06, 'outskirts_illustrative': 0.10}
out = dict(beta_per_kpc=bpk, lambda_upper_kpc=lam_hi, f=F, lambda_kpc={})
for k, f in F.items():
    lam = {f'ratio_{r}': (1 / r) / (1.5 * f * bpk) for r in (1.0, 0.5, 0.2)}
    lam['M_A_at_10kpc'] = (1.5 * f * bpk * 10) ** 0.5
    lam['ratio_0.2_within_bound'] = lam['ratio_0.2'] < lam_hi
    out['lambda_kpc'][k] = lam
json.dump(out, open('cluster_field_motions_2026.json', 'w'), indent=1); print(json.dumps(out, indent=1))
