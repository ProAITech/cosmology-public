# -*- coding: utf-8 -*-
"""Dated note in Workbench section 95 (8 December 2026): the optical depth to reionization after the first ground-based
measurement and three 2026 proposals for a high value.
Inputs: CLASS 90 GHz x Planck, tau = 0.053 (+0.018, -0.019) (Li et al. 2025, ApJ 986, 111; arXiv:2501.11904); astrophysical probes
without large-scale CMB polarization, 0.067 +- 0.011 (Montero-Camacho & Mao 2026, arXiv:2607.26373); the high values proposed:
0.090 +- 0.012 (Sailer et al. 2025, Workbench ref. in section 94) and 0.11 +- 0.006 (Sullivan, de Belsunce & Ivanov 2026,
arXiv:2606.30903); Entry 95's late history from neutral-fraction data, tau(z < 15) = 0.047-0.050, and Planck's 95% cap on
tau(15 < z < 30) = 0.020 (Heinrich & Hu 2021).
Run from code/:  python3 tau_2026_check.py   (writes tau_2026_check.json)"""
import json
out = {}
for name, (t, lo, hi) in {'CLASS x Planck': (0.053, 0.019, 0.018), 'astrophysical, no low-l polarization': (0.067, 0.011, 0.011)}.items():
    out[name] = {f'sigma below {v}': round((v - t) / hi, 2) for v in (0.090, 0.110)}
late = (0.047, 0.050); cap = 0.020
out['early tau needed (z > 15)'] = {str(v): [round(v - late[1], 3), round(v - late[0], 3)] for v in (0.090, 0.110)}
out['times Planck cap'] = {str(v): [round((v - late[1]) / cap, 1), round((v - late[0]) / cap, 1)] for v in (0.090, 0.110)}
json.dump(out, open('tau_2026_check.json', 'w'), indent=1); print(json.dumps(out, indent=1))
