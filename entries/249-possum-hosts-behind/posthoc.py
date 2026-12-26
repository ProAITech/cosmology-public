"""Workbench Entry 249, post hoc (after the frozen result): the background radio-galaxy excess inside R500 from SPICE-RACS (Entry 248)
and POSSUM (this entry), inverse-variance combined (independent sources and observations; each against its own frozen null), and
compared with Entry 180's background quasars. Writes posthoc.json. Run from the repository root."""
import json, os
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); ROOT = os.path.dirname(os.path.dirname(HERE))
P = json.load(open(os.path.join(HERE, 'results.json')))['ranges']['A']
S = json.load(open(os.path.join(ROOT, 'entries', '248-cluster-hosts-behind', 'results.json')))['ranges']['A']
Q = json.load(open(os.path.join(ROOT, 'entries', '180-cluster-faraday-background', 'results.json')))['ranges']['A']
e = np.array([S['excess_variance'], P['excess_variance']]); s = np.array([S['null_sd'], P['perm_null_sd']])
w = 1 / s**2; m = float(np.sum(w * e) / w.sum()); sm = float(w.sum()**-0.5)
q, sq = Q['excess_variance'], Q['null_sd']
out = dict(spice_hosts=[S['excess_variance'], S['null_sd'], S['n']], possum_hosts=[P['excess_variance'], P['perm_null_sd'], P['n']],
           hosts_combined=dict(excess=m, sd=sm, t=m / sm, n=S['n'] + P['n']),
           quasars_180=[q, sq, Q['n']], ratio_hosts_to_quasars=[m / q, float(np.hypot(sm / q, m * sq / q**2))],
           quasars_minus_hosts=dict(difference=q - m, sd=float(np.hypot(sq, sm)), sigma=(q - m) / float(np.hypot(sq, sm))))
json.dump(out, open(os.path.join(HERE, 'posthoc.json'), 'w'), indent=1)
print(json.dumps(out, indent=1))
