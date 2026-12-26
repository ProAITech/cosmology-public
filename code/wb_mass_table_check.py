# -*- coding: utf-8 -*-
"""Check made after the result (25 December 2026): the mass table of code/wide_binaries_model.js (MG, MM; Table A1 of the wide-binary
paper), whose source was not recorded, against E. Mamajek's dwarf sequence (Pecaut & Mamajek 2013, ApJS 208, 9; version 2022.04.16).
Data: data/mamajek-dwarfs/EEM_dwarf_UBVIJHK_colors_Teff.txt, https://www.pas.rochester.edu/~emamajek/EEM_dwarf_UBVIJHK_colors_Teff.txt,
55,680 bytes, sha256 1de2edeec17bb3346e0e4e70b999de5ee29947df38474e64cddb7cfacc164b7f, fetched 25 December 2026.
Also lists the fitted velocity scale kappa (grid 0.95-1.03) at each boost, from code/wb_dr4_result.json.
Run from inside code/:  python3 wb_mass_table_check.py   (writes wb_mass_table_check.json)
"""
import json, re
import numpy as np
js = open('wide_binaries_model.js', encoding='utf-8').read()
MG, MM = (np.array(json.loads('[' + re.search(k + r'=\[([^\]]*)\]', js).group(1) + ']')) for k in ('MG', 'MM'))
rows, h = [], None
for l in open('../data/mamajek-dwarfs/EEM_dwarf_UBVIJHK_colors_Teff.txt'):
    if l.startswith('#SpT'):
        if h: break
        h = l.split(); continue
    if h and l.strip() and not l.startswith('#'):
        p = l.split()
        try: rows.append((float(p[h.index('M_G')]), float(p[h.index('Msun')])))
        except (ValueError, IndexError): pass
g, m = np.array(sorted(rows)).T
pub = lambda x: np.exp(np.interp(x, g, np.log(m))); mod = lambda x: np.exp(np.interp(x, MG, np.log(MM)))
x = np.arange(4, 12.01, 0.1); v = np.sqrt(mod(x) / pub(x)); fits = json.load(open('wb_dr4_result.json'))['fits']
out = dict(table=[dict(M_G=float(a), model=float(b), published=round(float(pub(a)), 3), ratio=round(float(b / pub(a)), 3)) for a, b in zip(MG, MM)],
           velocity_ratio_MG_4_to_12=dict(mean=float(v.mean()), min=float(v.min()), max=float(v.max())),
           kappa_by_mu={k: [[q[0], float(q[5])] for q in sorted(fits[k]['per_mu'])] for k in ('dB25r16', 'dB25r17', 'dB50r16', 'dB50r17')})
json.dump(out, open('wb_mass_table_check.json', 'w'), indent=1); print(json.dumps(out['velocity_ratio_MG_4_to_12']), [(k, q[-1]) for k, q in out['kappa_by_mu'].items()])
