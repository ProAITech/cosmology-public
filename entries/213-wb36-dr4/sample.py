"""Entry 213: the sample.  Parses Table 2 of Chae et al. (2026, arXiv:2601.21728v4) for the 75 basic-cut wide binaries, their
Gaia DR3 identifiers and selection merits; the 36 with merits (not 'None') are the clean sample the paper analyses.  Adds, from
the authors' Zenodo table (doi:10.5281/zenodo.22803893, gaia_purewb_3D_valueadded_basic75_corrected.csv), each pair's distance,
projected separation and v / (sqrt(2) vc), the 3D speed over the Newtonian escape speed at the projected separation, and marks the
two systems the paper names as dominating its anomaly (HD 189739/HD 189760 and TYC 259-236-1/TYC 259-906-1, by position).
Data: data/chae2026-wb36/arxiv_2601.21728v4.html (arXiv HTML, fetched 7 December 2026) and the Zenodo CSV (README).
Run from the repository root:  .venv/bin/python -I entries/213-wb36-dr4/sample.py   (writes wb36_sample.json)
"""
import csv, html, json, math, os, re
HERE = os.path.dirname(os.path.abspath(__file__)); ROOT = os.path.abspath(os.path.join(HERE, '..', '..'))
D = os.path.join(ROOT, 'data', 'chae2026-wb36')
NAMED = {'TYC 259-236-1 / TYC 259-906-1': (158.02662, 5.24687), 'HD 189739 / HD 189760': (300.40407, -1.67126)}

t = open(os.path.join(D, 'arxiv_2601.21728v4.html'), encoding='utf-8', errors='replace').read()
s = html.unescape(re.sub(r'<[^>]+>', ' ', re.sub(r'<(script|style|math)[^>]*>.*?</\1>', ' ', t, flags=re.S)))
s = re.sub(r'\s+', ' ', s)
k = s.find('Table 2 :'); i = s.find('Star A,B', k); e = s.find('Table 3 :', i)
rows = re.findall(r'(\d{1,2}) (\d{12,20}),(\d{12,20}) \( \) ([ALHMS,]+) (None|[\d,]+)', s[i:e])
assert len(rows) == 75, len(rows)
Z = {(r['source_id_A'], r['source_id_B']): r for r in csv.DictReader(open(os.path.join(D, 'gaia_purewb_3D_valueadded_basic75_corrected.csv'), encoding='utf-8'))}
out = []
for n, a, b, obs, merit in rows:
    z = Z[(a, b)]
    ra, dec = float(z['RA_A[deg]']), float(z['DEC_A[deg]'])
    name = [k2 for k2, (r2, d2) in NAMED.items() if abs(r2 - ra) * math.cos(math.radians(dec)) < 0.01 and abs(d2 - dec) < 0.01]
    out.append(dict(id=int(n), A=a, B=b, rv_source=obs, merits=merit, clean=merit != 'None', ra=ra, dec=dec,
                    d_pc=float(z['d_A[pc]']), s_kau=float(z['s[kau]']), v_over_vesc_proj=float(z['v[km/s]']) / (math.sqrt(2) * float(z['vc[km/s]'])),
                    named=name[0] if name else None))
assert sum(o['clean'] for o in out) == 36 and sum(1 for o in out if o['named']) == 2
json.dump(out, open(os.path.join(HERE, 'wb36_sample.json'), 'w'), indent=1)
print('75 systems, 36 clean; named:', [(o['id'], o['named'], round(o['v_over_vesc_proj'], 2)) for o in out if o['named']],
      'clean above escape:', sum(1 for o in out if o['clean'] and o['v_over_vesc_proj'] > 1))
