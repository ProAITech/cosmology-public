"""Workbench Entry 209: figure.  Reads results.json beside it and Entry 197's results.json; writes figure.svg.
The fitted current A (1e17 A) at the Galactic centre and at the false centres, uncleaned (Entry 197, grey) and with the
rotation Halpha predicts removed (accent).  Red dashed: the Bennett pinch's 2.6.
Run from the repository root:  python3 entries/209-bubble-current-clean/figure.py
"""
import json, os
HERE = os.path.dirname(os.path.abspath(__file__)); ROOT = os.path.abspath(os.path.join(HERE, '..', '..'))
R = json.load(open(os.path.join(HERE, 'results.json'), encoding='utf-8'))
E197 = json.load(open(os.path.join(ROOT, 'entries', '197-bubble-current', 'results.json'), encoding='utf-8'))
W, H, x0, x1, y0, y1 = 700, 250, 170, 680, 20, 200
xa, xb = -4.0, 8.0
X = lambda v: x0 + (min(max(v, xa), xb) - xa) / (xb - xa) * (x1 - x0)
o = []
for v in range(-4, 9, 2):
    o.append(f'<line x1="{X(v):.1f}" x2="{X(v):.1f}" y1="{y0}" y2="{y1}" style="stroke:var(--rule)"/>')
    o.append(f'<text x="{X(v):.1f}" y="{y1 + 16}" text-anchor="middle" font-size="11" style="fill:var(--muted)">{v:+d}</text>'.replace('+0', '0').replace('-', '−'))
o.append(f'<text x="{(x0 + x1) / 2:.1f}" y="{y1 + 34}" text-anchor="middle" font-size="12" style="fill:var(--muted)">current along the axis (10¹⁷ A)</text>')
o.append(f'<line x1="{X(2.6):.1f}" x2="{X(2.6):.1f}" y1="{y0}" y2="{y1}" style="stroke:var(--bad);stroke-width:2;stroke-dasharray:6 4"/>')
o.append(f'<text x="{X(2.6) + 5:.1f}" y="{y0 + 12}" font-size="11" style="fill:var(--bad)">Bennett pinch</text>')
rows = [('Entry 197, uncleaned', E197['primary'], 'var(--muted)', 70), ('Entry 209, Hα-cleaned', R['primary'], 'var(--accent)', 150)]
for lab, P, col, yy in rows:
    o.append(f'<text x="{x0 - 10}" y="{yy + 4}" text-anchor="end" font-size="12" style="fill:{col}">{lab}</text>')
    for v in P['null_values']:
        o.append(f'<circle cx="{X(v):.1f}" cy="{yy - 14}" r="3.5" style="fill:none;stroke:{col};stroke-width:1.3"/>')
    o.append(f'<circle cx="{X(P["A"]):.1f}" cy="{yy + 8}" r="6" style="fill:{col}"/>')
o.append(f'<text x="{x0 - 10}" y="{y1 - 4}" text-anchor="end" font-size="10.5" style="fill:var(--muted)">hollow: false centres; filled: the centre</text>')
aria = ('Fitted axial current at the Galactic centre and at false centres, before and after removing rotation predicted by Halpha: '
        'both centres sit inside their false-centre spread, and the cleaned spread is wider, so the Bennett current is neither seen nor excluded.')
svg = (f'<svg id="bubblecleanfig" viewBox="0 0 {W} {H}" role="img" aria-label="{aria}" xmlns="http://www.w3.org/2000/svg" '
       f'font-family="var(--sans, system-ui, sans-serif)">' + ''.join(o) + '</svg>')
assert 'NaN' not in svg and 'nan' not in svg and 'e+' not in svg
open(os.path.join(HERE, 'figure.svg'), 'w', encoding='utf-8').write(svg + '\n')
print('wrote', len(svg))
