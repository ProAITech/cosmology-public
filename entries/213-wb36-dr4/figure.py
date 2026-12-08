"""Workbench Entry 213: figure.  Reads results.json beside it; writes figure.svg (inline SVG, page CSS variables).
Each of the 75 basic-cut pairs at its 3D speed over the Newtonian escape speed at the projected separation (authors' values),
clean pairs (accent) above, rejected pairs (grey) below; filled = flagged by Gaia DR4 (Entry 114's flag), hollow = not.
Run from the repository root:  .venv/bin/python -I entries/213-wb36-dr4/figure.py
"""
import json, os
HERE = os.path.dirname(os.path.abspath(__file__))
R = json.load(open(os.path.join(HERE, 'results.json'), encoding='utf-8'))
W, H, x0, x1 = 700, 230, 150, 680
xa, xb = 0.0, 2.8
X = lambda v: x0 + (min(max(v, xa), xb) - xa) / (xb - xa) * (x1 - x0)
o = []
rows = [('36 clean pairs', True, 70, 'var(--accent)'), ('39 rejected pairs', False, 150, 'var(--muted)')]
for v in (0, 0.5, 1.0, 1.5, 2.0, 2.5):
    o.append(f'<line x1="{X(v):.1f}" x2="{X(v):.1f}" y1="30" y2="185" style="stroke:var(--rule)"/>')
    o.append(f'<text x="{X(v):.1f}" y="202" text-anchor="middle" font-size="11" style="fill:var(--muted)">{v:g}</text>')
o.append(f'<line x1="{X(1):.1f}" x2="{X(1):.1f}" y1="30" y2="185" style="stroke:var(--bad);stroke-width:2;stroke-dasharray:6 4"/>')
o.append(f'<text x="{X(1) + 5:.1f}" y="40" font-size="11" style="fill:var(--bad)">Newtonian escape</text>')
o.append(f'<text x="{(x0 + x1) / 2:.1f}" y="222" text-anchor="middle" font-size="12" style="fill:var(--muted)">3D speed over escape speed at the projected separation (authors’ values)</text>')
for lab, cl, y, col in rows:
    ps = sorted([p for p in R['pairs'] if p['clean'] == cl], key=lambda p: p['v_over_vesc_proj'])
    n = sum(p['flagged'] for p in ps)
    o.append(f'<text x="{x0 - 12}" y="{y + 4}" text-anchor="end" font-size="12" style="fill:{col}">{lab}</text>')
    o.append(f'<text x="{x0 - 12}" y="{y + 19}" text-anchor="end" font-size="10.5" style="fill:var(--muted)">{n} flagged by DR4</text>')
    for k, p in enumerate(ps):
        yy = y + (k % 5 - 2) * 7
        fill = col if p['flagged'] else 'none'
        o.append(f'<circle cx="{X(p["v_over_vesc_proj"]):.1f}" cy="{yy}" r="4.2" style="fill:{fill};stroke:{col};stroke-width:1.4"/>')
        if p.get('named'):
            o.append(f'<text x="{X(p["v_over_vesc_proj"]):.1f}" y="{y - 22}" text-anchor="middle" font-size="10" style="fill:var(--ink, currentColor)">{p["named"].split(" / ")[0]}</text>')
o.append(f'<text x="{x1}" y="20" text-anchor="end" font-size="10.5" style="fill:var(--muted)">filled: a DR4 orbit, acceleration, resolved neighbour or RUWE &gt; 1.2</text>')
aria = ('Speeds of 75 wide binaries over Newtonian escape, clean and rejected, with Gaia DR4 companion flags: 8 of 36 clean pairs '
        'flagged, including HD 189739, one of the two systems that dominate the claimed anomaly; TYC 259-236-1 is not flagged.')
svg = (f'<svg id="wb36dr4fig" viewBox="0 0 {W} {H}" role="img" aria-label="{aria}" xmlns="http://www.w3.org/2000/svg" '
       f'font-family="var(--sans, system-ui, sans-serif)">' + ''.join(o) + '</svg>')
assert 'NaN' not in svg and 'e+' not in svg
open(os.path.join(HERE, 'figure.svg'), 'w', encoding='utf-8').write(svg + '\n')
print('wrote', len(svg))
