"""Workbench Entry 206: figure.  Reads results.json beside it and writes figure.svg (inline SVG, page CSS variables).
The variance slope s_V of the two halves of each split: the half with more Galactic foreground (bright Halpha, rough foreground,
low latitude) and the half with less, +-1 sd approximated as the random-split sd of their difference / sqrt 2.  Dashed: the
union's slope.  Run from the repository root:  python3 entries/206-growth-galactic/figure.py
"""
import json, math, os
HERE = os.path.dirname(os.path.abspath(__file__))
R = json.load(open(os.path.join(HERE, 'results.json'), encoding='utf-8'))
rows = [('Galactic Hα (decides)', R['primary_halpha'], 'var(--accent)'), ('foreground roughness', R['reported']['neighbour_roughness'], 'var(--muted)'),
        ('latitude', R['reported']['low_latitude'], 'var(--muted)')]
W, H, x0, x1, y0, y1 = 700, 300, 80, 680, 20, 250
ya, yb = -20.0, 140.0
Y = lambda v: y1 - (min(max(v, ya), yb) - ya) / (yb - ya) * (y1 - y0)
o = []
for v in (0, 40, 80, 120):
    o.append(f'<line x1="{x0}" x2="{x1}" y1="{Y(v):.1f}" y2="{Y(v):.1f}" style="stroke:var(--rule)"/>')
    o.append(f'<text x="{x0 - 8}" y="{Y(v) + 4:.1f}" text-anchor="end" font-size="11" style="fill:var(--muted)">{v}</text>')
o.append(f'<text x="18" y="{(y0 + y1) / 2:.1f}" text-anchor="middle" font-size="12" style="fill:var(--muted)" transform="rotate(-90 18 {(y0 + y1) / 2:.1f})">s_V (rad²/m⁴ per log₁₀(1+z))</text>')
o.append(f'<line x1="{x0}" x2="{x1}" y1="{Y(R["primary_halpha"]["s_V_all"]):.1f}" y2="{Y(R["primary_halpha"]["s_V_all"]):.1f}" style="stroke:var(--ink);stroke-dasharray:5 4"/>')
o.append(f'<text x="{x1 - 4}" y="{Y(R["primary_halpha"]["s_V_all"]) - 6:.1f}" text-anchor="end" font-size="11" style="fill:var(--ink)">all 10,449 sight lines</text>')
span = (x1 - x0) / 3
for k, (lab, T, col) in enumerate(rows):
    cx = x0 + span * (k + 0.5); sd = T['null_sd'] / math.sqrt(2)
    for dx, v, name in ((-40, T['s_V_high'], 'more foreground'), (40, T['s_V_low'], 'less foreground')):
        o.append(f'<line x1="{cx + dx:.1f}" x2="{cx + dx:.1f}" y1="{Y(v - sd):.1f}" y2="{Y(v + sd):.1f}" style="stroke:{col};stroke-width:2"/>')
        o.append(f'<circle cx="{cx + dx:.1f}" cy="{Y(v):.1f}" r="5" style="fill:{col}"/>')
        o.append(f'<text x="{cx + dx:.1f}" y="{y1 + 16}" text-anchor="middle" font-size="10.5" style="fill:var(--muted)">{name}</text>')
    o.append(f'<text x="{cx:.1f}" y="{y1 + 34}" text-anchor="middle" font-size="12" style="fill:{col}">{lab}: t = {T["t"]:+.2f}</text>'.replace('= -', '= −'))
aria = ('Variance slope of the Faraday growth in halves split by Galactic foreground: the half with bright Halpha, rough foreground or low '
        'latitude does not grow faster than the other half; all agree with the union slope of about 61.')
svg = (f'<svg id="growthgalfig" viewBox="0 0 {W} {H + 10}" role="img" aria-label="{aria}" xmlns="http://www.w3.org/2000/svg" '
       f'font-family="var(--sans, system-ui, sans-serif)">' + ''.join(o) + '</svg>')
assert 'NaN' not in svg and 'nan' not in svg and 'e+' not in svg
open(os.path.join(HERE, 'figure.svg'), 'w', encoding='utf-8').write(svg + '\n')
print('wrote', len(svg))
