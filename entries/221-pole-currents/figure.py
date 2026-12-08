"""Workbench Entry 221: figure.  Reads results.json and posthoc.json and writes figure.svg (colours from the page's CSS variables).
Left: the pole-current fits of the 117 galaxies in units of each galaxy's blank-sky spread (bars), against the pooled blank-sky
fits (line), both with the same heavy tails; the outer bins collect everything beyond 6.  Right: the stacks with their 95% ranges
from blank-sky draws, against the Milky Way's 0.09 x 1e18 A (dashed) on either side.
Run from the repository root:  python3 entries/221-pole-currents/figure.py
"""
import json, os
HERE = os.path.dirname(os.path.abspath(__file__))
R = json.load(open(os.path.join(HERE, 'results.json'))); P = json.load(open(os.path.join(HERE, 'posthoc.json')))
W, H = 720, 300
o = []
# left panel: histogram
h = P['all']['hist']; E = h['edges']; nobs = sum(h['obs'])
x0, x1, y0, y1 = 50, 330, 30, 240
X = lambda z: x0 + (z - E[0]) / (E[-1] - E[0]) * (x1 - x0)
ymax = max(max(h['obs']) / nobs, max(h['null'])) * 1.1
Y = lambda f: y1 - f / ymax * (y1 - y0)
o.append(f'<line x1="{x0}" x2="{x1}" y1="{y1}" y2="{y1}" style="stroke:var(--rule)"/>')
for z in range(-6, 7, 2):
    lab = ('0' if z == 0 else f'{z:+d}').replace('-', '−')
    o.append(f'<text x="{X(z):.1f}" y="{y1 + 15}" text-anchor="middle" font-size="11" style="fill:var(--muted)">{lab}</text>')
for k, c in enumerate(h['obs']):
    f = c / nobs
    o.append(f'<rect x="{X(E[k]) + 1:.1f}" y="{Y(f):.1f}" width="{X(E[k + 1]) - X(E[k]) - 2:.1f}" height="{y1 - Y(f):.1f}" style="fill:var(--accent);opacity:0.75"/>')
pts = ' '.join(f'{X(0.5 * (E[k] + E[k + 1])):.1f},{Y(f):.1f}' for k, f in enumerate(h['null']))
o.append(f'<polyline points="{pts}" style="fill:none;stroke:var(--ink);stroke-width:1.5"/>')
o.append(f'<text x="{(x0 + x1) / 2}" y="{y1 + 32}" text-anchor="middle" font-size="11.5" style="fill:var(--muted)">pole fit ÷ blank-sky spread (outer bins: beyond ±6)</text>')
o.append(f'<text x="{x0 + 4}" y="{y0 + 2}" font-size="11" style="fill:var(--accent)">117 galaxies</text>')
o.append(f'<text x="{x0 + 4}" y="{y0 + 16}" font-size="11" style="fill:var(--ink)">blank places</text>')
# right panel: stacks
a = P['all']; k9 = P['KLum_ge_9']; pr = R['primary']
rows = [('frozen weighted mean', pr['Q'], pr['lower95'], pr['upper95'], 'var(--accent)'),
        ('clipped at ±3 spreads', a['wins']['obs'], a['wins']['lower95'], a['wins']['upper95'], 'var(--muted)'),
        ('weighted median', a['wmed']['obs'], a['wmed']['lower95'], a['wmed']['upper95'], 'var(--muted)'),
        ('log L(K) ≥ 9, clipped', k9['wins']['obs'], k9['wins']['lower95'], k9['wins']['upper95'], 'var(--muted)')]
u0, u1, v0 = 520, 700, 50
vlo, vhi = -0.3, 0.3
U = lambda v: u0 + (v - vlo) / (vhi - vlo) * (u1 - u0)
dy = 44
vb = v0 + dy * len(rows)
for v in (-0.2, -0.1, 0.0, 0.1, 0.2):
    o.append(f'<line x1="{U(v):.1f}" x2="{U(v):.1f}" y1="{v0 - 10}" y2="{vb}" style="stroke:var(--rule)"/>')
    lab = ('0' if v == 0 else f'{v:+.1f}').replace('-', '−')
    o.append(f'<text x="{U(v):.1f}" y="{vb + 15}" text-anchor="middle" font-size="11" style="fill:var(--muted)">{lab}</text>')
for v in (-0.09, 0.09):
    o.append(f'<line x1="{U(v):.1f}" x2="{U(v):.1f}" y1="{v0 - 16}" y2="{vb}" style="stroke:var(--bad);stroke-dasharray:4 3;stroke-width:1.4"/>')
o.append(f'<text x="{U(0):.1f}" y="{v0 - 20}" text-anchor="middle" font-size="11" style="fill:var(--bad)">the Milky Way’s 0.09, either sense</text>')
for i, (lab, v, lo, hi, col) in enumerate(rows):
    y = v0 + dy * (i + 0.5)
    o.append(f'<text x="{u0 - 10}" y="{y + 4:.1f}" text-anchor="end" font-size="11.5" style="fill:var(--ink)">{lab}</text>')
    o.append(f'<line x1="{U(max(lo, vlo)):.1f}" x2="{U(min(hi, vhi)):.1f}" y1="{y:.1f}" y2="{y:.1f}" style="stroke:{col};stroke-width:2"/>')
    o.append(f'<circle cx="{U(v):.1f}" cy="{y:.1f}" r="5" style="fill:{col}"/>')
o.append(f'<text x="{(u0 + u1) / 2 - 40}" y="{vb + 32}" text-anchor="middle" font-size="11.5" style="fill:var(--muted)">pole current, 10¹⁸ A (positive: outward)</text>')
aria = (f'Pole currents around 117 nearby galaxies. The fits, in units of each galaxy\'s blank-sky spread, have the same heavy tails as fits at '
        f'blank places. The frozen weighted mean is {pr["Q"]:.3f}; clipped at three spreads {a["wins"]["obs"]:.3f}; weighted median {a["wmed"]["obs"]:.3f}, '
        f'in units of 1e18 amperes, against the Milky Way\'s 0.09.')
svg = f'<svg id="polecurrentsfig" viewBox="0 0 {W} {H}" role="img" aria-label="{aria}">' + ''.join(o) + '</svg>'
open(os.path.join(HERE, 'figure.svg'), 'w', encoding='utf-8').write(svg)
print('wrote entries/221-pole-currents/figure.svg', len(svg))
