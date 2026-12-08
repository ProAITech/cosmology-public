"""Workbench Entry 212: figure.  Reads results.json beside it; writes figure.svg (inline SVG, page CSS variables).
Residual rotation (the catalogue's RRM) of the 63 sight lines in the window against their offset across the A3667-A3651 axis
(grey), medians in 0.1 deg bins (accent), the fitted c0 + A T(x) (accent line), and what a current of 1e18 A either way would
add to c0 (red dashed).  Run from the repository root:  .venv/bin/python -I entries/212-filament-current-a3667/figure.py
"""
import json, os, sys
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
import filament_current as fc                            # noqa: E402
R = json.load(open(os.path.join(HERE, 'results.json'), encoding='utf-8'))
P = R['reported']['points']; x, y = np.array(P['x']), np.array(P['rrm'])
c0, A = R['primary']['real']['c0'], R['primary']['real']['A']
W, H, x0, x1, y0, y1 = 700, 300, 70, 680, 20, 250
xa, xb, ya, yb = -0.32, 0.32, -40.0, 40.0
X = lambda v: x0 + (v - xa) / (xb - xa) * (x1 - x0)
Y = lambda v: y1 - (min(max(v, ya), yb) - ya) / (yb - ya) * (y1 - y0)
o = []
for v in (-40, -20, 0, 20, 40):
    o.append(f'<line x1="{x0}" x2="{x1}" y1="{Y(v):.1f}" y2="{Y(v):.1f}" style="stroke:var(--rule)"/>')
    o.append(f'<text x="{x0 - 8}" y="{Y(v) + 4:.1f}" text-anchor="end" font-size="11" style="fill:var(--muted)">{v:+d}</text>'.replace('+0', '0').replace('-', '−'))
for v in (-0.3, -0.2, -0.1, 0.0, 0.1, 0.2, 0.3):
    o.append(f'<text x="{X(v):.1f}" y="{y1 + 16}" text-anchor="middle" font-size="11" style="fill:var(--muted)">{v:+.1f}</text>'.replace('+0.0', '0').replace('-', '−'))
o.append(f'<line x1="{X(0):.1f}" x2="{X(0):.1f}" y1="{y0}" y2="{y1}" style="stroke:var(--muted);stroke-dasharray:2 3"/>')
o.append(f'<text x="{(x0 + x1) / 2:.1f}" y="{y1 + 34}" text-anchor="middle" font-size="12" style="fill:var(--muted)">offset across the A3667–A3651 axis (degrees; 0.25° ≈ 1 Mpc)</text>')
o.append(f'<text x="16" y="{(y0 + y1) / 2:.1f}" text-anchor="middle" font-size="12" style="fill:var(--muted)" transform="rotate(-90 16 {(y0 + y1) / 2:.1f})">residual rotation (rad/m²)</text>')
for a, b in zip(x, y):
    o.append(f'<circle cx="{X(a):.1f}" cy="{Y(b):.1f}" r="2.8" style="fill:var(--muted);opacity:0.6"/>')
xs = np.linspace(xa, xb, 161)
for I, lab in ((10.0, ''), (-10.0, '')):
    pts = ' '.join(f'{X(v):.1f},{Y(c0 + I * fc.template(np.array([v]))[0]):.1f}' for v in xs)
    o.append(f'<polyline points="{pts}" style="fill:none;stroke:var(--bad);stroke-width:1.6;stroke-dasharray:6 4"/>')
o.append(f'<text x="{X(0.12):.1f}" y="{Y(c0 - 9.5):.1f}" font-size="11" style="fill:var(--bad)">±10¹⁸ A along the filament</text>')
pts = ' '.join(f'{X(v):.1f},{Y(c0 + A * fc.template(np.array([v]))[0]):.1f}' for v in xs)
o.append(f'<polyline points="{pts}" style="fill:none;stroke:var(--accent);stroke-width:1.8"/>')
edges = np.arange(-0.3, 0.301, 0.1)
for lo, hi in zip(edges[:-1], edges[1:]):
    m = (x >= lo) & (x < hi)
    if m.sum() >= 4:
        med = np.median(y[m]); se = 1.2533 * y[m].std(ddof=1) / np.sqrt(m.sum())
        xc = (lo + hi) / 2
        o.append(f'<line x1="{X(xc):.1f}" x2="{X(xc):.1f}" y1="{Y(med - se):.1f}" y2="{Y(med + se):.1f}" style="stroke:var(--accent);stroke-width:2.5"/>')
        o.append(f'<circle cx="{X(xc):.1f}" cy="{Y(med):.1f}" r="5.5" style="fill:var(--accent)"/>')
aria = ('Residual rotation of 63 sight lines across the Abell 3667-3651 filament: the medians keep one sign on both sides of the axis, '
        'with no step of the kind a current of 1e18 A along the filament would make.')
svg = (f'<svg id="filcurrentfig" viewBox="0 0 {W} {H}" role="img" aria-label="{aria}" xmlns="http://www.w3.org/2000/svg" '
       f'font-family="var(--sans, system-ui, sans-serif)">' + ''.join(o) + '</svg>')
assert 'NaN' not in svg and 'nan' not in svg and 'e+' not in svg
open(os.path.join(HERE, 'figure.svg'), 'w', encoding='utf-8').write(svg + '\n')
print('wrote', len(svg))
