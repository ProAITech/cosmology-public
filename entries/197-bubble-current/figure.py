"""Workbench Entry 197: figure.  Reads results.json beside it and writes figure.svg (inline SVG, page CSS variables).

Top: the part of the rotation odd in longitude and even in latitude (E), after the fitted smooth terms are removed, averaged
over the cells at 15-42 deg of latitude in each 3-degree longitude bin (error: cell scatter / sqrt(n)).  Curves: the pinch
template for the Bennett current, 2.6e17 A, along +z and -z, and the fitted current.
Bottom: the fitted amplitude about the true centre against the 15 false centres, in units of 1e17 A.
Run from the repository root:  .venv/bin/python -I entries/197-bubble-current/figure.py
"""
import json, os, sys
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
R = json.load(open(os.path.join(HERE, 'results.json'), encoding='utf-8'))
P = R['primary']; C = R['cells']
L, B, T = np.array(C['L']), np.array(C['B']), np.array(C['T'])
E = np.array([np.nan if v is None else v for v in C['E']])
sl, sb = np.sin(np.radians(L)), np.sin(np.radians(B))
Xn = np.vstack([sl / sb, sl, np.sin(np.radians(2 * L)) / sb, np.sin(np.radians(2 * L))]).T
res = E - Xn @ np.array(P['nuisance'])
MINUS = lambda s: str(s).replace('-', '−')
lb = np.unique(L)
band = B < 42
mean, err, tm = [], [], []
for v in lb:
    m = (L == v) & band & np.isfinite(res)
    mean.append(np.mean(res[m])); err.append(np.std(res[m]) / np.sqrt(m.sum())); tm.append(np.mean(T[(L == v) & band]))
mean, err, tm = np.array(mean), np.array(err), np.array(tm)
W = 700; x0, x1 = 90, 670; top, ph = 30, 230
ylo, yhi = -16, 16
X = lambda l: x0 + l / 60.0 * (x1 - x0)
Y = lambda v: top + (yhi - min(max(v, ylo), yhi)) / (yhi - ylo) * ph
o = []
for v in (-15, -10, -5, 0, 5, 10, 15):
    o.append(f'<line x1="{x0}" x2="{x1}" y1="{Y(v):.1f}" y2="{Y(v):.1f}" style="stroke:var(--rule)"/>')
    o.append(f'<text x="{x0 - 8}" y="{Y(v) + 4:.1f}" text-anchor="end" font-size="11" style="fill:var(--muted)">{MINUS(v)}</text>')
for l in range(0, 61, 10):
    o.append(f'<text x="{X(l):.1f}" y="{top + ph + 16}" text-anchor="middle" font-size="11" style="fill:var(--muted)">{l}°</text>')
o.append(f'<line x1="{x0}" x2="{x1}" y1="{Y(0):.1f}" y2="{Y(0):.1f}" style="stroke:var(--good);stroke-width:1.2"/>')
for sgn, dash in ((1, ''), (-1, ';stroke-dasharray:5 3')):
    pts = ' '.join(f'{X(l):.1f},{Y(sgn * 2.6 * t):.1f}' for l, t in zip(lb, tm))
    o.append(f'<polyline points="{pts}" style="fill:none;stroke:var(--bad);stroke-width:1.6{dash}"/>')
pts = ' '.join(f'{X(l):.1f},{Y(P["A"] * t):.1f}' for l, t in zip(lb, tm))
o.append(f'<polyline points="{pts}" style="fill:none;stroke:var(--accent);stroke-width:1.4;stroke-dasharray:2 2"/>')
for l, m, e in zip(lb, mean, err):
    o.append(f'<line x1="{X(l):.1f}" x2="{X(l):.1f}" y1="{Y(m - e):.1f}" y2="{Y(m + e):.1f}" style="stroke:var(--accent);stroke-width:1.6"/>')
    o.append(f'<circle cx="{X(l):.1f}" cy="{Y(m):.1f}" r="3.6" style="fill:var(--accent)"/>')
o.append(f'<text x="{X(14):.1f}" y="{Y(2.6 * tm.max()) - 8:.1f}" text-anchor="middle" font-size="10.5" style="fill:var(--bad)">Bennett pinch, +z</text>')
o.append(f'<text x="{X(14):.1f}" y="{Y(-2.6 * tm.max()) + 16:.1f}" text-anchor="middle" font-size="10.5" style="fill:var(--bad)">Bennett pinch, −z</text>')
o.append(f'<text x="{(x0 + x1) / 2:.1f}" y="{top + ph + 34}" text-anchor="middle" font-size="12" style="fill:var(--muted)">Galactic longitude |ℓ| (cells at 15–42° latitude)</text>')
o.append(f'<text x="{x0 - 52}" y="{top + ph / 2:.1f}" text-anchor="middle" font-size="12" transform="rotate(-90 {x0 - 52} {top + ph / 2:.1f})" style="fill:var(--muted)">odd–even rotation, rad/m²</text>')
# bottom strip
y2 = top + ph + 78; lo, hi = -4, 4
XS = lambda v: x0 + (min(max(v, lo), hi) - lo) / (hi - lo) * (x1 - x0)
for v in range(-4, 5):
    o.append(f'<line x1="{XS(v):.1f}" x2="{XS(v):.1f}" y1="{y2 - 14}" y2="{y2 + 14}" style="stroke:var(--rule)"/>')
    o.append(f'<text x="{XS(v):.1f}" y="{y2 + 30}" text-anchor="middle" font-size="11" style="fill:var(--muted)">{MINUS(v)}</text>')
for v in (-2.6, 2.6):
    o.append(f'<line x1="{XS(v):.1f}" x2="{XS(v):.1f}" y1="{y2 - 18}" y2="{y2 + 18}" style="stroke:var(--bad);stroke-width:2"/>')
for k, v in enumerate(P['null_values']):
    o.append(f'<circle cx="{XS(v):.1f}" cy="{y2 + (k % 3 - 1) * 6:.1f}" r="3" style="fill:var(--muted);opacity:0.75"/>')
o.append(f'<circle cx="{XS(P["A"]):.1f}" cy="{y2}" r="6" style="fill:var(--accent)"/>')
o.append(f'<text x="{(x0 + x1) / 2:.1f}" y="{y2 + 48}" text-anchor="middle" font-size="12" style="fill:var(--muted)">current along the axis, 10¹⁷ A: the Galactic centre (accent) and 15 false centres (grey); red: the Bennett current</text>')
H = y2 + 58
aria = (f'Rotation measures across the Fermi bubbles, the part odd in longitude and even in latitude, after smooth terms. It stays near zero '
        f'and shows no pinch pattern. The fitted current is {P["A"]:.2f} times ten to the 17 amperes about the Galactic centre; false centres '
        f'scatter by {P["null_sd"]:.2f}, so the Bennett current of 2.6 is neither seen nor excluded.')
svg = (f'<svg id="bubblecurrentfig" viewBox="0 0 {W} {H}" role="img" aria-label="{aria}" xmlns="http://www.w3.org/2000/svg" '
       f'font-family="var(--sans, system-ui, sans-serif)">' + ''.join(o) + '</svg>')
assert 'nan' not in svg.lower().replace('nano', '') and 'e+' not in svg
open(os.path.join(HERE, 'figure.svg'), 'w', encoding='utf-8').write(svg + '\n')
print('wrote figure.svg', len(svg), 'profile', np.round(mean, 2).tolist())
