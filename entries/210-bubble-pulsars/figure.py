"""Workbench Entry 210: figure.  Reads results.json beside it and writes figure.svg (inline SVG, page CSS variables).
The rotation beyond each pulsar, D, after the twelve smooth terms are fitted (with the template's own fitted part added back),
against the template T_d: points (grey), means in bins of T_d (accent, +-1 sd), the fitted A (accent line) and what a Bennett
current would give (red dashed, 2.6 T_d).  Run from the repository root:  .venv/bin/python -I entries/210-bubble-pulsars/figure.py
"""
import json, os, sys
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
import bubble_pulsars as bp                              # noqa: E402
R = json.load(open(os.path.join(HERE, 'results.json'), encoding='utf-8'))
P = R['points']; l, b, T, D = (np.array(P[k]) for k in ('l', 'b', 'T', 'D'))
X = np.c_[T, bp.nuisance(l, b)]; beta = np.linalg.lstsq(X, D, rcond=None)[0]
y = D - X[:, 1:] @ beta[1:]
W, H, x0, x1, y0, y1 = 700, 300, 70, 680, 20, 250
xa, xb, ya, yb = -1.0, 5.5, -60.0, 60.0
Xp = lambda v: x0 + (min(max(v, xa), xb) - xa) / (xb - xa) * (x1 - x0)
Yp = lambda v: y1 - (min(max(v, ya), yb) - ya) / (yb - ya) * (y1 - y0)
o = []
for v in (-60, -30, 0, 30, 60):
    o.append(f'<line x1="{x0}" x2="{x1}" y1="{Yp(v):.1f}" y2="{Yp(v):.1f}" style="stroke:var(--rule)"/>')
    o.append(f'<text x="{x0 - 8}" y="{Yp(v) + 4:.1f}" text-anchor="end" font-size="11" style="fill:var(--muted)">{v:+d}</text>'.replace('+0', '0').replace('-', '−'))
for v in (0, 1, 2, 3, 4, 5):
    o.append(f'<text x="{Xp(v):.1f}" y="{y1 + 16}" text-anchor="middle" font-size="11" style="fill:var(--muted)">{v}</text>')
o.append(f'<text x="{(x0 + x1) / 2:.1f}" y="{y1 + 34}" text-anchor="middle" font-size="12" style="fill:var(--muted)">template beyond the pulsar, T_d (rad/m² per 10¹⁷ A)</text>')
o.append(f'<text x="16" y="{(y0 + y1) / 2:.1f}" text-anchor="middle" font-size="12" style="fill:var(--muted)" transform="rotate(-90 16 {(y0 + y1) / 2:.1f})">rotation beyond the pulsar (rad/m²)</text>')
for t, v in zip(T, y):
    o.append(f'<circle cx="{Xp(t):.1f}" cy="{Yp(v):.1f}" r="2.6" style="fill:var(--muted);opacity:0.55"/>')
edges = [-1, 0.5, 2, 3.5, 5.5]
for lo, hi in zip(edges[:-1], edges[1:]):
    m = (T >= lo) & (T < hi)
    if m.sum() >= 3:
        mu, se = y[m].mean(), y[m].std(ddof=1) / np.sqrt(m.sum())
        o.append(f'<line x1="{Xp(T[m].mean()):.1f}" x2="{Xp(T[m].mean()):.1f}" y1="{Yp(mu - se):.1f}" y2="{Yp(mu + se):.1f}" style="stroke:var(--accent);stroke-width:2.5"/>')
        o.append(f'<circle cx="{Xp(T[m].mean()):.1f}" cy="{Yp(mu):.1f}" r="5.5" style="fill:var(--accent)"/>')
A = R['primary']['A']
o.append(f'<line x1="{Xp(xa):.1f}" y1="{Yp(A * xa):.1f}" x2="{Xp(xb):.1f}" y2="{Yp(A * xb):.1f}" style="stroke:var(--accent);stroke-width:1.5"/>')
o.append(f'<line x1="{Xp(xa):.1f}" y1="{Yp(2.6 * xa):.1f}" x2="{Xp(xb):.1f}" y2="{Yp(2.6 * xb):.1f}" style="stroke:var(--bad);stroke-width:2;stroke-dasharray:6 4"/>')
o.append(f'<text x="{Xp(4.2):.1f}" y="{Yp(2.6 * 4.2) - 8:.1f}" font-size="11" style="fill:var(--bad)">Bennett pinch</text>')
aria = (f'Rotation beyond 149 pulsars against the axial-current template: binned means stay near zero; the fitted current is {A:+.2f} x 1e17 A '
        'with sd 1.79, so the Bennett pinch (dashed) is neither seen nor excluded.')
svg = (f'<svg id="bubblepsrfig" viewBox="0 0 {W} {H}" role="img" aria-label="{aria}" xmlns="http://www.w3.org/2000/svg" '
       f'font-family="var(--sans, system-ui, sans-serif)">' + ''.join(o) + '</svg>')
assert 'NaN' not in svg and 'nan' not in svg and 'e+' not in svg
open(os.path.join(HERE, 'figure.svg'), 'w', encoding='utf-8').write(svg + '\n')
print('wrote', len(svg))
