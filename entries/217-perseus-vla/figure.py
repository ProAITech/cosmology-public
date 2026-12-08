# -*- coding: utf-8 -*-
"""Workbench Entry 217: figure.  The VLA rotation measures across Perseus's spine, after removing Model Z's offset and along-spine
gradient (c0 + c1 t) but keeping its across-spine gradient: medians in 0.25 deg bins of d, with the fitted gradient c2 d and the
profile a 5e15 A current (Entry 161's size, A = 24.8 rad/m^2 at 0.03 cm^-3) would add.
Reads results.json and data/perseus-vla/table2.tsv; writes figure.svg (inline SVG, page CSS variables).
Run from the repository root:  .venv/bin/python -I entries/217-perseus-vla/figure.py
"""
import json, math, os, sys
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
import perseus_vla as V                                                    # noqa: E402
import positions as PO                                                     # noqa: E402

R = json.load(open(os.path.join(HERE, 'results.json'), encoding='utf-8'))
G = V.geometry(); T, info = V.fetch(); l, b = PO.gal(T['ra'], T['dec'])
t, d = V.spine_d(G, *V.tn(G, l, b)); m = V.clip(T['rm'], V.window(G, t, d))
c0, c1, c2 = R['primary']['Z']['c']; s = R['primary']['Z']['s']
r = T['rm'] - c0 - c1 * t
edges = np.arange(-2.0, 2.0001, 0.25); pts = []
for a, c in zip(edges[:-1], edges[1:]):
    k = m & (d > a) & (d <= c)
    if k.sum() >= 3:
        sig = math.sqrt(s ** 2 + float(np.median(T['e'][k])) ** 2)
        pts.append(((a + c) / 2, float(np.median(r[k])), 1.2533 * sig / math.sqrt(k.sum()), int(k.sum())))
W, H = 700, 400; x0, x1, y0, y1 = 70, 680, 30, 340
lo, hi = -45.0, 45.0
X = lambda v: x0 + (v + 2.0) / 4.0 * (x1 - x0)
Y = lambda v: y1 - (min(max(v, lo), hi) - lo) / (hi - lo) * (y1 - y0)
o = []
for v in (-40, -20, 0, 20, 40):
    o.append(f'<line x1="{x0}" x2="{x1}" y1="{Y(v):.1f}" y2="{Y(v):.1f}" style="stroke:var(--rule)"/>')
    o.append(f'<text x="{x0 - 8}" y="{Y(v) + 4:.1f}" text-anchor="end" font-size="11" style="fill:var(--muted)">{v:+d}</text>'.replace('+0', '0').replace('-', '−'))
for v in (-2, -1, 0, 1, 2):
    o.append(f'<line x1="{X(v):.1f}" x2="{X(v):.1f}" y1="{y0}" y2="{y1}" style="stroke:var(--rule)"/>')
    o.append(f'<text x="{X(v):.1f}" y="{y1 + 16}" text-anchor="middle" font-size="11" style="fill:var(--muted)">{v:+d}°</text>'.replace('+0', '0').replace('-', '−'))
o.append(f'<text x="{(x0 + x1) / 2:.0f}" y="{H - 8}" text-anchor="middle" font-size="12" style="fill:var(--muted)">distance from the spine, d (positive toward higher latitude; 1° = 5.2 pc)</text>')
o.append(f'<text x="16" y="{(y0 + y1) / 2:.0f}" text-anchor="middle" font-size="12" style="fill:var(--muted)" transform="rotate(-90 16 {(y0 + y1) / 2:.0f})">RM − offset − along-spine gradient, rad/m²</text>')
# current profile: c2 d + 24.8 sgn(d)
A = 24.8
for sgn in (-1, 1):
    xs = np.linspace(0.02 * sgn, 2.0 * sgn, 30)
    path = ' '.join(f'{"M" if i == 0 else "L"}{X(v):.1f},{Y(c2 * v + A * sgn):.1f}' for i, v in enumerate(xs))
    o.append(f'<path d="{path}" style="fill:none;stroke:var(--bad);stroke-width:1.6;stroke-dasharray:6 4"/>')
o.append(f'<path d="M{X(-2):.1f},{Y(-2 * c2):.1f} L{X(2):.1f},{Y(2 * c2):.1f}" style="fill:none;stroke:var(--muted);stroke-width:1.4"/>')
for xc, med, err, n in pts:
    o.append(f'<line x1="{X(xc):.1f}" x2="{X(xc):.1f}" y1="{Y(med - err):.1f}" y2="{Y(med + err):.1f}" style="stroke:var(--accent);stroke-width:1.6"/>')
    o.append(f'<circle cx="{X(xc):.1f}" cy="{Y(med):.1f}" r="4.5" style="fill:var(--accent)"/>')
o.append(f'<text x="{X(0.15):.1f}" y="{Y(42):.1f}" font-size="11" style="fill:var(--bad)">a 5 × 10¹⁵ A current along the spine (Entry 161’s size)</text>')
o.append(f'<text x="{X(-1.95):.1f}" y="{Y(-30):.1f}" font-size="11" style="fill:var(--muted)">fitted gradient across the cloud, {c2:+.1f} rad/m² per degree</text>'.replace('+', '+').replace('-', '−', 0))
aria = ('VLA rotation measures across the Perseus cloud spine in 0.25 degree bins, following a smooth gradient with no step at the spine, '
        'against the step a five times ten to the fifteen ampere current would add.')
svg = (f'<svg id="perseusvlafig" viewBox="0 0 {W} {H}" role="img" aria-label="{aria}" xmlns="http://www.w3.org/2000/svg" '
       f'font-family="var(--sans, system-ui, sans-serif)">' + ''.join(o) + '</svg>')
assert 'NaN' not in svg and 'e+' not in svg
open(os.path.join(HERE, 'figure.svg'), 'w', encoding='utf-8').write(svg + '\n'); print('wrote', len(svg), 'bins', [(round(p[0], 3), round(p[1], 1), round(p[2], 1), p[3]) for p in pts])
