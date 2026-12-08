# -*- coding: utf-8 -*-
"""Workbench Entry 214: figure.  Reads results.json and posthoc.json; writes figure.svg (inline SVG, page CSS variables).
The component of the count dipole along the CMB direction in eight Quaia redshift slices (G < 20.5), with the frozen errors
(solid) and the errors scaled by the slices' perpendicular scatter (faint), against our motion at the CMB speed, a faster Sun
(best k) and the CMB speed plus a fixed added dipole (best a).
Run from the repository root:  .venv/bin/python -I entries/214-quaia-dipole-slices/figure.py
"""
import json, os
HERE = os.path.dirname(os.path.abspath(__file__))
R = json.load(open(os.path.join(HERE, 'results.json'), encoding='utf-8')); PH = json.load(open(os.path.join(HERE, 'posthoc.json'), encoding='utf-8'))
P = R['primary']; S = P['slices']; h = P['hyp']; sc = PH['perpendicular']['error_scale']
W, H, x0, x1, y0, y1 = 700, 330, 80, 680, 30, 270
lo, hi = -0.025, 0.04
X = lambda i: x0 + (i + 0.5) / len(S) * (x1 - x0)
Y = lambda v: y1 - (v - lo) / (hi - lo) * (y1 - y0)
o = []
for v in (-0.02, -0.01, 0.0, 0.01, 0.02, 0.03, 0.04):
    o.append(f'<line x1="{x0}" x2="{x1}" y1="{Y(v):.1f}" y2="{Y(v):.1f}" style="stroke:var(--rule)"/>')
    o.append(f'<text x="{x0 - 8}" y="{Y(v) + 4:.1f}" text-anchor="end" font-size="11" style="fill:var(--muted)">{v * 100:+.0f}%</text>'.replace('+0%', '0%').replace('-', '−'))
o.append(f'<text x="18" y="{(y0 + y1) / 2:.0f}" transform="rotate(-90 18 {(y0 + y1) / 2:.0f})" text-anchor="middle" font-size="12" style="fill:var(--muted)">dipole along the CMB direction</text>')
def line(vals, style, dash=''):
    pts = ' '.join(f'{X(i):.1f},{Y(v):.1f}' for i, v in enumerate(vals))
    return f'<polyline points="{pts}" style="fill:none;{style}{dash}"/>'
Dk = [s['D_kin'] for s in S]
o.append(line(Dk, 'stroke:var(--muted);stroke-width:2'))
o.append(line([h['k'] * d for d in Dk], 'stroke:var(--bad);stroke-width:1.6', ';stroke-dasharray:6 4'))
o.append(line([d + h['a'] for d in Dk], 'stroke:var(--good);stroke-width:1.6', ';stroke-dasharray:2 3'))
for i, s in enumerate(S):
    x = X(i)
    o.append(f'<line x1="{x:.1f}" x2="{x:.1f}" y1="{Y(s["d_par"] - sc * s["e_par"]):.1f}" y2="{Y(s["d_par"] + sc * s["e_par"]):.1f}" style="stroke:var(--accent);stroke-opacity:0.35;stroke-width:6"/>')
    o.append(f'<line x1="{x:.1f}" x2="{x:.1f}" y1="{Y(s["d_par"] - s["e_par"]):.1f}" y2="{Y(s["d_par"] + s["e_par"]):.1f}" style="stroke:var(--accent);stroke-width:2"/>')
    o.append(f'<circle cx="{x:.1f}" cy="{Y(s["d_par"]):.1f}" r="4.5" style="fill:var(--accent)"/>')
    o.append(f'<text x="{x:.1f}" y="{y1 + 18}" text-anchor="middle" font-size="10.5" style="fill:var(--muted)">{s["z1"]:.2f}–{s["z2"]:.2f}</text>')
o.append(f'<text x="{(x0 + x1) / 2:.0f}" y="{y1 + 38}" text-anchor="middle" font-size="12" style="fill:var(--muted)">Quaia redshift slice (eight of equal count, G &lt; 20.5)</text>')
leg = [('var(--muted)', '', 'our motion at the CMB speed'), ('var(--bad)', 'stroke-dasharray:6 4;', 'faster Sun, k = %.2f' % h['k']),
       ('var(--good)', 'stroke-dasharray:2 3;', 'CMB speed + added %.2f%%' % (100 * h['a']))]
for j, (c, d, t) in enumerate(leg):
    yy = y0 + 4 + 16 * j
    o.append(f'<line x1="{x1 - 230}" x2="{x1 - 200}" y1="{yy}" y2="{yy}" style="stroke:{c};stroke-width:2;{d}"/>')
    o.append(f'<text x="{x1 - 194}" y="{yy + 4}" font-size="11" style="fill:var(--muted)">{t}</text>')
aria = ('Count dipole along the CMB direction in eight Quaia redshift slices with errors, against our motion, a faster Sun and an added '
        'dipole. The slices scatter about twice their errors; with that scatter neither reading is preferred.')
svg = (f'<svg id="dipslicesfig" viewBox="0 0 {W} {H}" role="img" aria-label="{aria}" xmlns="http://www.w3.org/2000/svg" '
       f'font-family="var(--sans, system-ui, sans-serif)">' + ''.join(o) + '</svg>')
assert 'NaN' not in svg and 'e+' not in svg
open(os.path.join(HERE, 'figure.svg'), 'w', encoding='utf-8').write(svg + '\n'); print('wrote', len(svg))
