# -*- coding: utf-8 -*-
"""Workbench Entry 218: figure.  For each cloud, the step across the cloud in the published RMmc before (s0) and after (s) the Galactic
gradient measured from SPICE-RACS off the cloud, with formal 1 and 2 sigma bars.  Reads results.json; writes figure.svg.
Run from the repository root:  .venv/bin/python -I entries/218-mcblos-gradient/figure.py
"""
import json, os
HERE = os.path.dirname(os.path.abspath(__file__))
R = json.load(open(os.path.join(HERE, 'results.json'), encoding='utf-8'))['clouds']
names = dict(orionA='Orion A', california='California', perseus='Perseus')
W, H = 700, 300; x0, x1 = 170, 680; lo, hi = -40.0, 40.0
X = lambda v: x0 + (min(max(v, lo), hi) - lo) / (hi - lo) * (x1 - x0)
o = []
for v in (-40, -20, 0, 20, 40):
    o.append(f'<line x1="{X(v):.1f}" x2="{X(v):.1f}" y1="20" y2="{H - 40}" style="stroke:var(--rule)"/>')
    o.append(f'<text x="{X(v):.1f}" y="{H - 24}" text-anchor="middle" font-size="11" style="fill:var(--muted)">{v:+d}</text>'.replace('+0', '0').replace('-', '−'))
o.append(f'<text x="{(x0 + x1) / 2:.0f}" y="{H - 6}" text-anchor="middle" font-size="12" style="fill:var(--muted)">step across the cloud in the published RMmc (half-jump), rad/m²</text>')
for k, c in enumerate(('orionA', 'california', 'perseus')):
    m = R[c]['model']; yb = 50 + 80 * k
    o.append(f'<text x="{x0 - 12}" y="{yb + 12}" text-anchor="end" font-size="12.5" style="fill:var(--fg)">{names[c]}</text>')
    for j, (v, e, col, lab) in enumerate(((m['s0'], m['e_s0'], 'var(--bad)', 'published, one reference'), (m['s'], m['e_s'], 'var(--accent)', 'after the Galactic gradient'))):
        y = yb + 22 * j
        o.append(f'<line x1="{X(v - 2 * e):.1f}" x2="{X(v + 2 * e):.1f}" y1="{y}" y2="{y}" style="stroke:{col};stroke-width:1;stroke-opacity:0.6"/>')
        o.append(f'<line x1="{X(v - e):.1f}" x2="{X(v + e):.1f}" y1="{y}" y2="{y}" style="stroke:{col};stroke-width:2.6"/>')
        o.append(f'<circle cx="{X(v):.1f}" cy="{y}" r="4.5" style="fill:{col}"/>')
        if k == 0:
            o.append(f'<text x="{X(22):.1f}" y="{y - 6}" font-size="10.5" style="fill:{col}">{lab}</text>')
aria = ('Steps across Orion A, California and Perseus in the published cloud rotation measures, before and after removing the Galactic gradient '
        'measured off each cloud: about half of each step goes, and what remains is within two standard deviations of zero.')
svg = (f'<svg id="mcblosgradfig" viewBox="0 0 {W} {H}" role="img" aria-label="{aria}" xmlns="http://www.w3.org/2000/svg" '
       f'font-family="var(--sans, system-ui, sans-serif)">' + ''.join(o) + '</svg>')
assert 'NaN' not in svg and 'e+' not in svg
open(os.path.join(HERE, 'figure.svg'), 'w', encoding='utf-8').write(svg + '\n'); print('wrote', len(svg))
