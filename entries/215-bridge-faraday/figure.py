# -*- coding: utf-8 -*-
"""Workbench Entry 215: figure.  Reads results.json; writes figure.svg (inline SVG, page CSS variables).
Excess RM variance E (rad^2/m^4) in cluster-pair bridges with its rotation spread, for the primary test and each reported variant,
against the A3667-A3651 bridge (Stuardi et al. 2026, 48 rad^2/m^4) and the supercluster filaments of Pignataro et al. (2025,
2.5 rad^2/m^4), and the rule's line at half the A3667-A3651 excess.
Run from the repository root:  .venv/bin/python -I entries/215-bridge-faraday/figure.py
"""
import json, os
HERE = os.path.dirname(os.path.abspath(__file__))
R = json.load(open(os.path.join(HERE, 'results.json'), encoding='utf-8'))
rows = [('Physical pairs (decides)', R['primary'], 'var(--accent)')]
lab = {'projected': 'Projected pairs (control)', 'z_lt_0.1': 'Physical, z < 0.1', 'massive': 'Physical, both M500 ≥ 10¹⁴ M☉',
       'width_0.5': 'Physical, half-width 0.5 Mpc', 'spec_both': 'Physical, both spectroscopic', 'foreground_1deg': 'Physical, 1° foreground'}
for k, v in lab.items():
    rows.append((v, R['reported'][k], 'var(--muted)'))
W, H = 700, 60 + 34 * len(rows)
x0, x1 = 250, 680
lo, hi = -40.0, 80.0
X = lambda v: x0 + (min(max(v, lo), hi) - lo) / (hi - lo) * (x1 - x0)
o = []
for v in (-40, -20, 0, 20, 40, 60, 80):
    o.append(f'<line x1="{X(v):.1f}" x2="{X(v):.1f}" y1="24" y2="{H - 34}" style="stroke:var(--rule)"/>')
    o.append(f'<text x="{X(v):.1f}" y="{H - 18}" text-anchor="middle" font-size="11" style="fill:var(--muted)">{v:+d}'.replace('+0', '0').replace('-', '−') + '</text>')
o.append(f'<text x="{(x0 + x1) / 2:.0f}" y="{H - 2}" text-anchor="middle" font-size="12" style="fill:var(--muted)">excess RM variance in the bridges, rad²/m⁴</text>')
for v, c, t, dy in ((48, 'var(--bad)', 'A3667–A3651', 14), (24, 'var(--bad)', 'half of it', 14), (2.5, 'var(--good)', 'superclusters', 14)):
    o.append(f'<line x1="{X(v):.1f}" x2="{X(v):.1f}" y1="24" y2="{H - 34}" style="stroke:{c};stroke-width:1.4;stroke-dasharray:5 4"/>')
    o.append(f'<text x="{X(v) + 3:.1f}" y="{dy}" font-size="10.5" style="fill:{c}">{t}</text>')
for k, (name, r, col) in enumerate(rows):
    y = 40 + 34 * k
    o.append(f'<text x="{x0 - 10}" y="{y + 4}" text-anchor="end" font-size="11.5" style="fill:{col}">{name}</text>')
    o.append(f'<line x1="{X(r["E"] - r["null_sd"]):.1f}" x2="{X(r["E"] + r["null_sd"]):.1f}" y1="{y}" y2="{y}" style="stroke:{col};stroke-width:2.5"/>')
    o.append(f'<line x1="{X(r["E"] - 2 * r["null_sd"]):.1f}" x2="{X(r["E"] + 2 * r["null_sd"]):.1f}" y1="{y}" y2="{y}" style="stroke:{col};stroke-width:1;stroke-opacity:0.6"/>')
    o.append(f'<circle cx="{X(r["E"]):.1f}" cy="{y}" r="5" style="fill:{col}"/>')
    o.append(f'<text x="{x1}" y="{y - 7}" text-anchor="end" font-size="10" style="fill:var(--muted)">n = {r["n"]:,}, t = {r["t"]:+.2f}</text>'.replace('-', '−').replace('t = +', 't = +'))
aria = ('Excess Faraday rotation variance in the bridges between eRASS1 cluster pairs, with one and two standard deviation ranges, for the '
        'primary test and six variants, against the A3667-A3651 bridge, half of it, and supercluster filaments.')
svg = (f'<svg id="clusterbridgesfig" viewBox="0 0 {W} {H}" role="img" aria-label="{aria}" xmlns="http://www.w3.org/2000/svg" '
       f'font-family="var(--sans, system-ui, sans-serif)">' + ''.join(o) + '</svg>')
assert 'NaN' not in svg and 'e+' not in svg
open(os.path.join(HERE, 'figure.svg'), 'w', encoding='utf-8').write(svg + '\n'); print('wrote', len(svg))
