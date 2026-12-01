"""Entry 188: figure of the scatter of D = RM(0.9 GHz) - RM(144 MHz) in the eight redshift bins of the decision sample.

Reads results.json (the frozen run) and writes figure.svg, an inline SVG for the Workbench (colours from the page's CSS variables).
Accent: sigma = 1.4826 MAD of D per bin, +-1 bootstrap error.  Grey: the same 839 components' own 0.9 GHz rotation measure with one
SPICE-RACS foreground removed (reported only), in the same bins.  Red dashed: what D's scatter would be if D carried all of the
0.9 GHz growth of the union of Entries 171-174 (62.8 rad^2/m^4 per unit log10(1+z)), added to D's lowest bin.
Run from the repository root:  .venv/bin/python entries/188-two-band-faraday/figure.py
"""
import json
import math
import os

HERE = os.path.dirname(os.path.abspath(__file__))
R = json.load(open(os.path.join(HERE, 'results.json'), encoding='utf-8'))
A = R['decision_stat']['bins']
B = R['reported_only']['single_band_spice']['bins']
slope = R['cfg']['pred_V_slope']
W, H, x0, x1, y0, y1 = 660, 300, 60, 640, 24, 240
lo, hi, top = 0.02, 0.43, 8.0
X = lambda v: x0 + (v - lo) / (hi - lo) * (x1 - x0)
Y = lambda s: y1 - s / top * (y1 - y0)
m = lambda s: s.replace('-', '−')
o = []
for s in range(0, 9, 2):
    o.append(f'<line x1="{x0}" x2="{x1}" y1="{Y(s):.1f}" y2="{Y(s):.1f}" style="stroke:var(--rule)"/>')
    o.append(f'<text x="{x0 - 6}" y="{Y(s) + 4:.1f}" text-anchor="end" font-size="11" style="fill:var(--muted)">{s}</text>')
for z in (0.1, 0.25, 0.5, 0.75, 1.0, 1.5):
    xv = math.log10(1 + z)
    o.append(f'<line x1="{X(xv):.1f}" x2="{X(xv):.1f}" y1="{y1}" y2="{y1 + 4}" style="stroke:var(--muted)"/>')
    o.append(f'<text x="{X(xv):.1f}" y="{y1 + 17}" text-anchor="middle" font-size="11" style="fill:var(--muted)">{z:g}</text>')
# the prediction: D's lowest bin plus all of the union's growth
s0, xa = A['sigma'][0], A['x'][0]
pts = []
for k in range(41):
    xv = xa + (hi - 0.005 - xa) * k / 40
    pts.append(f'{X(xv):.1f},{Y(math.sqrt(s0 ** 2 + slope * (xv - xa))):.1f}')
o.append(f'<polyline points="{" ".join(pts)}" style="fill:none;stroke:var(--bad);stroke-width:1.6;stroke-dasharray:5 4"/>')
xe = hi - 0.005
o.append(f'<text x="{X(xe) - 4:.1f}" y="{Y(3.2):.1f}" text-anchor="end" font-size="11" style="fill:var(--bad)">if D carried all of the 0.9 GHz growth</text>')
for series, col, r, lab in ((B, 'var(--muted)', 3.5, 'single band, 0.9 GHz, same sources'), (A, 'var(--accent)', 4.5, 'D = RM(0.9 GHz) − RM(144 MHz)')):
    for xv, s, e in zip(series['x'], series['sigma'], series['err']):
        o.append(f'<line x1="{X(xv):.1f}" x2="{X(xv):.1f}" y1="{Y(s - e):.1f}" y2="{Y(s + e):.1f}" style="stroke:{col};stroke-width:1.5"/>')
        o.append(f'<circle cx="{X(xv):.1f}" cy="{Y(s):.1f}" r="{r}" style="fill:{col}"/>')
    yl = Y(max(series['sigma']) + max(series['err'])) - 8 if series is B else Y(min(series['sigma']) - max(series['err'])) + 16
    o.append(f'<text x="{X(0.03):.1f}" y="{yl:.1f}" font-size="12" style="fill:{col};font-weight:{700 if series is A else 400}">{lab}</text>')
o.append(f'<text x="{(x0 + x1) / 2:.1f}" y="{H - 8}" text-anchor="middle" font-size="12" style="fill:var(--muted)">host redshift (axis in log₁₀(1+z)); eight bins of about 105 components</text>')
o.append(f'<text x="16" y="{(y0 + y1) / 2:.1f}" transform="rotate(-90 16 {(y0 + y1) / 2:.1f})" text-anchor="middle" font-size="11" style="fill:var(--muted)">scatter, 1.4826 MAD (rad/m²)</text>')
aria = (f'In all eight redshift bins the difference between the 0.9 gigahertz and 144 megahertz rotation measures scatters by 1.5 to 1.9 rad per square metre, '
        f'flat with redshift and no more than its measurement error. Had it carried the 0.9 gigahertz growth it would rise to about 5 by redshift 1.5. '
        f'The same sources measured at 0.9 gigahertz alone scatter by about 6, set by the Galactic foreground.')
svg = f'<svg id="twobandfig" viewBox="0 0 {W} {H}" role="img" aria-label="{aria}">' + ''.join(o) + '</svg>'
open(os.path.join(HERE, 'figure.svg'), 'w', encoding='utf-8').write(svg + '\n')
print(len(svg), [round(s, 2) for s in B['sigma']])
