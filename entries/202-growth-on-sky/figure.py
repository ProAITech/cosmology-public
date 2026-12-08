"""Workbench Entry 202: figure.  Reads results.json beside it and writes figure.svg (inline SVG, page CSS variables).

Scatter (1.4826 MAD) of D = RM(SPICE-RACS) - RM(POSSUM) in the 8 redshift bins of the 266 shared sources (accent), the rms of
their combined errors (grey), and what D's scatter would do if the union's growth were a SPICE-RACS artefact (red dashed: the
first bin's variance plus 60.6 rad^2/m^4 per unit log10(1+z)).
Run from the repository root:  python3 entries/202-growth-on-sky/figure.py
"""
import json, math, os
HERE = os.path.dirname(os.path.abspath(__file__))
R = json.load(open(os.path.join(HERE, 'results.json'), encoding='utf-8'))
B = R['D_by_zbin']
W, H, x0, x1, y0, y1 = 700, 330, 70, 670, 20, 280
lx = lambda z: math.log10(1 + z)
xa, xb = lx(0.35), lx(3.0)
X = lambda z: x0 + (lx(z) - xa) / (xb - xa) * (x1 - x0)
ya, yb = 0.0, 8.0
Y = lambda s: y1 - (s - ya) / (yb - ya) * (y1 - y0)
o = []
for s in range(0, 9, 2):
    o.append(f'<line x1="{x0}" x2="{x1}" y1="{Y(s):.1f}" y2="{Y(s):.1f}" style="stroke:var(--rule)"/>')
    o.append(f'<text x="{x0 - 8}" y="{Y(s) + 4:.1f}" text-anchor="end" font-size="11" style="fill:var(--muted)">{s}</text>')
for z in (0.5, 1, 1.5, 2, 3):
    o.append(f'<text x="{X(z):.1f}" y="{y1 + 16}" text-anchor="middle" font-size="11" style="fill:var(--muted)">{z:g}</text>')
o.append(f'<text x="{(x0 + x1) / 2:.1f}" y="{y1 + 34}" text-anchor="middle" font-size="12" style="fill:var(--muted)">quasar redshift</text>')
o.append(f'<text x="16" y="{(y0 + y1) / 2:.1f}" text-anchor="middle" font-size="12" style="fill:var(--muted)" transform="rotate(-90 16 {(y0 + y1) / 2:.1f})">scatter of D (rad/m²)</text>')
# artefact prediction
v0 = B[0]['sigma_mad'] ** 2
pts = []
for k in range(41):
    z = 0.4 + k * (2.7 - 0.4) / 40
    pts.append(f'{X(z):.1f},{Y(math.sqrt(v0 + 60.6 * (lx(z) - lx(B[0]["z"])))):.1f}')
o.append(f'<polyline points="{" ".join(pts)}" style="fill:none;stroke:var(--bad);stroke-width:2;stroke-dasharray:6 4"/>')
o.append(f'<text x="{X(2.0):.1f}" y="{Y(math.sqrt(v0 + 60.6 * (lx(2.0) - lx(B[0]["z"])))) - 10:.1f}" text-anchor="middle" font-size="11" style="fill:var(--bad)">if the growth were a SPICE-RACS artefact</text>')
# errors
o.append('<polyline points="' + ' '.join(f'{X(b["z"]):.1f},{Y(b["e_rms"]):.1f}' for b in B) + '" style="fill:none;stroke:var(--muted);stroke-width:1.5"/>')
o.append(f'<text x="{X(B[-1]["z"]) + 6:.1f}" y="{Y(B[-1]["e_rms"]) + 4:.1f}" font-size="11" style="fill:var(--muted)">errors</text>')
# measured
o.append('<polyline points="' + ' '.join(f'{X(b["z"]):.1f},{Y(b["sigma_mad"]):.1f}' for b in B) + '" style="fill:none;stroke:var(--accent);stroke-width:1.5"/>')
for b in B:
    o.append(f'<circle cx="{X(b["z"]):.1f}" cy="{Y(b["sigma_mad"]):.1f}" r="4.5" style="fill:var(--accent)"/>')
o.append(f'<text x="{X(B[-1]["z"]) + 6:.1f}" y="{Y(B[-1]["sigma_mad"]) + 4:.1f}" font-size="11" style="fill:var(--accent)">measured</text>')
P = R['primary']
aria = (f'Scatter of the difference between SPICE-RACS and POSSUM rotation measures of 266 shared quasars against redshift: flat or '
        f'falling (variance slope {P["s_V"]:.0f} against a null of {P["null_mean"]:.0f} plus or minus {P["null_sd"]:.0f}), far below the rise a '
        f'SPICE-RACS artefact would give.')
svg = (f'<svg id="growthskyfig" viewBox="0 0 {W} {H}" role="img" aria-label="{aria}" xmlns="http://www.w3.org/2000/svg" '
       f'font-family="var(--sans, system-ui, sans-serif)">' + ''.join(o) + '</svg>')
assert 'NaN' not in svg and 'nan' not in svg and 'e+' not in svg
open(os.path.join(HERE, 'figure.svg'), 'w', encoding='utf-8').write(svg + '\n')
print('wrote figure.svg', len(svg))
