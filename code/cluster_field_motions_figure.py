# -*- coding: utf-8 -*-
"""Workbench Entry 219: figure.  Alfven Mach number of the gas motions at 0.75 R500, M_A = sqrt(1.5 f beta(Lambda)), against the field's
reversal length Lambda, for three kinetic-pressure shares f; the allowed Lambda range from Entry 176 shaded.  Reads cluster_field_motions.json;
writes cluster_field_motions.svg.  Run from code/:  ../.venv/bin/python -I cluster_field_motions_figure.py
"""
import json, math, os
HERE = os.path.dirname(os.path.abspath(__file__)); R = json.load(open(os.path.join(HERE, 'cluster_field_motions.json')))
W, H = 700, 380; x0, x1, y0, y1 = 70, 670, 24, 320
lx0, lx1 = math.log10(5), math.log10(150); ylo, yhi = 0.0, 4.5
X = lambda lam: x0 + (math.log10(lam) - lx0) / (lx1 - lx0) * (x1 - x0)
Y = lambda v: y1 - (min(max(v, ylo), yhi) - ylo) / (yhi - ylo) * (y1 - y0)
o = []
lo = R['lambda_lower_median_source'][0]; hi = R['lambda_upper']
o.append(f'<rect x="{X(7):.1f}" y="{y0}" width="{X(lo) - X(7):.1f}" height="{y1 - y0}" style="fill:var(--accent);fill-opacity:0.05"/>')
o.append(f'<rect x="{X(lo):.1f}" y="{y0}" width="{X(hi) - X(lo):.1f}" height="{y1 - y0}" style="fill:var(--accent);fill-opacity:0.11"/>')
for v in (0, 1, 2, 3, 4):
    o.append(f'<line x1="{x0}" x2="{x1}" y1="{Y(v):.1f}" y2="{Y(v):.1f}" style="stroke:var(--rule)"/>')
    o.append(f'<text x="{x0 - 8}" y="{Y(v) + 4:.1f}" text-anchor="end" font-size="11" style="fill:var(--muted)">{v}</text>')
for lam in (5, 10, 20, 50, 100, 150):
    o.append(f'<line x1="{X(lam):.1f}" x2="{X(lam):.1f}" y1="{y0}" y2="{y1}" style="stroke:var(--rule)"/>')
    o.append(f'<text x="{X(lam):.1f}" y="{y1 + 16}" text-anchor="middle" font-size="11" style="fill:var(--muted)">{lam}</text>')
o.append(f'<text x="{(x0 + x1) / 2:.0f}" y="{H - 22}" text-anchor="middle" font-size="12" style="fill:var(--muted)">field reversal length Λ at 0.75 R500, kpc (shaded: allowed by Entry 176)</text>')
o.append(f'<text x="16" y="{(y0 + y1) / 2:.0f}" text-anchor="middle" font-size="12" style="fill:var(--muted)" transform="rotate(-90 16 {(y0 + y1) / 2:.0f})">Alfvén Mach number of the motions, M_A</text>')
for v, lab in ((1.0, 'equipartition: E_B = E_kin'), (math.sqrt(2), 'E_B = ½ E_kin, near a saturated dynamo')):
    o.append(f'<line x1="{x0}" x2="{x1}" y1="{Y(v):.1f}" y2="{Y(v):.1f}" style="stroke:var(--fg);stroke-width:1;stroke-dasharray:4 4"/>')
    o.append(f'<text x="{x0 + 6}" y="{Y(v) - 5:.1f}" font-size="10.5" style="fill:var(--fg)">{lab}</text>')
cols = dict(A2029_le='var(--bad)', Coma_centre='var(--accent)', outskirts_illustrative='var(--good)')
labs = dict(A2029_le='f = 2% (A2029 inside 0.5 R500, upper limit)', Coma_centre='f = 3.1% (Coma centre)', outskirts_illustrative='f = 10% (outskirts, illustrative)')
for i, (k, f) in enumerate(R['f'].items()):
    pts = [5 * (150 / 5) ** (j / 60) for j in range(61)]
    path = ' '.join(f'{"M" if j == 0 else "L"}{X(l):.1f},{Y(math.sqrt(1.5 * f * R["beta_per_kpc"] * l)):.1f}' for j, l in enumerate(pts))
    o.append(f'<path d="{path}" style="fill:none;stroke:{cols[k]};stroke-width:2"/>')
    o.append(f'<text x="{X(5.6):.1f}" y="{Y(4.25 - 0.32 * i):.1f}" font-size="11" style="fill:{cols[k]}">{labs[k]}</text>')
c = R['coma_centre']
o.append(f'<text x="{x1 - 4}" y="{Y(c["M_A"]) - 6:.1f}" text-anchor="end" font-size="10.5" style="fill:var(--muted)">Coma centre, both measured: M_A = {c["M_A"]:.1f}</text>')
o.append(f'<line x1="{x1 - 60}" x2="{x1}" y1="{Y(c["M_A"]):.1f}" y2="{Y(c["M_A"]):.1f}" style="stroke:var(--muted);stroke-width:2"/>')
aria = ('Alfven Mach number of cluster gas motions at 0.75 R500 against the field reversal length, for three kinetic pressure shares: '
        'with the slow motions XRISM finds, the field matches or exceeds the motions unless the reversal length is above 30 to 60 kpc.')
svg = (f'<svg id="fieldmotionsfig" viewBox="0 0 {W} {H}" role="img" aria-label="{aria}" xmlns="http://www.w3.org/2000/svg" '
       f'font-family="var(--sans, system-ui, sans-serif)">' + ''.join(o) + '</svg>')
assert 'NaN' not in svg and 'e+' not in svg
open(os.path.join(HERE, 'cluster_field_motions.svg'), 'w', encoding='utf-8').write(svg + '\n'); print('wrote', len(svg))
