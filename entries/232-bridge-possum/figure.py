"""Workbench Entry 232: figure.  A: the Bridge coupling beyond the misaligned null (k minus null mean, rad/m^2 per 1e21 cm^-2,
+-1 null sd) at the frozen 1 deg high-pass, at the other radii and unfiltered (after the result), against the claim (-25.4).
B: robust scatter of the high-passed rotation by distance from the SMC's centre, against the control region and the synthetic
skies (after the result).
Run from the repository root:  .venv/bin/python -I entries/232-bridge-possum/figure.py
"""
import json, os
HERE = os.path.dirname(os.path.abspath(__file__))
R = json.load(open(os.path.join(HERE, 'results.json')))['results']; P = json.load(open(os.path.join(HERE, 'posthoc.json')))
Q = json.load(open(os.path.join(HERE, 'posthoc_scatter.json')))
M = lambda s: s.replace('-', '−')
W, H = 720, 330; o = []
rows = [('frozen', '1° (the rule)', R['k'] - R['null_mean'], R['null_sd'], R['t'])]
for r in ('0.5', '1.5', '2.0', '3.0'):
    d = P['radii'][r]; rows.append((r, f'{float(r):g}°*', d['excess'], d['null_sd'], d['t']))
d = P['radii']['none']; rows.append(('none', 'unfiltered*', d['excess'], d['null_sd'], d['t']))
x0, x1 = 120, 340; lo, hi = -45.0, 20.0
X = lambda v: x0 + (v - lo) / (hi - lo) * (x1 - x0)
y0 = 62; dy = 34
for i, (k, lab, ex, sd, t) in enumerate(rows):
    y = y0 + i * dy; col = 'var(--accent)'
    o.append(f'<line x1="{X(max(ex - sd, lo)):.1f}" x2="{X(min(ex + sd, hi)):.1f}" y1="{y}" y2="{y}" style="stroke:{col};stroke-width:2"/>')
    o.append(f'<circle cx="{X(ex):.1f}" cy="{y}" r="{5 if k == "frozen" else 4}" style="fill:{col}"/>')
    o.append(f'<text x="{x0 - 8}" y="{y + 4}" text-anchor="end" font-size="11" style="fill:var(--ink)">{lab}</text>')
    o.append(f'<text x="{x1 + 6}" y="{y + 4}" font-size="10" style="fill:var(--accent)">t = {M(f"{t:+.2f}")}</text>')
yb = y0 + len(rows) * dy - 12
o.append(f'<line x1="{X(0):.1f}" x2="{X(0):.1f}" y1="44" y2="{yb}" style="stroke:var(--muted);stroke-dasharray:3 3"/>')
o.append(f'<line x1="{X(R["k_claim"]):.1f}" x2="{X(R["k_claim"]):.1f}" y1="44" y2="{yb}" style="stroke:var(--bad);stroke-width:1.5"/>')
o.append(f'<text x="{X(R["k_claim"]) - 4:.1f}" y="40" text-anchor="middle" font-size="10" style="fill:var(--bad)">claim {M(f"{R["k_claim"]:.1f}")}</text>')
o.append(f'<line x1="{x0}" x2="{x1}" y1="{yb}" y2="{yb}" style="stroke:var(--muted)"/>')
for v in (-40, -20, 0, 20):
    o.append(f'<text x="{X(v):.1f}" y="{yb + 15}" text-anchor="middle" font-size="11" style="fill:var(--muted)">{M(str(v))}</text>')
o.append(f'<text x="{(x0 + x1) / 2:.1f}" y="{yb + 31}" text-anchor="middle" font-size="11" style="fill:var(--muted)">coupling beyond the null, rad/m² per 10²¹ cm⁻²</text>')
o.append('<text x="16" y="22" font-size="12.5" style="fill:var(--ink)">A · no clump-by-clump coupling at any scale</text>')
# panel B
bx0, bx1 = 450, 690; by0, by1 = 250, 60; vmax = 18.0
YB = lambda v: by0 - v / vmax * (by0 - by1)
bins = [('2.5-5', '2.5–5°'), ('8-12', '8–12°'), ('12-25', '12–25°')]
dx = (bx1 - bx0) / 3
for i, (k, lab) in enumerate(bins):
    d = Q['distance_from_SMC_deg'][k]; x = bx0 + dx * (i + 0.5)
    o.append(f'<line x1="{x:.1f}" x2="{x:.1f}" y1="{YB(d["mad"] - d["err"]):.1f}" y2="{YB(d["mad"] + d["err"]):.1f}" style="stroke:var(--accent);stroke-width:2"/>')
    o.append(f'<circle cx="{x:.1f}" cy="{YB(d["mad"]):.1f}" r="5" style="fill:var(--accent)"/>')
    o.append(f'<text x="{x:.1f}" y="{by0 + 15}" text-anchor="middle" font-size="10.5" style="fill:var(--muted)">{lab}</text>')
    o.append(f'<text x="{x + 9:.1f}" y="{YB(d["mad"]) + 4:.1f}" font-size="10" style="fill:var(--muted)">{d["n"]}</text>')
cm = Q['control']['mad']; sy = (P['scatter']['synthetic_fg4.0_box_mad'], P['scatter']['synthetic_fg7.0_box_mad'])
o.append(f'<line x1="{bx0}" x2="{bx1}" y1="{YB(cm):.1f}" y2="{YB(cm):.1f}" style="stroke:var(--ink);stroke-width:1.2;stroke-dasharray:4 3"/>')
o.append(f'<text x="{bx1}" y="{YB(cm) - 6:.1f}" text-anchor="end" font-size="10" style="fill:var(--ink)">control, away from the Clouds: {cm:.1f}</text>')
o.append(f'<rect x="{bx0}" y="{YB(sy[1]):.1f}" width="{bx1 - bx0}" height="{YB(sy[0]) - YB(sy[1]):.1f}" style="fill:var(--muted);opacity:0.18"/>')
o.append(f'<text x="{bx0 + 4}" y="{YB(sy[0]) + 12:.1f}" font-size="10" style="fill:var(--muted)">synthetic skies</text>')
o.append(f'<line x1="{bx0}" x2="{bx0}" y1="{by1}" y2="{by0}" style="stroke:var(--muted)"/><line x1="{bx0}" x2="{bx1}" y1="{by0}" y2="{by0}" style="stroke:var(--muted)"/>')
for v in (0, 5, 10, 15):
    o.append(f'<text x="{bx0 - 6}" y="{YB(v) + 4:.1f}" text-anchor="end" font-size="10.5" style="fill:var(--muted)">{v}</text>')
o.append(f'<text x="{(bx0 + bx1) / 2:.1f}" y="{by0 + 31}" text-anchor="middle" font-size="11" style="fill:var(--muted)">distance from the SMC’s centre</text>')
o.append(f'<text x="{bx0 - 30}" y="{(by0 + by1) / 2:.1f}" text-anchor="middle" font-size="11" transform="rotate(-90 {bx0 - 30} {(by0 + by1) / 2:.1f})" style="fill:var(--muted)">RM scatter, rad/m² (1.48 MAD)</text>')
o.append('<text x="392" y="22" font-size="12.5" style="fill:var(--ink)">B · extra small-scale rotation near the SMC*</text>')
o.append(f'<text x="16" y="{H - 6}" font-size="10" style="fill:var(--muted)">* after the result. The high-pass removes structure above the radius shown; the null misaligns the Bridge’s own gas pattern with the sources.</text>')
aria = M(f'Entry 232. Coupling of the Magellanic Bridge rotation to its gas column beyond the misaligned null: {R["k"] - R["null_mean"]:.1f} plus or minus {R["null_sd"]:.1f} '
         f'at the frozen 1 degree high-pass (t = {R["t"]:+.2f}), against a claim of {R["k_claim"]:.1f}; other radii and unfiltered also near zero. '
         f'Panel B: rotation scatter {Q["distance_from_SMC_deg"]["2.5-5"]["mad"]:.1f} within 5 degrees of the SMC, {Q["distance_from_SMC_deg"]["8-12"]["mad"]:.1f} at 8 to 12 degrees, against {cm:.1f} away from the Clouds.')
svg = f'<svg id="bridgepossumfig" viewBox="0 0 {W} {H}" role="img" aria-label="{aria}">' + ''.join(o) + '</svg>'
open(os.path.join(HERE, 'figure.svg'), 'w', encoding='utf-8').write(svg); print('wrote', len(svg))
