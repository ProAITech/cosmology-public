"""Workbench Entry 233: figure.  A: the step at each spine beyond its null (A_in - mu, rad/m^2, +-1 null sd), six stacked clouds and
the two reported, against Entry 161's size (+-24.8).  B: the 95% bound on the typical step: as frozen, and (after the result) the
bound an average or an unlucky null sky would give, and the eight-cloud stack, against Entry 161's size and half of it.
Run from the repository root:  .venv/bin/python -I entries/233-cloud-currents-stack/figure.py
"""
import json, os
HERE = os.path.dirname(os.path.abspath(__file__))
R = json.load(open(os.path.join(HERE, 'results.json'))); P = json.load(open(os.path.join(HERE, 'posthoc.json')))
M = lambda s: s.replace('-', '−')
W, H = 720, 372; o = []
names = dict(orib='Orion B', cal='California', lup='Lupus', cra='Corona Australis', cha='Chamaeleon I', mus='Musca', oria='Orion A*', per='Perseus*')
keys = R['kept'] + R['reported']
x0, x1 = 150, 360; lo, hi = -50.0, 50.0
X = lambda v: x0 + (min(max(v, lo), hi) - lo) / (hi - lo) * (x1 - x0)
y0, dy = 58, 30
for i, k in enumerate(keys):
    c = R['clouds'][k]; y = y0 + i * dy + (10 if k in R['reported'] else 0); v = c['A_in'] - c['null_mu']; s = c['null_sd']
    o.append(f'<line x1="{X(v - s):.1f}" x2="{X(v + s):.1f}" y1="{y}" y2="{y}" style="stroke:var(--accent);stroke-width:2"/>')
    o.append(f'<circle cx="{X(v):.1f}" cy="{y}" r="4.5" style="fill:{"var(--accent)" if k in R["kept"] else "var(--surface)"};stroke:var(--accent);stroke-width:1.5"/>')
    o.append(f'<text x="{x0 - 8}" y="{y + 4}" text-anchor="end" font-size="11" style="fill:var(--ink)">{names[k]}</text>')
yb = y0 + len(keys) * dy + 4
for v in (-24.8, 24.8):
    o.append(f'<line x1="{X(v):.1f}" x2="{X(v):.1f}" y1="40" y2="{yb}" style="stroke:var(--bad);stroke-width:1.3;stroke-dasharray:5 3"/>')
o.append(f'<text x="{X(24.8) + 4:.1f}" y="48" font-size="10" style="fill:var(--bad)">Entry 161’s size</text>')
o.append(f'<line x1="{X(0):.1f}" x2="{X(0):.1f}" y1="40" y2="{yb}" style="stroke:var(--muted);stroke-dasharray:2 3"/>')
o.append(f'<line x1="{x0}" x2="{x1}" y1="{yb}" y2="{yb}" style="stroke:var(--muted)"/>')
for v in (-40, -20, 0, 20, 40):
    o.append(f'<text x="{X(v):.1f}" y="{yb + 15}" text-anchor="middle" font-size="11" style="fill:var(--muted)">{M(str(v))}</text>')
o.append(f'<text x="{(x0 + x1) / 2:.1f}" y="{yb + 31}" text-anchor="middle" font-size="11" style="fill:var(--muted)">step at the spine beyond its null, rad/m²</text>')
o.append('<text x="16" y="22" font-size="12.5" style="fill:var(--ink)">A · no step at any spine</text>')
# panel B: bounds
bx0, bx1 = 520, 700; blo, bhi = 0.0, 30.0
BX = lambda v: bx0 + (v - blo) / (bhi - blo) * (bx1 - bx0)
bars = [('frozen: six clouds', R['A0_95'], True), ('eight clouds*', P['eight']['A0_95'], False),
        ('null-median sky*', P['six']['A0_95_at_null_median'], False), ('84th-percentile sky*', P['six']['A0_95_at_null_84th'], False)]
for i, (lab, v, frozen) in enumerate(bars):
    y = 70 + i * 40
    o.append(f'<rect x="{bx0}" y="{y - 9}" width="{BX(v) - bx0:.1f}" height="18" style="fill:var(--accent);opacity:{1.0 if frozen else 0.45}"/>')
    o.append(f'<text x="{bx0 - 8}" y="{y + 4}" text-anchor="end" font-size="11" style="fill:var(--ink)">{lab}</text>')
    o.append(f'<text x="{BX(v) + 4:.1f}" y="{y + 4}" font-size="10.5" style="fill:var(--accent)">{v:.1f}</text>')
ybb = 70 + 4 * 40 - 14
for v, lab in ((12.4, 'rule’s line'), (24.8, 'Entry 161')):
    o.append(f'<line x1="{BX(v):.1f}" x2="{BX(v):.1f}" y1="50" y2="{ybb}" style="stroke:var(--bad);stroke-width:1.3;stroke-dasharray:5 3"/>')
    o.append(f'<text x="{BX(v):.1f}" y="46" text-anchor="middle" font-size="10" style="fill:var(--bad)">{lab}</text>')
o.append(f'<line x1="{bx0}" x2="{bx1}" y1="{ybb}" y2="{ybb}" style="stroke:var(--muted)"/>')
for v in (0, 10, 20, 30):
    o.append(f'<text x="{BX(v):.1f}" y="{ybb + 15}" text-anchor="middle" font-size="11" style="fill:var(--muted)">{v}</text>')
o.append(f'<text x="{(bx0 + bx1) / 2:.1f}" y="{ybb + 31}" text-anchor="middle" font-size="11" style="fill:var(--muted)">95% bound on the typical step, rad/m²</text>')
o.append(f'<text x="{(bx0 + bx1) / 2:.1f}" y="{ybb + 46}" text-anchor="middle" font-size="10" style="fill:var(--muted)">(×2 × 10¹⁴ A per rad/m² at 0.03 cm⁻³)</text>')
o.append('<text x="392" y="22" font-size="12.5" style="fill:var(--ink)">B · how far the bound reaches</text>')
o.append(f'<text x="16" y="{H - 6}" font-size="10" style="fill:var(--muted)">* reported or after the result. Open circles: Orion A and Perseus, tested before and not in the stack. Error bars: the sd of the same frame moved across the sky.</text>')
aria = M(f'Entry 233. Rotation-measure steps at the dust spines of six star-forming clouds, each within about one null standard deviation of zero; stack p = {R["p_S"]:.2f}. '
         f'The 95% bound on the typical step is {R["A0_95"]:.1f} rad/m2 as frozen, {P["six"]["A0_95_at_null_median"]:.1f} for a median null sky, against 24.8 for a current of Entry 161 size.')
svg = f'<svg id="cloudstackfig" viewBox="0 0 {W} {H}" role="img" aria-label="{aria}">' + ''.join(o) + '</svg>'
open(os.path.join(HERE, 'figure.svg'), 'w', encoding='utf-8').write(svg); print('wrote', len(svg))
