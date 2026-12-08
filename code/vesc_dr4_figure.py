"""Workbench Entry 189, Gaia DR4 escape speed: figure.  Reads code/vesc_dr4_result.json (the frozen runs of 3 December 2026 and
the post hoc checks) and writes code/vesc_dr4_figure.svg, an inline SVG for the Workbench (colours from the page's CSS variables).

Each row is one estimate of the escape speed at the Sun, with its interval: the total error for the frozen DR3 rerun and DR4
(statistical, bootstrap and systematic), the profile-likelihood interval for the post hoc fits.  A filled marker at the right edge
means the fit's tail slope k ran to the grid's edge (7), which the rule reads as unresolved.  Vertical lines: Entry 103's halo to
2 R200 (482 km/s), its escape to infinity (511) and MOND at the external field of Entry 108 (519).
Run from the repository root:  python3 code/vesc_dr4_figure.py
"""
import json
import os

HERE = os.path.dirname(os.path.abspath(__file__))
R = json.load(open(os.path.join(HERE, 'vesc_dr4_result.json'), encoding='utf-8'))
P = R['posthoc']['fits']
W, H = 700, 330
x0, x1, y0 = 250, 618, 30
vlo, vhi = 440, 780
X = lambda v: x0 + (v - vlo) / (vhi - vlo) * (x1 - x0)
rows = [
    ('Entry 151 (DR3, method not kept)', 515, 497, 537, False, 'var(--muted)', ''),
    ('DR3 rerun, frozen method', R['dr3']['main']['vesc'], R['dr3']['main']['vesc'] - R['dr3']['combined']['tot'][0],
     R['dr3']['main']['vesc'] + R['dr3']['combined']['tot'][1], False, 'var(--accent)', 'undecided'),
    ('DR4, frozen rule', R['dr4']['main']['vesc'], R['dr4']['main']['vesc'] - R['dr4']['combined']['tot'][0],
     R['dr4']['main']['vesc'] + R['dr4']['combined']['tot'][1], True, 'var(--accent)', 'unresolved'),
    ('post hoc: DR3, parallax +20 µas', P['dr3_plx_plus_0p020']['main']['vesc'], P['dr3_plx_plus_0p020']['main']['lo'],
     P['dr3_plx_plus_0p020']['main']['hi'], False, 'var(--muted)', ''),
    ('post hoc: DR4, parallax +46 µas', P['dr4_plx_plus_0p046']['main']['vesc'], P['dr4_plx_plus_0p046']['main']['lo'],
     P['dr4_plx_plus_0p046']['main']['hi'], True, 'var(--muted)', ''),
    ('  …only stars with a DR3 velocity', P['dr4_plx_plus_0p046_dr3rv_only']['main']['vesc'], P['dr4_plx_plus_0p046_dr3rv_only']['main']['lo'],
     P['dr4_plx_plus_0p046_dr3rv_only']['main']['hi'], False, 'var(--muted)', ''),
    ('  …and within 1.5 kpc', P['dr4_plx_plus_0p046_dr3rv_only']['within_1p5kpc']['vesc'], P['dr4_plx_plus_0p046_dr3rv_only']['within_1p5kpc']['lo'],
     P['dr4_plx_plus_0p046_dr3rv_only']['within_1p5kpc']['hi'], False, 'var(--muted)', ''),
]
dy = 36
y1 = y0 + dy * len(rows) + 6
o = []
for v in range(450, 781, 50):
    o.append(f'<line x1="{X(v):.1f}" x2="{X(v):.1f}" y1="{y0 - 6}" y2="{y1}" style="stroke:var(--rule)"/>')
    o.append(f'<text x="{X(v):.1f}" y="{y1 + 16}" text-anchor="middle" font-size="11" style="fill:var(--muted)">{v}</text>')
for v, lab, col in ((482, 'halo, 2 R₂₀₀', 'var(--bad)'), (511, '∞', 'var(--bad)'), (519, 'MOND', 'var(--good)')):
    o.append(f'<line x1="{X(v):.1f}" x2="{X(v):.1f}" y1="{y0 - 14}" y2="{y1}" style="stroke:{col};stroke-dasharray:4 3;stroke-width:1.4"/>')
    anchor = 'end' if v == 482 else ('middle' if v == 511 else 'start')
    dx = -3 if v == 482 else (0 if v == 511 else 3)
    o.append(f'<text x="{X(v) + dx:.1f}" y="{y0 - 18}" text-anchor="{anchor}" font-size="11" style="fill:{col}">{lab}</text>')
for i, (lab, v, lo, hi, edge, col, tag) in enumerate(rows):
    y = y0 + dy * (i + 0.5) + 6
    o.append(f'<text x="{x0 - 10}" y="{y + 4:.1f}" text-anchor="end" font-size="11.5" style="fill:var(--ink)">{lab}</text>')
    o.append(f'<line x1="{X(max(lo, vlo)):.1f}" x2="{X(min(hi, vhi)):.1f}" y1="{y:.1f}" y2="{y:.1f}" style="stroke:{col};stroke-width:2"/>')
    if edge:
        o.append(f'<rect x="{X(v) - 5:.1f}" y="{y - 5:.1f}" width="10" height="10" style="fill:{col}"/>')
    else:
        o.append(f'<circle cx="{X(v):.1f}" cy="{y:.1f}" r="5" style="fill:{col}"/>')
    if tag:
        o.append(f'<text x="{X(min(hi, vhi)) + 6:.1f}" y="{y + 4:.1f}" font-size="10.5" style="fill:{col}">{tag}</text>')
o.append(f'<text x="{(x0 + x1) / 2:.1f}" y="{H - 6}" text-anchor="middle" font-size="12" style="fill:var(--muted)">escape speed at the Sun (km/s); squares: tail slope at the grid edge</text>')
d3, d4 = R['dr3'], R['dr4']
aria = (f'Escape speed at the Sun: the DR3 rerun with the frozen method gives {d3["main"]["vesc"]} km/s, minus {d3["combined"]["tot"][0]:.0f} plus {d3["combined"]["tot"][1]:.0f}, '
        f'undecided between the halo at 482 and MOND at 519. DR4 gives {d4["main"]["vesc"]} with its tail slope at the edge of the grid, unresolved. '
        f'Post hoc, correcting the parallax zero point and keeping stars that also have a DR3 velocity brings DR4 down to about 600, and to about 510 within 1.5 kiloparsecs.')
svg = f'<svg id="vescdr4fig" viewBox="0 0 {W} {H}" role="img" aria-label="{aria}">' + ''.join(o) + '</svg>'
open(os.path.join(HERE, 'vesc_dr4_figure.svg'), 'w', encoding='utf-8').write(svg)
print('wrote code/vesc_dr4_figure.svg', len(svg))
