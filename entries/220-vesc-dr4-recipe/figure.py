"""Workbench Entry 220: figure.  Reads entries/220-vesc-dr4-recipe/results.json, code/vesc_dr4_result.json and code/vesc_dr4_rvvar.json
and writes entries/220-vesc-dr4-recipe/figure.svg, an inline SVG for the Workbench (colours from the page's CSS variables).

Each row is one estimate of the escape speed at the Sun with its interval: the total error (statistical, bootstrap and systematic)
for the frozen main fits, the profile-likelihood interval for variants.  A square marks a fit whose tail slope k ran to the grid's
edge (7), which the rule reads as unresolved.  Vertical lines: Entry 103's halo to 2 R200 (482 km/s), to infinity (511), and MOND at
the external field of Entry 108 (519).
Run from the repository root:  python3 entries/220-vesc-dr4-recipe/figure.py
"""
import json
import os

HERE = os.path.dirname(os.path.abspath(__file__)); ROOT = os.path.abspath(os.path.join(HERE, '..', '..'))
R = json.load(open(os.path.join(HERE, 'results.json'), encoding='utf-8'))['result']
E189 = json.load(open(os.path.join(ROOT, 'code', 'vesc_dr4_result.json'), encoding='utf-8'))['dr4']
RV = json.load(open(os.path.join(ROOT, 'code', 'vesc_dr4_rvvar.json'), encoding='utf-8'))['result']['variants']['no_rv_variables']
W = 700
x0, x1, y0 = 270, 618, 30
vlo, vhi = 440, 780
X = lambda v: x0 + (v - vlo) / (vhi - vlo) * (x1 - x0)
m, c = R['main'], R['combined']
var = lambda r: (r['vesc'], r['lo'], r['hi'], r['edge'])
rows = [('Entry 189, DR4 as frozen', E189['main']['vesc'], E189['main']['vesc'] - E189['combined']['tot'][0],
         E189['main']['vesc'] + E189['combined']['tot'][1], E189['main']['edge'], 'var(--muted)', 'unresolved'),
        ('Entry 189 without RV variables', *var(RV), 'var(--muted)', ''),
        ('Entry 220: recipe + clean velocities', m['vesc'], m['vesc'] - c['tot'][0], m['vesc'] + c['tot'][1], m['edge'], 'var(--accent)',
         R['decision'].split(' (')[0])]
for key, lab in (('zp_plus_0p010', '  parallax +10 µas'), ('zp_minus_0p010', '  parallax −10 µas')):
    r = R['zero_point_variants'][key]; rows.append((lab, *var(r), 'var(--accent)', ''))
for key, lab in (('within_1p5kpc', '  within 1.5 kpc'), ('vmin_375', '  v_min = 375 km/s'), ('sun_238', '  Sun 238 km/s'), ('sun_252', '  Sun 252 km/s'),
                 ('err_below_10', '  speed error < 10 km/s')):
    r = R['variants'].get(key)
    if r:
        rows.append((lab, *var(r), 'var(--accent)', ''))
g13 = (R.get('reported') or {}).get('grvs_below_13')
if g13:
    rows.append(('  reported: grvs_mag < 13', *var(g13), 'var(--muted)', ''))
dy = 30
y1 = y0 + dy * len(rows) + 6
H = y1 + 40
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
aria = (f'Escape speed at the Sun from Gaia DR4. As frozen in Entry 189: {E189["main"]["vesc"]} km/s at the grid edge. With DPAC parallax recipe and '
        f'cleaned velocities (Entry 220): {m["vesc"]} km/s, minus {c["tot"][0]:.0f} plus {c["tot"][1]:.0f}; decision: {R["decision"]}.')
svg = f'<svg id="vescrecipefig" viewBox="0 0 {W} {H}" role="img" aria-label="{aria}">' + ''.join(o) + '</svg>'
open(os.path.join(HERE, 'figure.svg'), 'w', encoding='utf-8').write(svg)
print('wrote entries/220-vesc-dr4-recipe/figure.svg', len(svg))
