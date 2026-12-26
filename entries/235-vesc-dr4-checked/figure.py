"""Workbench Entry 235: figure.  Reads entries/235-vesc-dr4-checked/results.json and entries/220-vesc-dr4-recipe/results.json, and
writes entries/235-vesc-dr4-checked/figure.svg, an inline SVG for the Workbench (colours from the page's CSS variables).
Rows: Entry 220's frozen fit, this entry's frozen fit (total error), its variants and reported fits (profile-likelihood intervals).
A square marks a fit whose tail slope k ran to its grid's edge.  Vertical lines: Entry 103's halo to 2 R200 (482 km/s), to infinity
(511), and MOND at the external field of Entry 108 (519).
Run from the repository root:  python3 entries/235-vesc-dr4-checked/figure.py
"""
import json, os
HERE = os.path.dirname(os.path.abspath(__file__)); ROOT = os.path.abspath(os.path.join(HERE, '..', '..'))
R = json.load(open(os.path.join(HERE, 'results.json'), encoding='utf-8'))
E220 = json.load(open(os.path.join(ROOT, 'entries', '220-vesc-dr4-recipe', 'results.json'), encoding='utf-8'))['result']
m, c = R['result']['main'], R['result']['combined']; rep = R['reported']; var = R['result']['variants']; zp = R['result']['zero_point_variants']
W, x0, x1, y0, vlo, vhi = 700, 290, 618, 30, 440, 760
X = lambda v: x0 + (v - vlo) / (vhi - vlo) * (x1 - x0)
f = lambda r: (r['vesc'], r['lo'], r['hi'], r['edge'])
rows = [('Entry 220 (recipe, clean velocities)', E220['main']['vesc'], E220['main']['vesc'] - E220['combined']['tot'][0],
         E220['main']['vesc'] + E220['combined']['tot'][1], E220['main']['edge'], 'var(--muted)', 'unresolved'),
        ('Entry 235, frozen: all corrections', m['vesc'], m['vesc'] - c['tot'][0], m['vesc'] + c['tot'][1], m['edge'], 'var(--accent)', 'undecided'),
        ('  parallax +10 µas', *f(zp['zp_plus_0p010']), 'var(--accent)', ''), ('  parallax −10 µas', *f(zp['zp_minus_0p010']), 'var(--accent)', ''),
        ('  Sun 238 km/s', *f(var['sun_238']), 'var(--accent)', ''), ('  Sun 252 km/s', *f(var['sun_252']), 'var(--accent)', ''),
        ('  v_min = 375 km/s', *f(var['vmin_375']), 'var(--accent)', ''),
        ('reported: within 1.5 kpc', *f(rep['within_1p5kpc']), 'var(--muted)', ''),
        ('reported: k held to 2.3–3.7', *f(rep['k_2p3_3p7']), 'var(--muted)', ''),
        ('reported: no confirmation cut', *f(rep['without_confirmation']), 'var(--muted)', '')]
dy = 30; y1 = y0 + dy * len(rows) + 6; H = y1 + 40; o = []
for v in range(450, 761, 50):
    o.append(f'<line x1="{X(v):.1f}" x2="{X(v):.1f}" y1="{y0 - 6}" y2="{y1}" style="stroke:var(--rule)"/>')
    o.append(f'<text x="{X(v):.1f}" y="{y1 + 16}" text-anchor="middle" font-size="11" style="fill:var(--muted)">{v}</text>')
for v, lab, col in ((482, 'halo, 2 R₂₀₀', 'var(--bad)'), (511, '∞', 'var(--bad)'), (519, 'MOND', 'var(--good)')):
    o.append(f'<line x1="{X(v):.1f}" x2="{X(v):.1f}" y1="{y0 - 14}" y2="{y1}" style="stroke:{col};stroke-dasharray:4 3;stroke-width:1.4"/>')
    anchor, dx = ('end', -3) if v == 482 else (('middle', 0) if v == 511 else ('start', 3))
    o.append(f'<text x="{X(v) + dx:.1f}" y="{y0 - 18}" text-anchor="{anchor}" font-size="11" style="fill:{col}">{lab}</text>')
for i, (lab, v, lo, hi, edge, col, tag) in enumerate(rows):
    y = y0 + dy * (i + 0.5) + 6
    o.append(f'<text x="{x0 - 10}" y="{y + 4:.1f}" text-anchor="end" font-size="11.5" style="fill:var(--ink)">{lab}</text>')
    o.append(f'<line x1="{X(max(lo, vlo)):.1f}" x2="{X(min(hi, vhi)):.1f}" y1="{y:.1f}" y2="{y:.1f}" style="stroke:{col};stroke-width:2"/>')
    o.append(f'<rect x="{X(v) - 5:.1f}" y="{y - 5:.1f}" width="10" height="10" style="fill:{col}"/>' if edge else f'<circle cx="{X(v):.1f}" cy="{y:.1f}" r="5" style="fill:{col}"/>')
    if tag:
        o.append(f'<text x="{X(min(hi, vhi)) + 6:.1f}" y="{y + 4:.1f}" font-size="10.5" style="fill:{col}">{tag}</text>')
o.append(f'<text x="{(x0 + x1) / 2:.1f}" y="{H - 6}" text-anchor="middle" font-size="12" style="fill:var(--muted)">escape speed at the Sun (km/s); squares: tail slope at its grid edge</text>')
aria = (f'Escape speed at the Sun from Gaia DR4 with every correction fixed before the fit: {m["vesc"]} km/s, minus {c["tot"][0]:.0f} plus '
        f'{c["tot"][1]:.0f}; decision: {R["result"]["decision"]}. Entry 220 gave {E220["main"]["vesc"]} at the grid edge.')
svg = f'<svg id="vesccheckedfig" viewBox="0 0 {W} {H}" role="img" aria-label="{aria}">' + ''.join(o) + '</svg>'
open(os.path.join(HERE, 'figure.svg'), 'w', encoding='utf-8').write(svg); print('wrote figure.svg', len(svg))
