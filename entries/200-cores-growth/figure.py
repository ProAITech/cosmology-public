"""Workbench Entry 200: figure.  Reads results.json beside it and writes figure.svg (inline SVG, page CSS variables).

For each split of the union's sight lines: the estimated share phi of the Faraday growth carried by the named group (flat
spectrum, compact, ...), with the one-sided 95% bounds of the rule (1.645 sd) as a bar, and the group's fraction of the sources
(the share an even spread gives) as an open tick.  Dashed: 0.5 and 0.75, the rule's lines.
Run from the repository root:  python3 entries/200-cores-growth/figure.py
"""
import json, os
HERE = os.path.dirname(os.path.abspath(__file__))
R = json.load(open(os.path.join(HERE, 'results.json'), encoding='utf-8'))
rep = R['reported']
rows = [('flat spectrum, α > −0.5 (deciding)', R['primary_spectrum'], 'var(--accent)'),
        ('flat spectrum, α > −0.3', rep['spectrum_alpha_gt_m0p3'], 'var(--muted)'),
        ('flat and compact', rep['flat_and_compact'], 'var(--muted)'),
        ('compact (below the cell median)', rep['size_compact'], 'var(--muted)'),
        ('flat, Milliquas only', rep['spectrum_milliquas'], 'var(--muted)'),
        ('flat, DESI only', rep['spectrum_desi_only'], 'var(--muted)'),
        ('flat, new Quaia only', rep['spectrum_quaia_new'], 'var(--muted)')]
W, x0, x1, y0, dy = 700, 250, 670, 34, 30
lo, hi = -0.6, 1.2
X = lambda v: x0 + (min(max(v, lo), hi) - lo) / (hi - lo) * (x1 - x0)
y1 = y0 + dy * len(rows)
o = []
for v in (-0.5, 0, 0.25, 0.5, 0.75, 1.0):
    dash = ' stroke-dasharray="4 3"' if v in (0.5, 0.75) else ''
    o.append(f'<line x1="{X(v):.1f}" x2="{X(v):.1f}" y1="{y0 - 8}" y2="{y1}" style="stroke:var(--rule)"{dash}/>')
    o.append(f'<text x="{X(v):.1f}" y="{y1 + 15}" text-anchor="middle" font-size="11" style="fill:var(--muted)">{v:g}</text>'.replace('-', '−'))
o.append(f'<text x="{X(1.0):.1f}" y="{y0 - 14}" text-anchor="middle" font-size="10.5" style="fill:var(--muted)">all of it</text>')
o.append(f'<text x="{X(0.5):.1f}" y="{y0 - 14}" text-anchor="middle" font-size="10.5" style="fill:var(--muted)">half</text>')
for i, (lab, T, col) in enumerate(rows):
    y = y0 + dy * (i + 0.5)
    o.append(f'<text x="{x0 - 10}" y="{y + 4:.1f}" text-anchor="end" font-size="11.5" style="fill:{"var(--ink)" if i == 0 else "var(--muted)"}">{lab}</text>')
    o.append(f'<line x1="{X(T["phi_lo95"]):.1f}" x2="{X(T["phi_up95"]):.1f}" y1="{y:.1f}" y2="{y:.1f}" style="stroke:{col};stroke-width:2"/>')
    o.append(f'<line x1="{X(T["f"]):.1f}" x2="{X(T["f"]):.1f}" y1="{y - 7:.1f}" y2="{y + 7:.1f}" style="stroke:var(--ink);stroke-width:1.4"/>')
    o.append(f'<circle cx="{X(T["phi"]):.1f}" cy="{y:.1f}" r="{5 if i == 0 else 4.2}" style="fill:{col}"/>')
o.append(f'<text x="{(x0 + x1) / 2:.1f}" y="{y1 + 32}" text-anchor="middle" font-size="12" style="fill:var(--muted)">share of the Faraday growth carried by the group (φ); tick: the group’s share of sources</text>')
H = y1 + 42
P = R['primary_spectrum']
aria = (f'Share of the growth of Faraday rotation with redshift carried by flat-spectrum quasars: {P["phi"]:.2f}, 95% upper bound '
        f'{P["phi_up95"]:.2f}, against their share of sources {P["f"]:.2f}. Compact sources and each sample show no concentration either.')
svg = (f'<svg id="coresgrowthfig" viewBox="0 0 {W} {H}" role="img" aria-label="{aria}" xmlns="http://www.w3.org/2000/svg" '
       f'font-family="var(--sans, system-ui, sans-serif)">' + ''.join(o) + '</svg>')
assert 'NaN' not in svg and 'nan' not in svg and 'e+' not in svg
open(os.path.join(HERE, 'figure.svg'), 'w', encoding='utf-8').write(svg + '\n')
print('wrote figure.svg', len(svg))
