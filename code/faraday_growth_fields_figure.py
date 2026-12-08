"""faraday_growth_fields_figure.py - Workbench Entry 201, Fig. 237.  Reads faraday_growth_fields.json, writes
faraday_growth_fields.svg (inline SVG, page CSS variables).  Two log-scale panels: the primordial field (rms, nG) the 0.9 GHz
growth would need, with LOFAR's own and the published limits; and the filament field at z = 0 (nG), with LOFAR's and the
stacked-synchrotron range (Vernstrom et al. 2021).
Run from code/:  python3 faraday_growth_fields_figure.py
"""
import json, math, os
HERE = os.path.dirname(os.path.abspath(__file__))
R = json.load(open(os.path.join(HERE, 'faraday_growth_fields.json'), encoding='utf-8'))
W, x0, x1 = 700, 230, 670
o = []


def axis(lo, hi, y_top, y_bot, ticks, unit):
    X = lambda v: x0 + (math.log10(v) - math.log10(lo)) / (math.log10(hi) - math.log10(lo)) * (x1 - x0)
    for v in ticks:
        o.append(f'<line x1="{X(v):.1f}" x2="{X(v):.1f}" y1="{y_top}" y2="{y_bot}" style="stroke:var(--rule)"/>')
        o.append(f'<text x="{X(v):.1f}" y="{y_bot + 14}" text-anchor="middle" font-size="11" style="fill:var(--muted)">{v:g}</text>')
    o.append(f'<text x="{(x0 + x1) / 2:.1f}" y="{y_bot + 30}" text-anchor="middle" font-size="12" style="fill:var(--muted)">{unit}</text>')
    return X


def bar(X, y, lo, hi, lo68, hi68, col, lab, strong=False):
    o.append(f'<text x="{x0 - 10}" y="{y + 4:.1f}" text-anchor="end" font-size="11.5" style="fill:{"var(--ink)" if strong else "var(--muted)"}">{lab}</text>')
    if lo68 is not None:
        o.append(f'<line x1="{X(lo68):.1f}" x2="{X(hi68):.1f}" y1="{y:.1f}" y2="{y:.1f}" style="stroke:{col};stroke-width:1.5"/>')
    o.append(f'<rect x="{X(lo):.1f}" y="{y - 5:.1f}" width="{max(2.0, X(hi) - X(lo)):.1f}" height="10" rx="2" style="fill:{col}"/>')


def limit(X, y, v, lab, col='var(--bad)'):
    o.append(f'<line x1="{X(v):.1f}" x2="{X(v):.1f}" y1="{y - 7:.1f}" y2="{y + 7:.1f}" style="stroke:{col};stroke-width:2"/>')
    o.append(f'<text x="{X(v) + 5:.1f}" y="{y + 4:.1f}" font-size="10.5" style="fill:{col}">{lab}</text>')


# panel 1: primordial, rms nG
o.append('<text x="12" y="20" font-size="12.5" font-weight="600" style="fill:var(--ink)">If primordial: field rms (nG)</text>')
X = axis(0.03, 3.0, 30, 210, [0.03, 0.1, 0.3, 1, 3], 'nG, rms')
p = R['primordial_rms_nG']
bar(X, 45, p['central'][0], p['central'][1], p['range68'][0], p['range68'][1], 'var(--accent)', 'needed for the 0.9 GHz growth', True)
bar(X, 70, 0.04 * 1.25, 0.11 * 1.5, None, None, 'var(--muted)', 'LOFAR’s own (Carretti 2023)')
L = R['limits_nG']
rows = [('21-cm dawn halved', L['cosmic_dawn_half']), ('21-cm dawn erased', L['cosmic_dawn_erased']), ('reionization τ, n = +2', L['tau_nBp2']),
        ('reionization τ, n = −2', L['tau_nBm2']), ('Lyman-α forest', L['lyman_alpha']), ('Planck heating', L['planck_heating']),
        ('NVSS rotation (Jeans scale)', L['nvss_jeans'])]
for i, (lab, v) in enumerate(rows):
    y = 95 + 17 * i
    o.append(f'<text x="{x0 - 10}" y="{y + 4:.1f}" text-anchor="end" font-size="11" style="fill:var(--muted)">{lab}</text>')
    o.append(f'<line x1="{X(v):.1f}" x2="{X(3.0):.1f}" y1="{y:.1f}" y2="{y:.1f}" style="stroke:var(--bad);stroke-width:1.2;stroke-dasharray:3 3"/>')
    o.append(f'<circle cx="{X(v):.1f}" cy="{y:.1f}" r="3" style="fill:var(--bad)"/>')
# panel 2: filaments, nG at z = 0
y0 = 265
o.append(f'<text x="12" y="{y0 - 8}" font-size="12.5" font-weight="600" style="fill:var(--ink)">If filaments: field at z = 0 (nG)</text>')
X2 = axis(3, 300, y0, y0 + 80, [3, 10, 30, 100, 300], 'nG at z = 0')
f = R['filament_Bf0_nG']
bar(X2, y0 + 15, f['central'][0], f['central'][1], f['range68'][0], f['range68'][1], 'var(--accent)', 'needed for the 0.9 GHz growth', True)
bar(X2, y0 + 40, 11, 15, 7, 19, 'var(--muted)', 'LOFAR’s own (Carretti 2025)')
bar(X2, y0 + 65, 30, 60, None, None, 'var(--good)', 'stacked synchrotron (Vernstrom 2021)')
H = y0 + 120
aria = (f'If the growth of Faraday rotation at 0.9 GHz is primordial, it needs a field of {p["central"][0]:.2f} to {p["central"][1]:.2f} nG rms, '
        f'at or above the reionization and Lyman-alpha limits; if it is in filaments, {f["central"][0]:.0f} to {f["central"][1]:.0f} nG at z = 0, '
        f'inside the 30 to 60 nG from stacked synchrotron and 3.5 times what LOFAR finds.')
svg = (f'<svg id="growthfieldsfig" viewBox="0 0 {W} {H}" role="img" aria-label="{aria}" xmlns="http://www.w3.org/2000/svg" '
       f'font-family="var(--sans, system-ui, sans-serif)">' + ''.join(o) + '</svg>')
assert 'NaN' not in svg and 'nan' not in svg and 'e+' not in svg
open(os.path.join(HERE, 'faraday_growth_fields.svg'), 'w', encoding='utf-8').write(svg + '\n')
print('wrote faraday_growth_fields.svg', len(svg))
