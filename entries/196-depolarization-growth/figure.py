"""Workbench Entry 196: figure.  Reads results.json and posthoc.json beside it and writes figure.svg, an inline SVG for the
Workbench (colours from the page's CSS variables).

Top: epsilon, the share of the Faraday growth concentrated in the more depolarized half (0: spread evenly; 1: all of it in
that half), with +-1 sigma bars and the 95% upper tick.  The frozen test, the reported rows, and post hoc rows (open circles).
Bottom: median ln DP = ln[fracpol(0.9 GHz) / m(1.4 GHz)] in eight redshift bins, all NVSS-matched sight lines and the
compact ones (one row, deconvolved major axis below 10"), and compact with S/N >= 15 in both bands.
Run from the repository root:  python3 entries/196-depolarization-growth/figure.py
"""
import json
import os

HERE = os.path.dirname(os.path.abspath(__file__))
R = json.load(open(os.path.join(HERE, 'results.json'), encoding='utf-8'))
P = json.load(open(os.path.join(HERE, 'posthoc.json'), encoding='utf-8'))
G = R['config']['G']
MINUS = lambda s: str(s).replace('-', '−')


def row(lab, T, col, kind):
    sd = T['null_sd'] / (2 * G)
    return (lab, T['eps'], sd, col, kind)


rows = [row('union, σ_add (frozen)', R['primary_sigma_add'], 'var(--accent)', 'big')]
rows.append(row('  NVSS subset, 1.4/0.9 GHz ratio', R['reported_dp'], 'var(--accent)', 'rep'))
rows.append(row('  NVSS subset, σ_add', R['reported_sigma_add_on_nvss_subset'], 'var(--accent)', 'rep'))
rows.append(row('  Milliquas quasars', R['reported_sample_milliquas'], 'var(--accent)', 'rep'))
rows.append(row('  DESI-only quasars', R['reported_sample_desi_only'], 'var(--accent)', 'rep'))
rows.append(row('  new Quaia quasars', R['reported_sample_quaia_new'], 'var(--accent)', 'rep'))
H2 = P['sigma_add_test_by_half']
for key, lab in (('I_sum_high', '  brighter half (I ≥ 0.17 Jy), post hoc'), ('I_sum_low', '  fainter half, post hoc'),
                 ('snr_polint_high', '  higher polarized S/N half, post hoc'), ('snr_polint_low', '  lower polarized S/N half, post hoc')):
    T = dict(H2[key]); T['null_sd'] = T['null_sd']
    rows.append((lab, T['eps'], T['null_sd'] / (2 * G), 'var(--muted)', 'post'))
W, x0, x1, y0, dy = 700, 280, 670, 40, 23
lo, hi = -2.5, 2.5
X = lambda v: x0 + (min(max(v, lo), hi) - lo) / (hi - lo) * (x1 - x0)
y1 = y0 + dy * len(rows)
o = [f'<rect x="{X(0.5):.1f}" y="{y0 - 8}" width="{X(hi) - X(0.5):.1f}" height="{y1 - y0 + 8}" style="fill:var(--bad);opacity:0.08"/>']
for v in (-2, -1, 0, 1, 2):
    o.append(f'<line x1="{X(v):.1f}" x2="{X(v):.1f}" y1="{y0 - 8}" y2="{y1}" style="stroke:var(--rule)"/>')
    o.append(f'<text x="{X(v):.1f}" y="{y1 + 15}" text-anchor="middle" font-size="11" style="fill:var(--muted)">{MINUS(v)}</text>')
o.append(f'<line x1="{X(0):.1f}" x2="{X(0):.1f}" y1="{y0 - 8}" y2="{y1}" style="stroke:var(--good);stroke-width:1.2"/>')
o.append(f'<text x="{X(0):.1f}" y="{y0 - 14}" text-anchor="middle" font-size="10.5" style="fill:var(--good)">spread evenly</text>')
o.append(f'<text x="{X(1):.1f}" y="{y0 - 14}" text-anchor="middle" font-size="10.5" style="fill:var(--bad)">all in the depolarized half</text>')
for i, (lab, m, s, col, kind) in enumerate(rows):
    y = y0 + dy * (i + 0.5)
    o.append(f'<text x="{x0 - 10}" y="{y + 4:.1f}" text-anchor="end" font-size="11.5" style="fill:{"var(--ink)" if kind == "big" else "var(--muted)"}">{lab.strip()}</text>')
    o.append(f'<line x1="{X(m - s):.1f}" x2="{X(m + s):.1f}" y1="{y:.1f}" y2="{y:.1f}" style="stroke:{col};stroke-width:2"/>')
    if kind == 'post':
        o.append(f'<circle cx="{X(m):.1f}" cy="{y:.1f}" r="3.8" style="fill:var(--surface);stroke:{col};stroke-width:1.6"/>')
    else:
        o.append(f'<circle cx="{X(m):.1f}" cy="{y:.1f}" r="{5.5 if kind == "big" else 3.8}" style="fill:{col}"/>')
    up = m + 1.645 * s
    o.append(f'<line x1="{X(up):.1f}" x2="{X(up):.1f}" y1="{y - 5:.1f}" y2="{y + 5:.1f}" style="stroke:{col};stroke-width:2"/>')
o.append(f'<text x="{(x0 + x1) / 2:.1f}" y="{y1 + 32}" text-anchor="middle" font-size="12" style="fill:var(--muted)">ε, share of the growth concentrated in the more depolarized half; tick: 95% upper limit</text>')
# bottom panel
D = P['lnDP_vs_z']
top = y1 + 70; ph = 190; bx0, bx1 = 120, 640
zlo, zhi, ylo, yhi = 0.4, 3.0, -0.45, 0.25
BX = lambda z: bx0 + (z - zlo) / (zhi - zlo) * (bx1 - bx0)
BY = lambda v: top + (yhi - v) / (yhi - ylo) * ph
for v in (-0.4, -0.2, 0.0, 0.2):
    o.append(f'<line x1="{bx0}" x2="{bx1}" y1="{BY(v):.1f}" y2="{BY(v):.1f}" style="stroke:var(--rule)"/>')
    lab_v = MINUS('%+.1f' % v) if v else '0'
    o.append(f'<text x="{bx0 - 8}" y="{BY(v) + 4:.1f}" text-anchor="end" font-size="11" style="fill:var(--muted)">{lab_v}</text>')
for z in (0.5, 1.0, 1.5, 2.0, 2.5, 3.0):
    o.append(f'<text x="{BX(z):.1f}" y="{top + ph + 16}" text-anchor="middle" font-size="11" style="fill:var(--muted)">{z:g}</text>')
series = (('all', 'all NVSS-matched (3,468)', 'var(--accent)', 2.2), ('compact_one_row_dcmaj_lt10', 'compact (834)', 'var(--muted)', 1.6),
          ('both_snr_ge15_compact', 'compact, S/N ≥ 15 in both bands (580)', 'var(--muted)', 1.6))
for k, (key, lab, col, w) in enumerate(series):
    S = D[key]
    pts = ' '.join(f'{BX(z):.1f},{BY(v):.1f}' for z, v in zip(S['z_median'], S['medians']))
    dash = '' if k == 0 else (';stroke-dasharray:5 3' if k == 1 else ';stroke-dasharray:2 3')
    o.append(f'<polyline points="{pts}" style="fill:none;stroke:{col};stroke-width:{w}{dash}"/>')
    for z, v in zip(S['z_median'], S['medians']):
        o.append(f'<circle cx="{BX(z):.1f}" cy="{BY(v):.1f}" r="{3 if k == 0 else 2.4}" style="fill:{col}"/>')
    ly = top + 14 + 16 * k
    o.append(f'<line x1="{bx1 - 250}" x2="{bx1 - 226}" y1="{ly - 4}" y2="{ly - 4}" style="stroke:{col};stroke-width:{w}{dash}"/>')
    sl = MINUS('%+.2f' % S['slope'])
    o.append(f'<text x="{bx1 - 220}" y="{ly}" font-size="11" style="fill:var(--muted)">{lab}; slope {sl} ± {S["sd"]:.2f}</text>')
o.append(f'<text x="{(bx0 + bx1) / 2:.1f}" y="{top + ph + 34}" text-anchor="middle" font-size="12" style="fill:var(--muted)">redshift (bin median); slope per unit log₁₀(1+z)</text>')
o.append(f'<text x="{bx0 - 40}" y="{top + ph / 2:.1f}" text-anchor="middle" font-size="12" transform="rotate(-90 {bx0 - 40} {top + ph / 2:.1f})" style="fill:var(--muted)">median ln DP</text>')
H = top + ph + 44
pr = R['primary_sigma_add']
aria = (f'Share of the Faraday growth concentrated in the more depolarized half. The frozen test on 10,449 sight lines gives epsilon {pr["eps"]:.2f}, '
        f'95 percent upper limit {pr["eps_up95"]:.2f}. Reported and post hoc subsets are shown; the brighter half leans to the depolarized half and the fainter '
        f'half does not. Below, the median 1.4 to 0.9 GHz depolarization ratio falls with redshift for all matched sources and much less for compact ones.')
svg = (f'<svg id="depolgrowthfig" viewBox="0 0 {W} {H}" role="img" aria-label="{aria}" xmlns="http://www.w3.org/2000/svg" '
       f'font-family="var(--sans, system-ui, sans-serif)">' + ''.join(o) + '</svg>')
assert 'NaN' not in svg and 'e+' not in svg
open(os.path.join(HERE, 'figure.svg'), 'w', encoding='utf-8').write(svg + '\n')
print('wrote figure.svg', len(svg))
