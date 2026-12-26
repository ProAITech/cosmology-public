"""Workbench Entry 239: figure.  Reads code/pmf_three_ways.json, writes code/pmf_three_ways.svg (inline SVG, colours from the page's
CSS variables).  Field strengths on a log axis: the primordial preference and where it goes (voids, clusters), the 2026 pair-halo
measurement and its reading for kiloparsec coherence, the cluster field measured at 0.75 R500, and the Faraday growth's need.
Run from the repository root:  python3 code/pmf_three_ways_figure.py
"""
import json, math, os
HERE = os.path.dirname(os.path.abspath(__file__))
R = json.load(open(os.path.join(HERE, 'pmf_three_ways.json')))
c, v, g = R['clusters'], R['voids'], R['faraday_growth']
W, x0, x1, y0 = 700, 300, 680, 34
L0, L1 = -17.0, -5.0
X = lambda b: x0 + (math.log10(b) - L0) / (L1 - L0) * (x1 - x0)
rows = [('Primordial preference, 2025 (today)', 5e-12, 1e-11, None, 'var(--bad)'),
        ('  the same field in voids', v['B_void_G']['lo'], v['B_void_G']['hi'], None, 'var(--muted)'),
        ('Pair halo, 2026 (coherent over 1 Mpc)', v['halo_measured_G']['lo99'], v['halo_measured_G']['hi99'], v['halo_measured_G']['best'], 'var(--bad)'),
        ('  read for 0.1–10 kpc coherence', v['halo_measured_G']['lo99'], v['halo_read_for_small_coherence_G']['hi99_max'], None, 'var(--muted)'),
        ('Faraday growth, primordial reading', g['needed_G'][0], g['needed_G'][1], None, 'var(--accent)'),
        ('Preference compressed into clusters', c['B_compressed_G'][0], c['B_compressed_G'][1], None, 'var(--muted)'),
        ('Cluster field measured at 0.75 R500', c['B_measured_uG']['lam_lo'], c['B_measured_uG']['lam_hi'], c['B_measured_uG']['central'], 'var(--accent)')]
dy = 30; y1 = y0 + dy * len(rows) + 8; H = y1 + 44; o = []
for e in range(-17, -4):
    o.append(f'<line x1="{X(10 ** e):.1f}" x2="{X(10 ** e):.1f}" y1="{y0 - 6}" y2="{y1}" style="stroke:var(--rule)"/>')
    if e % 2 == 1:
        o.append(f'<text x="{X(10 ** e):.1f}" y="{y1 + 16}" text-anchor="middle" font-size="11" style="fill:var(--muted)">10<tspan dy="-5" font-size="8">−{-e}</tspan></text>')
for b, lab, anchor in ((47e-12, 'CMB limit, 47 pG', 'start'), (8.9e-12, '8.9 pG (rising spectrum)', 'end')):
    o.append(f'<line x1="{X(b):.1f}" x2="{X(b):.1f}" y1="{y0 - 14}" y2="{y1}" style="stroke:var(--good);stroke-dasharray:4 3;stroke-width:1.3"/>')
    o.append(f'<text x="{X(b) + (4 if anchor == "start" else -4):.1f}" y="{y0 - 18}" text-anchor="{anchor}" font-size="10.5" style="fill:var(--good)">{lab}</text>')
xi = X(1e-12)
o.append(f'<line x1="{xi:.1f}" x2="{xi:.1f}" y1="{y0 + dy * 2}" y2="{y0 + dy * 4 + 6}" style="stroke:var(--bad);stroke-width:1;stroke-dasharray:2 2"/>')
o.append(f'<text x="{xi + 4:.1f}" y="{y0 + dy * 4 + 2}" font-size="10" style="fill:var(--bad)">halos isotropic above</text>')
for i, (lab, lo, hi, best, col) in enumerate(rows):
    y = y0 + dy * (i + 0.5) + 6
    o.append(f'<text x="{x0 - 10}" y="{y + 4:.1f}" text-anchor="end" font-size="11.5" style="fill:var(--ink)">{lab}</text>')
    o.append(f'<line x1="{X(lo):.1f}" x2="{X(hi):.1f}" y1="{y:.1f}" y2="{y:.1f}" style="stroke:{col};stroke-width:5;stroke-linecap:round"/>')
    if best:
        o.append(f'<circle cx="{X(best):.1f}" cy="{y:.1f}" r="5" style="fill:{col};stroke:var(--bg);stroke-width:1.5"/>')
o.append(f'<text x="{(x0 + x1) / 2:.1f}" y="{H - 8}" text-anchor="middle" font-size="12" style="fill:var(--muted)">magnetic field (gauss)</text>')
aria = ('Field strengths on a log axis. The primordial field preferred for the Hubble tension, 5 to 10 picogauss, stays at 1.7 to 10 '
        'picogauss in voids, at least 33 times above what the 2026 pair-halo measurement allows for kiloparsec coherence. Compressed into '
        'clusters it gives 0.4 to 0.8 nanogauss, 2,500 to 4,900 times below the 2 microgauss measured at 0.75 R500.')
svg = f'<svg id="pmfthreefig" viewBox="0 0 {W} {H}" role="img" aria-label="{aria}">' + ''.join(o) + '</svg>'
open(os.path.join(HERE, 'pmf_three_ways.svg'), 'w', encoding='utf-8').write(svg); print('wrote', len(svg))
