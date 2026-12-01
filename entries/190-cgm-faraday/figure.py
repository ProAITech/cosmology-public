"""Entry 190: figure of the excess of median |RRM| within 100 kpc of galaxies, above the null of rotated galaxy lists.

Reads results.json (the frozen run) and the post hoc posthoc*.json in this folder and writes figure.svg, an inline SVG for the
Workbench (colours from the page's CSS variables).  Each row: E - null mean, with the null sd as a 1-sigma bar.  The published
value (Heesen et al. 2023, LoTSS 144 MHz, 3.7 +- 0.9 rad/m^2, no null subtracted) is drawn for comparison, as is the excess the
published signal would give in this sample (posthoc.json, injection of a 9.84 rad/m^2 rms Gaussian RM; see posthoc.js).
Run from the repository root:  .venv/bin/python entries/190-cgm-faraday/figure.py
"""
import json
import os

HERE = os.path.dirname(os.path.abspath(__file__))
J = lambda n: json.load(open(os.path.join(HERE, n), encoding='utf-8'))['result']
R, P, N, D = J('results.json'), J('posthoc.json'), J('posthoc_north.json'), J('posthoc_dist.json')
E_ = J('posthoc_err.json') if os.path.exists(os.path.join(HERE, 'posthoc_err.json')) else None


def row(s, mean, sd):
    return s['E'] - mean, sd


inj = [c for c in P['injection']['curve'] if c['s'] == 9.84][0]['E']
rows = [  # label, value, sd, kind, n
    ('Heesen et al. 2023, 144 MHz', 3.7, 0.9, 'ext', 29),
    ('the same excess put into these sight lines', inj - R['null']['mean'], None, 'exthollow', R['minor']['nIn']),
    ('Minor axis, i ≥ 55° (decides)', *row(R['minor'], R['null']['mean'], R['null']['sd']), 'decide', R['minor']['nIn']),
    ('Minor axis, south only', *row(R['minor_south'], R['null']['south_mean'], R['null']['south_sd']), 'frozen', R['minor_south']['nIn']),
    ('All galaxies, any axis', *row(R['all'], R['null']['all_mean'], R['null']['all_sd']), 'frozen', R['all']['nIn']),
    None,
]
S = N['sets']
for key, label in [('north_minor', 'Minor axis, north'), ('north_major', 'Major axis, north'), ('north_all', 'All galaxies, north'),
                   ('north_all_noVirgo', 'All, north, without Virgo'), ('south_all', 'All galaxies, south')]:
    s = S[key]; rows.append((label, s['E'] - s['null_mean'], s['null_sd'], 'post', s['nIn']))
for key, label in [('north_all_b30_100', 'All, north, 30–100 kpc only'), ('south_far_all', 'All, south, beyond 8 Mpc')]:
    s = D['sets'][key]; rows.append((label, s['E'] - s['null_mean'], s['null_sd'], 'post', s['nIn']))
if E_:
    for key, label in [('north_all_lowErr', 'All, north, RM error ≤ 1.5 rad/m²'), ('north_all_highErr', 'All, north, RM error &gt; 1.5 rad/m²')]:
        s = E_['sets'][key]; rows.append((label, s['E'] - s['null_mean'], s['null_sd'], 'post', s['nIn']))

W, x0, x1, top, dy = 640, 250, 620, 34, 26
lo, hi = -3.0, 6.0
X = lambda v: x0 + (v - lo) / (hi - lo) * (x1 - x0)
H = top + dy * len(rows) + 46
o = []
for t in range(-3, 7):
    o.append(f'<line x1="{X(t):.1f}" x2="{X(t):.1f}" y1="{top - 8}" y2="{H - 40}" style="stroke:var(--rule)"/>')
    lab = ('+' if t > 0 else '') + str(t).replace('-', '−')
    o.append(f'<text x="{X(t):.1f}" y="{H - 26}" text-anchor="middle" font-size="11" style="fill:var(--muted)">{lab}</text>')
o.append(f'<line x1="{X(0):.1f}" x2="{X(0):.1f}" y1="{top - 8}" y2="{H - 40}" style="stroke:var(--muted)"/>')
y = top
for r in rows:
    if r is None:
        o.append(f'<text x="{x0 - 8}" y="{y + 4}" text-anchor="end" font-size="11" style="fill:var(--muted);font-style:italic">after the result (post hoc)</text>')
        o.append(f'<line x1="12" x2="{x1}" y1="{y - 10}" y2="{y - 10}" stroke-dasharray="2 3" style="stroke:var(--rule)"/>')
        y += dy; continue
    label, v, sd, kind, n = r
    col = 'var(--bad)' if kind.startswith('ext') else 'var(--accent)'
    if sd is not None:
        o.append(f'<line x1="{X(v - sd):.1f}" x2="{X(v + sd):.1f}" y1="{y:.1f}" y2="{y:.1f}" style="stroke:{col};stroke-width:2"/>')
    hollow = kind in ('exthollow', 'post')
    rad = 6 if kind == 'decide' else 4.5
    o.append(f'<circle cx="{X(v):.1f}" cy="{y:.1f}" r="{rad}" style="fill:{"var(--surface)" if hollow else col};stroke:{col};stroke-width:1.5"/>')
    wt = ';font-weight:700' if kind == 'decide' else ''
    o.append(f'<text x="{x0 - 8}" y="{y + 4:.1f}" text-anchor="end" font-size="12" style="fill:var(--ink){wt}">{label}</text>')
    o.append(f'<text x="{x1 + 4}" y="{y + 4:.1f}" font-size="10" style="fill:var(--muted)">{n:,}</text>')
    y += dy
o.append(f'<text x="{x1 + 4}" y="{top - 14}" font-size="10" style="fill:var(--muted)">N</text>')
o.append(f'<text x="{(x0 + x1) / 2:.1f}" y="{H - 8}" text-anchor="middle" font-size="12" style="fill:var(--muted)">excess of median |RRM| within 100 kpc over the rotated-sky null (rad/m², ±1σ)</text>')
aria = ('The minor-axis excess at 0.9 GHz is zero within 0.4 rad per square metre, far below the published 3.7; '
        'after the result, galaxies north of the equator show about 1 to 2 rad per square metre on all axes, those in the south none.')
svg = f'<svg id="cgmfig" viewBox="0 0 {W + 20} {H}" role="img" aria-label="{aria}">' + ''.join(o) + '</svg>'
open(os.path.join(HERE, 'figure.svg'), 'w', encoding='utf-8').write(svg + '\n')
print(len(svg), 'rows', len(rows))
