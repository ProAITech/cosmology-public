"""Entry 191: figure of the excess of median |RRM| on high-velocity clouds over control sight lines, above the rotated-cloud null.

Reads results.json (the frozen run) and synthetic.json (the power study made before freezing) in this folder and writes figure.svg,
an inline SVG for the Workbench (colours from the page's CSS variables).  Each row: E - null mean, with the null sd as a 1-sigma
bar.  For scale, the hollow red points are what the synthetic skies gave with a rotation of 3 and 6 rad/m^2 rms per cloud (about
1.4 and 2.8 uG at the clouds' median column), as E - null mean averaged over the two skies.
Run from the repository root:  .venv/bin/python entries/191-hvc-faraday/figure.py
"""
import json
import os

HERE = os.path.dirname(os.path.abspath(__file__))
J = lambda n: json.load(open(os.path.join(HERE, n), encoding='utf-8'))['result']
R, SY = J('results.json'), J('synthetic.json')['runs']


def syn(sig):
    v = [r['E'] - r['null_mean'] for r in SY if r['injected_sigma'] == sig]
    return sum(v) / len(v)


S = R['sets']
rows = [  # label, value, sd, kind, n
    ('synthetic: 6 rad/m² per cloud (≈2.8 µG)', syn(6), None, 'ext', None),
    ('synthetic: 3 rad/m² per cloud (≈1.4 µG)', syn(3), None, 'ext', None),
    ('All clouds (decides)', S['all']['E'] - S['all']['null_mean'], S['all']['null_sd'], 'decide', S['all']['nOn']),
]
for key, label in [('ms', 'Magellanic Stream clouds'), ('la', 'Leading Arm clouds'), ('hiN', 'Peak column above median'),
                   ('loN', 'Peak column at or below median'), ('big', 'Clouds of radius ≥ 0.5°'), ('edge', 'Edge sight lines (r to 2r)')]:
    s = S[key]
    rows.append((label, s['E'] - s['null_mean'], s['null_sd'], 'frozen', s['nOn']))

W, x0, x1, top, dy = 640, 270, 620, 34, 26
lo, hi = -2.0, 2.0
X = lambda v: x0 + (max(lo, min(hi, v)) - lo) / (hi - lo) * (x1 - x0)
H = top + dy * len(rows) + 46
o = []
for k in range(0, 9):
    t = lo + k * 0.5
    o.append(f'<line x1="{X(t):.1f}" x2="{X(t):.1f}" y1="{top - 8}" y2="{H - 40}" style="stroke:var(--rule)"/>')
    lab = ('+' if t > 0 else '') + (f'{t:.1f}').replace('-', '−')
    o.append(f'<text x="{X(t):.1f}" y="{H - 26}" text-anchor="middle" font-size="11" style="fill:var(--muted)">{lab}</text>')
o.append(f'<line x1="{X(0):.1f}" x2="{X(0):.1f}" y1="{top - 8}" y2="{H - 40}" style="stroke:var(--muted)"/>')
y = top
for label, v, sd, kind, n in rows:
    col = 'var(--bad)' if kind == 'ext' else 'var(--accent)'
    if sd is not None:
        o.append(f'<line x1="{X(v - sd):.1f}" x2="{X(v + sd):.1f}" y1="{y:.1f}" y2="{y:.1f}" style="stroke:{col};stroke-width:2"/>')
    hollow = kind == 'ext'
    rad = 6 if kind == 'decide' else 4.5
    o.append(f'<circle cx="{X(v):.1f}" cy="{y:.1f}" r="{rad}" style="fill:{"var(--surface)" if hollow else col};stroke:{col};stroke-width:1.5"/>')
    wt = ';font-weight:700' if kind == 'decide' else ''
    o.append(f'<text x="{x0 - 8}" y="{y + 4:.1f}" text-anchor="end" font-size="12" style="fill:var(--ink){wt}">{label}</text>')
    if n is not None:
        o.append(f'<text x="{x1 + 4}" y="{y + 4:.1f}" font-size="10" style="fill:var(--muted)">{n:,}</text>')
    y += dy
o.append(f'<text x="{x1 + 4}" y="{top - 14}" font-size="10" style="fill:var(--muted)">N</text>')
o.append(f'<text x="{(x0 + x1) / 2:.1f}" y="{H - 8}" text-anchor="middle" font-size="12" style="fill:var(--muted)">excess of median |RRM| on clouds over control, above the rotated-cloud null (rad/m², ±1σ)</text>')
A = S['all']
aria = (f'On {A["nOn"]:,} sight lines through high-velocity clouds the excess of median rotation is '
        f'{A["E"] - A["null_mean"]:+.2f} ± {A["null_sd"]:.2f} rad per square metre; a field of about 2.8 microgauss per cloud would give '
        f'{syn(6):+.1f}.').replace('-', '−').replace('+', 'plus ').replace('−', 'minus ')
svg = f'<svg id="hvcfig" viewBox="0 0 {W + 20} {H}" role="img" aria-label="{aria}">' + ''.join(o) + '</svg>'
open(os.path.join(HERE, 'figure.svg'), 'w', encoding='utf-8').write(svg + '\n')
print(len(svg), 'rows', len(rows))
