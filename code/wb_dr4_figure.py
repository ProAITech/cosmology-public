"""Workbench Entry 114, Gaia DR4 rerun: figure.  Reads code/wb_dr4_result.json (the frozen run of 3 December 2026) and writes
code/wb_dr4_figure.svg, an inline SVG for the Workbench (colours from the page's CSS variables).

Scaled delta chi^2 of decision run B (flagged pairs removed, companion fraction free; mean of the 16- and 17-orbit profiles)
against the boost of gravity at low acceleration, for the two noise samples (below 25% of the circular speed; below 50 m/s).
Shaded: the readings committed in Entry 114 (below 2% Newton; 3-4% MOND with the sharper interpolation; 12% or more
galaxy-calibrated MOND).  Dotted: check run A (companion fraction fixed at the flagged share), known to be biased upward.
Run from the repository root:  python3 code/wb_dr4_figure.py
"""
import json
import os

HERE = os.path.dirname(os.path.abspath(__file__))
R = json.load(open(os.path.join(HERE, 'wb_dr4_result.json'), encoding='utf-8'))
W, H = 700, 300
x0, x1, y0, y1 = 64, 560, 22, 240
bmax, dmax = 17.0, 16.0
X = lambda b: x0 + b / bmax * (x1 - x0)
Y = lambda d: y1 - min(d, dmax) / dmax * (y1 - y0)
o = []
# reading bands
for lo, hi, lab in ((0, 2, 'Newton'), (3, 4, 'sharp MOND'), (12, bmax, 'galaxy-calibrated MOND')):
    o.append(f'<rect x="{X(lo):.1f}" y="{y0}" width="{X(hi) - X(lo):.1f}" height="{y1 - y0}" style="fill:var(--rule);opacity:0.55"/>')
    ty = y1 - 8 if lo >= 12 else y0 + 13
    o.append(f'<text x="{(X(lo) + X(hi)) / 2:.1f}" y="{ty}" text-anchor="middle" font-size="11" style="fill:var(--muted)">{lab}</text>')
for d in range(0, 17, 4):
    o.append(f'<line x1="{x0}" x2="{x1}" y1="{Y(d):.1f}" y2="{Y(d):.1f}" style="stroke:var(--rule)"/>')
    o.append(f'<text x="{x0 - 6}" y="{Y(d) + 4:.1f}" text-anchor="end" font-size="11" style="fill:var(--muted)">{d}</text>')
for b in (0, 2, 4, 6, 8, 10, 12, 14, 16):
    o.append(f'<line x1="{X(b):.1f}" x2="{X(b):.1f}" y1="{y1}" y2="{y1 + 4}" style="stroke:var(--muted)"/>')
    o.append(f'<text x="{X(b):.1f}" y="{y1 + 17}" text-anchor="middle" font-size="11" style="fill:var(--muted)">{b}%</text>')
o.append(f'<line x1="{x0}" x2="{x1}" y1="{Y(1):.1f}" y2="{Y(1):.1f}" style="stroke:var(--muted);stroke-dasharray:5 4"/>')
o.append(f'<text x="{x1 - 4}" y="{Y(1) - 4:.1f}" text-anchor="end" font-size="10" style="fill:var(--muted)">Δχ² = 1</text>')


def path(prof, style):
    pts = ' '.join(f'{X(b):.1f},{Y(d):.1f}' for b, d in prof if b <= bmax)
    return f'<polyline points="{pts}" style="fill:none;{style}"/>'


series = (('B25', 'var(--accent)', 'stroke-width:2.5', 'noise below 25% of circular speed'),
          ('B50', 'var(--good)', 'stroke-width:2.5', 'noise below 50 m/s'))
for key, col, sw, lab in series:
    o.append(path(R['decision'][key]['profile'], f'stroke:{col};{sw}'))
    r = R['decision'][key]
    o.append(f'<circle cx="{X(r["boost"]):.1f}" cy="{Y(0):.1f}" r="4.5" style="fill:{col}"/>')
for key, col in (('A25', 'var(--accent)'), ('A50', 'var(--good)')):
    o.append(path(R['check'][key]['profile'], f'stroke:{col};stroke-width:1.3;stroke-dasharray:2 3'))
# legend
lx, ly = x1 + 14, y0 + 20
for i, (key, col, sw, lab) in enumerate(series):
    r = R['decision'][key]
    yy = ly + i * 44
    o.append(f'<line x1="{lx}" x2="{lx + 22}" y1="{yy}" y2="{yy}" style="stroke:{col};stroke-width:2.5"/>')
    o.append(f'<text x="{lx + 28}" y="{yy + 4}" font-size="11" style="fill:{col};font-weight:700">run B</text>')
    o.append(f'<text x="{lx}" y="{yy + 18}" font-size="10" style="fill:var(--muted)">{lab}</text>')
    o.append(f'<text x="{lx}" y="{yy + 31}" font-size="10" style="fill:var(--muted)">{r["boost"]:.2f}% ({r["lo"]:.2f}–{r["hi"]:.2f})</text>')
yy = ly + 100
o.append(f'<line x1="{lx}" x2="{lx + 22}" y1="{yy}" y2="{yy}" style="stroke:var(--muted);stroke-width:1.3;stroke-dasharray:2 3"/>')
o.append(f'<text x="{lx + 28}" y="{yy + 4}" font-size="11" style="fill:var(--muted)">run A (check)</text>')
o.append(f'<text x="{(x0 + x1) / 2:.1f}" y="{H - 8}" text-anchor="middle" font-size="12" style="fill:var(--muted)">boost of gravity at low acceleration (16.8 μ per cent)</text>')
o.append(f'<text x="16" y="{(y0 + y1) / 2:.1f}" transform="rotate(-90 16 {(y0 + y1) / 2:.1f})" text-anchor="middle" font-size="11" style="fill:var(--muted)">scaled Δχ²</text>')
b25, b50 = R['decision']['B25'], R['decision']['B50']
aria = (f'Gaia DR4 wide binaries, decision run B: the boost is {b25["boost"]:.1f} per cent ({b25["lo"]:.1f} to {b25["hi"]:.1f}) for noise below 25 per cent '
        f'of the circular speed and {b50["boost"]:.1f} per cent ({b50["lo"]:.1f} to {b50["hi"]:.1f}) for noise below 50 metres per second; '
        f'galaxy-calibrated MOND at 12 per cent or more is excluded at {b25["galaxy_mond_sigma"]:.1f} and {b50["galaxy_mond_sigma"]:.1f} sigma.')
svg = f'<svg id="wbdr4fig" viewBox="0 0 {W} {H}" role="img" aria-label="{aria}">' + ''.join(o) + '</svg>'
open(os.path.join(HERE, 'wb_dr4_figure.svg'), 'w', encoding='utf-8').write(svg)
print('wrote code/wb_dr4_figure.svg', len(svg))
