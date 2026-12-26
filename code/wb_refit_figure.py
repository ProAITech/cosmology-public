"""Workbench Entry 114, check of 26 December 2026: figure.  Reads code/wb_refit_result.json (decision run B refitted with published stellar
masses and a wider velocity scale) and code/wb_dr4_result.json (the frozen run of 3 December) and writes code/wb_refit_figure.svg, an inline
SVG for the Workbench (colours from the page's CSS variables).  Vertical axis: distance from the best fit in sigma, the square root of the
scaled delta chi^2.  Solid: the recheck.  Dotted: 3 December.  Run from the repository root:  python3 code/wb_refit_figure.py
"""
import json, math, os

HERE = os.path.dirname(os.path.abspath(__file__)); L = lambda f: json.load(open(os.path.join(HERE, f), encoding='utf-8'))
OLD = L('wb_dr4_result.json')['decision']; NEW = {k: v['decision'] for k, v in L('wb_refit_result.json')['variants']['recheck'].items()}
W, H, x0, x1, y0, y1, bmax, smax = 700, 316, 58, 540, 34, 254, 17.0, 10.0
X = lambda b: x0 + b / bmax * (x1 - x0); Y = lambda s: y1 - min(s, smax) / smax * (y1 - y0)
o = []; T = lambda x, y, s, a='start', z=11, st='fill:var(--muted)': o.append(f'<text x="{x:.1f}" y="{y:.1f}" text-anchor="{a}" font-size="{z}" style="{st}">{s}</text>')
for lo, hi, lab in ((0, 2, 'Newton'), (3, 4, 'sharp MOND'), (12, bmax, 'galaxy-calibrated MOND')):
    o.append(f'<rect x="{X(lo):.1f}" y="{y0}" width="{X(hi) - X(lo):.1f}" height="{y1 - y0}" style="fill:var(--rule);opacity:0.45"/>'); T((X(lo) + X(hi)) / 2 + (8 if lo == 3 else 0), y0 - 8, lab, 'middle')
for s in range(0, 11, 2): T(x0 - 6, Y(s) + 4, f'{s}σ', 'end'); o.append(f'<line x1="{x0}" x2="{x1}" y1="{Y(s):.1f}" y2="{Y(s):.1f}" style="stroke:var(--rule);stroke-width:0.8"/>')
for b in range(0, 17, 2): o.append(f'<line x1="{X(b):.1f}" x2="{X(b):.1f}" y1="{y1}" y2="{y1 + 4}" style="stroke:var(--muted)"/>'); T(X(b), y1 + 17, f'{b}%', 'middle')
for s, lab in ((5, 'the exclusion stands above 5σ'), (3, 'withdrawn below 3σ')):
    o.append(f'<line x1="{x0}" x2="{x1}" y1="{Y(s):.1f}" y2="{Y(s):.1f}" style="stroke:var(--muted);stroke-dasharray:5 4"/>'); T(X(11.8), Y(s) + (-5 if s == 5 else 13), lab, 'end' if s == 5 else 'start', 10) if s == 3 else T(X(0.15), Y(s) - 5, lab, 'start', 10)
S = (('B25', 'var(--accent)', 'noise below 25% of speed'), ('B50', 'var(--good)', 'noise below 50 m/s'))
P = lambda prof, st: o.append('<polyline points="' + ' '.join(f'{X(b):.1f},{Y(math.sqrt(max(d, 0))):.1f}' for b, d in prof) + f'" style="fill:none;{st}"/>')
for k, c, _ in S: P(OLD[k]['profile'], f'stroke:{c};stroke-width:1.4;stroke-dasharray:2 3'); P(NEW[k]['profile'], f'stroke:{c};stroke-width:2.4'); o.append(f'<circle cx="{X(NEW[k]["boost"]):.1f}" cy="{Y(0):.1f}" r="4.5" style="fill:{c}"/>')
lx = x1 + 14
for i, (k, c, lab) in enumerate(S):
    r, y = NEW[k], y0 + 14 + i * 62
    o.append(f'<line x1="{lx}" x2="{lx + 22}" y1="{y}" y2="{y}" style="stroke:{c};stroke-width:2.4"/>'); T(lx + 28, y + 4, 'recheck', st=f'fill:{c};font-weight:700')
    T(lx, y + 18, lab, z=10); T(lx, y + 31, f'boost {r["boost"]:.1f}% ({r["lo"]:.1f}–{r["hi"]:.1f})', z=10); T(lx, y + 44, f'MOND out at {r["galaxy_mond_sigma"]:.1f}σ', z=10)
y = y0 + 142; o.append(f'<line x1="{lx}" x2="{lx + 22}" y1="{y}" y2="{y}" style="stroke:var(--muted);stroke-width:1.4;stroke-dasharray:2 3"/>'); T(lx + 28, y + 4, '3 December')
T((x0 + x1) / 2, H - 8, 'boost of orbital speed at low acceleration', 'middle', 12)
o.append(f'<text x="16" y="{(y0 + y1) / 2}" transform="rotate(-90 16 {(y0 + y1) / 2})" text-anchor="middle" font-size="11" style="fill:var(--muted)">distance from the best fit</text>')
a, b = NEW['B25'], NEW['B50']
aria = (f'Gaia DR4 wide binaries refitted with published star masses: the best boost is {a["boost"]:.1f} per cent in the first sample and {b["boost"]:.1f} per cent in the second; '
        f'galaxy-calibrated MOND is excluded at {a["galaxy_mond_sigma"]:.1f} and {b["galaxy_mond_sigma"]:.1f} sigma, against {OLD["B25"]["galaxy_mond_sigma"]:.1f} and {OLD["B50"]["galaxy_mond_sigma"]:.1f} on 3 December.')
svg = f'<svg id="wbrefitfig" viewBox="0 0 {W} {H}" role="img" aria-label="{aria}">' + ''.join(o) + '</svg>'
open(os.path.join(HERE, 'wb_refit_figure.svg'), 'w', encoding='utf-8').write(svg); print('wrote code/wb_refit_figure.svg', len(svg))
