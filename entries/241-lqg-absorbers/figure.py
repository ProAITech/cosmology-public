"""Workbench Entry 241: figure.  Reads entries/241-lqg-absorbers/results.json, writes figure.svg (colours from the page's CSS
variables): the 300 turned footprints' excess for the Huge-LQG (histogram), the observed excess, and the excess Clowes et al.'s two
overdensities predict.  Run from the repository root:  python3 entries/241-lqg-absorbers/figure.py
"""
import json, os
HERE = os.path.dirname(os.path.abspath(__file__))
R = json.load(open(os.path.join(HERE, 'results.json')))['results']['HugeLQG']
null = [x - R['null_mean'] for x in R['null_E']]
W, H, x0, x1, y0, y1 = 700, 300, 60, 670, 30, 240
lo, hi = -0.45, 0.65
X = lambda v: x0 + (v - lo) / (hi - lo) * (x1 - x0)
nb = 22; w = (hi - lo) / nb; cnt = [0] * nb
for v in null:
    k = int((v - lo) // w)
    if 0 <= k < nb:
        cnt[k] += 1
ymax = max(cnt) * 1.15; Y = lambda c: y1 - c / ymax * (y1 - y0)
o = [f'<line x1="{x0}" x2="{x1}" y1="{y1}" y2="{y1}" style="stroke:var(--rule)"/>']
for k, c in enumerate(cnt):
    o.append(f'<rect x="{X(lo + k * w) + 1:.1f}" y="{Y(c):.1f}" width="{X(lo + (k + 1) * w) - X(lo + k * w) - 2:.1f}" height="{y1 - Y(c):.1f}" style="fill:var(--muted);opacity:0.45"/>')
for v in (-0.4, -0.2, 0, 0.2, 0.4, 0.6):
    lab = (f'{v:+.1f}' if v else '0').replace('-', '−')
    o.append(f'<text x="{X(v):.1f}" y="{y1 + 16}" text-anchor="middle" font-size="11" style="fill:var(--muted)">{lab}</text>')
for v, txt, col, dy in ((0.141, 'their whole hull (+40%)', 'var(--bad)', 0), (0.525, 'main and branch sets (+112%)', 'var(--bad)', 0)):
    o.append(f'<line x1="{X(v):.1f}" x2="{X(v):.1f}" y1="{y0}" y2="{y1}" style="stroke:{col};stroke-width:1.6;stroke-dasharray:5 3"/>')
    o.append(f'<text x="{X(v) + 5:.1f}" y="{y0 + 12 + dy}" font-size="11" style="fill:{col}">{txt}</text>')
xo = R['X']
o.append(f'<line x1="{X(xo):.1f}" x2="{X(xo):.1f}" y1="{y0 - 6}" y2="{y1}" style="stroke:var(--accent);stroke-width:2.4"/>')
o.append(f'<text x="{X(xo) - 6:.1f}" y="{y0 - 10}" text-anchor="end" font-size="11" style="fill:var(--accent)">DESI: {R["N_S"]} absorbers against {R["expected"]:.0f} expected</text>')
o.append(f'<text x="{(x0 + x1) / 2:.1f}" y="{H - 22}" text-anchor="middle" font-size="12" style="fill:var(--muted)">excess of Mg II absorbers in the slice, over the turned footprints’ mean</text>')
aria = (f"The Huge-LQG's footprint holds {R['N_S']} DESI Mg II absorbers against {R['expected']:.0f} expected, an excess of "
        f"{R['X']:.2f} plus or minus {R['null_sd']:.2f}; Clowes et al.'s overdensities predict 0.14 to 0.53.")
svg = f'<svg id="lqgmgiifig" viewBox="0 0 {W} {H}" role="img" aria-label="{aria}">' + ''.join(o) + '</svg>'
open(os.path.join(HERE, 'figure.svg'), 'w', encoding='utf-8').write(svg); print('wrote', len(svg))
