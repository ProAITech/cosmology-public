"""Entry 192: figure of the null distribution of D (200 rotated configurations) with the Bridge's own D.

Reads results.json (the frozen run) and posthoc_null.json (the same 200 rotations with each D kept) and writes figure.svg, an inline
SVG for the Workbench (colours from the page's CSS variables).  Histogram of the rotated strips' D in 2 rad/m^2 bins; the Bridge's D
(accent); and where the claim puts the Bridge, the null median minus 7 rad/m^2 (Kaczmarek et al. 2017, red, hollow).
Run from the repository root:  .venv/bin/python entries/192-bridge-faraday/figure.py
"""
import json
import os

HERE = os.path.dirname(os.path.abspath(__file__))
J = lambda n: json.load(open(os.path.join(HERE, n), encoding='utf-8'))['result']
R, P = J('results.json'), J('posthoc_null.json')
D = [d for _, d in P['rows_l_centre_D']]
lo, hi, bw = -20.0, 26.0, 2.0
nb = int((hi - lo) / bw)
cnt = [0] * nb
for d in D:
    k = int((min(max(d, lo), hi - 1e-9) - lo) // bw)
    cnt[k] += 1
W, H, x0, x1, y0, y1 = 660, 300, 60, 640, 30, 240
X = lambda v: x0 + (v - lo) / (hi - lo) * (x1 - x0)
top = max(cnt) + 2
Y = lambda c: y1 - c / top * (y1 - y0)
o = []
for t in range(-20, 27, 5):
    o.append(f'<line x1="{X(t):.1f}" x2="{X(t):.1f}" y1="{y0}" y2="{y1}" style="stroke:var(--rule)"/>')
    o.append(f'<text x="{X(t):.1f}" y="{y1 + 16}" text-anchor="middle" font-size="11" style="fill:var(--muted)">{("+" if t > 0 else "") + str(t).replace("-", "−")}</text>')
for c in range(0, top + 1, 5):
    o.append(f'<text x="{x0 - 6}" y="{Y(c) + 4:.1f}" text-anchor="end" font-size="11" style="fill:var(--muted)">{c}</text>')
for k, c in enumerate(cnt):
    if c:
        o.append(f'<rect x="{X(lo + k * bw) + 1:.1f}" y="{Y(c):.1f}" width="{X(lo + bw) - X(lo) - 2:.1f}" height="{y1 - Y(c):.1f}" style="fill:var(--muted);opacity:0.45"/>')
real, claim = R['real']['D'], P['null_median'] - 7
o.append(f'<line x1="{X(real):.1f}" x2="{X(real):.1f}" y1="{y0 - 4}" y2="{y1}" style="stroke:var(--accent);stroke-width:2.5"/>')
o.append(f'<text x="{X(real) - 4:.1f}" y="{y0 + 8}" text-anchor="end" font-size="12" style="fill:var(--accent);font-weight:700">the Bridge, {real:+.1f}</text>'.replace('-', '−').replace('stroke−width', 'stroke-width').replace('text−anchor', 'text-anchor').replace('font−size', 'font-size').replace('font−weight', 'font-weight'))
o.append(f'<circle cx="{X(claim):.1f}" cy="{y0 + 34}" r="5" style="fill:var(--surface);stroke:var(--bad);stroke-width:1.5"/>')
o.append(f'<text x="{X(claim) - 9:.1f}" y="{y0 + 38}" text-anchor="end" font-size="11" style="fill:var(--bad)">claimed shift</text>')
o.append(f'<text x="{(x0 + x1) / 2:.1f}" y="{H - 8}" text-anchor="middle" font-size="12" style="fill:var(--muted)">D, median residual rotation on the strip (rad/m²); grey: 200 strips turned in longitude</text>')
o.append(f'<text x="16" y="{(y0 + y1) / 2:.1f}" transform="rotate(-90 16 {(y0 + y1) / 2:.1f})" text-anchor="middle" font-size="11" style="fill:var(--muted)">strips</text>')
aria = (f'The Bridge strip gives a median residual of minus {abs(real):.1f} rad per square metre, near the claimed shift, but 11 percent of strips turned '
        f'to other longitudes at the same latitudes are as negative, and the spread of those strips runs from minus 12 to plus 23.')
svg = f'<svg id="bridgefig" viewBox="0 0 {W} {H}" role="img" aria-label="{aria}">' + ''.join(o) + '</svg>'
open(os.path.join(HERE, 'figure.svg'), 'w', encoding='utf-8').write(svg + '\n')
print(len(svg), sum(cnt))
