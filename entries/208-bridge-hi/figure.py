"""Workbench Entry 208: figure.  Reads results.json beside it and writes figure.svg (inline SVG, page CSS variables).
Histogram of k for the 200 rotated configurations (grey), the Bridge's k (accent), and where the claim puts it (hollow red:
the null mean plus k_claim).  Run from the repository root:  python3 entries/208-bridge-hi/figure.py
"""
import json, os
HERE = os.path.dirname(os.path.abspath(__file__))
R = json.load(open(os.path.join(HERE, 'results.json'), encoding='utf-8'))
nk = R['null_k']; P = R['primary']
W, H, x0, x1, y0, y1 = 700, 280, 60, 680, 20, 230
xa, xb = -50.0, 50.0
X = lambda v: x0 + (min(max(v, xa), xb) - xa) / (xb - xa) * (x1 - x0)
bins = [xa + 4 * i for i in range(26)]
cnt = [sum(1 for v in nk if lo <= v < lo + 4) for lo in bins[:-1]]
top = max(cnt)
Y = lambda c: y1 - c / top * (y1 - y0 - 40)
o = []
for v in range(-40, 41, 20):
    o.append(f'<line x1="{X(v):.1f}" x2="{X(v):.1f}" y1="{y0}" y2="{y1}" style="stroke:var(--rule)"/>')
    o.append(f'<text x="{X(v):.1f}" y="{y1 + 16}" text-anchor="middle" font-size="11" style="fill:var(--muted)">{v:+d}</text>'.replace('+0', '0').replace('-', '−'))
o.append(f'<text x="{(x0 + x1) / 2:.1f}" y="{y1 + 34}" text-anchor="middle" font-size="12" style="fill:var(--muted)">k (rad/m² per 10²¹ cm⁻² of H I)</text>')
for lo, c in zip(bins[:-1], cnt):
    if c:
        o.append(f'<rect x="{X(lo) + 1:.1f}" y="{Y(c):.1f}" width="{X(lo + 4) - X(lo) - 2:.1f}" height="{y1 - Y(c):.1f}" style="fill:var(--muted);opacity:0.45"/>')
kc = P['null_mean'] + P['k_claim']
o.append(f'<line x1="{X(P["k"]):.1f}" x2="{X(P["k"]):.1f}" y1="{y0 + 10}" y2="{y1}" style="stroke:var(--accent);stroke-width:3"/>')
o.append(f'<text x="{X(P["k"]) + 6:.1f}" y="{y0 + 22}" font-size="12" style="fill:var(--accent)">the Bridge: {P["k"]:+.1f}</text>'.replace('+-', '−').replace(': -', ': −'))
o.append(f'<circle cx="{X(kc):.1f}" cy="{y0 + 40}" r="6" style="fill:none;stroke:var(--bad);stroke-width:2"/>')
o.append(f'<text x="{X(kc) - 10:.1f}" y="{y0 + 44}" text-anchor="end" font-size="11.5" style="fill:var(--bad)">claimed</text>')
o.append(f'<text x="{X(30):.1f}" y="{y0 + 60}" text-anchor="middle" font-size="11.5" style="fill:var(--muted)">200 rotated patches</text>')
aria = (f'Histogram of the H I slope k for 200 rotated patches of sky, centred near +2 with sd 10; the Bridge sits at {P["k"]:.1f}, '
        f'more negative than 97.5 percent of them, near the claimed value.')
svg = (f'<svg id="bridgehifig" viewBox="0 0 {W} {H}" role="img" aria-label="{aria}" xmlns="http://www.w3.org/2000/svg" '
       f'font-family="var(--sans, system-ui, sans-serif)">' + ''.join(o) + '</svg>')
assert 'NaN' not in svg and 'nan' not in svg and 'e+' not in svg
open(os.path.join(HERE, 'figure.svg'), 'w', encoding='utf-8').write(svg + '\n')
print('wrote', len(svg))
