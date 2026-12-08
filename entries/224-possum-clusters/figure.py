"""Workbench Entry 224: figure.  Reads posthoc.json and Entry 176's results.json; writes figure.svg (colours from CSS variables).
Excess RM variance (V minus the shuffle null with the pool at x >= 1) on POSSUM's new sight lines in ranges of x = theta/theta500,
against Entry 176's SPICE-RACS profile scaled by its mass relation to POSSUM's median cluster mass (factor (1.5/2.54)^0.86).  The
innermost POSSUM point is off scale and drawn as an arrow with its value.
Run from the repository root:  python3 entries/224-possum-clusters/figure.py
"""
import json, os
HERE = os.path.dirname(os.path.abspath(__file__)); ROOT = os.path.abspath(os.path.join(HERE, '..', '..'))
P = json.load(open(os.path.join(HERE, 'posthoc.json')))
E = json.load(open(os.path.join(ROOT, 'entries', '176-cluster-faraday-profile', 'results.json')))['reported_only']['profile']
f = (15.37 / 25.4) ** 0.86
M = lambda s: s.replace('-', '−')
W, H = 720, 320
x0, x1, y0, y1 = 70, 470, 30, 260
xl, xh, vl, vh = 0.0, 4.0, -40, 200
X = lambda x: x0 + (x - xl) / (xh - xl) * (x1 - x0)
Y = lambda v: y1 - (v - vl) / (vh - vl) * (y1 - y0)
o = []
for v in (-40, 0, 50, 100, 150, 200):
    o.append(f'<line x1="{x0}" x2="{x1}" y1="{Y(v):.1f}" y2="{Y(v):.1f}" style="stroke:var(--rule)"/>')
    o.append(f'<text x="{x0 - 8}" y="{Y(v) + 4:.1f}" text-anchor="end" font-size="11" style="fill:var(--muted)">{M(str(v))}</text>')
for xx in (0, 0.5, 1, 2, 3, 4):
    o.append(f'<text x="{X(xx):.1f}" y="{y1 + 16}" text-anchor="middle" font-size="11" style="fill:var(--muted)">{xx:g}</text>')
o.append(f'<line x1="{X(1):.1f}" x2="{X(1):.1f}" y1="{y0}" y2="{y1}" style="stroke:var(--muted);stroke-dasharray:3 3"/>')
o.append(f'<text x="{(x0 + x1) / 2}" y="{y1 + 34}" text-anchor="middle" font-size="11.5" style="fill:var(--muted)">distance from the nearest cluster, in R500</text>')
o.append(f'<text x="18" y="{(y0 + y1) / 2}" text-anchor="middle" font-size="11.5" transform="rotate(-90 18 {(y0 + y1) / 2})" style="fill:var(--muted)">excess variance, rad²/m⁴</text>')
for p in E:
    if p['hi'] > 4: continue
    m = 0.5 * (p['lo'] + p['hi']) + 0.04; v = p['excess_variance'] * f; s = p['null_sd'] * f
    o.append(f'<line x1="{X(m):.1f}" x2="{X(m):.1f}" y1="{Y(max(v - s, vl)):.1f}" y2="{Y(min(v + s, vh)):.1f}" style="stroke:var(--muted);stroke-width:1.6"/>')
    o.append(f'<rect x="{X(m) - 4:.1f}" y="{Y(min(v, vh)) - 4:.1f}" width="8" height="8" style="fill:var(--surface);stroke:var(--muted);stroke-width:1.6"/>')
pts = [('A1_0_0p5_pool_x_ge_1', 0.0, 0.5), ('A2_0p5_1_pool_x_ge_1', 0.5, 1.0), ('B_pool_x_ge_1', 1.0, 2.0), ('C_pool_x_ge_1', 2.0, 4.0)]
for k, lo, hi in pts:
    r = P[k]; v = r['V'] - r['null_mean']; s = r['null_sd']; m = 0.5 * (lo + hi) - 0.04
    if v > vh:
        o.append(f'<line x1="{X(m):.1f}" x2="{X(m):.1f}" y1="{Y(150):.1f}" y2="{Y(vh) + 2:.1f}" style="stroke:var(--accent);stroke-width:2.4"/>')
        o.append(f'<polygon points="{X(m) - 6:.1f},{Y(vh) + 10:.1f} {X(m) + 6:.1f},{Y(vh) + 10:.1f} {X(m):.1f},{Y(vh) - 2:.1f}" style="fill:var(--accent)"/>')
        o.append(f'<text x="{X(m) + 10:.1f}" y="{Y(vh) + 12:.1f}" font-size="11" style="fill:var(--accent)">{v:.0f} ± {s:.0f}</text>')
        continue
    o.append(f'<line x1="{X(lo):.1f}" x2="{X(hi):.1f}" y1="{Y(v):.1f}" y2="{Y(v):.1f}" style="stroke:var(--accent);stroke-width:1;opacity:0.5"/>')
    o.append(f'<line x1="{X(m):.1f}" x2="{X(m):.1f}" y1="{Y(v - s):.1f}" y2="{Y(v + s):.1f}" style="stroke:var(--accent);stroke-width:2"/>')
    o.append(f'<circle cx="{X(m):.1f}" cy="{Y(v):.1f}" r="5" style="fill:var(--accent)"/>')
lx = 495
o.append(f'<circle cx="{lx + 6}" cy="{y0 + 8}" r="5" style="fill:var(--accent)"/><text x="{lx + 18}" y="{y0 + 12}" font-size="11.5" style="fill:var(--ink)">POSSUM, new sight lines</text>')
o.append(f'<rect x="{lx + 2}" y="{y0 + 26}" width="8" height="8" style="fill:var(--surface);stroke:var(--muted);stroke-width:1.6"/><text x="{lx + 18}" y="{y0 + 34}" font-size="11.5" style="fill:var(--ink)">SPICE-RACS, Entry 176,</text>')
o.append(f'<text x="{lx + 18}" y="{y0 + 49}" font-size="11.5" style="fill:var(--ink)">scaled to the same mass</text>')
a = P['A_pool_x_ge_1']
o.append(f'<text x="{lx}" y="{y0 + 85}" font-size="11.5" style="fill:var(--muted)">inside R500: t = +{a["t"]:.1f}</text>')
o.append(f'<text x="{lx}" y="{y0 + 103}" font-size="11.5" style="fill:var(--muted)">0.5–1 R500: {P["half_0p5_1_vs_176"]["excess"]:.0f} ± {P["half_0p5_1_vs_176"]["sd"]:.0f}</text>')
o.append(f'<text x="{lx}" y="{y0 + 121}" font-size="11.5" style="fill:var(--muted)">Entry 176 there: {P["half_0p5_1_vs_176"]["entry176_scaled"]:.0f} ± {P["half_0p5_1_vs_176"]["entry176_scaled_sd"]:.0f}</text>')
aria = M(f'Excess Faraday-rotation variance on POSSUM sight lines that SPICE-RACS never measured, against distance from the nearest cluster: '
         f'{P["A1_0_0p5_pool_x_ge_1"]["V"] - P["A1_0_0p5_pool_x_ge_1"]["null_mean"]:.0f} inside 0.5 R500, {P["half_0p5_1_vs_176"]["excess"]:.0f} at 0.5 to 1 R500 '
         f'where Entry 176 predicts {P["half_0p5_1_vs_176"]["entry176_scaled"]:.0f}, and none beyond R500.')
svg = f'<svg id="possumclustersfig" viewBox="0 0 {W} {H}" role="img" aria-label="{aria}">' + ''.join(o).replace('>-', '>−') + '</svg>'
open(os.path.join(HERE, 'figure.svg'), 'w', encoding='utf-8').write(svg)
print('wrote entries/224-possum-clusters/figure.svg', len(svg))
