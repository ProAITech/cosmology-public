"""Workbench Entry 237: figure.  Reads entries/237-void-walls/results.json, posthoc.json and power.json, and writes figure.svg, an
inline SVG for the Workbench (colours from the page's CSS variables).  The excess of noise-removed RM variance over the reference ring
(1.3-2.0 void radii) against the projected distance from the void centre in void radii, each bin against 300 turns of the void list
(post hoc profile; the bins share sight lines and the reference, so their errors are correlated), the frozen limb result in bold,
and what walls carrying a field would add at the limb (synthetic excess curve).
Run from the repository root:  python3 entries/237-void-walls/figure.py
"""
import json, os
HERE = os.path.dirname(os.path.abspath(__file__))
R = json.load(open(os.path.join(HERE, 'results.json'))); P = json.load(open(os.path.join(HERE, 'posthoc.json')))
PW = json.load(open(os.path.join(HERE, 'power.json')))
W, H, x0, x1, y0, y1 = 700, 330, 80, 520, 26, 280
ylo, yhi = -20.0, 20.0
X = lambda r: x0 + r / 1.35 * (x1 - x0)
Y = lambda v: y1 - (v - ylo) / (yhi - ylo) * (y1 - y0)
o = []
for v in range(-20, 21, 10):
    o.append(f'<line x1="{x0}" x2="{x1}" y1="{Y(v):.1f}" y2="{Y(v):.1f}" style="stroke:var(--rule)"/>')
    lab = ('0' if v == 0 else f'{v:+d}').replace('-', '−')
    o.append(f'<text x="{x0 - 8}" y="{Y(v) + 4:.1f}" text-anchor="end" font-size="11" style="fill:var(--muted)">{lab}</text>')
for r in (0, 0.25, 0.5, 0.75, 1.0, 1.25):
    o.append(f'<text x="{X(r):.1f}" y="{y1 + 16}" text-anchor="middle" font-size="11" style="fill:var(--muted)">{r:g}</text>')
o.append(f'<rect x="{X(0.85):.1f}" y="{y0}" width="{X(1.15) - X(0.85):.1f}" height="{y1 - y0}" style="fill:var(--accent);opacity:0.08"/>')
o.append(f'<text x="{X(1.0):.1f}" y="{y0 + 12}" text-anchor="middle" font-size="10.5" style="fill:var(--muted)">limb (the test)</text>')
o.append(f'<line x1="{x0}" x2="{x1}" y1="{Y(0):.1f}" y2="{Y(0):.1f}" style="stroke:var(--good);stroke-width:1.4"/>')
o.append(f'<text x="{x1 - 2}" y="{Y(0) - 5:.1f}" text-anchor="end" font-size="10.5" style="fill:var(--good)">standard walls: below 0.1</text>')
bins = [('0.0-0.35', 0.175), ('0.35-0.7', 0.525), ('0.7-0.85', 0.775), ('1.15-1.3', 1.225)]
for k, r in bins:
    v, s = P[k]['excess'], P[k]['sd']
    o.append(f'<line x1="{X(r):.1f}" x2="{X(r):.1f}" y1="{Y(max(v - s, ylo)):.1f}" y2="{Y(min(v + s, yhi)):.1f}" style="stroke:var(--accent);stroke-width:1.6;opacity:0.7"/>')
    o.append(f'<circle cx="{X(r):.1f}" cy="{Y(v):.1f}" r="4" style="fill:var(--accent);opacity:0.7"/>')
p = R['primary']; v, s = p['excess'], p['null_sd']
o.append(f'<line x1="{X(1.0):.1f}" x2="{X(1.0):.1f}" y1="{Y(v - s):.1f}" y2="{Y(v + s):.1f}" style="stroke:var(--accent);stroke-width:2.6"/>')
o.append(f'<circle cx="{X(1.0):.1f}" cy="{Y(v):.1f}" r="6" style="fill:var(--accent)"/>')
o.append(f'<text x="{X(1.0) + 10:.1f}" y="{Y(v) + 18:.1f}" font-size="11" style="fill:var(--accent)">' + f'{v:.1f} ± {s:.1f}'.replace('-', '−') + ' (frozen)</text>')
for A in ('2.0', '3.0', '4.0'):
    e = PW['excess_curve'][A]
    o.append(f'<line x1="{X(1.15) + 4:.1f}" x2="{X(1.15) + 22:.1f}" y1="{Y(e):.1f}" y2="{Y(e):.1f}" style="stroke:var(--bad);stroke-width:1.6"/>')
    o.append(f'<text x="{X(1.15) + 26:.1f}" y="{Y(e) + 4:.1f}" font-size="10.5" style="fill:var(--bad)">wall {float(A):g} rad/m²</text>')
o.append(f'<text x="{x1 + 10}" y="{y0 + 4}" font-size="10.5" style="fill:var(--bad)">↑ dense wall at</text>')
o.append(f'<text x="{x1 + 10}" y="{y0 + 17}" font-size="10.5" style="fill:var(--bad)">equipartition: +76</text>')
o.append(f'<text x="{(x0 + x1) / 2:.1f}" y="{H - 14}" text-anchor="middle" font-size="12" style="fill:var(--muted)">distance from the void centre on the sky, in void radii</text>')
o.append(f'<text x="18" y="{(y0 + y1) / 2:.1f}" text-anchor="middle" font-size="12" transform="rotate(-90 18 {(y0 + y1) / 2:.1f})" style="fill:var(--muted)">excess RM variance (rad²/m⁴)</text>')
aria = (f'Excess Faraday rotation variance about 1,475 DESI voids. At the limb, the frozen test: {v:.1f} plus or minus {s:.1f} rad squared per metre '
        f'to the fourth, t = {p["t"]:.2f}, not seen. Walls with a 3 rad per square metre limb rotation would add about 8. Inside the voids the '
        f'scatter is lower than outside by about 6 to 10 (post hoc, about 2.5 sigma).')
svg = f'<svg id="voidwallsfig" viewBox="0 0 {W} {H}" role="img" aria-label="{aria}">' + ''.join(o) + '</svg>'
open(os.path.join(HERE, 'figure.svg'), 'w', encoding='utf-8').write(svg); print('wrote figure.svg', len(svg))
