"""Workbench Entry 244: figure.  Reads posthoc.json and results.json; writes figure.svg (colours from the page's CSS variables):
the rotation-measure variance in each of the 8 redshift bins of the 15,875 radio-galaxy sight lines, minus its shuffle mean, with
the shuffles' spread, and the union's growth (62.8 per unit log10(1+z)) drawn through the same bins.
Run from the repository root:  python3 entries/244-photoz-growth/figure.py"""
import json, os, math
HERE = os.path.dirname(os.path.abspath(__file__))
P = json.load(open(os.path.join(HERE, 'posthoc.json'))); R = json.load(open(os.path.join(HERE, 'results.json')))
B = P['bins']
W, H, x0, x1, y0, y1 = 700, 330, 80, 660, 40, 260
xs = [math.log10(1 + b['z_mean']) for b in B]; xm = sum(xs) / len(xs)
lo, hi = -0.02, 0.38
ylo, yhi = -16, 20
X = lambda v: x0 + (v - lo) / (hi - lo) * (x1 - x0); Y = lambda v: y1 - (v - ylo) / (yhi - ylo) * (y1 - y0)
o = []
for v in range(-15, 21, 5):
    o.append(f'<line x1="{x0}" x2="{x1}" y1="{Y(v):.1f}" y2="{Y(v):.1f}" style="stroke:var(--rule);stroke-width:{1.2 if v == 0 else 0.6}"/>')
    o.append(f'<text x="{x0 - 8}" y="{Y(v) + 4:.1f}" text-anchor="end" font-size="11" style="fill:var(--muted)">{("+" if v > 0 else "") + str(v).replace("-", "−")}</text>')
pts = []
for b, x in zip(B, xs):
    dv = b['V'] - b['V_null_mean']; sd = b['V_null_sd']
    o.append(f'<line x1="{X(x):.1f}" x2="{X(x):.1f}" y1="{Y(-sd):.1f}" y2="{Y(sd):.1f}" style="stroke:var(--muted);stroke-width:9;opacity:0.35"/>')
    pts.append((X(x), Y(dv)))
for px, py in pts:
    o.append(f'<circle cx="{px:.1f}" cy="{py:.1f}" r="5" style="fill:var(--accent)"/>')
G = 62.8
o.append(f'<line x1="{X(0):.1f}" x2="{X(0.36):.1f}" y1="{Y(G * (0 - xm)):.1f}" y2="{Y(G * (0.36 - xm)):.1f}" style="stroke:var(--bad);stroke-width:1.6;stroke-dasharray:6 4"/>')
o.append(f'<text x="{X(0.36) - 4:.1f}" y="{Y(G * (0.36 - xm)) - 8:.1f}" text-anchor="end" font-size="11" style="fill:var(--bad)">the quasars’ growth, if it held here</text>')
for z in (0.2, 0.5, 1.0, 1.4):
    x = math.log10(1 + z)
    o.append(f'<text x="{X(x):.1f}" y="{y1 + 18}" text-anchor="middle" font-size="11" style="fill:var(--muted)">z = {z:g}</text>')
o.append(f'<text x="{(x0 + x1) / 2:.1f}" y="{y1 + 40}" text-anchor="middle" font-size="12" style="fill:var(--muted)">redshift of the radio galaxy (8 bins of 1,984 sight lines)</text>')
o.append(f'<text x="18" y="{(y0 + y1) / 2:.1f}" transform="rotate(-90 18 {(y0 + y1) / 2:.1f})" text-anchor="middle" font-size="12" style="fill:var(--muted)">variance above the shuffles (rad²/m⁴)</text>')
r = R['primary']
aria = (f"Variance of rotation measures behind 15,875 radio galaxies in eight redshift bins, above shuffled redshifts: all bins lie within "
        f"about two shuffle spreads of zero except the highest (z near 1.2), which is 10 above; the slope is {r['excess']:.0f} plus or minus "
        f"{r['null_sd']:.0f}, t = {r['t']:.2f}.")
svg = f'<svg id="rghfig" viewBox="0 0 {W} {H}" role="img" aria-label="{aria}">' + ''.join(o) + '</svg>'
open(os.path.join(HERE, 'figure.svg'), 'w', encoding='utf-8').write(svg); print('wrote', len(svg))
