"""Workbench Entry 223: figure.  Reads results.json and posthoc.json and writes figure.svg (colours from the page's CSS variables).
Left: the excess RM variance V of MIGHTEE-POL's sources in four redshift bins (bootstrap errors), against no growth (the mean, flat)
and the union's growth G = 62.8 rad^2/m^4 per unit log10(1+z) through the same mean.  Right: the excess slope and its null spread
for the frozen test and the reported variants, against G (band: G's own error).
Run from the repository root:  python3 entries/223-mightee-growth/figure.py
"""
import json, os
HERE = os.path.dirname(os.path.abspath(__file__))
R = json.load(open(os.path.join(HERE, 'results.json'))); P = json.load(open(os.path.join(HERE, 'posthoc.json')))
G, GE = R['G'], R['G_err']
W, H = 720, 310
M = lambda s: s.replace('-', '−')
o = []
x0, x1, y0, y1 = 60, 320, 30, 240
xl, xh, vl, vh = 0.05, 0.55, -20, 60
X = lambda x: x0 + (x - xl) / (xh - xl) * (x1 - x0)
Y = lambda v: y1 - (v - vl) / (vh - vl) * (y1 - y0)
for v in (-20, 0, 20, 40, 60):
    o.append(f'<line x1="{x0}" x2="{x1}" y1="{Y(v):.1f}" y2="{Y(v):.1f}" style="stroke:var(--rule)"/>')
    o.append(f'<text x="{x0 - 8}" y="{Y(v) + 4:.1f}" text-anchor="end" font-size="11" style="fill:var(--muted)">{M(str(v))}</text>')
for z in (0.25, 0.5, 1.0, 2.0, 2.5):
    import math
    xx = math.log10(1 + z)
    if xl <= xx <= xh:
        o.append(f'<text x="{X(xx):.1f}" y="{y1 + 16}" text-anchor="middle" font-size="11" style="fill:var(--muted)">{z:g}</text>')
o.append(f'<text x="{(x0 + x1) / 2}" y="{y1 + 34}" text-anchor="middle" font-size="11.5" style="fill:var(--muted)">redshift (log scale in 1 + z)</text>')
o.append(f'<text x="16" y="{(y0 + y1) / 2}" text-anchor="middle" font-size="11.5" transform="rotate(-90 16 {(y0 + y1) / 2})" style="fill:var(--muted)">excess variance V, rad²/m⁴</text>')
B = P['bins']; xm = sum(b['x'] for b in B) / len(B); Vm = sum(b['V'] for b in B) / len(B)
o.append(f'<line x1="{X(xl):.1f}" x2="{X(xh):.1f}" y1="{Y(Vm):.1f}" y2="{Y(Vm):.1f}" style="stroke:var(--muted);stroke-width:1.5;stroke-dasharray:5 4"/>')
o.append(f'<line x1="{X(xl):.1f}" x2="{X(xh):.1f}" y1="{Y(Vm + G * (xl - xm)):.1f}" y2="{Y(Vm + G * (xh - xm)):.1f}" style="stroke:var(--bad);stroke-width:2"/>')
for b in B:
    o.append(f'<line x1="{X(b["x"]):.1f}" x2="{X(b["x"]):.1f}" y1="{Y(b["V"] - b["V_sd"]):.1f}" y2="{Y(b["V"] + b["V_sd"]):.1f}" style="stroke:var(--accent);stroke-width:2"/>')
    o.append(f'<circle cx="{X(b["x"]):.1f}" cy="{Y(b["V"]):.1f}" r="5" style="fill:var(--accent)"/>')
o.append(f'<text x="{X(0.07):.1f}" y="{y0 + 12}" font-size="11" style="fill:var(--bad)">the union’s growth, G = {G:.1f}</text>')
o.append(f'<text x="{X(0.07):.1f}" y="{y0 + 27}" font-size="11" style="fill:var(--muted)">no growth</text>')
o.append(f'<text x="{X(0.07):.1f}" y="{y0 + 42}" font-size="11" style="fill:var(--accent)">MIGHTEE-POL, 255 sources</text>')
# right panel
rows = [('frozen test', R['primary'], 'var(--accent)')] + [(lab, R['reported'][k], 'var(--muted)') for lab, k in (
    ('spectroscopic z', 'spectroscopic_only'), ('COSMOS', 'field_COSMOS'), ('XMM-LSS', 'field_XMMLSS'), ('25′ foreground', 'foreground_25arcmin'),
    ('RM_QU', 'RM_QU'), ('8 bins', 'eight_bins'), ('fainter half', 'faint_half'), ('brighter half', 'bright_half'))]
u0, u1, v0, dy = 500, 700, 26, 26
lo, hi = -150, 200
U = lambda v: u0 + (v - lo) / (hi - lo) * (u1 - u0)
vb = v0 + dy * len(rows)
o.append(f'<rect x="{U(G - GE):.1f}" y="{v0 - 6}" width="{U(G + GE) - U(G - GE):.1f}" height="{vb - v0 + 6}" style="fill:var(--bad);opacity:0.12"/>')
o.append(f'<line x1="{U(G):.1f}" x2="{U(G):.1f}" y1="{v0 - 6}" y2="{vb}" style="stroke:var(--bad);stroke-width:1.5"/>')
o.append(f'<line x1="{U(0):.1f}" x2="{U(0):.1f}" y1="{v0 - 6}" y2="{vb}" style="stroke:var(--muted);stroke-dasharray:3 3"/>')
for v in (-100, 0, 100, 200):
    o.append(f'<text x="{U(v):.1f}" y="{vb + 15}" text-anchor="middle" font-size="11" style="fill:var(--muted)">{M(str(v))}</text>')
o.append(f'<text x="{(u0 + u1) / 2:.1f}" y="{vb + 32}" text-anchor="middle" font-size="11.5" style="fill:var(--muted)">excess slope Δ, rad²/m⁴ per unit log₁₀(1+z)</text>')
for i, (lab, T, col) in enumerate(rows):
    y = v0 + dy * (i + 0.5); d = T['s_V'] - T['null_mean']
    o.append(f'<text x="{u0 - 10}" y="{y + 4:.1f}" text-anchor="end" font-size="11.5" style="fill:var(--ink)">{lab} ({T["n"]})</text>')
    o.append(f'<line x1="{U(max(lo, d - T["null_sd"])):.1f}" x2="{U(min(hi, d + T["null_sd"])):.1f}" y1="{y:.1f}" y2="{y:.1f}" style="stroke:{col};stroke-width:2"/>')
    o.append(f'<circle cx="{U(d):.1f}" cy="{y:.1f}" r="4.5" style="fill:{col}"/>')
p = R['primary']
aria = M(f'Excess Faraday-rotation variance of 255 MIGHTEE-POL sources in four redshift bins, flat within errors; the excess slope is '
         f'{p["s_V"] - p["null_mean"]:+.1f} plus or minus {p["null_sd"]:.1f}, against the union growth of {G:.1f} plus or minus {GE:.1f}.')
svg = f'<svg id="mighteegrowthfig" viewBox="0 0 {W} {H}" role="img" aria-label="{aria}">' + ''.join(o) + '</svg>'
open(os.path.join(HERE, 'figure.svg'), 'w', encoding='utf-8').write(svg)
print('wrote entries/223-mightee-growth/figure.svg', len(svg))
