"""Workbench Entry 222: figure.  Reads results.json and writes figure.svg (colours from the page's CSS variables).
The share of the sky's odd (latitude-antisymmetric) Faraday rotation made below pulsars, f_o, in three bands of height, with the
bootstrap errors, against the three readings: the rings rising from zero at the disc (Xu & Han's fit), the rings full at the disc,
and all of it made by local gas within 0.3 kpc (f_o = 1).
Run from the repository root:  python3 entries/222-halo-rings-pulsars/figure.py
"""
import json, os
HERE = os.path.dirname(os.path.abspath(__file__))
R = json.load(open(os.path.join(HERE, 'results.json'))); PH = json.load(open(os.path.join(HERE, 'posthoc.json')))
W, H = 720, 320
x0, x1, y0, y1 = 70, 470, 30, 260
hmax = 2.6
X = lambda h: x0 + h / hmax * (x1 - x0)
flo, fhi = -0.2, 1.3
Y = lambda f: y1 - (f - flo) / (fhi - flo) * (y1 - y0)
o = []
for f in (0.0, 0.25, 0.5, 0.75, 1.0, 1.25):
    o.append(f'<line x1="{x0}" x2="{x1}" y1="{Y(f):.1f}" y2="{Y(f):.1f}" style="stroke:var(--rule)"/>')
    o.append(f'<text x="{x0 - 8}" y="{Y(f) + 4:.1f}" text-anchor="end" font-size="11" style="fill:var(--muted)">{f:g}</text>')
for h in (0.0, 0.5, 1.0, 1.5, 2.0, 2.5):
    o.append(f'<text x="{X(h):.1f}" y="{y1 + 16}" text-anchor="middle" font-size="11" style="fill:var(--muted)">{h:g}</text>')
o.append(f'<text x="{(x0 + x1) / 2}" y="{y1 + 34}" text-anchor="middle" font-size="11.5" style="fill:var(--muted)">height of the pulsars above or below the disc, kpc</text>')
o.append(f'<text x="18" y="{(y0 + y1) / 2}" text-anchor="middle" font-size="11.5" transform="rotate(-90 18 {(y0 + y1) / 2})" style="fill:var(--muted)">share of the odd rotation made below them, f<tspan font-style="italic">o</tspan></text>')
B = R['bins']; P = R['predictions']
mid = [0.5 * (b['bin'][0] + b['bin'][1]) for b in B]
styles = dict(linear=('var(--good)', '', 'rings rise from zero (Xu & Han)'), disc=('var(--bad)', 'stroke-dasharray:6 4;', 'rings full at the disc'),
              local=('var(--muted)', 'stroke-dasharray:2 3;', 'local gas within 0.3 kpc'))
for k, (col, dash, lab) in styles.items():
    for b, p in zip(B, P[k]):
        o.append(f'<line x1="{X(b["bin"][0]):.1f}" x2="{X(b["bin"][1]):.1f}" y1="{Y(p):.1f}" y2="{Y(p):.1f}" style="stroke:{col};stroke-width:2;{dash}"/>')
for b, m in zip(B, mid):
    lo, hi = b['fo'] - b['sd_fo'], b['fo'] + b['sd_fo']
    o.append(f'<line x1="{X(m):.1f}" x2="{X(m):.1f}" y1="{Y(max(lo, flo)):.1f}" y2="{Y(min(hi, fhi)):.1f}" style="stroke:var(--accent);stroke-width:2"/>')
    o.append(f'<circle cx="{X(m):.1f}" cy="{Y(min(max(b["fo"], flo), fhi)):.1f}" r="5" style="fill:var(--accent)"/>')
    o.append(f'<text x="{X(m) + 9:.1f}" y="{Y(min(max(b["fo"], flo), fhi)) + 14:.1f}" font-size="10.5" style="fill:var(--muted)">{b["n"]} pulsars</text>')
mx = PH['mixture']['linear']; a = mx['a']
for b, p in zip(B, P['linear']):
    v = a + (1 - a) * p
    o.append(f'<line x1="{X(b["bin"][0]):.1f}" x2="{X(b["bin"][1]):.1f}" y1="{Y(v):.1f}" y2="{Y(v):.1f}" style="stroke:var(--accent);stroke-width:1.2;opacity:0.7"/>')
lx = 495
o.append(f'<circle cx="{lx + 8}" cy="{y0 + 10}" r="5" style="fill:var(--accent)"/><text x="{lx + 22}" y="{y0 + 14}" font-size="11.5" style="fill:var(--ink)">pulsars, ± 1 sd (bootstrap)</text>')
for i, (k, (col, dash, lab)) in enumerate(styles.items()):
    y = y0 + 38 + 24 * i
    o.append(f'<line x1="{lx}" x2="{lx + 16}" y1="{y}" y2="{y}" style="stroke:{col};stroke-width:2;{dash}"/><text x="{lx + 22}" y="{y + 4}" font-size="11.5" style="fill:var(--ink)">{lab}</text>')
yk = y0 + 38 + 24 * 3
o.append(f'<line x1="{lx}" x2="{lx + 16}" y1="{yk}" y2="{yk}" style="stroke:var(--accent);stroke-width:1.2;opacity:0.7"/><text x="{lx + 22}" y="{yk + 4}" font-size="11.5" style="fill:var(--ink)">post hoc: {a:.2f} local + rings rising</text>')
chi = R.get('chi2', {})
for i, k in enumerate(('linear', 'disc', 'local')):
    if k in chi:
        o.append(f'<text x="{lx}" y="{y0 + 150 + 18 * i}" font-size="11.5" style="fill:var(--muted)">χ² {styles[k][2].split(" (")[0]}: {chi[k]:.0f}</text>')
o.append(f'<text x="{lx}" y="{y0 + 150 + 18 * 3}" font-size="11.5" style="fill:var(--muted)">(3 bands; 99.9% bound 16.3)</text>')
svg_text = ''.join(o).replace('>-', '>−')
fo_txt = ', '.join(f'{b["fo"]:.2f} ± {b["sd_fo"]:.2f}' for b in B).replace('-', '−')
aria = (f'The share of the odd Faraday rotation made below pulsars in three height bands: {fo_txt}, against the predictions of the rings '
        f'rising from zero at the disc, the rings full at the disc, and local gas. None fits; post hoc, a local share of {a:.2f} plus rings rising from zero fits.')
svg = f'<svg id="ringprofilefig" viewBox="0 0 {W} {H}" role="img" aria-label="{aria}">' + svg_text + '</svg>'
open(os.path.join(HERE, 'figure.svg'), 'w', encoding='utf-8').write(svg)
print('wrote entries/222-halo-rings-pulsars/figure.svg', len(svg))
