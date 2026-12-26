"""Workbench Entry 250: figure (Fig. 276). Share of LoTSS sources polarized at 144 MHz near Wen-Han clusters, observed over
expected, in x < 1, 1-2 and 2-4 R500. Filled: expected from field sources beyond 4 R500 (post hoc, posthoc.json); open squares:
the frozen shuffle null (results.json), whose pool includes the depleted sources. Bars: one sd. Writes figure.svg."""
import json, os
HERE = os.path.dirname(os.path.abspath(__file__))
R = json.load(open(os.path.join(HERE, 'results.json'))); P = json.load(open(os.path.join(HERE, 'posthoc.json')))
W, H = 720, 300; x0, x1, y0, y1 = 70, 540, 24, 250
lo, hi = 0.0, 1.4
Y = lambda v: y1 - (min(max(v, lo), hi) - lo) / (hi - lo) * (y1 - y0)
cols = ['A', 'B', 'C']; labs = ['< 1 R₅₀₀', '1–2 R₅₀₀', '2–4 R₅₀₀']
X = lambda j, off: x0 + (j + 0.5) / 3 * (x1 - x0) + off * 26
o = [f'<line x1="{x0}" x2="{x1}" y1="{Y(1):.1f}" y2="{Y(1):.1f}" style="stroke:var(--rule);stroke-width:1.2;stroke-dasharray:4 3"/>',
     f'<line x1="{x0}" x2="{x1}" y1="{Y(0):.1f}" y2="{Y(0):.1f}" style="stroke:var(--rule);stroke-width:1"/>']
for v in (0, 0.5, 1.0):
    o.append(f'<text x="{x0 - 8}" y="{Y(v) + 4:.1f}" text-anchor="end" font-size="11" style="fill:var(--muted)">{v:g}</text>')
for j, lab in enumerate(labs):
    o.append(f'<text x="{X(j, 0):.1f}" y="{y1 + 18}" text-anchor="middle" font-size="11.5" style="fill:var(--muted)">{lab}</text>')
def pt(j, off, v, s, col, shape):
    o.append(f'<line x1="{X(j, off):.1f}" x2="{X(j, off):.1f}" y1="{Y(v - s):.1f}" y2="{Y(v + s):.1f}" style="stroke:{col};stroke-width:2"/>')
    if shape == 'dot':
        o.append(f'<circle cx="{X(j, off):.1f}" cy="{Y(v):.1f}" r="5" style="fill:{col}"/>')
    elif shape == 'ring':
        o.append(f'<circle cx="{X(j, off):.1f}" cy="{Y(v):.1f}" r="4.5" style="fill:var(--bg);stroke:{col};stroke-width:2"/>')
    else:
        o.append(f'<rect x="{X(j, off) - 4.5:.1f}" y="{Y(v) - 4.5:.1f}" width="9" height="9" style="fill:var(--bg);stroke:{col};stroke-width:1.6"/>')
for j, k in enumerate(cols):
    b = P['background'][k]; pt(j, -1, b['ratio'], b['sd'] / b['expected'], 'var(--accent)', 'dot')
    f = R['ranges'][k]; pt(j, -0.35, f['polarized'] / f['expected'], f['null_sd'] / f['expected'], 'var(--accent)', 'sq')
    m = P['members'][k]; pt(j, 0.35, m['ratio'], m['sd'] / m['expected'], 'var(--accent)', 'ring')
    q = P['foreground'][k]; pt(j, 1, q['ratio'], q['sd'] / q['expected'], 'var(--muted)', 'dot')
leg = [('background, field expectation', 'var(--accent)', 'dot'), ('background, frozen shuffle null', 'var(--accent)', 'sq'),
       ('cluster members', 'var(--accent)', 'ring'), ('foreground', 'var(--muted)', 'dot')]
lx = x1 + 22
for i, (name, col, sh) in enumerate(leg):
    yy = y0 + 16 + 22 * i
    if sh == 'dot':
        o.append(f'<circle cx="{lx}" cy="{yy}" r="5" style="fill:{col}"/>')
    elif sh == 'ring':
        o.append(f'<circle cx="{lx}" cy="{yy}" r="4.5" style="fill:var(--bg);stroke:{col};stroke-width:2"/>')
    else:
        o.append(f'<rect x="{lx - 4.5}" y="{yy - 4.5}" width="9" height="9" style="fill:var(--bg);stroke:{col};stroke-width:1.6"/>')
    o.append(f'<text x="{lx + 10}" y="{yy + 4}" font-size="11" style="fill:var(--muted)">{name}</text>')
o.append(f'<text transform="translate(18,{(y0 + y1) / 2:.0f}) rotate(-90)" text-anchor="middle" font-size="11" style="fill:var(--muted)">polarized at 144 MHz, observed / expected</text>')
B = P['background']
aria = ('Share of LoTSS sources behind Wen-Han clusters that stay polarized at 144 MHz, observed over expected from field sources: ' +
        f"inside R500 {B['A']['ratio']:.2f}, at 1 to 2 R500 {B['B']['ratio']:.2f}, at 2 to 4 R500 {B['C']['ratio']:.2f}; foreground sources "
        f"{P['foreground']['A']['ratio']:.2f}, {P['foreground']['B']['ratio']:.2f}, {P['foreground']['C']['ratio']:.2f}.")
svg = f'<svg id="lofardepolfig" viewBox="0 0 {W} {H}" role="img" aria-label="{aria}">' + ''.join(o) + '</svg>'
open(os.path.join(HERE, 'figure.svg'), 'w', encoding='utf-8').write(svg); print('wrote figure.svg', len(svg))
