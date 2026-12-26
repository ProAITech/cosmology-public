"""Workbench Entry 251: figure (Fig. 277). Share of LoTSS sources polarized at 144 MHz near Wen-Han clusters (M500 >= 1e14,
z <= 0.4), observed over expected from field sources, in x < 1, 1-2 and 2-4 R500: the sources with no redshift (this entry,
results.json), Entry 250's sources behind the clusters (entries/250-lofar-depolarization/posthoc.json) and the rotation null of
this entry (mean and spread of 200 turns of the cluster list). Bars: one sd. Writes figure.svg."""
import json, os
HERE = os.path.dirname(os.path.abspath(__file__)); ROOT = os.path.dirname(os.path.dirname(HERE))
R = json.load(open(os.path.join(HERE, 'results.json')))
P0 = json.load(open(os.path.join(ROOT, 'entries', '250-lofar-depolarization', 'posthoc.json')))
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
rn = R['reported_only']['rotation_null']
for j, k in enumerate(cols):
    r = R['ranges'][k]; pt(j, -0.8, r['ratio'], r['sd'] / r['expected'], 'var(--accent)', 'dot')
    b = P0['background'][k]; pt(j, 0, b['ratio'], b['sd'] / b['expected'], 'var(--accent)', 'ring')
    pt(j, 0.8, rn[k]['mean_ratio'], rn[k]['sd_ratio'], 'var(--muted)', 'sq')
leg = [('no redshift (this entry)', 'var(--accent)', 'dot'), ('with redshift, behind (Entry 250)', 'var(--accent)', 'ring'),
       ('clusters turned (null)', 'var(--muted)', 'sq')]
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
G = R['ranges']
aria = ('Share of LoTSS sources with no redshift that stay polarized at 144 MHz near Wen-Han clusters, observed over expected from field sources: '
        f"inside R500 {G['A']['ratio']:.2f}, at 1 to 2 R500 {G['B']['ratio']:.2f}, at 2 to 4 R500 {G['C']['ratio']:.2f}; Entry 250's sources behind the clusters "
        f"{P0['background']['A']['ratio']:.2f}, {P0['background']['B']['ratio']:.2f}, {P0['background']['C']['ratio']:.2f}; clusters turned "
        f"{rn['A']['mean_ratio']:.2f}, {rn['B']['mean_ratio']:.2f}, {rn['C']['mean_ratio']:.2f}.")
svg = f'<svg id="lofarnozfig" viewBox="0 0 {W} {H}" role="img" aria-label="{aria}">' + ''.join(o) + '</svg>'
open(os.path.join(HERE, 'figure.svg'), 'w', encoding='utf-8').write(svg); print('wrote figure.svg', len(svg))
