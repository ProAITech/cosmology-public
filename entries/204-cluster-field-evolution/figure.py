"""Workbench Entry 204: figure.  Reads results.json beside it and writes figure.svg (inline SVG, page CSS variables).

The rotation excess at 0.5-1 R500 in each redshift bin divided by the constant-field model (w_k times the R0 a constant field fits),
so that a field constant in time at fixed mass is 1 at every redshift: all clusters (accent, the deciding set) and clusters with
M500 >= 1.2e14 (grey), with +-1 sd.  Lines: constant field (1), and Entry 178's hint, a field about 0.2 times as strong
by z ~ 0.46 at equal pressure (beta_B ~ -7, red dashed).
Run from the repository root:  python3 entries/204-cluster-field-evolution/figure.py
"""
import json, math, os
HERE = os.path.dirname(os.path.abspath(__file__))
R = json.load(open(os.path.join(HERE, 'results.json'), encoding='utf-8'))


def norm(bins):
    A = [b['A'] for b in bins]; sd = [b['null_sd'] for b in bins]; w = [b['w'] for b in bins]
    R0 = sum(a * f / s ** 2 for a, f, s in zip(A, w, sd)) / sum(f * f / s ** 2 for f, s in zip(w, sd))
    return [(b['z_mean'], a / (R0 * f), s / (R0 * f)) for b, a, f, s in zip(bins, A, w, sd)]


allp = norm(R['bins']); mas = norm(R['reported']['massive_M500_ge_1p2e14']['bins'])
W, H, x0, x1, y0, y1 = 700, 330, 70, 670, 20, 280
X = lambda z: x0 + (math.log10(1 + z) - math.log10(1.1)) / (math.log10(2.0) - math.log10(1.1)) * (x1 - x0)
ya, yb = -1.0, 3.0
Y = lambda v: y1 - (min(max(v, ya), yb) - ya) / (yb - ya) * (y1 - y0)
o = []
for v in (-1, 0, 1, 2, 3):
    o.append(f'<line x1="{x0}" x2="{x1}" y1="{Y(v):.1f}" y2="{Y(v):.1f}" style="stroke:var(--rule)"/>')
    o.append(f'<text x="{x0 - 8}" y="{Y(v) + 4:.1f}" text-anchor="end" font-size="11" style="fill:var(--muted)">{v:g}</text>'.replace('-', '−'))
for z in (0.1, 0.2, 0.4, 0.6, 0.8, 1.0):
    o.append(f'<text x="{X(z):.1f}" y="{y1 + 16}" text-anchor="middle" font-size="11" style="fill:var(--muted)">{z:g}</text>')
o.append(f'<text x="{(x0 + x1) / 2:.1f}" y="{y1 + 34}" text-anchor="middle" font-size="12" style="fill:var(--muted)">cluster redshift</text>')
o.append(f'<text x="16" y="{(y0 + y1) / 2:.1f}" text-anchor="middle" font-size="12" style="fill:var(--muted)" transform="rotate(-90 16 {(y0 + y1) / 2:.1f})">excess ÷ constant-field model</text>')
o.append(f'<line x1="{x0}" x2="{x1}" y1="{Y(1):.1f}" y2="{Y(1):.1f}" style="stroke:var(--ink);stroke-width:1.5"/>')
o.append(f'<text x="{x1 - 4}" y="{Y(1) - 6:.1f}" text-anchor="end" font-size="11" style="fill:var(--ink)">field constant in time</text>')
# Entry 178's hint: beta_B ~ -7, normalized to 1 at z = 0.19
pts = []
for k in range(41):
    z = 0.1 + k * 0.9 / 40
    pts.append(f'{X(z):.1f},{Y(((1 + z) / 1.19) ** (2 * -7.2)):.1f}')
o.append(f'<polyline points="{" ".join(pts)}" style="fill:none;stroke:var(--bad);stroke-width:2;stroke-dasharray:6 4"/>')
o.append(f'<text x="{X(0.42):.1f}" y="{Y(0.05) + 16:.1f}" font-size="11" style="fill:var(--bad)">Entry 178’s hint (β_B ≈ −7)</text>')
for pts_, col, dx, r in ((mas, 'var(--muted)', 6, 4.0), (allp, 'var(--accent)', -6, 4.8)):
    for z, v, s in pts_:
        o.append(f'<line x1="{X(z) + dx:.1f}" x2="{X(z) + dx:.1f}" y1="{Y(v - s):.1f}" y2="{Y(v + s):.1f}" style="stroke:{col};stroke-width:2"/>')
        o.append(f'<circle cx="{X(z) + dx:.1f}" cy="{Y(v):.1f}" r="{r}" style="fill:{col}"/>')
o.append(f'<text x="{x0 + 10}" y="{y0 + 14}" font-size="11.5" style="fill:var(--accent)">● all clusters (decides)</text>')
o.append(f'<text x="{x0 + 10}" y="{y0 + 30}" font-size="11.5" style="fill:var(--muted)">● M500 ≥ 1.2 × 10¹⁴ M☉ (reported)</text>')
F = R['fit']
aria = (f'Cluster Faraday excess divided by a constant-field model in four redshift bins to z = 1: consistent with a field constant in time '
        f'(beta_B = {F["beta"]:+.2f}, 95% {F["lo95"]:.1f} to {F["hi95"]:+.1f}), and far from Entry 178’s hint of a much weaker field at z 0.46.')
svg = (f'<svg id="clusterevolfig" viewBox="0 0 {W} {H}" role="img" aria-label="{aria}" xmlns="http://www.w3.org/2000/svg" '
       f'font-family="var(--sans, system-ui, sans-serif)">' + ''.join(o) + '</svg>')
assert 'NaN' not in svg and 'nan' not in svg and 'e+' not in svg
open(os.path.join(HERE, 'figure.svg'), 'w', encoding='utf-8').write(svg + '\n')
print('wrote figure.svg', len(svg), [tuple(round(v, 2) for v in p) for p in allp], [tuple(round(v, 2) for v in p) for p in mas])
