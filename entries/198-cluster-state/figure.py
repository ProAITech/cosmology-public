"""Workbench Entry 198: figure.  Reads results.json beside it and writes figure.svg (inline SVG, page CSS variables).

Rows: the difference Delta in rotation-measure variance (rad^2/m^4) between sources near disturbed and near relaxed clusters,
for the frozen test (within R500), the other ranges, and the reported variants; bar = +-1 sd of the random splits, centred on
Delta minus the splits' mean.  Shaded beyond +-105.5: a 3:1 split of Entry 176's excess.  Below: each half's excess within
R500 over its own rotated clusters.
Run from the repository root:  python3 entries/198-cluster-state/figure.py
"""
import json, os
HERE = os.path.dirname(os.path.abspath(__file__))
R = json.load(open(os.path.join(HERE, 'results.json'), encoding='utf-8'))
MINUS = lambda s: str(s).replace('-', '−')
rows = []
D = R['delta']
rows.append(('within R500 (frozen)', D['A'], 'var(--accent)', 'big'))
rows.append(('  0.5–1 R500', D['A_out'], 'var(--accent)', 'rep'))
rows.append(('  inside 0.5 R500', D['A_in'], 'var(--accent)', 'rep'))
rows.append(('  1–2 R500', D['B'], 'var(--accent)', 'rep'))
rp = R['reported']
for key, lab in (('optical_centre_offset', '  offset from the optical centre'), ('precise_xray_centres', '  X-ray position error below 0.1 θ500'),
                 ('fixed_threshold_0.1', '  fixed threshold, offset above 0.1 θ500'), ('z_below_0.3', '  clusters at z below 0.3')):
    rows.append((lab, rp[key], 'var(--accent)', 'rep'))
H2 = R['halves_vs_rotations']
W, x0, x1, y0, dy = 700, 300, 670, 40, 23
lo, hi = -250, 250
X = lambda v: x0 + (min(max(v, lo), hi) - lo) / (hi - lo) * (x1 - x0)
y1 = y0 + dy * len(rows)
o = [f'<rect x="{X(105.5):.1f}" y="{y0 - 8}" width="{X(hi) - X(105.5):.1f}" height="{y1 - y0 + 8}" style="fill:var(--bad);opacity:0.08"/>',
     f'<rect x="{X(lo):.1f}" y="{y0 - 8}" width="{X(-105.5) - X(lo):.1f}" height="{y1 - y0 + 8}" style="fill:var(--bad);opacity:0.08"/>']
for v in (-200, -100, 0, 100, 200):
    o.append(f'<line x1="{X(v):.1f}" x2="{X(v):.1f}" y1="{y0 - 8}" y2="{y1}" style="stroke:var(--rule)"/>')
    o.append(f'<text x="{X(v):.1f}" y="{y1 + 15}" text-anchor="middle" font-size="11" style="fill:var(--muted)">{MINUS(v)}</text>')
o.append(f'<line x1="{X(0):.1f}" x2="{X(0):.1f}" y1="{y0 - 8}" y2="{y1}" style="stroke:var(--good);stroke-width:1.2"/>')
o.append(f'<text x="{X(170):.1f}" y="{y0 - 14}" text-anchor="middle" font-size="10.5" style="fill:var(--bad)">disturbed 3× relaxed</text>')
o.append(f'<text x="{X(-170):.1f}" y="{y0 - 14}" text-anchor="middle" font-size="10.5" style="fill:var(--bad)">relaxed 3× disturbed</text>')
for i, (lab, T, col, kind) in enumerate(rows):
    y = y0 + dy * (i + 0.5)
    m, s = T['delta'] - T['null_mean'], T['null_sd']
    o.append(f'<text x="{x0 - 10}" y="{y + 4:.1f}" text-anchor="end" font-size="11.5" style="fill:{"var(--ink)" if kind == "big" else "var(--muted)"}">{lab.strip()}</text>')
    o.append(f'<line x1="{X(m - s):.1f}" x2="{X(m + s):.1f}" y1="{y:.1f}" y2="{y:.1f}" style="stroke:{col};stroke-width:2"/>')
    o.append(f'<circle cx="{X(m):.1f}" cy="{y:.1f}" r="{5.5 if kind == "big" else 3.8}" style="fill:{col}"/>')
o.append(f'<text x="{(x0 + x1) / 2:.1f}" y="{y1 + 32}" text-anchor="middle" font-size="12" style="fill:var(--muted)">Δ variance, disturbed minus relaxed (rad²/m⁴); bars ±1 sd of 1,000 random splits</text>')
# halves
top = y1 + 62; lo2, hi2 = 0, 160
X2 = lambda v: x0 + (min(max(v, lo2), hi2) - lo2) / (hi2 - lo2) * (x1 - x0)
for v in (0, 40, 80, 120, 160):
    o.append(f'<line x1="{X2(v):.1f}" x2="{X2(v):.1f}" y1="{top - 8}" y2="{top + 4 * dy}" style="stroke:var(--rule)"/>')
    o.append(f'<text x="{X2(v):.1f}" y="{top + 4 * dy + 15}" text-anchor="middle" font-size="11" style="fill:var(--muted)">{v}</text>')
k = 0
for name in ('disturbed', 'relaxed'):
    for rng, lab in (('A', 'within R500'), ('A_out', '0.5–1 R500')):
        T = H2[name][rng]; y = top + dy * (k + 0.5); k += 1
        o.append(f'<text x="{x0 - 10}" y="{y + 4:.1f}" text-anchor="end" font-size="11.5" style="fill:var(--ink)">{name}, {lab}</text>')
        o.append(f'<line x1="{X2(T["excess_variance"] - T["null_sd"]):.1f}" x2="{X2(T["excess_variance"] + T["null_sd"]):.1f}" y1="{y:.1f}" y2="{y:.1f}" style="stroke:var(--accent);stroke-width:2"/>')
        o.append(f'<circle cx="{X2(T["excess_variance"]):.1f}" cy="{y:.1f}" r="4.5" style="fill:{"var(--accent)" if name == "disturbed" else "var(--surface)"};stroke:var(--accent);stroke-width:1.6"/>')
o.append(f'<text x="{(x0 + x1) / 2:.1f}" y="{top + 4 * dy + 34}" text-anchor="middle" font-size="12" style="fill:var(--muted)">excess over each half’s rotated clusters (rad²/m⁴), ±1 sd</text>')
H = top + 4 * dy + 44
A = D['A']
aria = (f'Faraday rotation variance near disturbed minus relaxed eRASS1 clusters: {A["delta"] - A["null_mean"]:.0f} plus or minus {A["null_sd"]:.0f} rad2/m4 within R500, '
        f'no significant difference; every variant leans to disturbed clusters. Disturbed clusters carry an excess of {H2["disturbed"]["A"]["excess_variance"]:.0f}, '
        f'relaxed {H2["relaxed"]["A"]["excess_variance"]:.0f}.')
svg = (f'<svg id="clusterstatefig" viewBox="0 0 {W} {H}" role="img" aria-label="{aria}" xmlns="http://www.w3.org/2000/svg" '
       f'font-family="var(--sans, system-ui, sans-serif)">' + ''.join(o) + '</svg>')
assert 'NaN' not in svg and 'nan' not in svg and 'e+' not in svg
open(os.path.join(HERE, 'figure.svg'), 'w', encoding='utf-8').write(svg + '\n')
print('wrote figure.svg', len(svg))
