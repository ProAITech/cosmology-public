"""Workbench Entry 240: figure.  Reads entries/240-quasar-groups/results.json and writes figure.svg (inline SVG, colours from the
page's CSS variables): for each of the 57 groups used, the independent DESI excess (N/E - 1 minus its placements' mean, with the
placements' sd) against the group's SDSS contrast; the Huge-LQG, the Clowes-Campusano group and U1.11 marked; the stack; the line a
real structure would follow (rho = 1) and the standard model's expectation (rho = 0.027).
Run from the repository root:  python3 entries/240-quasar-groups/figure.py
"""
import json, os
HERE = os.path.dirname(os.path.abspath(__file__))
R = json.load(open(os.path.join(HERE, 'results.json')))
U = [g for g in R['groups'] if g.get('null_sd')]
W, H, x0, x1, y0, y1 = 700, 360, 70, 560, 24, 300
xmax, ylo, yhi = 4.5, -0.6, 2.4
X = lambda v: x0 + v / xmax * (x1 - x0)
Y = lambda v: y1 - (v - ylo) / (yhi - ylo) * (y1 - y0)
o = []
for v in (-0.5, 0, 0.5, 1.0, 1.5, 2.0):
    o.append(f'<line x1="{x0}" x2="{x1}" y1="{Y(v):.1f}" y2="{Y(v):.1f}" style="stroke:var(--rule)"/>')
    lab = (f'{v:+.1f}' if v else '0').replace('-', '−')
    o.append(f'<text x="{x0 - 8}" y="{Y(v) + 4:.1f}" text-anchor="end" font-size="11" style="fill:var(--muted)">{lab}</text>')
for v in range(0, 5):
    o.append(f'<text x="{X(v):.1f}" y="{y1 + 16}" text-anchor="middle" font-size="11" style="fill:var(--muted)">{"+" if v else ""}{v}</text>')
o.append(f'<line x1="{X(0):.1f}" y1="{Y(0):.1f}" x2="{X(yhi):.1f}" y2="{Y(yhi):.1f}" style="stroke:var(--bad);stroke-width:1.6;stroke-dasharray:5 3"/>')
o.append(f'<text x="{X(1.55):.1f}" y="{Y(2.05):.1f}" font-size="11" style="fill:var(--bad)">a real structure (ρ = 1)</text>')
rl = R['stack']['rho_LCDM']
o.append(f'<line x1="{X(0):.1f}" y1="{Y(0):.1f}" x2="{X(xmax):.1f}" y2="{Y(rl * xmax):.1f}" style="stroke:var(--good);stroke-width:1.6"/>')
o.append(f'<text x="{X(3.0):.1f}" y="{Y(rl * 3.0) - 8:.1f}" font-size="11" style="fill:var(--good)">standard model (ρ = {rl:.3f})</text>')
key = {(n, round(z, 3)): name for name, n, z in (('Huge-LQG', 73, 1.269), ('CCLQG', 34, 1.282), ('U1.11', 38, 1.111))}
for g in U:
    ex = g['N'] / g['E'] - 1 - g['null_mean']; s = g['null_sd']; nm = key.get((g['n'], round(g['z'], 3)))
    col = 'var(--accent)' if nm else 'var(--muted)'; xs = min(g['delta_sdss'], xmax - 0.05)
    o.append(f'<line x1="{X(xs):.1f}" x2="{X(xs):.1f}" y1="{Y(max(ex - s, ylo)):.1f}" y2="{Y(min(ex + s, yhi)):.1f}" style="stroke:{col};opacity:{1 if nm else 0.45}"/>')
    o.append(f'<circle cx="{X(xs):.1f}" cy="{Y(ex):.1f}" r="{4.5 if nm else 2.6}" style="fill:{col};opacity:{1 if nm else 0.6}"/>')
    if nm:
        o.append(f'<text x="{X(xs) + 7:.1f}" y="{Y(ex) - 7:.1f}" font-size="11" style="fill:var(--accent)">{nm}</text>')
S = R['stack']; ex = S['Delta'] - S['null_mean']
o.append(f'<rect x="{X(S["delta_sdss"]) - 6:.1f}" y="{Y(ex) - 6:.1f}" width="12" height="12" style="fill:var(--accent);stroke:var(--surface);stroke-width:1.5"/>')
o.append(f'<text x="{X(S["delta_sdss"]) + 10:.1f}" y="{Y(ex) + 20:.1f}" font-size="11" style="fill:var(--accent)">all 57: ρ = {S["rho"]:.3f} (95% below {S["rho_upper95"]:.3f})</text>')
o.append(f'<text x="{(x0 + x1) / 2:.1f}" y="{H - 22}" text-anchor="middle" font-size="12" style="fill:var(--muted)">contrast of the group in SDSS (the quasars that defined it)</text>')
o.append(f'<text x="16" y="{(y0 + y1) / 2:.1f}" text-anchor="middle" font-size="12" transform="rotate(-90 16 {(y0 + y1) / 2:.1f})" style="fill:var(--muted)">excess of independent DESI quasars</text>')
aria = (f'For 57 large quasar groups, independent DESI quasars show an excess of {ex:.3f} against an SDSS contrast of {S["delta_sdss"]:.2f}: '
        f'rho = {S["rho"]:.3f}, as the standard model expects ({rl:.3f}); a real structure would give 1. The Huge-LQG shows no excess.')
svg = f'<svg id="lqgfig" viewBox="0 0 {W} {H}" role="img" aria-label="{aria}">' + ''.join(o) + '</svg>'
open(os.path.join(HERE, 'figure.svg'), 'w', encoding='utf-8').write(svg); print('wrote', len(svg))
