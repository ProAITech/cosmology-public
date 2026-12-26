"""Workbench Entry 242: figure.  Reads results.json and posthoc.json, writes figure.svg (colours from the page's CSS variables):
the excess Delta of DESI quasars at z = 1.6-2.1 (against 0.8-1.5 on the same sky) in every qualifying circle of 22.3 and 34.4 deg,
the rule's line at +0.10, and what the bursts' excess predicts.  Run from the repository root:  python3 entries/242-hcb-quasars/figure.py
"""
import json, os
HERE = os.path.dirname(os.path.abspath(__file__))
R = json.load(open(os.path.join(HERE, 'results.json')))['radii']; P = json.load(open(os.path.join(HERE, 'posthoc.json')))
W, H, x0, x1 = 700, 300, 70, 640
lo, hi = -0.05, 0.45
X = lambda v: x0 + (v - lo) / (hi - lo) * (x1 - x0)
o = []
rows = {'22.3': 70, '34.4': 150}
for r, y in rows.items():
    o.append(f'<text x="{x0 - 8}" y="{y + 4}" text-anchor="end" font-size="11" style="fill:var(--muted)">{r}°</text>')
    o.append(f'<line x1="{x0}" x2="{x1}" y1="{y}" y2="{y}" style="stroke:var(--rule)"/>')
    for ra, dec, D, dH, dL in R[r]['all']:
        o.append(f'<line x1="{X(D):.1f}" x2="{X(D):.1f}" y1="{y - 12}" y2="{y + 12}" style="stroke:var(--accent);stroke-width:1;opacity:0.35"/>')
    near = P[f'{r} deg, nearest Corona Borealis (RA 240, Dec +30)']['Delta']
    o.append(f'<circle cx="{X(near):.1f}" cy="{y}" r="4.5" style="fill:var(--accent)"/>')
o.append(f'<text x="{X(0.01):.1f}" y="{rows["22.3"] - 20}" font-size="11" style="fill:var(--accent)">every circle DESI can reach (dot: Corona Borealis)</text>')
o.append(f'<line x1="{X(0.10):.1f}" x2="{X(0.10):.1f}" y1="40" y2="190" style="stroke:var(--muted);stroke-width:1.4;stroke-dasharray:4 3"/>')
o.append(f'<text x="{X(0.10) + 5:.1f}" y="200" font-size="11" style="fill:var(--muted)">the rule’s line, +0.10</text>')
o.append(f'<rect x="{X(0.37):.1f}" y="40" width="{X(0.45) - X(0.37):.1f}" height="150" style="fill:var(--bad);opacity:0.12"/>')
o.append(f'<text x="{X(0.37) - 4:.1f}" y="54" text-anchor="end" font-size="11" style="fill:var(--bad)">bursts as matter, 90% of their excess</text>')
o.append(f'<text x="{X(0.37) - 4:.1f}" y="68" text-anchor="end" font-size="11" style="fill:var(--bad)">set aside as selection: +0.37 and up →</text>')
o.append(f'<text x="{X(0.37) - 4:.1f}" y="82" text-anchor="end" font-size="11" style="fill:var(--bad)">(all of it as matter: +3 to +7)</text>')
for v in (0, 0.1, 0.2, 0.3, 0.4):
    o.append(f'<text x="{X(v):.1f}" y="226" text-anchor="middle" font-size="11" style="fill:var(--muted)">{"+" if v else ""}{v:g}</text>')
o.append(f'<text x="{(x0 + x1) / 2:.1f}" y="{H - 40}" text-anchor="middle" font-size="12" style="fill:var(--muted)">excess of quasars at z = 1.6–2.1 over those at 0.8–1.5, in a circle of the bursts’ radius</text>')
aria = (f"In all {R['22.3']['circles']} circles of 22.3 degrees and {R['34.4']['circles']} of 34.4 degrees that DESI reaches, the excess of quasars at "
        f"z 1.6 to 2.1 lies between {R['22.3']['min_Delta']:.3f} and {R['22.3']['max_Delta']:.3f}; a matter overdensity behind the burst cluster predicts +0.37 or more.")
svg = f'<svg id="hcbfig" viewBox="0 0 {W} {H}" role="img" aria-label="{aria}">' + ''.join(o) + '</svg>'
open(os.path.join(HERE, 'figure.svg'), 'w', encoding='utf-8').write(svg); print('wrote', len(svg))
