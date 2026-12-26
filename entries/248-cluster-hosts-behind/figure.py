"""Workbench Entry 248: figure (Fig. 274). Excess RM variance (V minus the rotated-cluster mean, with its spread) inside R500,
at 1-2 and 2-4 R500, for background radio-galaxy hosts (this entry), Entry 180's background quasars, both together, and
(inside R500 only, post hoc with a pooled null) hosts at the cluster's redshift. Run from the repository root; writes figure.svg."""
import json, os
HERE = os.path.dirname(os.path.abspath(__file__)); ROOT = os.path.dirname(os.path.dirname(HERE))
R = json.load(open(os.path.join(HERE, 'results.json')))
Q = json.load(open(os.path.join(ROOT, 'entries', '180-cluster-faraday-background', 'results.json')))
series = [('background hosts (this entry)', R['ranges'], 'var(--accent)'),
          ('background quasars (Entry 180)', Q['ranges'], 'var(--muted)'),
          ('both together', R['reported_only']['with_entry180_quasars'], 'var(--good)')]
W, H = 720, 320; x0, x1, y0, y1 = 80, 700, 30, 250
vals = [s[1][k]['excess_variance'] + sg * s[1][k]['null_sd'] for s in series for k in 'ABC' for sg in (-1, 1)]
M = json.load(open(os.path.join(HERE, 'posthoc.json')))['members_inside_R500']; vals += [M['excess_variance'] + M['null_sd'], M['excess_variance'] - M['null_sd']]
lo, hi = min(vals + [0]) - 20, max(vals) + 20
Y = lambda v: y1 - (v - lo) / (hi - lo) * (y1 - y0)
o = [f'<line x1="{x0}" x2="{x1}" y1="{Y(0):.1f}" y2="{Y(0):.1f}" style="stroke:var(--rule);stroke-width:1.2"/>']
step = 100 if hi - lo > 400 else 50
v = (int(lo // step) + 1) * step
while v < hi:
    o.append(f'<text x="{x0 - 6}" y="{Y(v) + 4:.1f}" text-anchor="end" font-size="11" style="fill:var(--muted)">{str(v).replace("-", "−")}</text>')
    o.append(f'<line x1="{x0}" x2="{x1}" y1="{Y(v):.1f}" y2="{Y(v):.1f}" style="stroke:var(--rule);stroke-width:0.4"/>'); v += step
groups = [('A', 'inside R₅₀₀'), ('B', '1–2 R₅₀₀'), ('C', '2–4 R₅₀₀')]
gw = (x1 - x0) / 3.6
for gi, (k, lab) in enumerate(groups):
    gx = x0 + gw * (gi + 0.5)
    for si, (name, rr, col) in enumerate(series):
        xx = gx + (si - 1) * 26; e = rr[k]['excess_variance']; sd = rr[k]['null_sd']
        o.append(f'<line x1="{xx:.1f}" x2="{xx:.1f}" y1="{Y(e - sd):.1f}" y2="{Y(e + sd):.1f}" style="stroke:{col};stroke-width:2"/>')
        o.append(f'<circle cx="{xx:.1f}" cy="{Y(e):.1f}" r="5" style="fill:{col}"/>')
        o.append(f'<text x="{xx:.1f}" y="{y1 + 14}" text-anchor="middle" font-size="9" style="fill:var(--muted)">{rr[k]["n"]}</text>')
    o.append(f'<text x="{gx:.1f}" y="{y1 + 30}" text-anchor="middle" font-size="11" style="fill:var(--muted)">{lab}</text>')
mx = x0 + gw * 3.15; e = M['excess_variance']; sd = M['null_sd']
o.append(f'<line x1="{mx:.1f}" x2="{mx:.1f}" y1="{Y(e - sd):.1f}" y2="{Y(e + sd):.1f}" style="stroke:var(--bad);stroke-width:2"/>')
o.append(f'<rect x="{mx - 5:.1f}" y="{Y(e) - 5:.1f}" width="10" height="10" style="fill:var(--bad)"/>')
o.append(f'<text x="{mx:.1f}" y="{y1 + 14}" text-anchor="middle" font-size="9" style="fill:var(--muted)">{M["n"]}</text>')
o.append(f'<text x="{mx:.1f}" y="{y1 + 30}" text-anchor="middle" font-size="11" style="fill:var(--muted)">members (post hoc)</text>')
for si, (name, _, col) in enumerate(series + [('hosts at the cluster redshift', None, 'var(--bad)')]):
    o.append(f'<circle cx="{x0 + 10 + si * 160}" cy="{H - 22}" r="4" style="fill:{col}"/><text x="{x0 + 18 + si * 160}" y="{H - 18}" font-size="10" style="fill:var(--muted)">{name}</text>')
o.append(f'<text x="{x0}" y="{y0 - 10}" font-size="11" style="fill:var(--muted)">excess RM variance over rotated clusters (rad²/m⁴); numbers: sight lines</text>')
A = R['ranges']['A']
aria = (f"Excess rotation-measure variance around clusters for background radio-galaxy hosts: inside R500 {A['excess_variance']:.0f} plus or minus "
        f"{A['null_sd']:.0f} rad squared per metre to the fourth from {A['n']} sight lines, t = {A['t']:.1f}; compared with Entry 180's background quasars, both together, and hosts at the cluster redshift.")
svg = f'<svg id="hostsfig" viewBox="0 0 {W} {H}" role="img" aria-label="{aria}">' + ''.join(o) + '</svg>'
open(os.path.join(HERE, 'figure.svg'), 'w', encoding='utf-8').write(svg); print('wrote figure.svg', len(svg))
