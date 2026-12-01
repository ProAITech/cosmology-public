"""Entry 193: figure.  Reads results.json (the frozen run) and writes figure.svg, an inline SVG for the Workbench.

Left: excess RM variance (V minus the rotated-null mean, +-1 null sd) of field sight lines against their distance from the nearest
bright source (0.3 Jy or more), in the profile ranges 1.5-4-8-15-30 arcmin; the decision range P (1.5-8') as a wider accent bar.
Dashed: the 30 rad^2/m^4 line of the rule.  Red tick: the cluster excess at 0.5-1 R500 (Entry 176, 79.7), for scale.
Right: Entry 176's excess inside R500 and at 0.5-1 R500, as published (rerun) and without sight lines within 8' of a bright source.
Run from the repository root:  .venv/bin/python entries/193-bright-sources/figure.py
"""
import json
import math
import os

HERE = os.path.dirname(os.path.abspath(__file__))
R = json.load(open(os.path.join(HERE, 'results.json'), encoding='utf-8'))
res, cons = R['results'], R['consequence_176']
prof = R['cfg']['profile']
W, H = 700, 300
o = []
m = lambda v: ('%+.0f' % v).replace('-', '−')

# ---- left panel: excess against distance (log axis in arcmin)
x0, x1, y0, y1 = 64, 360, 26, 236
lo, hi = math.log10(1.2), math.log10(36)
vlo, vhi = -30, 120
X = lambda a: x0 + (math.log10(a) - lo) / (hi - lo) * (x1 - x0)
Y = lambda v: y1 - (v - vlo) / (vhi - vlo) * (y1 - y0)
for v in range(-30, 121, 30):
    o.append(f'<line x1="{x0}" x2="{x1}" y1="{Y(v):.1f}" y2="{Y(v):.1f}" style="stroke:var(--rule)"/>')
    o.append(f'<text x="{x0 - 6}" y="{Y(v) + 4:.1f}" text-anchor="end" font-size="11" style="fill:var(--muted)">{m(v) if v else 0}</text>')
for a in (1.5, 4, 8, 15, 30):
    o.append(f'<line x1="{X(a):.1f}" x2="{X(a):.1f}" y1="{y1}" y2="{y1 + 4}" style="stroke:var(--muted)"/>')
    o.append(f'<text x="{X(a):.1f}" y="{y1 + 17}" text-anchor="middle" font-size="11" style="fill:var(--muted)">{a:g}′</text>')
o.append(f'<line x1="{x0}" x2="{x1}" y1="{Y(30):.1f}" y2="{Y(30):.1f}" style="stroke:var(--muted);stroke-dasharray:5 4"/>')
o.append(f'<text x="{x1 - 4}" y="{Y(30) - 5:.1f}" text-anchor="end" font-size="11" style="fill:var(--muted)">rule’s 30 rad²/m⁴</text>')
o.append(f'<line x1="{X(1.5):.1f}" x2="{X(3.0):.1f}" y1="{Y(79.7):.1f}" y2="{Y(79.7):.1f}" style="stroke:var(--bad);stroke-width:2.5"/>')
o.append(f'<text x="{X(3.2):.1f}" y="{Y(79.7) + 4:.1f}" font-size="11" style="fill:var(--bad)">clusters, 0.5–1 R₅₀₀ (Entry 176)</text>')
P = res['P']
o.append(f'<rect x="{X(1.5):.1f}" y="{Y(P["excess"] + P["null_sd"]):.1f}" width="{X(8) - X(1.5):.1f}" height="{Y(P["excess"] - P["null_sd"]) - Y(P["excess"] + P["null_sd"]):.1f}" style="fill:var(--accent);opacity:0.18"/>')
o.append(f'<line x1="{X(1.5):.1f}" x2="{X(8):.1f}" y1="{Y(P["excess"]):.1f}" y2="{Y(P["excess"]):.1f}" style="stroke:var(--accent);stroke-width:2"/>')
for i in range(len(prof) - 1):
    r = res['prof%d' % i]
    xm = math.sqrt(prof[i] * prof[i + 1])
    o.append(f'<line x1="{X(xm):.1f}" x2="{X(xm):.1f}" y1="{Y(r["excess"] - r["null_sd"]):.1f}" y2="{Y(r["excess"] + r["null_sd"]):.1f}" style="stroke:var(--accent);stroke-width:1.5"/>')
    o.append(f'<circle cx="{X(xm):.1f}" cy="{Y(r["excess"]):.1f}" r="4.5" style="fill:var(--accent)"/>')
o.append(f'<text x="{(x0 + x1) / 2:.1f}" y="{H - 8}" text-anchor="middle" font-size="12" style="fill:var(--muted)">distance to the nearest source of 0.3 Jy or more</text>')
o.append(f'<text x="16" y="{(y0 + y1) / 2:.1f}" transform="rotate(-90 16 {(y0 + y1) / 2:.1f})" text-anchor="middle" font-size="11" style="fill:var(--muted)">excess RM variance (rad²/m⁴)</text>')
o.append(f'<text x="{x0 + 6}" y="{y0 + 4}" font-size="12" style="fill:var(--accent);font-weight:700">field sight lines near bright sources</text>')

# ---- right panel: the cluster excess with and without sight lines near bright sources
u0, u1 = 430, 680
vmax = 175
Yr = lambda v: y1 - (v - vlo) / (vmax - vlo) * (y1 - y0)
for v in range(0, 151, 50):
    o.append(f'<line x1="{u0}" x2="{u1}" y1="{Yr(v):.1f}" y2="{Yr(v):.1f}" style="stroke:var(--rule)"/>')
    o.append(f'<text x="{u0 - 6}" y="{Yr(v) + 4:.1f}" text-anchor="end" font-size="11" style="fill:var(--muted)">{v}</text>')
cols = (('as_entry_176', 'var(--muted)', 'all sight lines'), ('without_bright_and_8arcmin', 'var(--accent)', 'none within 8′ of a bright source'))
groups = (('A', 'inside R₅₀₀'), ('A_outer_0.5_1', '0.5–1 R₅₀₀'))
for gi, (key, lab) in enumerate(groups):
    xc = u0 + (gi + 0.5) * (u1 - u0) / 2
    for ci, (ck, col, _) in enumerate(cols):
        r = cons[ck]['ranges'][key]
        xx = xc + (ci - 0.5) * 34
        o.append(f'<line x1="{xx:.1f}" x2="{xx:.1f}" y1="{Yr(r["excess_variance"] - r["null_sd"]):.1f}" y2="{Yr(r["excess_variance"] + r["null_sd"]):.1f}" style="stroke:{col};stroke-width:1.5"/>')
        o.append(f'<circle cx="{xx:.1f}" cy="{Yr(r["excess_variance"]):.1f}" r="4.5" style="fill:{col}"/>')
    o.append(f'<text x="{xc:.1f}" y="{y1 + 17}" text-anchor="middle" font-size="11" style="fill:var(--muted)">{lab}</text>')
for ci, (ck, col, lab) in enumerate(cols):
    o.append(f'<text x="{u0 + 6}" y="{y0 + 4 + 15 * ci}" font-size="11" style="fill:{col};font-weight:{700 if ci else 400}">{lab}</text>')
o.append(f'<text x="{(u0 + u1) / 2:.1f}" y="{H - 8}" text-anchor="middle" font-size="12" style="fill:var(--muted)">eRASS1 clusters (Entry 176’s test)</text>')

a = cons['as_entry_176']['ranges']['A']; b = cons['without_bright_and_8arcmin']['ranges']['A']
aria = (f'Field sight lines 1.5 to 8 arcminutes from bright radio sources show an excess rotation-measure variance of {P["excess"]:.0f} '
        f'plus or minus {P["null_sd"]:.0f} rad squared per metre to the fourth, against a cluster excess of 80 at 0.5 to 1 R500. '
        f'Inside R500 of eRASS1 clusters the excess is {a["excess_variance"]:.0f} with all sight lines and {b["excess_variance"]:.0f} '
        f'without those near bright sources.')
svg = f'<svg id="brightfig" viewBox="0 0 {W} {H}" role="img" aria-label="{aria}">' + ''.join(o) + '</svg>'
open(os.path.join(HERE, 'figure.svg'), 'w', encoding='utf-8').write(svg + '\n')
print(len(svg))
