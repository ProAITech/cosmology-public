"""Workbench Entry 230: figure.  A: the three pair statistics (Z, self-normalised sums of rotation-measure products) against
their nulls from 500 rotated cluster lists (light bar 2.5-97.5%, dark +-1 sd).  B: 95% bounds on currents from this inquiry,
by the structure they would thread, against Peratt's range (shaded).  Writes figure.svg with the page's CSS variables.
Run from the repository root:  .venv/bin/python -I entries/230-cluster-currents/figure.py
"""
import json, math, os, sys
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
R = json.load(open(os.path.join(HERE, 'results.json')))
M = lambda s: s.replace('-', '−')
nullf = os.path.join(HERE, 'nulls.json')
if not os.path.exists(nullf):
    import cluster_currents as cc
    D = cc.sightlines(True); cl, _ = cc.clusters(); real, rot = cc.rotations(D, cl, cc.CFG['nrot'], cc.CFG['seed'])
    N = [cc.stat(D['d'], r['i'], r['j'], r['dth'], r['ins']) for r in rot]
    json.dump({k: [n[k] for n in N] for k in ('opp', 'all', 'same')}, open(nullf, 'w'))
NU = json.load(open(nullf))
W, H = 720, 324; o = []
# ---- panel A
x0, x1 = 120, 330; lo, hi = -3.0, 7.0
X = lambda v: x0 + (v - lo) / (hi - lo) * (x1 - x0)
rows = [('opp', 'opposite sides', 'current: negative'), ('all', 'all pairs', 'ordered field: positive'), ('same', 'same side', 'reported')]
for r_, (k, lab, sub) in enumerate(rows):
    y = 70 + r_ * 62; v = np.array([a for a in NU[k] if a is not None and np.isfinite(a)])
    q = np.quantile(v, [0.025, 0.975]); m, s = v.mean(), v.std(ddof=1)
    o.append(f'<rect x="{X(q[0]):.1f}" y="{y - 7}" width="{X(q[1]) - X(q[0]):.1f}" height="14" style="fill:var(--muted);opacity:0.15"/>')
    o.append(f'<rect x="{X(m - s):.1f}" y="{y - 7}" width="{X(m + s) - X(m - s):.1f}" height="14" style="fill:var(--muted);opacity:0.3"/>')
    o.append(f'<line x1="{X(m):.1f}" x2="{X(m):.1f}" y1="{y - 9}" y2="{y + 9}" style="stroke:var(--muted);stroke-width:1.2"/>')
    Z = R['evaluation'][k]['Z']; t = R['evaluation'][k]['t']
    o.append(f'<circle cx="{X(Z):.1f}" cy="{y}" r="5.5" style="fill:var(--accent)"/>')
    o.append(f'<text x="{X(Z) + 9:.1f}" y="{y - 9}" font-size="10.5" style="fill:var(--accent)">t = {M(f"{t:+.2f}")}</text>')
    o.append(f'<text x="{x0 - 8}" y="{y + 1}" text-anchor="end" font-size="11" style="fill:var(--ink)">{lab}</text>')
    o.append(f'<text x="{x0 - 8}" y="{y + 14}" text-anchor="end" font-size="9.5" style="fill:var(--muted)">{sub}</text>')
yb = 70 + 3 * 62 - 22
o.append(f'<line x1="{X(0):.1f}" x2="{X(0):.1f}" y1="52" y2="{yb}" style="stroke:var(--muted);stroke-dasharray:3 3"/>')
o.append(f'<line x1="{x0}" x2="{x1}" y1="{yb}" y2="{yb}" style="stroke:var(--muted)"/>')
for v in (-2, 0, 2, 4, 6):
    o.append(f'<text x="{X(v):.1f}" y="{yb + 15}" text-anchor="middle" font-size="11" style="fill:var(--muted)">{M(str(v))}</text>')
o.append(f'<text x="{(x0 + x1) / 2:.1f}" y="{yb + 32}" text-anchor="middle" font-size="11.5" style="fill:var(--muted)">Z = Σp / √Σp²</text>')
o.append('<text x="16" y="22" font-size="12.5" style="fill:var(--ink)">A · pairs inside R500, against rotated clusters</text>')
# ---- panel B
bx0, bx1 = 540, 706; L0, L1 = 15.0, 19.5
U = lambda v: bx0 + (math.log10(v) - L0) / (L1 - L0) * (bx1 - bx0)
bars = [('Milky Way, pole to pole', 1.5e16), ('poles of 117 galaxies (221)', 8.7e16), ('filaments, to denser end (195)', 2e17),
        ('Fermi bubbles (197)', 3.4e17), ('clusters (this entry)', R['bounds']['current_95_1e17A'] * 1e17),
        ('spirals, tied to spin (60)', 6e17), ('A3667–A3651 filament (212)', 1.0e18)]
o.append(f'<rect x="{U(1e17):.1f}" y="44" width="{U(1e19) - U(1e17):.1f}" height="{len(bars) * 26 + 6}" style="fill:var(--bad);opacity:0.10"/>')
o.append(f'<text x="{(U(1e17) + bx1) / 2:.1f}" y="{50 + len(bars) * 26 + 16}" text-anchor="middle" font-size="10" style="fill:var(--bad)">Peratt’s range</text>')
for r_, (lab, v) in enumerate(bars):
    y = 58 + r_ * 26; me = 'this' in lab
    o.append(f'<line x1="{bx0}" x2="{U(v):.1f}" y1="{y}" y2="{y}" style="stroke:{"var(--accent)" if me else "var(--muted)"};stroke-width:{6 if me else 4};opacity:{1 if me else 0.6}"/>')
    o.append(f'<text x="{bx0 - 8}" y="{y + 4}" text-anchor="end" font-size="10.5" style="fill:{"var(--accent)" if me else "var(--ink)"}">{lab}</text>')
yb2 = 58 + len(bars) * 26 + 22
o.append(f'<line x1="{bx0}" x2="{bx1}" y1="{yb2}" y2="{yb2}" style="stroke:var(--muted)"/>')
for e in (15, 16, 17, 18, 19):
    o.append(f'<text x="{U(10.0 ** e):.1f}" y="{yb2 + 15}" text-anchor="middle" font-size="11" style="fill:var(--muted)">10<tspan dy="-5" font-size="8">{e}</tspan></text>')
o.append(f'<text x="{(bx0 + bx1) / 2:.1f}" y="{yb2 + 32}" text-anchor="middle" font-size="11.5" style="fill:var(--muted)">95% bound on the current (A)</text>')
o.append('<text x="372" y="22" font-size="12.5" style="fill:var(--ink)">B · currents bounded so far</text>')
o.append(f'<text x="16" y="{H - 6}" font-size="10" style="fill:var(--muted)">A: dot, the real pairs; light bar 2.5–97.5% of the null, dark ±1 sd. B: bounds at each entry’s assumed gas density; the filament bound is at the SZ density.</text>')
ev = R['evaluation']; b = R['bounds']
aria = M(f'Entry 230. Rotation-measure products of sight-line pairs inside R500 of 86 clusters. Opposite pairs t = {ev["opp"]["t"]:+.2f}, all pairs t = {ev["all"]["t"]:+.2f}, '
         f'same-side pairs t = {ev["same"]["t"]:+.2f}: no current and no ordered field. 95% bounds: a current below {b["current_95_1e17A"]:.1f} times 10 to the 17 amperes '
         f'through each cluster, an ordered field below {b["coherent_95_uG"]:.2f} microgauss. Beside it, the inquiry\'s other current bounds, all below or at the low end of Peratt\'s range.')
svg = f'<svg id="clustercurrentsfig" viewBox="0 0 {W} {H}" role="img" aria-label="{aria}">' + ''.join(o) + '</svg>'
open(os.path.join(HERE, 'figure.svg'), 'w', encoding='utf-8').write(svg); print('wrote', len(svg))
