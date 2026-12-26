"""Workbench Entry 236: figure, written before the result (8 December 2026) and tested on a made-up results file only.
Reads results.json (spin_run.py analyse) and, if present, overlap.json (overlap_check.py analyse); writes figure.svg with the
page's CSS colour variables.  Left: the dipole toward (63, -39) on the true scale, d_true +- sd_true, against 0 and the claim's
D = 0.013, with the northern and southern cameras' d_obs / k.  Right: the chirality correlation of neighbours (amendment 1) by
separation, c_true +- sd_true.  Run from the repository root:
  python3 entries/236-spin-handedness/figure.py [results.json] [overlap.json] [out.svg]"""
import json, os, sys
HERE = os.path.dirname(os.path.abspath(__file__))
rp = sys.argv[1] if len(sys.argv) > 1 else os.path.join(HERE, 'results.json')
op = sys.argv[2] if len(sys.argv) > 2 else os.path.join(HERE, 'overlap.json')
outp = sys.argv[3] if len(sys.argv) > 3 else os.path.join(HERE, 'figure.svg')
R = json.load(open(rp)); O = json.load(open(op)) if os.path.exists(op) else None
W, H = 720, 340
o = []
num = lambda v, d=3: (f'{v:+.{d}f}').replace('-', '−')
# left panel: dipole
lx0, lx1, y0, y1 = 70, 330, 40, 270
k = R['k']; pts = [('all', R['d_true'], R['sd_true'], 'var(--accent)')]
for hemi in ('north', 'south'):
    h = R['reported'][hemi]
    if h.get('d_obs') is not None and h.get('n'):
        sd = R['sd_true'] * (R['called'] / h['n']) ** 0.5
        pts.append((hemi, h['d_obs'] / k, sd, 'var(--muted)'))
vals = [p[1] for p in pts] + [p[1] + 2 * p[2] for p in pts] + [p[1] - 2 * p[2] for p in pts] + [0.0, 0.013]
lo, hi = min(vals) - 0.003, max(vals) + 0.003
Y = lambda v: y1 - (v - lo) / (hi - lo) * (y1 - y0)
for v, lab, col in ((0.0, 'no dipole', 'var(--rule)'), (0.013, 'claim D = 0.013', 'var(--bad)')):
    o.append(f'<line x1="{lx0}" x2="{lx1}" y1="{Y(v):.1f}" y2="{Y(v):.1f}" style="stroke:{col};stroke-width:1.2;stroke-dasharray:{"" if v == 0 else "5 4"}"/>')
    o.append(f'<text x="{lx1}" y="{Y(v) - 5:.1f}" text-anchor="end" font-size="11" style="fill:{col if v else "var(--muted)"}">{lab}</text>')
for i, (lab, v, sd, col) in enumerate(pts):
    x = lx0 + (i + 0.6) * (lx1 - lx0) / (len(pts) + 0.4)
    o.append(f'<line x1="{x:.1f}" x2="{x:.1f}" y1="{Y(v - 2 * sd):.1f}" y2="{Y(v + 2 * sd):.1f}" style="stroke:{col};stroke-width:1.2"/>')
    o.append(f'<line x1="{x:.1f}" x2="{x:.1f}" y1="{Y(v - sd):.1f}" y2="{Y(v + sd):.1f}" style="stroke:{col};stroke-width:3.5"/>')
    o.append(f'<circle cx="{x:.1f}" cy="{Y(v):.1f}" r="4.5" style="fill:{col}"/>')
    o.append(f'<text x="{x:.1f}" y="{y1 + 18}" text-anchor="middle" font-size="11" style="fill:var(--muted)">{lab}</text>')
o.append(f'<text x="{(lx0 + lx1) / 2:.0f}" y="24" text-anchor="middle" font-size="12" style="fill:var(--muted)">dipole toward (63°, −39°), true scale</text>')
for v in (lo + 0.003, 0.0, 0.013):
    o.append(f'<text x="{lx0 - 6}" y="{Y(v) + 4:.1f}" text-anchor="end" font-size="10" style="fill:var(--muted)">{num(v)}</text>')
# right panel: chirality correlation
C = {kk: vv for kk, vv in R['reported']['amendment1_chirality_correlation'].items() if kk != 'decision' and kk != '0.783-5.0'}
rx0, rx1 = 420, 690
keys = list(C)
cv = [C[kk]['c_true'] for kk in keys]; cs = [C[kk]['sd_true'] for kk in keys]
lo2 = min([a - 2 * b for a, b in zip(cv, cs)] + [0.0]) - 0.002; hi2 = max([a + 2 * b for a, b in zip(cv, cs)] + [0.0]) + 0.002
Y2 = lambda v: y1 - (v - lo2) / (hi2 - lo2) * (y1 - y0)
o.append(f'<line x1="{rx0}" x2="{rx1}" y1="{Y2(0):.1f}" y2="{Y2(0):.1f}" style="stroke:var(--rule);stroke-width:1.2"/>')
for i, kk in enumerate(keys):
    x = rx0 + (i + 0.5) * (rx1 - rx0) / len(keys); v, sd = C[kk]['c_true'], C[kk]['sd_true']
    o.append(f'<line x1="{x:.1f}" x2="{x:.1f}" y1="{Y2(v - 2 * sd):.1f}" y2="{Y2(v + 2 * sd):.1f}" style="stroke:var(--accent);stroke-width:1.2"/>')
    o.append(f'<line x1="{x:.1f}" x2="{x:.1f}" y1="{Y2(v - sd):.1f}" y2="{Y2(v + sd):.1f}" style="stroke:var(--accent);stroke-width:3.5"/>')
    o.append(f'<circle cx="{x:.1f}" cy="{Y2(v):.1f}" r="4" style="fill:var(--accent)"/>')
    a, b = kk.split('-'); lab = f'{float(a):.1f}–{float(b):g}′'
    o.append(f'<text x="{x:.1f}" y="{y1 + 18}" text-anchor="middle" font-size="10" style="fill:var(--muted)">{lab}</text>')
for v in (lo2 + 0.002, 0.0, hi2 - 0.002):
    o.append(f'<text x="{rx0 - 6}" y="{Y2(v) + 4:.1f}" text-anchor="end" font-size="10" style="fill:var(--muted)">{num(v)}</text>')
o.append(f'<text x="{(rx0 + rx1) / 2:.0f}" y="24" text-anchor="middle" font-size="12" style="fill:var(--muted)">same-hand correlation of neighbours</text>')
if O:
    o.append(f'<text x="{rx1}" y="{H - 12}" text-anchor="end" font-size="11" style="fill:var(--muted)">same galaxies, two cameras: north − south {num(O["north_minus_south_clockwise"])} ± {O["its_sd"]:.3f}</text>')
P = os.path.join(HERE, 'posthoc.json')      # added after the result: what the error bars assume
if os.path.exists(P):
    o.append(f'<text x="{lx0}" y="{H - 12}" font-size="11" style="fill:var(--muted)">scaled with the frozen k = {k:.2f}; 3σ needs k ≥ {json.load(open(P))["k_needed_for_3_sigma"]:.2f}</text>')
aria = (f"Left: the spin-direction dipole toward Shamir's axis on the true scale, {num(R['d_true'])} plus or minus {R['sd_true']:.4f}, "
        f"with the claim at 0.013. Right: the same-hand correlation of neighbouring galaxies by separation.")
svg = f'<svg id="spinfig" viewBox="0 0 {W} {H}" role="img" aria-label="{aria}">' + ''.join(o) + '</svg>'
open(outp, 'w', encoding='utf-8').write(svg); print('wrote', outp, len(svg))
