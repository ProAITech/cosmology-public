"""Workbench Entry 243: figure.  Reads results.json and posthoc.json; writes figure.svg (colours from the page's CSS variables):
H0 from the Milky Way Cepheid anchor alone, EDR3 (published and this code) against DR4 (the frozen fit and its variants), each bar
the anchor's error with the rest of the ladder (1.19 km/s/Mpc) in quadrature, against Planck and the rule's lines.
Run from the repository root:  python3 entries/243-cepheid-dr4/figure.py"""
import json, os, math
HERE = os.path.dirname(os.path.abspath(__file__))
R = json.load(open(os.path.join(HERE, 'results.json'))); P = json.load(open(os.path.join(HERE, 'posthoc.json')))
REST = R['verdict']['rest_err']; M3 = R['M_DR3_same_code']
h0 = lambda M: 73.0 * 10 ** (0.2 * (M - M3)); aerr = lambda H, sM: H * 0.4605 * sM
tot = lambda H, sM: math.hypot(aerr(H, sM), REST)
f3 = P['DR3 same code, the 61 stars']; V = R['variants']
rows = [('EDR3, published (Riess et al. 2021)', 73.0, 1.4, 'bad', False),
        ('EDR3, this code, the 61 stars DR4 keeps', h0(f3['M']), tot(h0(f3['M']), f3['M_err']), 'muted', False),
        ('DR4, the frozen rule (61 stars)', R['verdict']['H0'], tot(R['verdict']['H0'], R['primary']['M_err']), 'accent', True),
        ('DR4, no prior on the offset', V['no prior on zp']['H0'], tot(V['no prior on zp']['H0'], V['no prior on zp']['M_err']), 'accent', False),
        ('DR4, its own selection (66 stars)', V['DR4 own selection (all 74, DR4 GOF <= 12.5)']['H0'],
         tot(V['DR4 own selection (all 74, DR4 GOF <= 12.5)']['H0'], V['DR4 own selection (all 74, DR4 GOF <= 12.5)']['M_err']), 'accent', False),
        ('DR4, errors ×1.95 (post hoc)', P['DR4 errors x 1.95']['verdict']['H0'], tot(P['DR4 errors x 1.95']['verdict']['H0'], P['DR4 errors x 1.95']['fit']['M_err']), 'accent', False),
        ('DR4, recipe trusted (offset 0)', V['one parameter (zp = 0)']['H0'], tot(V['one parameter (zp = 0)']['H0'], V['one parameter (zp = 0)']['M_err']), 'accent', False)]
W, H, x0, x1, y0, dy = 720, 60 + 34 * len(rows) + 60, 300, 690, 50, 34
lo, hi = 65.5, 76.0
X = lambda v: x0 + (v - lo) / (hi - lo) * (x1 - x0)
o = []
yb = y0 + dy * len(rows)
o.append(f'<rect x="{X(66.9):.1f}" y="{y0 - 18}" width="{X(67.9) - X(66.9):.1f}" height="{yb - y0 + 10}" style="fill:var(--good);opacity:0.18"/>')
o.append(f'<text x="{X(67.4):.1f}" y="{y0 - 24}" text-anchor="middle" font-size="11" style="fill:var(--good)">Planck 67.4 ± 0.5</text>')
s = math.sqrt(aerr(R['verdict']['H0'], R['primary']['M_err']) ** 2 + REST ** 2 + 0.25)
for n, lab in ((3, 'n = 3'), (2, 'n = 2')):
    xv = X(67.4 + n * s)
    o.append(f'<line x1="{xv:.1f}" x2="{xv:.1f}" y1="{y0 - 18}" y2="{yb - 8}" style="stroke:var(--muted);stroke-width:1.2;stroke-dasharray:4 3"/>')
    o.append(f'<text x="{xv:.1f}" y="{yb + 8}" text-anchor="middle" font-size="11" style="fill:var(--muted)">{lab}</text>')
for k, (lab, v, e, col, bold) in enumerate(rows):
    y = y0 + dy * k
    o.append(f'<text x="{x0 - 10}" y="{y + 4}" text-anchor="end" font-size="11.5" style="fill:var(--ink){";font-weight:600" if bold else ""}">{lab}</text>')
    o.append(f'<line x1="{X(v - e):.1f}" x2="{X(v + e):.1f}" y1="{y}" y2="{y}" style="stroke:var(--{col});stroke-width:{3 if bold else 2}"/>')
    o.append(f'<circle cx="{X(v):.1f}" cy="{y}" r="{5.5 if bold else 4.5}" style="fill:var(--{col})"/>')
    o.append(f'<text x="{X(v + e) + 6:.1f}" y="{y + 4}" font-size="11" style="fill:var(--{col})">{v:.1f}</text>')
for t in range(66, 77, 2):
    o.append(f'<line x1="{X(t):.1f}" x2="{X(t):.1f}" y1="{yb + 18}" y2="{yb + 23}" style="stroke:var(--rule)"/>')
    o.append(f'<text x="{X(t):.1f}" y="{yb + 36}" text-anchor="middle" font-size="11" style="fill:var(--muted)">{t}</text>')
o.append(f'<line x1="{x0}" x2="{x1}" y1="{yb + 18}" y2="{yb + 18}" style="stroke:var(--rule)"/>')
o.append(f'<text x="{(x0 + x1) / 2:.1f}" y="{yb + 54}" text-anchor="middle" font-size="12" style="fill:var(--muted)">H₀ from the Milky Way Cepheid anchor alone (km/s/Mpc; bars include the rest of the ladder)</text>')
aria = (f"Hubble constant from the Milky Way Cepheid anchor: EDR3 gives 73.0; Gaia DR4 with the frozen rule gives {R['verdict']['H0']:.1f}, "
        f"{R['verdict']['n_sigma']:.1f} sigma above Planck's 67.4; variants run from {min(r[1] for r in rows[3:]):.1f} to {max(r[1] for r in rows[3:]):.1f}.")
svg = f'<svg id="cephfig" viewBox="0 0 {W} {H + 10}" role="img" aria-label="{aria}">' + ''.join(o) + '</svg>'
open(os.path.join(HERE, 'figure.svg'), 'w', encoding='utf-8').write(svg); print('wrote', len(svg), [round(r[1], 2) for r in rows], round(s, 3))
