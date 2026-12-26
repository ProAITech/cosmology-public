"""Workbench Entry 247: figure (Fig. 273) from mond_halo_flattening.json. Run from code/.
Euclid DR1's measured f_h per early-type lens bin (external, var(--bad)) against the QUMOND prediction with the extra
baryons round (A, var(--accent)) or flattened like the stars (B, accent outline); the combined values at the right."""
import json
R = json.load(open('mond_halo_flattening.json'))
from mond_halo_flattening import BINS
W, H = 720, 330
x0, x1, y0, y1 = 70, 700, 30, 260
keys = list(BINS)
fmin, fmax = -0.05, 0.40
Y = lambda v: y1 - (min(max(v, fmin), fmax) - fmin) / (fmax - fmin) * (y1 - y0)
n = len(keys) + 2
X = lambda i: x0 + (i + 0.5) * (x1 - x0) / n
o = []
for v in (0.0, 0.1, 0.2, 0.3, 0.4):
    o.append(f'<line x1="{x0}" x2="{x1}" y1="{Y(v):.1f}" y2="{Y(v):.1f}" style="stroke:var(--rule);stroke-width:{1.2 if v == 0 else 0.5}"/>')
    o.append(f'<text x="{x0 - 6}" y="{Y(v) + 4:.1f}" text-anchor="end" font-size="11" style="fill:var(--muted)">{v:.1f}</text>')
A = R['baseline_A_round_gas']['bins']; B = R['baseline_B_flattened']['bins']
for i, k in enumerate(keys + ['all']):
    xi = X(i + (1 if k == 'all' else 0))
    if k == 'all':
        fm, sm = R['measured']['f_h'], R['measured']['err']; fa = R['decision']['F_A']; fb = R['decision']['F_B']
        lab1, lab2 = 'combined', ''
    else:
        z, lm, fm, sm = BINS[k][:4]; fa = A[str(k)]['f_h'] if str(k) in A else A[k]['f_h']; fb = B[str(k)]['f_h'] if str(k) in B else B[k]['f_h']
        lab1, lab2 = f'z {z:.1f}', f'{lm:.2f}'
    o.append(f'<line x1="{xi - 9:.1f}" x2="{xi - 9:.1f}" y1="{Y(fm - sm):.1f}" y2="{Y(fm + sm):.1f}" style="stroke:var(--bad);stroke-width:1.5"/>')
    o.append(f'<circle cx="{xi - 9:.1f}" cy="{Y(fm):.1f}" r="4" style="fill:var(--bad)"/>')
    if fm > fmax:
        o.append(f'<text x="{xi - 9:.1f}" y="{Y(fmax) + 16:.1f}" text-anchor="middle" font-size="9" style="fill:var(--bad)">↑ {fm:.2f}</text>')
    o.append(f'<rect x="{xi + 2:.1f}" y="{Y(fa) - 3.5:.1f}" width="7" height="7" style="fill:var(--accent)"/>')
    o.append(f'<rect x="{xi + 2:.1f}" y="{Y(fb) - 3.5:.1f}" width="7" height="7" style="fill:none;stroke:var(--accent);stroke-width:1.5"/>')
    o.append(f'<line x1="{xi + 5.5:.1f}" x2="{xi + 5.5:.1f}" y1="{Y(fa):.1f}" y2="{Y(fb):.1f}" style="stroke:var(--accent);stroke-width:1;stroke-dasharray:2 2"/>')
    o.append(f'<text x="{xi:.1f}" y="{y1 + 16}" text-anchor="middle" font-size="10" style="fill:var(--muted)">{lab1}</text>')
    if lab2:
        o.append(f'<text x="{xi:.1f}" y="{y1 + 29}" text-anchor="middle" font-size="10" style="fill:var(--muted)">{lab2}</text>')
o.append(f'<text x="{x0}" y="{y1 + 46}" font-size="10" style="fill:var(--muted)">lens bins: redshift, then log stellar mass</text>')
o.append(f'<text x="{x0 + 4}" y="{y0 - 10}" font-size="11" style="fill:var(--muted)">aligned halo-to-light ellipticity ratio f_h</text>')
lx = x1 - 300
o.append(f'<circle cx="{lx}" cy="{y0 - 14}" r="4" style="fill:var(--bad)"/><text x="{lx + 8}" y="{y0 - 10}" font-size="11" style="fill:var(--muted)">Euclid DR1</text>')
o.append(f'<rect x="{lx + 80}" y="{y0 - 17.5}" width="7" height="7" style="fill:var(--accent)"/><text x="{lx + 91}" y="{y0 - 10}" font-size="11" style="fill:var(--muted)">MOND, round gas</text>')
o.append(f'<rect x="{lx + 190}" y="{y0 - 17.5}" width="7" height="7" style="fill:none;stroke:var(--accent);stroke-width:1.5"/><text x="{lx + 201}" y="{y0 - 10}" font-size="11" style="fill:var(--muted)">MOND, flattened</text>')
d = R['decision']
aria = (f"Euclid DR1's aligned halo flattening f_h per early-type lens bin against the MOND prediction. Combined: measured "
        f"{R['measured']['f_h']} plus or minus {R['measured']['err']}; MOND {d['F_A']} with round gas and {d['F_B']} with flattened extra baryons.")
svg = f'<svg id="mondflatfig" viewBox="0 0 {W} {H}" role="img" aria-label="{aria}">' + ''.join(o) + '</svg>'
open('mond_halo_flattening_figure.svg', 'w', encoding='utf-8').write(svg); print('wrote figure', len(svg))
