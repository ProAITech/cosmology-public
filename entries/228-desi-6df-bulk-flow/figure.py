"""Workbench Entry 228: figure.  Reads results.json and posthoc.json; writes figure.svg (colours from the page's CSS variables).
A: DESI minus 6dF log-distance ratio for the galaxies both measured, median in 2-degree declination bins (bootstrap errors), with
the frozen tie and the tie from galaxies below Dec -9.5.  B: the flow along (298, -8) for each way of joining the surveys, against
the standard-model spread (+-1 and +-3 sd of each null).
Run from the repository root:  .venv/bin/python -I entries/228-desi-6df-bulk-flow/figure.py
"""
import json, os
HERE = os.path.dirname(os.path.abspath(__file__))
R = json.load(open(os.path.join(HERE, 'results.json'))); P = json.load(open(os.path.join(HERE, 'posthoc.json')))
M = lambda s: s.replace('-', '−')
W, H = 720, 300; o = []
# panel A
x0, x1, y0, y1 = 52, 330, 40, 232
lo, hi = -20.0, 1.0; vlo, vhi = -0.06, 0.07
X = lambda d: x0 + (d - lo) / (hi - lo) * (x1 - x0); Y = lambda v: y1 - (v - vlo) / (vhi - vlo) * (y1 - y0)
o.append(f'<line x1="{x0}" x2="{x1}" y1="{Y(0):.1f}" y2="{Y(0):.1f}" style="stroke:var(--muted);stroke-dasharray:3 3"/>')
for v, lab, dyl in ((R['tie'], f'frozen tie {M(f"{R["tie"]:+.3f}")}', -4), (P['joint_tie_variants']['below_-9.5']['tie'], 'tie below −9.5°', 13)):
    o.append(f'<line x1="{x0}" x2="{x1}" y1="{Y(v):.1f}" y2="{Y(v):.1f}" style="stroke:var(--bad);stroke-width:1;opacity:0.7"/>')
    o.append(f'<text x="{x0 + 4}" y="{Y(v) + dyl:.1f}" font-size="10" style="fill:var(--bad)">{lab}</text>')
o.append(f'<line x1="{X(-9.5):.1f}" x2="{X(-9.5):.1f}" y1="{y0}" y2="{y1}" style="stroke:var(--muted);stroke-width:0.8;stroke-dasharray:2 3"/>')
for k, v in P['tie_by_region']['dec_2deg'].items():
    if v[0] is None:
        continue
    a = float(k.split('..')[0]); xc = X(a + 1); m, s, n = v
    o.append(f'<line x1="{xc:.1f}" x2="{xc:.1f}" y1="{Y(max(vlo, m - s)):.1f}" y2="{Y(min(vhi, m + s)):.1f}" style="stroke:var(--accent);stroke-width:1.6"/>')
    o.append(f'<circle cx="{xc:.1f}" cy="{Y(m):.1f}" r="{3 + min(n, 120) / 40:.1f}" style="fill:var(--accent)"/>')
for d in (-20, -15, -10, -5, 0):
    o.append(f'<text x="{X(d):.1f}" y="{y1 + 15}" text-anchor="middle" font-size="11" style="fill:var(--muted)">{M(str(d))}°</text>')
for v in (-0.04, 0.0, 0.04):
    o.append(f'<text x="{x0 - 6}" y="{Y(v) + 4:.1f}" text-anchor="end" font-size="10.5" style="fill:var(--muted)">{M(f"{v:+.2f}" if v else "0")}</text>')
o.append(f'<line x1="{x0}" x2="{x1}" y1="{y1}" y2="{y1}" style="stroke:var(--muted)"/>')
o.append(f'<text x="{(x0 + x1) / 2:.1f}" y="{y1 + 32}" text-anchor="middle" font-size="11.5" style="fill:var(--muted)">declination; DESI − 6dF, same galaxies (dex)</text>')
o.append(f'<text x="{x0}" y="18" font-size="12.5" style="fill:var(--ink)">A · the tie is not constant</text>')
# panel B
bx0, bx1 = 520, 708; ulo, uhi = -150, 800
U = lambda v: bx0 + (v - ulo) / (uhi - ulo) * (bx1 - bx0)
jf, jb, jo = P['joint_free_offsets'], P['joint_tie_variants']['below_-9.5'], P['joint_tie_variants']['above_-9.5']
rows = [('DESI alone', R['desi_alone_cmbz']['u_par'], 111.3, 'var(--accent)', True),
        ('6dF alone, own zero point', R['sixdf_alone']['u_par'], None, 'var(--accent)', False),
        ('joint, frozen tie', R['u_par'], R['null_sd'], 'var(--accent)', True),
        ('joint, tie below −9.5°*', jb['u_par'], jb['null_sd'], 'var(--accent)', False),
        ('joint, separate zero points*', jf['u_par'], jf['null_sd'], 'var(--accent)', False)]
ty0, dy = 52, 38
for i, (lab, v, sd, col, filled) in enumerate(rows):
    y = ty0 + i * dy
    if sd:
        for k, op in ((3, 0.12), (1, 0.22)):
            a, b = max(U(-k * sd), bx0), min(U(k * sd), bx1)
            o.append(f'<rect x="{a:.1f}" y="{y - 7}" width="{b - a:.1f}" height="14" style="fill:var(--muted);opacity:{op}"/>')
    o.append(f'<circle cx="{U(v):.1f}" cy="{y}" r="5" style="fill:{col if filled else "var(--surface)"};stroke:{col};stroke-width:1.6"/>')
    o.append(f'<text x="{bx0 - 8}" y="{y + 4}" text-anchor="end" font-size="11" style="fill:var(--ink)">{lab}</text>')
    o.append(f'<text x="{min(U(v) + 8, bx1 - 2):.1f}" y="{y - 8}" font-size="10" style="fill:{col}">{v:.0f}</text>')
yb = ty0 + len(rows) * dy - 14
o.append(f'<line x1="{U(0):.1f}" x2="{U(0):.1f}" y1="{ty0 - 14}" y2="{yb}" style="stroke:var(--muted);stroke-dasharray:3 3"/>')
o.append(f'<line x1="{bx0}" x2="{bx1}" y1="{yb}" y2="{yb}" style="stroke:var(--muted)"/>')
for v in (0, 400, 800):
    o.append(f'<text x="{U(v):.1f}" y="{yb + 15}" text-anchor="middle" font-size="11" style="fill:var(--muted)">{v}</text>')
o.append(f'<text x="{(bx0 + bx1) / 2:.1f}" y="{yb + 32}" text-anchor="middle" font-size="11.5" style="fill:var(--muted)">flow along (298°, {M("-8")}°), km/s</text>')
o.append(f'<text x="372" y="18" font-size="12.5" style="fill:var(--ink)">B · the flow, by how the surveys are joined</text>')
o.append(f'<text x="16" y="{H - 8}" font-size="10.5" style="fill:var(--muted)">* after the result. B: dark band ±1, light ±3 standard-model sd; open circles after the result or without a null.</text>')
aria = M(f'Entry 228. The DESI minus 6dF log-distance ratio of the same galaxies steps from about +0.025 above declination -9.5 to about 0 below it. '
         f'Joining the surveys with the frozen tie gives a flow of {R["u_par"]:.0f} km/s along the Cosmicflows-4 direction; with the tie from below the step '
         f'{jb["u_par"]:.0f}, with separate zero points {jf["u_par"]:.0f}; DESI alone {R["desi_alone_cmbz"]["u_par"]:.0f}.')
svg = f'<svg id="jointbulkfig" viewBox="0 0 {W} {H}" role="img" aria-label="{aria}">' + ''.join(o) + '</svg>'
open(os.path.join(HERE, 'figure.svg'), 'w', encoding='utf-8').write(svg)
print('wrote', len(svg))
