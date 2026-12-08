"""Workbench Entry 226: figure.  Reads results.json, posthoc.json and the simulation files; writes figure.svg (colours from the page's
CSS variables).  A: u_par, the flow of all galaxies along Cosmicflows-4's direction at 200 Mpc/h, in 800 standard-model skies (400 frozen
+ 400 post hoc) and in 100 skies with a 403 km/s Cosmicflows-4 flow added; lines: DESI as frozen and with DESI's own selection.
B: directions on the Galactic sky (Aitoff, l = 0 at the centre, increasing to the left).
Run from the repository root:  .venv/bin/python -I entries/226-desi-bulk-flow/figure.py
"""
import json, os, sys
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
import bulk_flow as B
R = json.load(open(os.path.join(HERE, 'results.json'))); P = json.load(open(os.path.join(HERE, 'posthoc.json')))
M = lambda s: s.replace('-', '−')
ax = B.unit_lb(298.0, -8.0)
L = B.load_sims('lcdm'); S = np.load(os.path.join(HERE, 'sims_posthoc.npz')); Cf = B.load_sims('cf4')
lc = np.r_[L['desi_1e+09'] @ ax, S['all'] @ ax]; cf = Cf['desi_1e+09'] @ ax
W, H = 720, 300; o = []
# ---- panel A
x0, x1, yb, yt = 46, 330, 236, 40
lo, hi = -400, 900
X = lambda v: x0 + (v - lo) / (hi - lo) * (x1 - x0)
bins = np.arange(lo, hi + 1, 50)
for arr, col, op, scale in ((lc, 'var(--muted)', 0.45, 1.0), (cf, 'var(--bad)', 0.35, 1.0)):
    h, _ = np.histogram(arr, bins=bins); h = h / h.sum()
    for k, v in enumerate(h):
        if v > 0:
            hh = v / 0.2 * (yb - yt)
            o.append(f'<rect x="{X(bins[k]) + 0.5:.1f}" y="{yb - hh:.1f}" width="{X(bins[k + 1]) - X(bins[k]) - 1:.1f}" height="{hh:.1f}" style="fill:{col};opacity:{op}"/>')
o.append(f'<line x1="{x0}" x2="{x1}" y1="{yb}" y2="{yb}" style="stroke:var(--muted)"/>')
for v in range(-400, 901, 200):
    o.append(f'<line x1="{X(v):.1f}" x2="{X(v):.1f}" y1="{yb}" y2="{yb + 4}" style="stroke:var(--muted)"/>')
    o.append(f'<text x="{X(v):.1f}" y="{yb + 16}" text-anchor="middle" font-size="11" style="fill:var(--muted)">{M(str(v))}</text>')
fz = R['result']['primary']['u_par']; dz = P['desi_selection']['desi_cut']['u_par']
for v, lab, solid in ((fz, f'DESI, frozen: {fz:.0f}', True), (dz, f'DESI’s selection*: {dz:.0f}', False)):
    o.append(f'<line x1="{X(v):.1f}" x2="{X(v):.1f}" y1="{yt - 4}" y2="{yb}" style="stroke:var(--accent);stroke-width:{2 if solid else 1.4};{"" if solid else "stroke-dasharray:4 3"}"/>')
    o.append(f'<text x="{X(v) + 5 if solid else X(v) - 5:.1f}" y="{yt + 6 if solid else yt + 22}" text-anchor="{"start" if solid else "end"}" font-size="11" style="fill:var(--accent)">{lab}</text>')
o.append(f'<text x="{X(-200):.1f}" y="{yb - 120}" text-anchor="end" font-size="11" style="fill:var(--ink)">standard model</text>')
o.append(f'<text x="{X(640):.1f}" y="{yb - 52}" text-anchor="start" font-size="11" style="fill:var(--bad)">with CF4’s flow</text>')
o.append(f'<text x="{(x0 + x1) / 2:.1f}" y="{yb + 34}" text-anchor="middle" font-size="11.5" style="fill:var(--muted)">flow along (ℓ, b) = (298°, {M("-8")}°), km/s</text>')
o.append(f'<text x="{x0}" y="18" font-size="12.5" style="fill:var(--ink)">A · the frozen statistic</text>')
# ---- panel B: Aitoff
cx, cy, rx, ry = 564, 140, 150, 75


def aitoff(l, b):
    lam = np.radians(((l + 180) % 360) - 180); ph = np.radians(b)
    al = np.arccos(np.cos(ph) * np.cos(lam / 2)); s = np.sinc(al / np.pi)      # sin(al)/al
    x = 2 * np.cos(ph) * np.sin(lam / 2) / s; y = np.sin(ph) / s               # x in [-pi, pi], y in [-pi/2, pi/2]
    return cx - x / np.pi * rx, cy - y / (np.pi / 2) * ry   # l increases to the left


pts = []
for b in range(-90, 91, 2):
    pts.append(aitoff(180.0001, b))
for b in range(90, -91, -2):
    pts.append(aitoff(179.9999, b))
o.append('<path d="M' + ' L'.join(f'{x:.1f},{y:.1f}' for x, y in pts) + 'Z" style="fill:var(--surface);stroke:var(--muted)"/>')
for b0 in (-60, -30, 0, 30, 60):
    seg = [aitoff(l, b0) for l in np.linspace(-179.9, 179.9, 90)]
    o.append('<path d="M' + ' L'.join(f'{x:.1f},{y:.1f}' for x, y in seg) + f'" style="fill:none;stroke:var(--muted);stroke-width:{0.8 if b0 == 0 else 0.4};opacity:0.6"/>')
for l0 in (-120, -60, 0, 60, 120):
    seg = [aitoff(l0 % 360, b) for b in np.linspace(-89.9, 89.9, 60)]
    o.append('<path d="M' + ' L'.join(f'{x:.1f},{y:.1f}' for x, y in seg) + '" style="fill:none;stroke:var(--muted);stroke-width:0.4;opacity:0.6"/>')
for l0, lab in ((0, '0°'), (120, '120°'), (240, '240°')):
    x, y = aitoff(l0 if l0 else 0.001, 0); o.append(f'<text x="{x:.1f}" y="{y + 12:.1f}" text-anchor="middle" font-size="9.5" style="fill:var(--muted)">{lab}</text>')
ds = P['desi_selection']
marks = [(R['result']['R_1e+09']['l'], R['result']['R_1e+09']['b'], 'DESI', 'var(--accent)', 'fill', (8, 9)),
         (ds['desi_cut']['l'], ds['desi_cut']['b'], '', 'var(--accent)', 'open', (0, 0)),
         (ds['FP_cut']['l'], ds['FP_cut']['b'], 'FP', 'var(--accent)', 'open', (7, -5)),
         (ds['TF_le05_cut']['l'], ds['TF_le05_cut']['b'], 'TF ≤ 0.05', 'var(--accent)', 'open', (9, 2)),
         (ds['TF_gt05']['l'], ds['TF_gt05']['b'], 'TF > 0.05', 'var(--muted)', 'open', (9, 15)),
         (298.0, -8.0, 'CF4', 'var(--bad)', 'fill', (-34, -4)),
         (264.02, 48.25, 'CMB apex', 'var(--muted)', 'star', (6, -4))]
for l, b, lab, col, kind, (dx, dy) in marks:
    x, y = aitoff(l, b)
    if kind == 'fill':
        o.append(f'<circle cx="{x:.1f}" cy="{y:.1f}" r="5" style="fill:{col}"/>')
    elif kind == 'open':
        o.append(f'<circle cx="{x:.1f}" cy="{y:.1f}" r="4.5" style="fill:none;stroke:{col};stroke-width:1.5"/>')
    else:
        o.append(f'<text x="{x:.1f}" y="{y + 4:.1f}" text-anchor="middle" font-size="13" style="fill:{col}">✦</text>')
    if lab:
        o.append(f'<text x="{x + dx:.1f}" y="{y + dy:.1f}" font-size="10.5" style="fill:{col}">{lab}</text>')
o.append(f'<text x="414" y="18" font-size="12.5" style="fill:var(--ink)">B · directions, Galactic sky</text>')
o.append(f'<text x="16" y="{H - 8}" font-size="10.5" style="fill:var(--muted)">* after the result. B: filled, as frozen and published; open, DESI’s selection and its parts (after the result).</text>')
aria = M(f'Bulk flow in DESI DR1 peculiar velocities. The component along the Cosmicflows-4 direction is {fz:.0f} km/s as frozen and {dz:.0f} with DESI’s own '
         f'selection, against a standard-model spread of about {lc.std():.0f} km/s centred on zero; skies with the Cosmicflows-4 flow centre near {np.median(cf):.0f}. '
         f'The DESI flow points to l = {R["result"]["R_1e+09"]["l"]:.0f}, b = {R["result"]["R_1e+09"]["b"]:.0f} degrees.')
svg = f'<svg id="desibulkfig" viewBox="0 0 {W} {H}" role="img" aria-label="{aria}">' + ''.join(o) + '</svg>'
open(os.path.join(HERE, 'figure.svg'), 'w', encoding='utf-8').write(svg)
print('wrote', len(svg), 'lcdm sd', round(float(lc.std()), 1), 'cf4 median', round(float(np.median(cf)), 1))
