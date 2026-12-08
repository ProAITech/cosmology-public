"""Workbench Entry 205: figure.  Median RM against sqrt(Halpha) in each quadrant of Entry 197's window (five equal-count bins
per quadrant, +-1 sd of the median; logarithmic x axis), from the data (post hoc reading).  Writes figure.svg (inline SVG, page CSS variables).
Run from the repository root:  .venv/bin/python -I entries/205-axial-feature-halpha/figure.py
"""
import os, sys
import numpy as np
import healpy as hp
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
import halpha_feature as hf                             # noqa: E402
l360, b, rm, e = hf.load()
I = hp.read_map(hf.MAP, nest=True)[hp.ang2pix(512, l360, b, lonlat=True, nest=True)]
lr = (l360 + 180.0) % 360.0 - 180.0
w = hf.window(lr, b); lr, b, rm, x = lr[w], b[w], rm[w], np.sqrt(np.clip(I[w], 0, None))
quad = (lr >= 0).astype(int) * 2 + (b >= 0).astype(int)
series = []
for k, lab, col, dash in ((3, 'ℓ ≈ +6°, north (ζ Oph)', 'var(--accent)', ''), (2, 'ℓ ≈ +6°, south', 'var(--accent)', '6 4'),
                          (1, 'ℓ ≈ −6°, north', 'var(--muted)', ''), (0, 'ℓ ≈ −6°, south', 'var(--muted)', '6 4')):
    m = quad == k; xs, ys = x[m], rm[m]; o = np.argsort(xs); xs, ys = xs[o], ys[o]
    pts = []
    for ch in np.array_split(np.arange(len(xs)), 5):
        md = np.median(ys[ch]); sd = 1.2533 * 1.4826 * np.median(np.abs(ys[ch] - md)) / np.sqrt(len(ch))
        pts.append((float(np.median(xs[ch])), float(md), float(sd)))
    series.append((lab, col, dash, pts))
W, H, x0, x1, y0, y1 = 700, 340, 70, 520, 20, 290
xa, xb, ya, yb = 0.7, 11.0, -260.0, 60.0
X = lambda v: x0 + (np.log10(min(max(v, xa), xb)) - np.log10(xa)) / (np.log10(xb) - np.log10(xa)) * (x1 - x0)
Y = lambda v: y1 - (min(max(v, ya), yb) - ya) / (yb - ya) * (y1 - y0)
o = []
for v in range(-240, 61, 60):
    o.append(f'<line x1="{x0}" x2="{x1}" y1="{Y(v):.1f}" y2="{Y(v):.1f}" style="stroke:var(--rule)"/>')
    o.append(f'<text x="{x0 - 8}" y="{Y(v) + 4:.1f}" text-anchor="end" font-size="11" style="fill:var(--muted)">{v:+d}</text>'.replace('-', '−').replace('+0', '0'))
for v in (1, 2, 4, 8):
    o.append(f'<text x="{X(v):.1f}" y="{y1 + 16}" text-anchor="middle" font-size="11" style="fill:var(--muted)">{v}</text>')
o.append(f'<text x="{(x0 + x1) / 2:.1f}" y="{y1 + 34}" text-anchor="middle" font-size="12" style="fill:var(--muted)">√(Hα intensity / R), logarithmic</text>')
o.append(f'<text x="16" y="{(y0 + y1) / 2:.1f}" text-anchor="middle" font-size="12" style="fill:var(--muted)" transform="rotate(-90 16 {(y0 + y1) / 2:.1f})">median RM (rad/m²)</text>')
o.append(f'<line x1="{x0}" x2="{x1}" y1="{Y(0):.1f}" y2="{Y(0):.1f}" style="stroke:var(--ink);stroke-width:1"/>')
for j, (lab, col, dash, pts) in enumerate(series):
    st = f'fill:none;stroke:{col};stroke-width:2' + (f';stroke-dasharray:{dash}' if dash else '')
    o.append(f'<polyline points="{" ".join(f"{X(a):.1f},{Y(m):.1f}" for a, m, s in pts)}" style="{st}"/>')
    for a, m, s in pts:
        o.append(f'<line x1="{X(a):.1f}" x2="{X(a):.1f}" y1="{Y(m - s):.1f}" y2="{Y(m + s):.1f}" style="stroke:{col};stroke-width:1.5"/>')
        o.append(f'<circle cx="{X(a):.1f}" cy="{Y(m):.1f}" r="3.5" style="fill:{col}"/>')
    yl = 40 + 22 * j
    o.append(f'<line x1="{x1 + 16}" x2="{x1 + 44}" y1="{yl}" y2="{yl}" style="{st}"/>')
    o.append(f'<text x="{x1 + 50}" y="{yl + 4}" font-size="11.5" style="fill:{col}">{lab}</text>')
aria = ('Median rotation measure against the square root of Halpha intensity in the four quadrants of the feature window: at l about +6 '
        'north (zeta Oph) rotation falls steeply with Halpha; in the south it rises with Halpha at l about -6 and falls at l about +6, '
        'and the two meet where Halpha is faint.')
svg = (f'<svg id="axialhalphafig" viewBox="0 0 {W} {H}" role="img" aria-label="{aria}" xmlns="http://www.w3.org/2000/svg" '
       f'font-family="var(--sans, system-ui, sans-serif)">' + ''.join(o) + '</svg>')
assert 'NaN' not in svg and 'nan' not in svg and 'e+' not in svg
open(os.path.join(HERE, 'figure.svg'), 'w', encoding='utf-8').write(svg + '\n')
print('wrote', len(svg)); [print(s[0], [tuple(round(v, 1) for v in p) for p in s[3]]) for s in series]
