"""Workbench Entry 199: figure.  Reads results.json beside it and writes figure.svg (inline SVG, page CSS variables).

Rows: the excess RM variance over the field (rad^2/m^4) of bright (>= 0.3 Jy) SPICE-RACS sources far from clusters, by group.  For
the deciding splits and the reported depolarization splits each half is drawn with +-1 sd, taken as the relabelling sd of the
difference over sqrt(2); the four combinations of spectrum and size are drawn without bars.
Run from the repository root:  python3 entries/199-bright-source-rotation/figure.py
"""
import json, math, os
HERE = os.path.dirname(os.path.abspath(__file__))
R = json.load(open(os.path.join(HERE, 'results.json'), encoding='utf-8'))
rep = R['reported']
rows = [('all bright sources', R['X_bright'], None, 'var(--ink)', 'head')]
for key, a, b in (('spectrum', 'flat spectrum (α > −0.5)', 'steep spectrum'), ('size', 'compact', 'extended')):
    T = R[key]; s = T['null_sd'] / math.sqrt(2)
    rows += [(a, T['X_true'], s, 'var(--accent)', 'big'), (b, T['X_false'], s, 'var(--accent)', 'open')]
for key, lab in (('flat_compact', 'flat and compact'), ('flat_extended', 'flat and extended'), ('steep_compact', 'steep and compact'), ('steep_extended', 'steep and extended')):
    rows.append(('  ' + lab, rep[key]['X'], None, 'var(--muted)', 'combo'))
for key, a, b in (('sigma_add_high_minus_low', 'depolarized in band (high σ_add), reported', 'low σ_add'),
                  ('fracpol_low_minus_high', 'low fractional polarization, reported', 'high fractional polarization')):
    T = rep[key]; s = T['null_sd'] / math.sqrt(2)
    rows += [(a, T['X_true'], s, 'var(--muted)', 'big'), (b, T['X_false'], s, 'var(--muted)', 'open')]
W, x0, x1, y0, dy = 700, 320, 670, 30, 22
lo, hi = 0, 160
X = lambda v: x0 + (min(max(v, lo), hi) - lo) / (hi - lo) * (x1 - x0)
y1 = y0 + dy * len(rows)
o = []
for v in range(0, 161, 40):
    o.append(f'<line x1="{X(v):.1f}" x2="{X(v):.1f}" y1="{y0 - 6}" y2="{y1}" style="stroke:var(--rule)"/>')
    o.append(f'<text x="{X(v):.1f}" y="{y1 + 15}" text-anchor="middle" font-size="11" style="fill:var(--muted)">{v}</text>')
for i, (lab, m, s, col, kind) in enumerate(rows):
    y = y0 + dy * (i + 0.5)
    o.append(f'<text x="{x0 - 10}" y="{y + 4:.1f}" text-anchor="end" font-size="11.5" style="fill:{"var(--ink)" if kind in ("head", "big", "open") and col != "var(--muted)" else "var(--muted)"}">{lab.strip()}</text>')
    if s is not None:
        o.append(f'<line x1="{X(m - s):.1f}" x2="{X(m + s):.1f}" y1="{y:.1f}" y2="{y:.1f}" style="stroke:{col};stroke-width:2"/>')
    if kind == 'open':
        o.append(f'<circle cx="{X(m):.1f}" cy="{y:.1f}" r="4.2" style="fill:var(--surface);stroke:{col};stroke-width:1.6"/>')
    elif kind == 'combo':
        o.append(f'<rect x="{X(m) - 3.5:.1f}" y="{y - 3.5:.1f}" width="7" height="7" style="fill:{col}"/>')
    else:
        o.append(f'<circle cx="{X(m):.1f}" cy="{y:.1f}" r="{5 if kind == "head" else 4.2}" style="fill:{col}"/>')
o.append(f'<text x="{(x0 + x1) / 2:.1f}" y="{y1 + 32}" text-anchor="middle" font-size="12" style="fill:var(--muted)">rotation-measure variance above the field (rad²/m⁴)</text>')
H = y1 + 42
Z, A = R['size'], R['spectrum']
aria = (f'Excess Faraday rotation of bright radio sources far from clusters. Compact sources {Z["X_true"]:.0f}, extended {Z["X_false"]:.0f} rad2/m4 '
        f'(t = {Z["t"]:.1f}); flat-spectrum {A["X_true"]:.0f}, steep {A["X_false"]:.0f} (t = {A["t"]:.1f}); sources depolarized in band '
        f'{rep["sigma_add_high_minus_low"]["X_true"]:.0f} against {rep["sigma_add_high_minus_low"]["X_false"]:.0f}.')
svg = (f'<svg id="brightcoresfig" viewBox="0 0 {W} {H}" role="img" aria-label="{aria}" xmlns="http://www.w3.org/2000/svg" '
       f'font-family="var(--sans, system-ui, sans-serif)">' + ''.join(o) + '</svg>')
assert 'NaN' not in svg and 'nan' not in svg and 'e+' not in svg
open(os.path.join(HERE, 'figure.svg'), 'w', encoding='utf-8').write(svg + '\n')
print('wrote figure.svg', len(svg))
