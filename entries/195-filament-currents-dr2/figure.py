"""Workbench Entry 195: figure.  Reads entries/195-filament-currents-dr2/results.json and code/filament_spice.json (Entry 68)
and writes figure.svg, an inline SVG for the Workbench (colours from the page's CSS variables).

Rows: the current toward each filament's denser end, in 1e17 A at n_e = 1e-5 cm^-3 (top axis: the rest-frame step as a share
of the 0.71 rad/m^2 each filament adds, which needs no density).  Dot and bar: estimate +-1 sigma; tick: the 95% limit,
max(I, 0) + 2 sigma.  Shaded: the 1.7-2.3 x 1e17 A a wrapped 11-15 nG field would need.  Entry 68's DR1 row is shown as
published and rescaled by the response correction this entry measured on the DR2 sky.
Run from the repository root:  python3 entries/195-filament-currents-dr2/figure.py
"""
import json
import os

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.abspath(os.path.join(HERE, '..', '..'))
R = json.load(open(os.path.join(HERE, 'results.json'), encoding='utf-8'))
E68 = json.load(open(os.path.join(ROOT, 'code', 'filament_spice.json'), encoding='utf-8'))
AMP17, ROT = 0.1652, 0.71
rd = R['readings']
inj = R['result']['inj10']
corr = inj['dB_fixed_mask'] / inj['dB']                 # how much the fixed-set response overstated it
rows = []
lot = E68['rows']['LoTSS, half the signal lost']
rows.append(('LoTSS (Entry 13, half lost)', lot['est'], lot['sd'], 'var(--muted)', 3.5))
d1 = E68['rows']['SPICE-RACS DR1, single sources']
rows.append(('SPICE-RACS DR1 (Entry 68)', d1['est'], d1['sd'], 'var(--muted)', 3.5))
rows.append(('  DR1, response corrected', d1['est'] * corr, d1['sd'] * corr, 'var(--muted)', 3.5))
rows.append(('SPICE-RACS DR2 (this entry)', rd['I17'], rd['I17_sd'], 'var(--accent)', 5.5))
rep = R['reported']
for key, lab in (('near_third', '  nearest third of filaments'), ('mid_third', '  middle third'), ('far_third', '  farthest third'),
                 ('dec_ge_15', '  sources at Dec ≥ +15°'), ('dec_lt_15', '  sources at Dec &lt; +15°'),
                 ('Rh_0.5', '  crossing radius 0.5 Mpc/h'), ('Rh_1.0', '  crossing radius 1.0 Mpc/h'),
                 ('Rfg_0.7', '  foreground radius 0.7°'), ('Rfg_1.5', '  foreground radius 1.5°')):
    v = rep.get(key)
    if v:
        rows.append((lab, v['I17'], v['I17_sd'], 'var(--accent)', 3.5))
W, x0, x1, y0, dy = 700, 250, 670, 46, 24
H = y0 + dy * len(rows) + 58
lo, hi = -4.0, 6.0
X = lambda v: x0 + (min(max(v, lo), hi) - lo) / (hi - lo) * (x1 - x0)
MINUS = lambda s: str(s).replace('-', '−')
y1 = y0 + dy * len(rows)
o = [f'<rect x="{X(1.7):.1f}" y="{y0 - 8}" width="{X(2.3) - X(1.7):.1f}" height="{y1 - y0 + 8}" style="fill:var(--bad);opacity:0.15"/>']
for v in range(-4, 7, 2):
    o.append(f'<line x1="{X(v):.1f}" x2="{X(v):.1f}" y1="{y0 - 8}" y2="{y1}" style="stroke:var(--rule)"/>')
    o.append(f'<text x="{X(v):.1f}" y="{y1 + 15}" text-anchor="middle" font-size="11" style="fill:var(--muted)">{MINUS(v)}</text>')
for s in (0.25, 0.5, 1.0):
    v = s * ROT / AMP17
    o.append(f'<line x1="{X(v):.1f}" x2="{X(v):.1f}" y1="{y0 - 14}" y2="{y0 - 8}" style="stroke:var(--muted)"/>')
    o.append(f'<text x="{X(v):.1f}" y="{y0 - 18}" text-anchor="middle" font-size="10.5" style="fill:var(--muted)">{int(s * 100)}%</text>')
o.append(f'<text x="{x0 - 10}" y="{y0 - 18}" text-anchor="end" font-size="10.5" style="fill:var(--muted)">share of the filament rotation:</text>')
o.append(f'<line x1="{X(0):.1f}" x2="{X(0):.1f}" y1="{y0 - 8}" y2="{y1}" style="stroke:var(--good);stroke-width:1.2"/>')
for i, (lab, m, s, col, rad) in enumerate(rows):
    y = y0 + dy * (i + 0.5)
    lim = max(m, 0) + 2 * s
    o.append(f'<text x="{x0 - 10}" y="{y + 4:.1f}" text-anchor="end" font-size="11.5" style="fill:{"var(--ink)" if not lab.startswith("  ") else "var(--muted)"}">{lab.strip()}</text>')
    o.append(f'<line x1="{X(m - s):.1f}" x2="{X(m + s):.1f}" y1="{y:.1f}" y2="{y:.1f}" style="stroke:{col};stroke-width:2"/>')
    o.append(f'<circle cx="{X(m):.1f}" cy="{y:.1f}" r="{rad}" style="fill:{col}"/>')
    o.append(f'<line x1="{X(lim):.1f}" x2="{X(lim):.1f}" y1="{y - 5:.1f}" y2="{y + 5:.1f}" style="stroke:{col};stroke-width:2"/>')
o.append(f'<text x="{X(2.0):.1f}" y="{y1 + 30}" text-anchor="middle" font-size="10.5" style="fill:var(--bad)">a wrapped 11–15 nG field</text>')
o.append(f'<text x="{(x0 + x1) / 2:.1f}" y="{H - 6}" text-anchor="middle" font-size="12" style="fill:var(--muted)">current toward the denser end (10¹⁷ A at 10⁻⁵ cm⁻³); tick: 95% limit</text>')
aria = (f'Current along SDSS filaments toward their denser end. SPICE-RACS DR2 gives {rd["I17"]:.2f} plus or minus {rd["I17_sd"]:.2f} times ten to the 17 amperes, '
        f'95 percent limit {rd["lim17"]:.2f}, a share of {100 * rd["share"]:.0f} percent of the rotation filaments add. Earlier grids and the reported variants are shown.')
svg = (f'<svg id="fildr2fig" viewBox="0 0 {W} {H}" role="img" aria-label="{aria}" xmlns="http://www.w3.org/2000/svg" '
       f'font-family="var(--sans, system-ui, sans-serif)">' + ''.join(o) + '</svg>')
open(os.path.join(HERE, 'figure.svg'), 'w', encoding='utf-8').write(svg + '\n')
print('wrote figure.svg', len(svg), 'response correction', round(corr, 3))
