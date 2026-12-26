"""Workbench Entry 249: figure (Fig. 275). Excess RM variance inside R500 over each sample's frozen null, for sources behind their
cluster: SPICE-RACS radio galaxies (Entry 248), POSSUM pilot radio galaxies (this entry), the two combined (post hoc), Entry 180's
quasars; and POSSUM sources at their cluster's redshift (reported). Run from the repository root; writes figure.svg."""
import json, os
HERE = os.path.dirname(os.path.abspath(__file__))
R = json.load(open(os.path.join(HERE, 'results.json'))); P = json.load(open(os.path.join(HERE, 'posthoc.json')))
M = R['reported_only']['members']['A']
rows = [('SPICE-RACS radio galaxies behind (248)', P['spice_hosts'][0], P['spice_hosts'][1], P['spice_hosts'][2], 'var(--accent)', 'c'),
        ('POSSUM radio galaxies behind (249)', P['possum_hosts'][0], P['possum_hosts'][1], P['possum_hosts'][2], 'var(--accent)', 'c'),
        ('radio galaxies, both (post hoc)', P['hosts_combined']['excess'], P['hosts_combined']['sd'], P['hosts_combined']['n'], 'var(--good)', 'c'),
        ('SPICE-RACS quasars behind (180)', P['quasars_180'][0], P['quasars_180'][1], P['quasars_180'][2], 'var(--muted)', 'c'),
        ('POSSUM sources at the cluster redshift', M['excess_variance'], M['perm_null_sd'], M['n'], 'var(--bad)', 's')]
W, H = 720, 260; x0, x1, y0 = 300, 690, 30; rh = 38
lo, hi = -40, 520
X = lambda v: x0 + (v - lo) / (hi - lo) * (x1 - x0)
o = [f'<line x1="{X(0):.1f}" x2="{X(0):.1f}" y1="{y0 - 8}" y2="{y0 + rh * len(rows)}" style="stroke:var(--rule);stroke-width:1.2"/>']
for v in (0, 100, 200, 300, 400, 500):
    o.append(f'<text x="{X(v):.1f}" y="{y0 + rh * len(rows) + 16}" text-anchor="middle" font-size="11" style="fill:var(--muted)">{v}</text>')
for i, (lab, e, s, n, col, sh) in enumerate(rows):
    y = y0 + rh * i + rh / 2
    o.append(f'<text x="{x0 - 10}" y="{y + 4:.1f}" text-anchor="end" font-size="11.5" style="fill:var(--muted)">{lab}</text>')
    o.append(f'<line x1="{X(e - s):.1f}" x2="{X(e + s):.1f}" y1="{y:.1f}" y2="{y:.1f}" style="stroke:{col};stroke-width:2"/>')
    o.append(f'<circle cx="{X(e):.1f}" cy="{y:.1f}" r="5" style="fill:{col}"/>' if sh == 'c' else
             f'<rect x="{X(e) - 5:.1f}" y="{y - 5:.1f}" width="10" height="10" style="fill:{col}"/>')
    o.append(f'<text x="{X(e + s) + 6:.1f}" y="{y + 4:.1f}" font-size="10" style="fill:var(--muted)">{n}</text>')
o.append(f'<text x="{(x0 + x1) / 2:.0f}" y="{y0 + rh * len(rows) + 34}" text-anchor="middle" font-size="11" style="fill:var(--muted)">excess RM variance inside R₅₀₀ over the null (rad²/m⁴); numbers: sight lines</text>')
hc = P['hosts_combined']
aria = (f"Excess rotation-measure variance inside R500 for sources behind clusters: SPICE-RACS radio galaxies {P['spice_hosts'][0]:.0f}, POSSUM radio galaxies "
        f"{P['possum_hosts'][0]:.0f}, both {hc['excess']:.0f} plus or minus {hc['sd']:.0f}, quasars {P['quasars_180'][0]:.0f}; POSSUM sources at the cluster redshift {M['excess_variance']:.0f}.")
svg = f'<svg id="possumbehindfig" viewBox="0 0 {W} {H}" role="img" aria-label="{aria}">' + ''.join(o) + '</svg>'
open(os.path.join(HERE, 'figure.svg'), 'w', encoding='utf-8').write(svg); print('wrote figure.svg', len(svg))
