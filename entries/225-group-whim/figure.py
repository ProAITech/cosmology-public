"""Workbench Entry 225: figure.  Reads results.json and posthoc.json; writes figure.svg (colours from the page's CSS variables).
Two panels, within 2 splashback radii (A) and at 2-7 (B): the excess rotation-measure variance over sight lines beyond 7 radii, for
the frozen SPICE-RACS test and its Anderson-foreground variant (against turned groups), and, after the result, for the POSSUM pilot
with the paper's 55 groups (bootstrap over whole fields) and with Tully's groups (plain contrast).  Band: the published excess.
Run from the repository root:  python3 entries/225-group-whim/figure.py
"""
import json, os
HERE = os.path.dirname(os.path.abspath(__file__))
R = json.load(open(os.path.join(HERE, 'results.json'))); P = json.load(open(os.path.join(HERE, 'posthoc.json')))
M = lambda s: s.replace('-', '−')
W, H = 720, 260
pr, af = R['primary'], R['reported']['anderson_foreground']; fb = P['field_block']
rows = [('SPICE-RACS, frozen', {k: (pr[k]['excess'], pr[k]['null_sd']) for k in 'AB'}, 'var(--accent)'),
        ('SPICE-RACS, paper’s foreground', {k: (af[k]['excess'], af[k]['null_sd']) for k in 'AB'}, 'var(--muted)'),
        ('POSSUM pilot, paper’s groups*', {'A': tuple(fb['their_groups']['field_block']['D_A']), 'B': tuple(fb['their_groups']['field_block']['D_B'])}, 'var(--ink)'),
        ('POSSUM pilot, Tully’s groups*', {'A': (fb['tully_groups']['D_A'], None), 'B': (fb['tully_groups']['D_B'], None)}, 'var(--ink)')]
claim = {'A': (47.6, 26.0, 75.7), 'B': (17.6, 9.0, 29.2)}
o = []
lo, hi = -40, 90
panels = [('A', 'within 2 splashback radii', 250, 470), ('B', '2–7 splashback radii', 500, 715)]
y0, dy = 46, 38
for key, title, u0, u1 in panels:
    U = lambda v, u0=u0, u1=u1: u0 + (v - lo) / (hi - lo) * (u1 - u0)
    yb = y0 + dy * len(rows)
    c0, cl, ch = claim[key]
    o.append(f'<rect x="{U(cl):.1f}" y="{y0 - 14}" width="{U(ch) - U(cl):.1f}" height="{yb - y0 + 10}" style="fill:var(--bad);opacity:0.12"/>')
    o.append(f'<line x1="{U(c0):.1f}" x2="{U(c0):.1f}" y1="{y0 - 14}" y2="{yb - 4}" style="stroke:var(--bad);stroke-width:1.5"/>')
    o.append(f'<line x1="{U(0):.1f}" x2="{U(0):.1f}" y1="{y0 - 14}" y2="{yb - 4}" style="stroke:var(--muted);stroke-dasharray:3 3"/>')
    o.append(f'<text x="{(u0 + u1) / 2:.1f}" y="{y0 - 22}" text-anchor="middle" font-size="12" style="fill:var(--ink)">{title}</text>')
    for v in (-40, 0, 40, 80):
        o.append(f'<text x="{U(v):.1f}" y="{yb + 10}" text-anchor="middle" font-size="11" style="fill:var(--muted)">{M(str(v))}</text>')
    for i, (lab, vals, col) in enumerate(rows):
        y = y0 + dy * i; v, s = vals[key]
        if s is not None:
            o.append(f'<line x1="{U(max(lo, v - s)):.1f}" x2="{U(min(hi, v + s)):.1f}" y1="{y}" y2="{y}" style="stroke:{col};stroke-width:2"/>')
            o.append(f'<circle cx="{U(v):.1f}" cy="{y}" r="5" style="fill:{col}"/>')
        else:
            o.append(f'<circle cx="{U(v):.1f}" cy="{y}" r="5" style="fill:var(--surface);stroke:{col};stroke-width:1.6"/>')
for i, (lab, _, col) in enumerate(rows):
    o.append(f'<text x="236" y="{y0 + dy * i + 4}" text-anchor="end" font-size="11.5" style="fill:var(--ink)">{lab}</text>')
o.append(f'<text x="482" y="{y0 + dy * len(rows) + 28}" text-anchor="middle" font-size="11.5" style="fill:var(--muted)">excess rotation-measure variance over sight lines beyond 7 radii, rad²/m⁴</text>')
o.append(f'<text x="16" y="{H - 8}" font-size="10.5" style="fill:var(--muted)">* after the result; filled: bootstrap over whole fields; open: plain contrast, no error. Band: the published excess.</text>')
aria = M(f'Excess rotation-measure variance around nearby galaxy groups. SPICE-RACS frozen test: {pr["A"]["excess"]:.1f} plus or minus {pr["A"]["null_sd"]:.1f} '
         f'within 2 splashback radii and {pr["B"]["excess"]:.1f} plus or minus {pr["B"]["null_sd"]:.1f} at 2 to 7, against published 47.6 and 17.6.')
svg = f'<svg id="groupwhimfig" viewBox="0 0 {W} {H}" role="img" aria-label="{aria}">' + ''.join(o) + '</svg>'
open(os.path.join(HERE, 'figure.svg'), 'w', encoding='utf-8').write(svg)
print('wrote entries/225-group-whim/figure.svg', len(svg))
