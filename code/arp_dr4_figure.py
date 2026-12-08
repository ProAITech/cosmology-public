"""Workbench Entry 194, Arp's ejected quasars on Gaia DR4: figure.  Reads code/arp_dr4_result.json (the frozen run of
3 December 2026) and writes code/arp_dr4_figure.svg, an inline SVG for the Workbench (colours from the page's CSS variables).

Each row is one test, in units of what ejection predicts: for a field, the mean outward drift of its quasars divided by the
drift that 12,000 km/s across the line of sight gives at the field's distance; for the stack, the outward speed within 200 kpc
divided by 7,400 km/s (Entry 17's slowest model).  0 is no motion, 1 is the prediction.  Bars are one standard error; the tick
is the 95% upper limit.  Grey: Gaia DR3 (Entry 17's inputs, rebuilt); colour: DR4.  The open marker is post hoc: M82 without
Dahlem 7, the catalogued quasar that DR4 classifies as a late-G star.
Run from the repository root:  python3 code/arp_dr4_figure.py
"""
import json
import os

HERE = os.path.dirname(os.path.abspath(__file__))
R = json.load(open(os.path.join(HERE, 'arp_dr4_result.json'), encoding='utf-8'))
W, H = 700, 400
x0, x1, y0 = 200, 640, 34
lo, hi = -1.5, 2.5
MINUS = lambda v: str(v).replace('-', '\u2212')
X = lambda v: x0 + (min(max(v, lo), hi) - lo) / (hi - lo) * (x1 - x0)


def rowvals(run):
    out = []
    w = run['stack_within200']
    out.append(('Stack: 874 galaxies, within 200 kpc', w['v'][0] / 7400, w['v'][1] / 7400, run['stack_ul95_kms'] / 7400))
    for f in run['fields']:
        out.append((f"{f['name']} ({f['n']} quasars)", f['mr'] / f['pred'], f['er'] / f['pred'], f['ul95'] / f['pred']))
    return out


r3, r4 = rowvals(R['dr3_rehearsal']), rowvals(R['dr4'])
ph = R['posthoc']['m82_without_dahlem7']
m82 = next(f for f in R['dr4']['fields'] if f['name'] == 'M82')
post = ('  M82 without Dahlem 7 (post hoc)', ph['mr'] / m82['pred'], ph['er'] / m82['pred'], (max(ph['mr'], 0) + 1.645 * ph['er']) / m82['pred'])
dy = 44
y1 = y0 + dy * (len(r4) + 1)
o = []
for v in (-1, 0, 1, 2):
    o.append(f'<line x1="{X(v):.1f}" x2="{X(v):.1f}" y1="{y0 - 6}" y2="{y1}" style="stroke:var(--rule)"/>')
    o.append(f'<text x="{X(v):.1f}" y="{y1 + 16}" text-anchor="middle" font-size="11" style="fill:var(--muted)">{MINUS(v)}</text>')
o.append(f'<line x1="{X(0):.1f}" x2="{X(0):.1f}" y1="{y0 - 14}" y2="{y1}" style="stroke:var(--good);stroke-width:1.4"/>')
o.append(f'<text x="{X(0) - 3:.1f}" y="{y0 - 18}" text-anchor="end" font-size="11" style="fill:var(--good)">no motion</text>')
o.append(f'<line x1="{X(1):.1f}" x2="{X(1):.1f}" y1="{y0 - 14}" y2="{y1}" style="stroke:var(--bad);stroke-dasharray:4 3;stroke-width:1.4"/>')
o.append(f'<text x="{X(1) + 3:.1f}" y="{y0 - 18}" font-size="11" style="fill:var(--bad)">ejection, the authors’ speed</text>')
for i, ((lab, m3, e3, u3), (name, m4, e4, u4)) in enumerate(zip(r3, r4)):
    y = y0 + dy * (i + 0.5 + (1 if i >= 2 else 0))
    o.append(f'<text x="{x0 - 10}" y="{y + 4:.1f}" text-anchor="end" font-size="11.5" style="fill:var(--ink)">{name}</text>')
    for (m, e, u, col, dyy, rad) in ((m3, e3, u3, 'var(--muted)', -7, 3.5), (m4, e4, u4, 'var(--accent)', 6, 5)):
        yy = y + dyy
        o.append(f'<line x1="{X(m - e):.1f}" x2="{X(m + e):.1f}" y1="{yy:.1f}" y2="{yy:.1f}" style="stroke:{col};stroke-width:2"/>')
        o.append(f'<circle cx="{X(m):.1f}" cy="{yy:.1f}" r="{rad}" style="fill:{col}"/>')
        o.append(f'<line x1="{X(u):.1f}" x2="{X(u):.1f}" y1="{yy - 5:.1f}" y2="{yy + 5:.1f}" style="stroke:{col};stroke-width:2"/>')
yp = y0 + dy * 2.5
lab, m, e, u = post
o.append(f'<text x="{x0 - 10}" y="{yp + 4:.1f}" text-anchor="end" font-size="11" style="fill:var(--muted)">{lab.strip()}</text>')
o.append(f'<line x1="{X(m - e):.1f}" x2="{X(m + e):.1f}" y1="{yp:.1f}" y2="{yp:.1f}" style="stroke:var(--accent);stroke-width:2"/>')
o.append(f'<circle cx="{X(m):.1f}" cy="{yp:.1f}" r="4.5" style="fill:var(--bg);stroke:var(--accent);stroke-width:2"/>')
o.append(f'<line x1="{X(u):.1f}" x2="{X(u):.1f}" y1="{yp - 5:.1f}" y2="{yp + 5:.1f}" style="stroke:var(--accent);stroke-width:2"/>')
o.append(f'<circle cx="{x0 + 4}" cy="{H - 30}" r="3.5" style="fill:var(--muted)"/><text x="{x0 + 12}" y="{H - 26}" font-size="11" style="fill:var(--muted)">Gaia DR3</text>')
o.append(f'<circle cx="{x0 + 84}" cy="{H - 30}" r="5" style="fill:var(--accent)"/><text x="{x0 + 93}" y="{H - 26}" font-size="11" style="fill:var(--accent)">Gaia DR4</text>')
o.append(f'<text x="{x0 + 160}" y="{H - 26}" font-size="11" style="fill:var(--muted)">bar: ±1 standard error; tick: 95% upper limit</text>')
o.append(f'<text x="{(x0 + x1) / 2:.1f}" y="{H - 6}" text-anchor="middle" font-size="12" style="fill:var(--muted)">outward motion ÷ the motion ejection predicts</text>')
dec = {f['name']: f['decision'] for f in R['dr4']['fields']}
aria = ('Outward motion of quasars around Arp’s showcase galaxies, in units of what ejection at 12,000 kilometres per second predicts. '
        + '; '.join(f"{n}: {d}" for n, d in dec.items()) + f". The stack of 648 galaxies: {R['dr4']['stack_decision']}.")
svg = (f'<svg id="arpdr4fig" viewBox="0 0 {W} {H}" role="img" aria-label="{aria}" xmlns="http://www.w3.org/2000/svg" '
       f'font-family="var(--sans, system-ui, sans-serif)">' + ''.join(o) + '</svg>')
open(os.path.join(HERE, 'arp_dr4_figure.svg'), 'w', encoding='utf-8').write(svg + '\n')
print('wrote code/arp_dr4_figure.svg', len(svg))
