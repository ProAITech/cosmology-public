"""Workbench Entry 231: figure.  A: the position-angle correlation beyond each null (xi+ minus the cell-shuffled null mean, units
of 1e-4, +-1 null sd), for LoTSS with FIRST (the test), each survey with itself, and the cross value a sky alignment would give
(the geometric mean of the two same-survey excesses).  B: each survey's own preferred position angle by declination band, drawn
as headless sticks at that angle, length proportional to the amplitude |<exp 2i PA>| (after the result).
Run from the repository root:  .venv/bin/python -I entries/231-jet-alignment/figure.py
"""
import json, math, os
HERE = os.path.dirname(os.path.abspath(__file__))
R = json.load(open(os.path.join(HERE, 'results.json'))); P = json.load(open(os.path.join(HERE, 'posthoc.json')))
M = lambda s: s.replace('-', '−')
W, H = 720, 320; o = []
r = R['results']; ex = {k: (r[k]['primary']['value'] - r[k]['primary']['null_mean']) * 1e4 for k in r}; sd = {k: r[k]['primary']['null_sd'] * 1e4 for k in r}
pred = math.sqrt(ex['LL'] * ex['FF'])
x0, x1 = 150, 340; lo, hi = -2.0, 7.0
X = lambda v: x0 + (v - lo) / (hi - lo) * (x1 - x0)
rows = [('LF', 'LoTSS × FIRST', 'the test', True), ('pred', 'if it were the sky', 'from the two below', False), ('LL', 'LoTSS × LoTSS', 'reported', True), ('FF', 'FIRST × FIRST', 'reported', True)]
for i, (k, lab, sub, meas) in enumerate(rows):
    y = 64 + i * 50
    if k == 'pred':
        o.append(f'<circle cx="{X(pred):.1f}" cy="{y}" r="5" style="fill:var(--surface);stroke:var(--bad);stroke-width:1.6"/>')
        o.append(f'<text x="{X(pred) + 9:.1f}" y="{y - 8}" font-size="10.5" style="fill:var(--bad)">{pred:.1f}</text>')
    else:
        v, s = ex[k], sd[k]
        o.append(f'<line x1="{X(v - s):.1f}" x2="{X(v + s):.1f}" y1="{y}" y2="{y}" style="stroke:var(--accent);stroke-width:2"/>')
        o.append(f'<circle cx="{X(v):.1f}" cy="{y}" r="5" style="fill:var(--accent)"/>')
        o.append(f'<text x="{X(v) + 9:.1f}" y="{y - 8}" font-size="10.5" style="fill:var(--accent)">t = {M(f"{r[k]["primary"]["t"]:+.2f}")}</text>')
    o.append(f'<text x="{x0 - 8}" y="{y + 1}" text-anchor="end" font-size="11" style="fill:var(--ink)">{lab}</text>')
    o.append(f'<text x="{x0 - 8}" y="{y + 14}" text-anchor="end" font-size="9.5" style="fill:var(--muted)">{sub}</text>')
yb = 64 + 4 * 50 - 22
o.append(f'<line x1="{X(0):.1f}" x2="{X(0):.1f}" y1="46" y2="{yb}" style="stroke:var(--muted);stroke-dasharray:3 3"/>')
o.append(f'<line x1="{x0}" x2="{x1}" y1="{yb}" y2="{yb}" style="stroke:var(--muted)"/>')
for v in (-2, 0, 2, 4, 6):
    o.append(f'<text x="{X(v):.1f}" y="{yb + 15}" text-anchor="middle" font-size="11" style="fill:var(--muted)">{M(str(v))}</text>')
o.append(f'<text x="{(x0 + x1) / 2:.1f}" y="{yb + 32}" text-anchor="middle" font-size="11.5" style="fill:var(--muted)">ξ₊ beyond the null, 10⁻⁴ (0.75–4°)</text>')
o.append('<text x="16" y="22" font-size="12.5" style="fill:var(--ink)">A · aligned within each telescope, not across them</text>')
# panel B
bands = ['dec -15 to 10', 'dec 10 to 30', 'dec 30 to 45', 'dec 45 to 60', 'dec 60 to 90']
labs = ['−15–10°', '10–30°', '30–45°', '45–60°', '60–90°']
cx0 = 470; dx = 52
for j, (surv, name) in enumerate((('lotss', 'LoTSS'), ('first', 'FIRST'))):
    y = 100 + j * 90
    o.append(f'<text x="{cx0 - 30}" y="{y + 4}" text-anchor="end" font-size="11" style="fill:var(--ink)">{name}</text>')
    for i, bnd in enumerate(bands):
        x = cx0 + i * dx
        g = P['global_preference'][surv].get(bnd)
        if not g:
            o.append(f'<text x="{x}" y="{y + 4}" text-anchor="middle" font-size="10" style="fill:var(--muted)">–</text>')
            continue
        amp = math.hypot(g[0], g[1]); ang = 0.5 * math.atan2(g[1], g[0])          # east of north
        L = min(40.0, amp * 400.0)
        ddx, ddy = math.sin(ang) * L / 2, -math.cos(ang) * L / 2                   # drawn with north up and east to the right
        o.append(f'<line x1="{x + ddx:.1f}" y1="{y + ddy:.1f}" x2="{x - ddx:.1f}" y2="{y - ddy:.1f}" style="stroke:var(--accent);stroke-width:3;stroke-linecap:round"/>')
        o.append(f'<text x="{x}" y="{y + 32}" text-anchor="middle" font-size="9.5" style="fill:var(--muted)">{amp:.3f}</text>')
for i, lb in enumerate(labs):
    o.append(f'<text x="{cx0 + i * dx}" y="{100 + 2 * 90 - 22}" text-anchor="middle" font-size="10.5" style="fill:var(--muted)">{lb}</text>')
o.append(f'<text x="{cx0 + 2 * dx}" y="{100 + 2 * 90 - 6}" text-anchor="middle" font-size="11.5" style="fill:var(--muted)">declination</text>')
o.append('<text x="372" y="22" font-size="12.5" style="fill:var(--ink)">B · each telescope’s own preferred angle*</text>')
o.append('<text x="372" y="40" font-size="10" style="fill:var(--muted)">sticks at the preferred angle (north up, east right); length ∝ amplitude</text>')
o.append(f'<text x="16" y="{H - 6}" font-size="10" style="fill:var(--muted)">* after the result. A: open circle, the cross value a common sky alignment would give: √(LoTSS excess × FIRST excess).</text>')
aria = M(f'Entry 231. Position-angle correlation 0.75 to 4 degrees: LoTSS with FIRST t = {r["LF"]["primary"]["t"]:+.2f}; LoTSS with itself t = {r["LL"]["primary"]["t"]:+.2f}; '
         f'FIRST with itself t = {r["FF"]["primary"]["t"]:+.2f}. A sky alignment would give {pred:.1f} times 10 to the minus 4 across the telescopes; the measured value is {ex["LF"]:.1f} plus or minus {sd["LF"]:.1f}. '
         'Each telescope prefers its own position angle: LoTSS about 63 degrees at all declinations, FIRST turning toward north-south above +45 degrees.')
svg = f'<svg id="jetalignfig" viewBox="0 0 {W} {H}" role="img" aria-label="{aria}">' + ''.join(o) + '</svg>'
open(os.path.join(HERE, 'figure.svg'), 'w', encoding='utf-8').write(svg); print('wrote', len(svg))
