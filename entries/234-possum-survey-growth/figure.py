"""Workbench Entry 234: figure (Fig. 280).  Left: noise-removed RM scatter V per redshift octile, POSSUM's 5,836 new sight lines (work/primary.npz)
and the union of Entries 171-174 (Entry 174's union.npz); bars: one sd from 400 bootstraps.  Right: growth of V per unit log10(1+z), above
shuffled redshifts, for this entry (results.json, posthoc_*.json) and the earlier tests (Entries 188/196, 223, 244).  Bars: one sd.
Writes figure.svg."""
import json, os, sys
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); ROOT = os.path.dirname(os.path.dirname(HERE)); sys.path.insert(0, HERE)
import posthoc_fraction as H
J = lambda *p: json.load(open(os.path.join(*p)))
R, S1, SK = J(HERE, 'results.json'), J(HERE, 'posthoc_sources.json'), J(HERE, 'posthoc_sky.json')
M = J(ROOT, 'entries', '223-mightee-growth', 'results.json'); G = J(ROOT, 'entries', '244-photoz-growth', 'results.json')
rng = np.random.default_rng(1)
def octiles(z, d, e):
    out = []
    for g in np.array_split(np.argsort(z), 8):
        b = [H.V(d[i], e[i]) for i in (rng.choice(g, len(g)) for _ in range(400))]
        out.append((float(np.mean(np.log10(1 + z[g]))), H.V(d[g], e[g]), float(np.std(b))))
    return out
P1 = H.sample(); U = np.load(H.P.UNION); new, old = octiles(P1['z'], P1['d'], P1['e']), octiles(U['z'], U['d'], U['e'])
W, HH = 760, 330; x0, x1, y0, y1 = 58, 330, 40, 280; hi = 120.0
X = lambda lz: x0 + (lz - 0.08) / (0.62 - 0.08) * (x1 - x0); Y = lambda v: y1 - v / hi * (y1 - y0)
T = lambda x, y, s, a='start', c='var(--muted)', z=11, w='': f'<text x="{x:.1f}" y="{y:.1f}" text-anchor="{a}" font-size="{z}"{w} style="fill:{c}">{s}</text>'
o = [T(x0, 20, 'Scatter against redshift', c='var(--ink)', z=12.5)]
for v in (0, 40, 80, 120):
    o.append(f'<line x1="{x0}" x2="{x1}" y1="{Y(v):.1f}" y2="{Y(v):.1f}" style="stroke:var(--rule);stroke-width:{1.2 if v == 0 else 0.7}"/>' + T(x0 - 7, Y(v) + 4, v, 'end'))
for z in (0.5, 1, 2, 3):
    o.append(T(X(np.log10(1 + z)), y1 + 17, f'{z:g}', 'middle'))
o.append(T((x0 + x1) / 2, y1 + 36, 'quasar redshift', 'middle'))
o.append(f'<text transform="translate(16,{(y0 + y1) / 2:.0f}) rotate(-90)" text-anchor="middle" font-size="11" style="fill:var(--muted)">extra RM scatter V, rad²/m⁴</text>')
for data, col, ring in ((old, 'var(--muted)', True), (new, 'var(--accent)', False)):
    for lz, v, s in data:
        o.append(f'<line x1="{X(lz):.1f}" x2="{X(lz):.1f}" y1="{Y(v - s):.1f}" y2="{Y(min(v + s, hi)):.1f}" style="stroke:{col};stroke-width:2"/>')
        o.append(f'<circle cx="{X(lz):.1f}" cy="{Y(v):.1f}" r="4.5" style="fill:{"var(--bg)" if ring else col};stroke:{col};stroke-width:2"/>')
o.append(f'<circle cx="{x0 + 14}" cy="{y0 + 8}" r="4.5" style="fill:var(--accent)"/>' + T(x0 + 24, y0 + 12, 'POSSUM, new sight lines'))
o.append(f'<circle cx="{x0 + 14}" cy="{y0 + 26}" r="4.5" style="fill:var(--bg);stroke:var(--muted);stroke-width:2"/>' + T(x0 + 24, y0 + 30, 'SPICE-RACS (Entries 171–174)'))
p = R['primary']; g = lambda d: (d['excess'], d['null_sd'], d['n'])
q = G['primary']; m = M['primary']; m = dict(m, excess=m['s_V'] - m['null_mean'])
rows = [('SPICE-RACS quasars', (62.8, 20.6, 10449), 'm'), ('MIGHTEE, faint', g(m), 'm'), ('radio galaxies', g(q), 'm'), None,
        ('POSSUM quasars, the rule', g(p), 'a'), ('at least 1% polarised', g(S1['true pfrac 0.01-0.3']), 'a'),
        ('less polarised half', g(S1['less polarised at fixed flux']), 'a'), ('more polarised half', g(S1['more polarised at fixed flux']), 'a'),
        ('neighbours, same z given', g(SK["stand-ins at the quasars' positions"]), 'm')]
a0, a1 = 545, 735; A = lambda v: a0 + (v + 40) / (240 + 40) * (a1 - a0)
o.append(T(375, 20, 'Growth with redshift, test by test', c='var(--ink)', z=12.5))
o.append(f'<line x1="{A(0):.1f}" x2="{A(0):.1f}" y1="{y0 - 6}" y2="{y1}" style="stroke:var(--rule);stroke-width:1.2;stroke-dasharray:4 3"/>')
for i, r in enumerate(rows):
    if r is None: continue
    n, (v, s, k), c = r; yy = y0 + 8 + i * 27; col = 'var(--accent)' if c == 'a' else 'var(--muted)'
    o.append(T(375, yy + 4, n) + f'<line x1="{A(v - s):.1f}" x2="{A(v + s):.1f}" y1="{yy}" y2="{yy}" style="stroke:{col};stroke-width:2"/><circle cx="{A(v):.1f}" cy="{yy}" r="4.5" style="fill:{"var(--bg)" if c == "m" else col};stroke:{col};stroke-width:2"/>')
for v in (0, 100, 200):
    o.append(T(A(v), y1 + 17, v, 'middle'))
o.append(T((a0 + a1) / 2, y1 + 36, 'growth, rad²/m⁴ per unit log₁₀(1+z)', 'middle'))
aria = (f"Left: extra rotation-measure scatter of POSSUM's 5,836 new quasar sight lines rises from {new[0][1]:.0f} to {new[-1][1]:.0f} rad2/m4 between redshift 0.5 and 2.8. Right: growth with redshift: "
        + '; '.join(f'{r[0]} {r[1][0]:.0f} plus or minus {r[1][1]:.0f}' for r in rows if r) + '.')
svg = f'<svg id="possumgrowthfig" viewBox="0 0 {W} {HH}" role="img" aria-label="{aria}">' + ''.join(o) + '</svg>'
open(os.path.join(HERE, 'figure.svg'), 'w', encoding='utf-8').write(svg); print(aria); print([tuple(round(a, 2) for a in b) for b in old])
