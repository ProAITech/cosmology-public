"""Workbench Entry 246: figure.  Reads results.json and sample.json; writes figure.svg (colours from the page's CSS variables).
Each Cepheid's parallax minus its cluster's, DR3 (Lindegren 2021 recipe, muted) and DR4 (DPAC's tentative bias, accent), with
formal errors.  Run from the repository root:  python3 entries/246-cluster-cepheids-dr4/figure.py"""
import json, os, math
HERE = os.path.dirname(os.path.abspath(__file__))
R = json.load(open(os.path.join(HERE, 'results.json'))); S = json.load(open(os.path.join(HERE, 'sample.json')))['clusters']
names = sorted(R['clusters'], key=lambda c: S[c]['plx_dr3'])
W, H, x0, x1, y0, y1 = 700, 360, 80, 670, 40, 270
lo, hi = -90, 70
X = lambda i: x0 + (i + 0.5) / len(names) * (x1 - x0); Y = lambda v: y1 - (v - lo) / (hi - lo) * (y1 - y0)
o = []
for v in range(-80, 61, 20):
    o.append(f'<line x1="{x0}" x2="{x1}" y1="{Y(v):.1f}" y2="{Y(v):.1f}" style="stroke:var(--rule);stroke-width:{1.3 if v == 0 else 0.6}"/>')
    o.append(f'<text x="{x0 - 8}" y="{Y(v) + 4:.1f}" text-anchor="end" font-size="11" style="fill:var(--muted)">{("+" if v > 0 else "") + str(v).replace("-", "−")}</text>')
for i, c in enumerate(names):
    ac = S[c]['ac'] * 1e3; x = X(i)
    r3 = S[c]['cep_dr3']
    if r3 and r3['parallax'] is not None:
        d3 = ((r3['parallax'] - r3['zp_l21']) - S[c]['plx_dr3']) * 1e3; e3 = math.hypot(r3['parallax_error'] * 1e3, ac)
        o.append(f'<line x1="{x - 5:.1f}" x2="{x - 5:.1f}" y1="{Y(max(lo, d3 - e3)):.1f}" y2="{Y(min(hi, d3 + e3)):.1f}" style="stroke:var(--muted);stroke-width:1.2"/>')
        o.append(f'<circle cx="{x - 5:.1f}" cy="{Y(max(lo, min(hi, d3))):.1f}" r="3.2" style="fill:var(--bg);stroke:var(--muted);stroke-width:1.3"/>')
    cp = R['clusters'][c]['cep']
    if cp and cp['bias'] is not None:
        d4 = ((cp['plx'] - cp['bias']) - R['clusters'][c]['dr4']) * 1e3; e4 = math.hypot(cp['err'] * 1e3, ac)
        o.append(f'<line x1="{x + 5:.1f}" x2="{x + 5:.1f}" y1="{Y(max(lo, d4 - e4)):.1f}" y2="{Y(min(hi, d4 + e4)):.1f}" style="stroke:var(--accent);stroke-width:1.6"/>')
        o.append(f'<circle cx="{x + 5:.1f}" cy="{Y(max(lo, min(hi, d4))):.1f}" r="3.8" style="fill:var(--accent)"/>')
    o.append(f'<text x="{x:.1f}" y="{y1 + 14}" text-anchor="end" font-size="10" transform="rotate(-45 {x:.1f} {y1 + 14})" style="fill:var(--muted)">{c.split("-")[0] + " " + c.split("-")[1].title()}</text>')
m4 = R['cepheid_minus_cluster']['mean_uas']
o.append(f'<line x1="{x0}" x2="{x1}" y1="{Y(m4):.1f}" y2="{Y(m4):.1f}" style="stroke:var(--accent);stroke-width:1;stroke-dasharray:5 4"/>')
o.append(f'<text x="{x1 - 4}" y="{Y(hi) + 14:.1f}" text-anchor="end" font-size="11" style="fill:var(--accent)">DR4, DPAC recipe: mean {m4:+.1f} ± {R["cepheid_minus_cluster"]["err_uas"]:.1f} µas</text>'.replace('-', '−').replace('+', '+'))
o.append(f'<text x="{x1 - 4}" y="{Y(hi) + 30:.1f}" text-anchor="end" font-size="11" style="fill:var(--muted)">open: DR3, Lindegren recipe</text>')
o.append(f'<text x="18" y="{(y0 + y1) / 2:.1f}" transform="rotate(-90 18 {(y0 + y1) / 2:.1f})" text-anchor="middle" font-size="12" style="fill:var(--muted)">Cepheid − its cluster (µas)</text>')
aria = (f"Parallax of each of 16 cluster Cepheids minus its cluster's, in DR3 and DR4. With DPAC's DR4 bias the Cepheids agree with their "
        f"clusters to {m4:+.1f} plus or minus {R['cepheid_minus_cluster']['err_uas']:.1f} microarcseconds; V340 Nor is the one outlier.")
svg = f'<svg id="clcfig" viewBox="0 0 {W} {H}" role="img" aria-label="{aria}">' + ''.join(o) + '</svg>'
open(os.path.join(HERE, 'figure.svg'), 'w', encoding='utf-8').write(svg); print('wrote', len(svg))
