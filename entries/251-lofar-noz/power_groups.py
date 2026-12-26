"""Workbench Entry 251, power study before the rule (positions, redshifts and peak fluxes only; no polarized flag is read).
Do galaxy groups (Wen & Han 2024 clusters with M500 < 1e14 Msun) depolarize background LoTSS sources at 144 MHz?
Counts the sample sources by class around groups, away from every massive cluster (M500 >= 1e14, beyond 4 R500), and the
expected polarized counts from Entry 250's published global shares by peak flux (entries/250-lofar-depolarization/power.json).
Data: as Entry 250 (LoTSS DR2 VAC v1.2, data/lotss-dr2-vac/; Wen & Han 2024, data/wen-han-2024/).
Run from the repository root:  .venv/bin/python -I entries/251-lofar-noz/power_groups.py"""
import json, os, sys
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); ROOT = os.path.dirname(os.path.dirname(HERE))
sys.path.insert(0, os.path.join(ROOT, 'entries', '250-lofar-depolarization'))
import lofar_depol as L   # noqa: E402
c = L.c

def all_wen_han():
    cls = []
    for t in ('table2_dec_lt50.tsv', 'table2_dec_ge50.tsv'):
        L.WH.TAB = os.path.join(ROOT, 'data', 'wen-han-2024', t)
        cl, _ = L.WH.load(bmin=0.0); cls.append(cl)
    return {k: np.concatenate([q[k] for q in cls]) for k in ('l', 'b', 'th', 'z', 'm500')}

if __name__ == '__main__':
    S = L.sources(); vec = c.gal_unit(S['l'], S['b'])
    W = all_wen_han()
    mass = {k: v[W['m500'] >= 10.0] for k, v in W.items()}; grp = {k: v[W['m500'] < 10.0] for k, v in W.items()}
    out = dict(n_sources=int(len(S['z'])), n_massive=int(len(mass['z'])), n_groups=int(len(grp['z'])),
               group_m500_1e13_pct=[float(q) for q in np.percentile(grp['m500'], [0, 5, 25, 50, 75, 95, 100])],
               group_z_pct=[float(q) for q in np.percentile(grp['z'], [5, 25, 50, 75, 95])],
               group_theta500_arcmin_pct=[float(q) for q in np.percentile(grp['th'] * 60, [5, 25, 50, 75, 95])])
    xm, wm = L.scaled(vec, mass)                     # massive clusters, out to 4 R500
    away = ~np.isfinite(xm)
    xg, wg = L.scaled(vec, grp)                      # nearest group by theta/theta500, out to 4 R500
    zg = grp['z'][np.maximum(wg, 0)]
    bk = (wg >= 0) & (S['z'] - 2 * S['ze'] > zg + 0.1)
    fr = (wg >= 0) & (S['z'] + 2 * S['ze'] < zg - 0.02)
    mem = (wg >= 0) & (np.abs(S['z'] - zg) <= 0.02 + 2 * S['ze'])
    sh = json.load(open(os.path.join(ROOT, 'entries', '250-lofar-depolarization', 'power.json')))['global_share']
    edges = [3, 10, 30, 100, 300, 1e9]; shares = [sh['3-10'][2], sh['10-30'][2], sh['30-100'][2], sh['100-300'][2], sh['300-1000000.0'][2]]
    p = np.array(shares)[np.digitize(S['pk'], edges[1:-1])]
    out['away_from_massive'] = int(away.sum())
    for lo in (2.0, 3.0, 4.0):
        f = away & ~(xg < lo)
        out[f'field_beyond_{lo:g}R500_of_groups'] = dict(n=int(f.sum()), expected_polarized=float(p[f].sum()))
    for lab, sel in (('background', bk), ('foreground', fr), ('members', mem)):
        for k, (a, b) in (('A', (0, 1)), ('B', (1, 2)), ('C', (2, 4))):
            m = away & sel & (xg >= a) & (xg < b)
            e = float(p[m].sum())
            out[f'{lab}_{k}'] = dict(n=int(m.sum()), expected_polarized=e, sd=float(np.sqrt((p[m] * (1 - p[m])).sum())),
                                     t_if_kept_0p8=float(-0.2 * e / np.sqrt(max(e, 1e-9))), t_if_kept_0p6=float(-0.4 * e / np.sqrt(max(e, 1e-9))))
    m = away & bk & (xg < 1)
    out['background_A_group_m500_median_1e13'] = float(np.median(grp['m500'][wg[m]]))
    json.dump(out, open(os.path.join(HERE, "power_groups.json"), "w"), indent=1)
    print(json.dumps(out, indent=1))
