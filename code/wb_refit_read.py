#!/usr/bin/env python3
# Workbench Entry 114, check of 26 December 2026: reads the fits written by wb_refit.js and applies the note's rule (section 114).
#   python3 code/wb_refit_read.py selftest        reads the 3 December fits (code/wb_dr4_result.json) and must return their published numbers
#   python3 code/wb_refit_read.py plan <dir>      writes the plans: repro.json (step 1), recheck.json (step 2), reported.json (step 4)
#   python3 code/wb_refit_read.py read <dir>      reads every finished fit and writes code/wb_refit_result.json
# read_boost is readBoost of code/wb_dr4.js line for line; the two draws (16 and 17 orbits per pair) are averaged in chi^2, as there.
import json, math, os, sys, pathlib
ROOT = pathlib.Path(__file__).resolve().parent.parent
MU = [0, .025, .05, .075, .1, .125, .15, .175, .2, .225, .25, .275, .3, .4, .5, .7, 1.0]; BOOST_PER_MU = 16.8


def reading(b, red):
    return 'none (poor fit)' if red > 5 else 'Newton' if b < 2 else 'sharp MOND' if 3 <= b <= 4 else 'galaxy-calibrated MOND' if b >= 12 else 'between readings'


def read_boost(chi, npar=5):                       # chi: {mu: chi2}
    prof = [(m * BOOST_PER_MU, chi[m]) for m in MU]; k = min(range(len(prof)), key=lambda i: prof[i][1])
    c2, dof = prof[k][1], 30 - npar; s = max(1, c2 / dof); D = [(x, (c - c2) / s) for x, c in prof]; best = D[k][0]
    if 0 < k < len(D) - 1:
        (x0, y0), (x1, y1), (x2, y2) = D[k - 1:k + 2]; den = (x0 - x1) * (x0 - x2) * (x1 - x2)
        A = (x2 * (y1 - y0) + x1 * (y0 - y2) + x0 * (y2 - y1)) / den; B = (x2 * x2 * (y0 - y1) + x1 * x1 * (y2 - y0) + x0 * x0 * (y1 - y2)) / den
        if A > 0: best = -B / (2 * A)

    def cross(d):
        i = k
        while 0 <= i < len(D):
            j = i + d
            if j < 0 or j >= len(D): return None
            if D[j][1] >= 1: (xa, ya), (xb, yb) = D[i], D[j]; return xa + (1 - ya) * (xb - xa) / (yb - ya)
            i = j
    c = cross(-1); lo = 0 if k == 0 or c is None else c; hi = cross(1)
    return dict(boost=round(best, 2), lo=round(lo, 2), hi=None if hi is None else round(hi, 2), chi2min=round(c2, 2), scale=round(s, 3),
                newton_sigma=round(math.sqrt(max(D[0][1], 0)), 2), galaxy_mond_sigma=round(math.sqrt(max(D[-1][1], 0)), 2), reading=reading(best, c2 / dof), profile=[[round(x + 1e-9, 2), round(y, 2)] for x, y in D])


def name(masses, sample, R, mu, lab): return f'{masses}_{sample}_r{R}_{lab}_mu{mu}.json'


def plan(d):
    d = pathlib.Path(d); d.mkdir(parents=True, exist_ok=True)
    job = lambda m, s, R, mu, lab, lo, hi, dplx=0, al=None: [m, s, R, mu, lo, hi, 0.01, dplx, str(d / name(m, s, R, mu, lab))] + ([al] if al else [])
    S = [(s, R) for s in ('25', '50') for R in (16, 17)]
    # the old masses are run on the wide range at once: the old range 0.95-1.02 is read from the same file
    P = dict(repro=[job('old', s, R, mu, 'wide', 0.85, 1.08) for mu in (0, 1.0) for s, R in S],
             recheck=[job('pm', s, R, mu, 'wide', 0.85, 1.08) for mu in MU for s, R in S],
             reported=[job('old', s, R, mu, 'wide', 0.85, 1.08) for mu in MU for s, R in S]
             + [job('pm', s, R, mu, 'plx', 0.85, 1.08, 0.046) for mu in MU for s, R in S]
             + [job('pm', s, R, mu, 'alpha', 0.85, 1.08, 0, '2.5,3.0') for mu in MU for s, R in S])
    for k, v in P.items(): (d / f'{k}.json').write_text(json.dumps(v)); print(k, len(v), 'jobs')


def best_of(files, lo, hi):                         # the best fit of one gravity, from one or more files, with kappa between lo and hi
    q = [a for f in files for a in json.loads(f.read_text())['all'] if lo - 1e-9 <= a[3] <= hi + 1e-9]
    return min(q, key=lambda a: a[4])


def variant(d, masses, labs, lo, hi):
    out = {}
    for s in ('25', '50'):
        per = {}
        for R in (16, 17):
            fs = {mu: [d / name(masses, s, R, mu, l) for l in labs] for mu in MU}
            if not all(f.exists() for v in fs.values() for f in v): return None
            per[R] = {mu: best_of(v, lo, hi) for mu, v in fs.items()}
        ex = json.loads((d / name(masses, s, 16, 0, labs[0])).read_text())
        out['B' + s] = dict(N=ex['N'], kept=ex['kept'], decision=read_boost({mu: (per[16][mu][4] + per[17][mu][4]) / 2 for mu in MU}),
                            draws={f'r{R}': read_boost({mu: per[R][mu][4] for mu in MU}) for R in per},
                            fits={f'r{R}': [[mu, round(b[4], 4), *b[:4]] for mu, b in per[R].items()] for R in per}, fit_columns=['mu', 'chi2', 'alpha_w', 'f_c', 'v_k', 'kappa'],
                            kappa_at_edge=[f'r{R} mu {mu}' for R in per for mu, b in per[R].items() if b[3] < lo + 1e-6 or b[3] > hi - 1e-6],
                            boost_beyond_10000AU=json.loads((d / name(masses, s, 16, 1.0, labs[0])).read_text())['boost_beyond_10000AU'])
    return out


def orders(d):                                      # step 1: how far chi^2 moves when the same pairs come in another order (each pair then gets other random orbits)
    out = {}; old = json.loads((ROOT / 'code/wb_dr4_result.json').read_text())['fits']
    for s in ('25', '50'):
        for R in (16, 17):
            for mu, m in ((0, '0'), (1.0, '1.0')):
                fs = sorted((d.parent / 'order').glob(f'full_{s}_r{R}_mu{m}_o*.json')) + [d / name('old', s, R, mu, 'wide')]
                v = [best_of([f], 0.95, 1.02)[4] for f in fs if f.exists()]
                if len(v) < 3: continue
                a = sum(v) / len(v); sd = (sum((x - a) ** 2 for x in v) / (len(v) - 1)) ** 0.5; then = {p[0]: p[1] for p in old[f'dB{s}r{R}']['per_mu']}[mu]
                out[f'B{s} r{R} mu {mu}'] = dict(run_of_3_December=then, this_order=round(v[-1], 4), orders=len(v), mean=round(a, 2), sd=round(sd, 2), lowest=round(min(v), 2), highest=round(max(v), 2))
    one = {}
    for s, R, mu, m in (('25', 16, 0, '0'), ('25', 16, 1.0, '1.0'), ('50', 17, 1.0, '1.0')):   # the best settings of 3 December, 24 orders each
        t = next(p for p in old[f'dB{s}r{R}']['per_mu'] if p[0] == mu)
        v = [a[4] for f in sorted((d.parent / 'order').glob(f'one_{s}_r{R}_mu{m}_o*.json')) for a in json.loads(f.read_text())['all'] if a[:4] == t[2:6]]
        if v: a = sum(v) / len(v); sd = (sum((x - a) ** 2 for x in v) / (len(v) - 1)) ** 0.5; one[f'B{s} r{R} mu {mu}'] = dict(settings=t[2:6], run_of_3_December=t[1], orders=len(v), mean=round(a, 2), sd=round(sd, 2), z=round((t[1] - a) / sd, 2))
    return dict(best_fit_over_the_old_grid=out, at_the_settings_of_3_December=one)


def read(d):
    d = pathlib.Path(d); old = json.loads((ROOT / 'code/wb_dr4_result.json').read_text()); rep = {}
    for s in ('25', '50'):
        for R in (16, 17):
            was = {p[0]: p[1] for p in old['fits'][f'dB{s}r{R}']['per_mu']}
            for mu in MU:
                f = d / name('old', s, R, mu, 'wide')
                if f.exists(): j = json.loads(f.read_text()); rep[f'B{s} r{R} mu {mu}'] = dict(then=was[mu], now=round(best_of([f], 0.95, 1.02)[4], 4), N=j['N'], N_then=old['fits'][f'dB{s}r{R}']['N'])
    V = dict(recheck=variant(d, 'pm', ['wide'], 0.85, 1.08), old_masses_wide_kappa=variant(d, 'old', ['wide'], 0.85, 1.08), new_masses_old_kappa=variant(d, 'pm', ['wide'], 0.95, 1.02),
             parallax_plus_0p046=variant(d, 'pm', ['plx'], 0.85, 1.08), alpha_to_3=variant(d, 'pm', ['wide', 'alpha'], 0.85, 1.08), old_masses_old_kappa=variant(d, 'old', ['wide'], 0.95, 1.02))
    out = dict(what='Workbench Entry 114, check made after the result (26 December 2026): Gaia DR4 decision run B refitted with published stellar masses and a wider velocity scale. Rule: section 114, note of the same day.',
               rows=json.loads((ROOT / 'data/wb-dr4/fetch.json').read_text()), order_test=orders(d), reproduction=rep, reproduction_worst=max((abs(v['now'] - v['then']) for v in rep.values()), default=None), variants={k: v for k, v in V.items() if v})
    r = V['recheck']
    if r:
        sig = [r[b]['decision']['galaxy_mond_sigma'] for b in ('B25', 'B50')]; red = [r[b]['decision']['chi2min'] / 25 for b in ('B25', 'B50')]
        reads = {r[b][k]['reading'] if k == 'decision' else r[b]['draws'][k]['reading'] for b in ('B25', 'B50') for k in ('decision', 'r16', 'r17')}
        out['outcome'] = dict(mond_claim='not read (poor fit)' if max(red) > 5 else 'stands' if min(sig) >= 5 else 'weakened' if min(sig) >= 3 else 'withdrawn', boost_reading=reads.pop() if len(reads) == 1 else 'no reading named (samples or draws differ)')
    (ROOT / 'code/wb_refit_result.json').write_text(json.dumps(out, indent=1, ensure_ascii=False) + '\n')
    print('reproduction: worst |difference| in chi2', out['reproduction_worst'], 'over', len(rep), 'fits'); print(out.get('outcome'))
    for k, v in out['variants'].items():
        for b in ('B25', 'B50'): x = v[b]; print(f"{k:24s}{b} N {x['N']}", x['decision'], 'edge', x['kappa_at_edge'][:4])


def selftest():
    o = json.loads((ROOT / 'code/wb_dr4_result.json').read_text()); bad = 0
    for s in ('25', '50'):
        c = {R: {p[0]: p[1] for p in o['fits'][f'dB{s}r{R}']['per_mu']} for R in (16, 17)}
        for lab, got, want in [(f'B{s}', read_boost({m: (c[16][m] + c[17][m]) / 2 for m in MU}), o['decision'][f'B{s}'])] + [(f'B{s}r{R}', read_boost(c[R]), o['draws'][f'B{s}r{R}']) for R in c]:
            d = {k: (got[k], want[k]) for k in got if k in want and got[k] != want[k]}; bad += bool(d); print(lab, 'same' if not d else d)
    print('self-test', 'passed' if not bad else 'FAILED'); sys.exit(bool(bad))


if __name__ == '__main__':
    m = sys.argv[1]; selftest() if m == 'selftest' else {'plan': plan, 'read': read}[m](sys.argv[2])
