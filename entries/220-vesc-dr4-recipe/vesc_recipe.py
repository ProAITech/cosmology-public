# -*- coding: utf-8 -*-
"""Workbench Entry 220: the escape speed from Gaia DR4 with DPAC's parallax-bias recipe and cleaned radial velocities.

A check on data already seen (Entry 189 read these stars' DR4 values and its post hoc analysis showed what moves the answer), with
the rule frozen in Workbench section 220 before any fit with these corrections was run.  The fitting code is Entry 189's,
code/vesc_dr4.js, unchanged; only its input rows change:
  parallax      parallax - tentative_parallax_bias (gaiadr4.gaia_source; Lindegren et al. 2026, "Gaia Data Release 4. A tentative
                recipe for the parallax bias versus magnitude, colour, and position"; corrected = parallax - bias), used in every cut
                and in the speeds; variants with a further +0.010 and -0.010 mas.
  cuts          Entry 189's: corrected parallax / parallax_error > 20, ruwe < 1.4, a radial velocity, corrected parallax > 0.333 mas,
                grvs_mag present (reliable: grvs_mag < 12); speed above 300 km/s pre-selected in the query at the most permissive
                shift.
  velocities    radial_velocity_error < 10 km/s; rv_nb_transits >= 10; radial-velocity variables removed as Entry 189 defined
                them (rv_chisq_pvalue <= 0.01 and rv_renormalised_gof > 4; rv_chisq_pvalue from gaiadr4.all_source_rvs).
Gaia DR4 through the ESA archive TAP service (https://gea.esac.esa.int/tap-server/tap/sync), anonymous; rows saved to
data/gaia-dr4-vesc/ (git-ignored; sizes and sha256 in results.json).
Run from the repository root:  .venv/bin/python -I entries/220-vesc-dr4-recipe/vesc_recipe.py query | merge | fit
"""
import csv, hashlib, io, json, os, subprocess, sys, time, urllib.parse, urllib.request
from concurrent.futures import ThreadPoolExecutor
HERE = os.path.dirname(os.path.abspath(__file__)); ROOT = os.path.abspath(os.path.join(HERE, '..', '..'))
DD = os.path.join(ROOT, 'data', 'gaia-dr4-vesc'); TAP = 'https://gea.esac.esa.int/tap-server/tap/sync'
SHIFT = 0.010; RV_ERR_MAX = 10.0; RV_NB_MIN = 10


def tap(q, tries=4):
    data = urllib.parse.urlencode(dict(REQUEST='doQuery', LANG='ADQL', FORMAT='csv', QUERY=q)).encode()
    for k in range(tries):
        try:
            txt = urllib.request.urlopen(urllib.request.Request(TAP, data=data), timeout=150).read().decode()
            if txt.startswith('<') or 'ERROR' in txt[:200]:
                raise RuntimeError(txt[:200])
            return list(csv.DictReader(io.StringIO(txt)))
        except Exception as e:
            err = e; time.sleep(3 + 5 * k)
    raise RuntimeError(str(err))


def base_query():
    js = ("const V=require('./code/vesc_dr4.js');"
          "const cols=V.CFG.cols.filter(c=>c!=='rv_chisq_pvalue').concat(['tentative_parallax_bias','rv_nb_transits']);"
          "process.stdout.write(JSON.stringify({cols, v2: V.adqlVgc2(V.CFG.sun), poe: V.CFG.poe, ruwe: V.CFG.ruwe, plx: V.CFG.plxMin, vq: V.CFG.vQuery}))")
    c = json.loads(subprocess.check_output(['node', '-e', js], cwd=ROOT).decode())
    lo_plx = f'(parallax - tentative_parallax_bias - {SHIFT})'          # smallest parallax: largest speed
    hi_plx = f'(parallax - tentative_parallax_bias + {SHIFT})'          # largest parallax: most permissive parallax cuts
    v2 = c['v2'].replace('/parallax)', '/' + lo_plx + ')')
    assert v2.count(lo_plx) == c['v2'].count('/parallax)') > 0 and '/parallax)' not in v2 and v2.count('parallax') == v2.count(lo_plx) * 2
    return (f"SELECT {', '.join(c['cols'])} FROM gaiadr4.gaia_source WHERE tentative_parallax_bias IS NOT NULL AND "
            f"{hi_plx}/parallax_error > {c['poe']} AND ruwe < {c['ruwe']} AND radial_velocity IS NOT NULL AND {hi_plx} > {c['plx']} "
            f"AND {lo_plx} > 0 AND {v2} > {c['vq'] * c['vq']}")


def piece(args):
    q, lo, hi = args
    try:
        return tap(q + f' AND source_id >= {lo} AND source_id < {hi}'), 0
    except Exception:
        step = (hi - lo) // 4; rows = []
        for i in range(4):
            a, b = lo + i * step, (hi if i == 3 else lo + (i + 1) * step)
            rows += tap(q + f' AND source_id >= {a} AND source_id < {b}')
        return rows, 1


def query():
    os.makedirs(DD, exist_ok=True); q = base_query(); jobs = [(q, h * 2 ** 53, (h + 1) * 2 ** 53) for h in range(768)]
    rows, nsplit, t0 = [], 0, time.time()
    with ThreadPoolExecutor(4) as ex:
        for i, (r, s) in enumerate(ex.map(piece, jobs)):
            rows += r; nsplit += s
            if i % 100 == 0:
                print(i, len(rows), round(time.time() - t0), flush=True)
    with open(os.path.join(DD, 'rows_recipe.csv'), 'w', newline='') as f:
        w = csv.DictWriter(f, list(rows[0].keys())); w.writeheader(); w.writerows(rows)
    info = dict(query=q, pieces=768, split=nsplit, rows=len(rows), blank_grvs=sum(1 for r in rows if not r['grvs_mag'].strip()),
                seconds=round(time.time() - t0))
    json.dump(info, open(os.path.join(DD, 'recipe_query_info.json'), 'w'), indent=1); print({k: v for k, v in info.items() if k != 'query'})


def merge():
    rows = [r for r in csv.DictReader(open(os.path.join(DD, 'rows_recipe.csv'))) if r['grvs_mag'].strip()]
    ids = [r['source_id'] for r in rows if float(r['grvs_mag']) < 13]; pv = {}
    for i in range(0, len(ids), 400):
        for r in tap('SELECT source_id, rv_chisq_pvalue FROM gaiadr4.all_source_rvs WHERE source_id IN (' + ','.join(ids[i:i + 400]) + ')'):
            pv[r['source_id']] = r['rv_chisq_pvalue']
    for r in rows:
        r['rv_chisq_pvalue'] = pv.get(r['source_id'], '')
    json.dump(rows, open(os.path.join(DD, 'rows_recipe_with_pval.json'), 'w'))
    print(dict(rows=len(rows), grvs_below_13=len(ids), with_pvalue=sum(1 for v in pv.values() if v.strip())))


def prep(rows, shift):
    """Rows passing Entry 189's cuts with the corrected parallax (+ shift) and the velocity-quality cleaning; counts of each step."""
    f = lambda r, k: float(r[k]) if r[k].strip() else float('nan')
    n = dict(start=0, parallax_cuts=0, rv_error=0, rv_transits=0, rv_variable=0)
    out = []
    for r in rows:
        n['start'] += 1
        pc = f(r, 'parallax') - f(r, 'tentative_parallax_bias') + shift
        if not (pc / f(r, 'parallax_error') > 20 and pc > 0.333):
            continue
        n['parallax_cuts'] += 1
        if not f(r, 'radial_velocity_error') < RV_ERR_MAX:
            continue
        n['rv_error'] += 1
        if not f(r, 'rv_nb_transits') >= RV_NB_MIN:
            continue
        n['rv_transits'] += 1
        p, g = f(r, 'rv_chisq_pvalue'), f(r, 'rv_renormalised_gof')
        if p == p and g == g and p <= 0.01 and g > 4:
            continue
        n['rv_variable'] += 1
        s = dict(r); s['parallax'] = repr(pc); out.append(s)
    n['reliable_kept'] = sum(1 for r in out if float(r['grvs_mag']) < 12)
    return out, n


def fit():
    rows = json.load(open(os.path.join(DD, 'rows_recipe_with_pval.json')))
    counts, paths = {}, []
    for tag, sh in (('main', 0.0), ('plus', SHIFT), ('minus', -SHIFT)):
        o, n = prep(rows, sh); counts[tag] = n; p = os.path.join(DD, f'recipe_rows_{tag}.json'); json.dump(o, open(p, 'w')); paths.append(p)
    print(json.dumps(counts))
    res = json.loads(subprocess.check_output(['node', os.path.join(HERE, 'run_fit.js')] + paths, cwd=ROOT).decode().strip().splitlines()[-1])
    files = {}
    for fn in ('rows_recipe.csv', 'rows_recipe_with_pval.json', 'recipe_query_info.json'):
        b = open(os.path.join(DD, fn), 'rb').read(); files['data/gaia-dr4-vesc/' + fn] = dict(bytes=len(b), sha256=hashlib.sha256(b).hexdigest())
    sha = lambda p: hashlib.sha256(open(p, 'rb').read()).hexdigest()
    rec = dict(what='Workbench Entry 220: Gaia DR4 escape speed with tentative_parallax_bias and cleaned radial velocities (a check frozen before it was run)',
               code_sha256={'code/vesc_dr4.js': sha(os.path.join(ROOT, 'code', 'vesc_dr4.js')),
                            'entries/220-vesc-dr4-recipe/run_fit.js': sha(os.path.join(HERE, 'run_fit.js')),
                            'entries/220-vesc-dr4-recipe/vesc_recipe.py': sha(os.path.abspath(__file__))},
               query_info={k: v for k, v in json.load(open(os.path.join(DD, 'recipe_query_info.json'))).items()}, files=files,
               counts=counts, result=res)
    json.dump(rec, open(os.path.join(HERE, 'results.json'), 'w'), indent=1)
    r = dict(res); r.pop('bootstrap', None); print(json.dumps(r)[:4000])


if __name__ == '__main__':
    {'query': query, 'merge': merge, 'fit': fit, 'adql': lambda: print(base_query())}[sys.argv[1]]()
