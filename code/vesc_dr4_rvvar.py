# -*- coding: utf-8 -*-
"""Workbench Entry 189, dated correction of 7 December 2026: the frozen variant 'radial-velocity variables removed' on DR4.

On 2 December the schema check found rv_chisq_pvalue missing from gaiadr4.gaia_source and the DR4 run skipped the variant (DR3 ran
it).  DR4 publishes the column in gaiadr4.all_source_rvs ("P-value for radial velocity constancy using a chi-squared criterion").
This script re-queries the frozen DR4 sample (code/vesc_dr4.js: parallax_over_error > 20, ruwe < 1.4, a radial velocity,
parallax > 0.333 mas, Galactocentric speed > 300 km/s computed in the query) in source_id pieces (HEALPix level 3, split in four on
an error), leaves out rows with an empty grvs_mag (as on 3 December), adds rv_chisq_pvalue from gaiadr4.all_source_rvs for the reliable
stars (grvs_mag < 12), and runs the committed fitting code unchanged in Node (code/vesc_dr4_rvvar_run.js), which forms all six variants.
Data written to data/gaia-dr4-vesc/ (git-ignored): rows_dr4.csv and rows_dr4_with_pval.json; sizes and sha256 in
code/vesc_dr4_rvvar.json.  Gaia DR4 via the ESA archive TAP service (https://gea.esac.esa.int/tap-server/tap/sync), anonymous.
Run from the repository root:  .venv/bin/python -I code/vesc_dr4_rvvar.py query | merge | fit
"""
import csv, hashlib, io, json, os, subprocess, sys, time, urllib.parse, urllib.request
from concurrent.futures import ThreadPoolExecutor
HERE = os.path.dirname(os.path.abspath(__file__)); ROOT = os.path.abspath(os.path.join(HERE, '..'))
DD = os.path.join(ROOT, 'data', 'gaia-dr4-vesc'); TAP = 'https://gea.esac.esa.int/tap-server/tap/sync'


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
    return subprocess.check_output(['node', '-e', "const V=require('./code/vesc_dr4.js');"
        "const cols=V.CFG.cols.filter(c=>c!=='rv_chisq_pvalue');"
        "process.stdout.write('SELECT '+cols.join(', ')+' FROM gaiadr4.gaia_source WHERE parallax_over_error > '+V.CFG.poe+' AND ruwe < '+V.CFG.ruwe+"
        "' AND radial_velocity IS NOT NULL AND parallax > '+V.CFG.plxMin+' AND '+V.adqlVgc2(V.CFG.sun)+' > '+(V.CFG.vQuery*V.CFG.vQuery))"],
        cwd=ROOT).decode()


def piece(args):
    q, lo, hi = args
    try:
        return tap(q + f' AND source_id >= {lo} AND source_id < {hi}'), [(lo, hi)], 0
    except Exception:
        step = (hi - lo) // 4; rows = []; parts = []
        for i in range(4):
            a, b = lo + i * step, (hi if i == 3 else lo + (i + 1) * step)
            rows += tap(q + f' AND source_id >= {a} AND source_id < {b}'); parts.append((a, b))
        return rows, parts, 1


def query():
    os.makedirs(DD, exist_ok=True); q = base_query(); jobs = [(q, h * 2 ** 53, (h + 1) * 2 ** 53) for h in range(768)]
    rows, nsplit, t0 = [], 0, time.time()
    with ThreadPoolExecutor(4) as ex:
        for i, (r, parts, s) in enumerate(ex.map(piece, jobs)):
            rows += r; nsplit += s
            if i % 100 == 0:
                print(i, len(rows), round(time.time() - t0), flush=True)
    hdr = list(rows[0].keys())
    with open(os.path.join(DD, 'rows_dr4.csv'), 'w', newline='') as f:
        w = csv.DictWriter(f, hdr); w.writeheader(); w.writerows(rows)
    blank = sum(1 for r in rows if not r['grvs_mag'].strip())
    info = dict(query=q, pieces=768, split=nsplit, rows=len(rows), blank_grvs=blank, kept=len(rows) - blank, seconds=round(time.time() - t0))
    json.dump(info, open(os.path.join(DD, 'query_info.json'), 'w'), indent=1); print(info)


def merge():
    rows = [r for r in csv.DictReader(open(os.path.join(DD, 'rows_dr4.csv'))) if r['grvs_mag'].strip()]
    rel = [r for r in rows if float(r['grvs_mag']) < 12]; ids = [r['source_id'] for r in rel]; pv = {}
    for i in range(0, len(ids), 400):
        for r in tap('SELECT source_id, rv_chisq_pvalue FROM gaiadr4.all_source_rvs WHERE source_id IN (' + ','.join(ids[i:i + 400]) + ')'):
            pv[r['source_id']] = r['rv_chisq_pvalue']
    for r in rows:
        r['rv_chisq_pvalue'] = pv.get(r['source_id'], '')
    json.dump(rows, open(os.path.join(DD, 'rows_dr4_with_pval.json'), 'w'))
    have = sum(1 for r in rel if pv.get(r['source_id'], '').strip())
    print(dict(rows=len(rows), reliable=len(rel), reliable_with_pvalue=have))


def fit():
    out = subprocess.check_output(['node', os.path.join(HERE, 'vesc_dr4_rvvar_run.js'), os.path.join(DD, 'rows_dr4_with_pval.json')], cwd=ROOT).decode()
    res = json.loads(out.strip().splitlines()[-1])
    files = {}
    for fn in ('rows_dr4.csv', 'rows_dr4_with_pval.json', 'query_info.json'):
        b = open(os.path.join(DD, fn), 'rb').read(); files['data/gaia-dr4-vesc/' + fn] = dict(bytes=len(b), sha256=hashlib.sha256(b).hexdigest())
    rec = dict(what=__doc__.strip().splitlines()[0], query_info=json.load(open(os.path.join(DD, 'query_info.json'))), files=files,
               code_sha256=hashlib.sha256(open(os.path.join(HERE, 'vesc_dr4.js'), 'rb').read()).hexdigest(), result=res)
    json.dump(rec, open(os.path.join(HERE, 'vesc_dr4_rvvar.json'), 'w'), indent=1)
    print(json.dumps({k: v for k, v in res.items() if k != 'bootstrap'}, indent=0)[:3000])


if __name__ == '__main__':
    {'query': query, 'merge': merge, 'fit': fit}[sys.argv[1]]()
