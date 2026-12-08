# -*- coding: utf-8 -*-
"""Workbench Entry 220, post hoc (run after the frozen result was recorded): why does DR4's cleaned tail still reach the grid's edge?

Fetches DR3 radial velocities for the main sample's reliable stars faster than 350 km/s (gaiadr4.dr3_neighbourhood, nearest DR3 match
by angular_distance, then gaiadr3.gaia_source radial_velocity) and runs posthoc.js: fits with the outlier floor at 1, 2 and 5%,
with the tail slope limited to the simulation range 2.3-3.7, and on stars whose DR4 velocity a DR3 velocity confirms within 3 sigma;
plus the list of stars faster than 500 km/s.  Writes posthoc.json.
Run from the repository root:  .venv/bin/python -I entries/220-vesc-dr4-recipe/posthoc.py
"""
import json, os, subprocess, sys
HERE = os.path.dirname(os.path.abspath(__file__)); ROOT = os.path.abspath(os.path.join(HERE, '..', '..'))
sys.path.insert(0, HERE)
from vesc_recipe import tap, DD


def main():
    p = os.path.join(DD, 'recipe_rows_main.json'); rows = json.load(open(p))
    # stars faster than 350 km/s need DR3 velocities; speeds from the frozen code (seeded, row order as in the run)
    js = ("const V=require('./code/vesc_dr4.js');const rows=JSON.parse(require('fs').readFileSync(process.argv[1],'utf8')).filter(r=>+r.grvs_mag<12);"
          "const s=V.speeds(rows,V.CFG.sun);console.log(JSON.stringify(s.filter(x=>x.v>350).map(x=>x.id)))")
    ids = json.loads(subprocess.check_output(['node', '-e', js, p], cwd=ROOT).decode())
    nb = {}
    for i in range(0, len(ids), 300):
        for r in tap('SELECT source_id, dr3_source_id, angular_distance FROM gaiadr4.dr3_neighbourhood WHERE source_id IN (' + ','.join(ids[i:i + 300]) + ')'):
            if r['source_id'] not in nb or float(r['angular_distance']) < float(nb[r['source_id']][1]):
                nb[r['source_id']] = (r['dr3_source_id'], r['angular_distance'])
    d3 = {}
    ids3 = [v[0] for v in nb.values()]
    for i in range(0, len(ids3), 300):
        for r in tap('SELECT source_id, radial_velocity, radial_velocity_error FROM gaiadr3.gaia_source WHERE source_id IN (' + ','.join(ids3[i:i + 300]) + ') AND radial_velocity IS NOT NULL'):
            d3[r['source_id']] = [float(r['radial_velocity']), float(r['radial_velocity_error'])]
    rv3 = {k: d3[v[0]] for k, v in nb.items() if v[0] in d3}
    q = os.path.join(DD, 'recipe_dr3rv.json'); json.dump(rv3, open(q, 'w'))
    out = json.loads(subprocess.check_output(['node', os.path.join(HERE, 'posthoc.js'), p, q], cwd=ROOT).decode().strip().splitlines()[-1])
    out['n_fast'] = len(ids); out['n_dr3_match'] = len(nb)
    json.dump(out, open(os.path.join(HERE, 'posthoc.json'), 'w'), indent=1)
    print(json.dumps({k: v for k, v in out.items() if k != 'fastest'}, indent=0)); print(json.dumps(out['fastest'][:30]))


if __name__ == '__main__':
    main()
