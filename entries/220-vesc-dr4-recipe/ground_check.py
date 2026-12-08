# -*- coding: utf-8 -*-
"""Workbench Entry 220, a check after the result (7 December 2026): do ground-based spectra confirm the DR4 velocities of the fast tail?

Entry 220's DR4 tail (585 reliable stars faster than 350 km/s) had 34 stars whose DR4 velocity no DR3 velocity confirms (29 with no DR3
velocity), the five fastest among them; the log named ground spectra as the decider.  For every tail star this script takes the nearest
row within 5 arcsec in four ground surveys on VizieR (CfA mirror) and in SDSS-V DR20 (SkyServer spAll, BOSS optical spectra):
  APOGEE DR17   III/286/catalog          HRV, e_HRV, s_HRV (visit scatter)
  RAVE DR6      III/283/ravedr6          HRV, e_HRV
  GALAH DR3     J/MNRAS/506/150/stars    RVgalah, e_RVgalah
  LAMOST DR7    V/156/dr7slrs            RV, e_RV
  SDSS-V DR20   spAll                    xcsao_rv, xcsao_erv (fiber within 0.002 deg, class STAR)
z = (RV_ground - RV_DR4) / sqrt(e_ground^2 + e_DR4^2 + f^2), with f = 2 km/s (APOGEE, RAVE, GALAH) or 5 km/s (LAMOST, BOSS), a floor for
zero points.  A star is confirmed if any survey gives |z| <= 3 and none gives |z| > 3; refuted if every survey gives |z| > 3.
Then Entry 189's fit (code/vesc_dr4.js, unchanged) through ground_fit.js: the main sample without refuted fast stars, and the fast stars
confirmed by DR3 or the ground only.  Writes ground_check.json.
Run from the repository root:  .venv/bin/python -I entries/220-vesc-dr4-recipe/ground_check.py
"""
import json, os, subprocess, sys, time, urllib.parse, urllib.request
from concurrent.futures import ThreadPoolExecutor
HERE = os.path.dirname(os.path.abspath(__file__)); ROOT = os.path.abspath(os.path.join(HERE, '..', '..'))
DD = os.path.join(ROOT, 'data', 'gaia-dr4-vesc')
CATS = {'apogee': ('III/286/catalog', '_r,HRV,e_HRV,s_HRV', 2.0), 'rave': ('III/283/ravedr6', '_r,HRV,e_HRV', 2.0),
        'galah': ('J/MNRAS/506/150/stars', '_r,RVgalah,e_RVgalah', 2.0), 'lamost': ('V/156/dr7slrs', '_r,RV,e_RV', 5.0)}


def tail():
    js = ("const V=require('./code/vesc_dr4.js');const fs=require('fs');"
          "const rows=JSON.parse(fs.readFileSync(process.argv[1],'utf8')).filter(r=>+r.grvs_mag<V.CFG.grvsMax);"
          "const s=V.speeds(rows,V.CFG.sun);const by={};rows.forEach(r=>by[r.source_id]=r);"
          "console.log(JSON.stringify(s.filter(x=>x.v>350).map(x=>{const r=by[x.id];return {id:x.id,v:x.v,ra:+r.ra,dec:+r.dec,"
          "rv:+r.radial_velocity,erv:+r.radial_velocity_error}})))")
    return json.loads(subprocess.check_output(['node', '-e', js, os.path.join(DD, 'recipe_rows_main.json')], cwd=ROOT).decode())


def vizier(args):
    key, o = args; src, cols, f = CATS[key]
    u = 'https://vizier.cfa.harvard.edu/viz-bin/asu-tsv?' + urllib.parse.urlencode(
        {'-source': src, '-out': cols, '-c': f"{o['ra']:.6f} {o['dec']:+.6f}", '-c.rs': '5', '-sort': '_r', '-out.max': '3'})
    for k in range(4):
        try:
            t = urllib.request.urlopen(u, timeout=60).read().decode()
            rows = [l.split('\t') for l in t.splitlines() if l and not l.startswith('#')]
            rows = [r for r in rows[3:] if len(r) >= 3 and r[0].strip()] if len(rows) > 3 else []
            for r in rows:
                try:
                    vals = [float(x) for x in r[:len(cols.split(','))]]
                except ValueError:
                    continue
                return key, o['id'], dict(sep=vals[0], rv=vals[1], e=vals[2], extra=vals[3:])
            return key, o['id'], None
        except Exception:
            time.sleep(2 + 3 * k)
    return key, o['id'], 'error'


def boss(T):
    out = {}
    for i in range(0, len(T), 40):
        part = T[i:i + 40]
        conds = ' OR '.join(f"(fiber_ra BETWEEN {o['ra'] - 0.002:.5f} AND {o['ra'] + 0.002:.5f} AND fiber_dec BETWEEN {o['dec'] - 0.002:.5f} AND {o['dec'] + 0.002:.5f})" for o in part)
        sql = f"SELECT fiber_ra, fiber_dec, class, xcsao_rv, xcsao_erv, sn_median_all FROM spAll WHERE class='STAR' AND ({conds})"
        u = 'https://skyserver.sdss.org/dr20/SkyServerWS/SearchTools/SqlSearch?' + urllib.parse.urlencode({'cmd': sql, 'format': 'csv'})
        t = subprocess.run(['curl', '-s', '-m', '180', u], capture_output=True, text=True).stdout.splitlines()
        for l in t[2:]:
            v = l.split(',')
            try:
                ra, de, rv, e, sn = float(v[0]), float(v[1]), float(v[3]), float(v[4]), float(v[5])
            except (ValueError, IndexError):
                continue
            for o in part:
                if abs(o['ra'] - ra) < 0.002 and abs(o['dec'] - de) < 0.002:
                    if o['id'] not in out or sn > out[o['id']]['sn']:
                        out[o['id']] = dict(rv=rv, e=e, sn=sn)
    return out


def main():
    T = tail()
    rv3 = json.load(open(os.path.join(DD, 'recipe_dr3rv.json')))
    jobs = [(k, o) for k in CATS for o in T]
    with ThreadPoolExecutor(6) as ex:
        res = list(ex.map(vizier, jobs))
    G = {o['id']: {} for o in T}
    for k, i, d in res:
        if isinstance(d, dict):
            G[i][k] = d
    B = boss(T)
    for i, d in B.items():
        G[i]['boss'] = d
    floor = {k: CATS[k][2] for k in CATS}; floor['boss'] = 5.0
    stars = []
    for o in T:
        d3 = rv3.get(o['id'])
        dr3 = None if d3 is None else ('confirmed' if abs(o['rv'] - d3[0]) < 3 * (o['erv'] ** 2 + d3[1] ** 2) ** 0.5 else 'refuted')
        zs = {k: (d['rv'] - o['rv']) / (d['e'] ** 2 + o['erv'] ** 2 + floor[k] ** 2) ** 0.5 for k, d in G[o['id']].items()}
        ground = None if not zs else ('confirmed' if all(abs(z) <= 3 for z in zs.values()) else ('refuted' if all(abs(z) > 3 for z in zs.values()) else 'mixed'))
        stars.append(dict(id=o['id'], v=round(o['v'], 1), rv=o['rv'], erv=o['erv'], dr3=dr3, ground=ground,
                          surveys={k: dict(rv=round(d['rv'], 2), e=round(d['e'], 2), z=round(zs[k], 2), **({'scatter': d['extra'][0]} if d.get('extra') else {}))
                                   for k, d in G[o['id']].items()}))
    status = {}
    for s in stars:
        st = 'refuted' if (s['ground'] == 'refuted' or (s['dr3'] == 'refuted' and s['ground'] != 'confirmed')) else (
             'confirmed' if (s['dr3'] == 'confirmed' or s['ground'] == 'confirmed') else 'unchecked')
        s['status'] = st; status[s['id']] = st
    p = os.path.join(DD, 'ground_status.json'); json.dump(status, open(p, 'w'))
    fits = json.loads(subprocess.check_output(['node', os.path.join(HERE, 'ground_fit.js'), os.path.join(DD, 'recipe_rows_main.json'), p], cwd=ROOT).decode().strip().splitlines()[-1])
    agree = [s for s in stars if s['dr3'] == 'confirmed' and s['ground']]
    out = dict(n_tail=len(stars), n_ground=sum(1 for s in stars if s['ground']),
               calibration=dict(dr3_confirmed_with_ground=len(agree), ground_agrees=sum(1 for s in agree if s['ground'] == 'confirmed'),
                                ground_refutes=sum(1 for s in agree if s['ground'] == 'refuted'), mixed=sum(1 for s in agree if s['ground'] == 'mixed')),
               counts={k: sum(1 for s in stars if s['status'] == k) for k in ('confirmed', 'refuted', 'unchecked')},
               unconfirmed_by_dr3=[s for s in sorted(stars, key=lambda s: -s['v']) if s['dr3'] != 'confirmed'], fits=fits)
    json.dump(out, open(os.path.join(HERE, 'ground_check.json'), 'w'), indent=1)
    print(json.dumps({k: v for k, v in out.items() if k != 'unconfirmed_by_dr3'}, indent=1))
    for s in out['unconfirmed_by_dr3']:
        print(s['id'], s['v'], s['rv'], s['erv'], s['dr3'], s['ground'], s['status'], s['surveys'])


if __name__ == '__main__':
    main()
