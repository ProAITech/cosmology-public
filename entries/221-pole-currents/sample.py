# -*- coding: utf-8 -*-
"""Workbench Entry 221 (before the rule): the galaxy sample and a power study from positions only.

Galaxies: Karachentsev et al. (2013) Updated Nearby Galaxy Catalog, VizieR J/AJ/145/101/catalog (Name, position, Dist, i, KLum,
TT, a26, b/a), with position angles from HyperLEDA (Paturel et al. 2003, VizieR VII/237/pgc: PA, logD25, logR25), matched within
1 arcmin to the brightest (largest logD25) entry; both read from the VizieR mirror at vizier.cfa.harvard.edu and saved to
data/pole-currents/ (git-ignored; sizes and sha256 in sample.json).  Sight lines: positions only of SPICE-RACS DR2 sources
(entries/172-spice-galaxy-currents/work/spice_rm.npz, Entry 172's extraction; the rotation measures are not read here).
Run from the repository root:  .venv/bin/python -I entries/221-pole-currents/sample.py
"""
import csv, hashlib, io, json, os, sys, time, urllib.parse, urllib.request
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); ROOT = os.path.abspath(os.path.join(HERE, '..', '..'))
sys.path.insert(0, os.path.join(ROOT, 'entries', '172-spice-galaxy-currents'))
import galaxy_currents as GC
DD = os.path.join(ROOT, 'data', 'pole-currents'); VZ = 'https://vizier.cfa.harvard.edu/viz-bin/asu-tsv?'
CUTS = dict(Dmin=1.5, Dmax=12.0, imin=40.0, bmin=20.0, decmax=49.0, nmin=30, qmin=0.10)


def vizier(params, path):
    if not os.path.exists(path):
        q = urllib.parse.urlencode(params)
        t = urllib.request.urlopen(VZ + q, timeout=300).read()
        open(path, 'wb').write(t)
    t = open(path, encoding='utf-8', errors='replace').read()
    L = [l for l in t.splitlines() if l and not l.startswith('#')]
    H = L[0].split('\t')
    return [dict(zip(H, [x.strip() for x in l.split('\t')])) for l in L[3:]]


def hms(s, hours):
    p = [float(x) for x in s.replace(':', ' ').split()]
    sg = -1 if s.strip().startswith('-') else 1
    v = abs(p[0]) + p[1] / 60 + (p[2] if len(p) > 2 else 0) / 3600
    return sg * v * (15 if hours else 1)


def main():
    os.makedirs(DD, exist_ok=True)
    U = vizier({'-source': 'J/AJ/145/101/catalog', '-out': 'Name,RAJ2000,DEJ2000,Dist,i,KLum,TT,a26,b/a,BMag', '-out.max': 'unlimited'},
               os.path.join(DD, 'ungc.tsv'))
    G = []
    for r in U:
        try:
            ra, de, D = hms(r['RAJ2000'], True), hms(r['DEJ2000'], False), float(r['Dist'])
        except Exception:
            continue
        inc = float(r['i']) if r['i'] else np.nan
        G.append(dict(name=r['Name'].replace(' ', ''), ra=ra, de=de, D=D, i=inc, KLum=float(r['KLum']) if r['KLum'] else np.nan,
                      TT=r['TT'], a26=float(r['a26']) if r['a26'] else np.nan))
    for g in G:
        g['b'] = float(GC.gal_b(g['ra'], g['de']))
    pre = [g for g in G if CUTS['Dmin'] <= g['D'] <= CUTS['Dmax'] and g['de'] < CUTS['decmax'] and abs(g['b']) >= CUTS['bmin']
           and np.isfinite(g['i']) and g['i'] >= CUTS['imin']]
    # HyperLEDA position angles: one cone per galaxy, cached in one file
    pa_path = os.path.join(DD, 'hyperleda_pa.json')
    PA = json.load(open(pa_path)) if os.path.exists(pa_path) else {}
    for g in pre:
        if g['name'] in PA:
            continue
        q = {'-source': 'VII/237/pgc', '-c': '%.5f %+.5f' % (g['ra'], g['de']), '-c.rm': '1', '-out': 'PGC,RAJ2000,DEJ2000,logD25,logR25,PA',
             '-out.max': '20'}
        t = urllib.request.urlopen(VZ + urllib.parse.urlencode(q), timeout=120).read().decode('utf-8', 'replace')
        L = [l for l in t.splitlines() if l and not l.startswith('#')]
        rows = []
        if len(L) > 3:
            H = L[0].split('\t')
            rows = [dict(zip(H, [x.strip() for x in l.split('\t')])) for l in L[3:]]
        PA[g['name']] = rows
        time.sleep(0.2)
    json.dump(PA, open(pa_path, 'w'))
    src = dict(np.load(os.path.join(ROOT, 'entries', '172-spice-galaxy-currents', 'work', 'spice_rm.npz')))
    sky = GC.Sky(dict(ra=src['ra'], dec=src['dec'], rm=np.zeros(len(src['ra']))))       # positions only
    out = []
    for g in pre:
        rows = [r for r in PA.get(g['name'], []) if r.get('PA') and r.get('logD25')]
        if not rows:
            g['status'] = 'no PA'; out.append(g); continue
        r = max(rows, key=lambda r: float(r['logD25']))
        g['PA'] = float(r['PA']); g['logD25'] = float(r['logD25']); g['logR25'] = float(r['logR25']) if r.get('logR25') else np.nan
        e, n, _ = sky.around(g['ra'], g['de'], g['D'], 204.0)
        g['n'], g['qmin'] = GC.cover(e, n, g['PA'])
        g['status'] = 'ok' if (g['n'] >= CUTS['nmin'] and g['qmin'] >= CUTS['qmin']) else 'few sight lines'
        out.append(g)
    ok = [g for g in out if g['status'] == 'ok']
    # thin overlapping windows: keep galaxies in order of K-band luminosity (then sight lines); drop any whose centre lies within
    # 200 kpc (at the nearer of the two distances) of a galaxy already kept
    ok.sort(key=lambda g: (-g['KLum'] if np.isfinite(g['KLum']) else 99.0, -g['n'])); kept = []
    for g in ok:
        vg = GC.unit(g['ra'], g['de'])
        if all(np.degrees(np.arccos(np.clip(vg @ GC.unit(h['ra'], h['de']), -1, 1))) > np.degrees(200.0 / (1000.0 * min(g['D'], h['D'])))
               for h in kept):
            kept.append(g)
    summ = dict(ungc=len(G), precut=len(pre), with_pa=sum(1 for g in out if g['status'] != 'no PA'), enough=len(ok), independent=len(kept),
                by_KLum={k: sum(1 for g in kept if np.isfinite(g['KLum']) and g['KLum'] >= k) for k in (8.0, 9.0, 9.5, 10.0)},
                n_median=float(np.median([g['n'] for g in kept])) if kept else None,
                D_median=float(np.median([g['D'] for g in kept])) if kept else None,
                forecast_sd=dict((str(r), r / np.sqrt(len(kept))) for r in (0.30, 0.35, 0.40)) if kept else None)
    files = {}
    for fn in ('ungc.tsv', 'hyperleda_pa.json'):
        b = open(os.path.join(DD, fn), 'rb').read(); files['data/pole-currents/' + fn] = dict(bytes=len(b), sha256=hashlib.sha256(b).hexdigest())
    clean = lambda g: {k: (None if isinstance(v, float) and not np.isfinite(v) else v) for k, v in g.items()}
    json.dump(dict(summary=summ, cuts=CUTS, files=files, kept=[clean(g) for g in kept], all=[clean(g) for g in out]),
              open(os.path.join(HERE, 'sample.json'), 'w'), indent=1)
    print(json.dumps(summ, indent=1))


if __name__ == '__main__':
    main()
