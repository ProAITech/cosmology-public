# -*- coding: utf-8 -*-
"""Refetch the inputs of Workbench Entry 114's DR4 run (code/wb_dr4.js) as files, for the check of 26 December 2026.

The run of 3 December kept its rows in a browser tab only.  This script asks the same archive for the same rows, with the same match and
flag definitions as wb_dr4.js (parent, dr4, layout), and writes them in the model's row layout.
It asks in another way, because the archive was busy: joins with an uploaded list of source IDs instead of long ID lists in the query; the small
non-single-star tables read whole; the second star of a resolved pair found through the pixel in the first star's source_id (pixel_ranges).
Parent pairs: El-Badry, Rix & Heintz 2021, VizieR J/MNRAS/506/2269/catalog (CfA mirror; query in wb_dr4.js parent()), saved as
data/wb-dr4/parent.tsv.  DR4: https://gea.esac.esa.int/tap-server/tap/sync, anonymous, tables gaiadr4.dr3_neighbourhood,
gaiadr4.gaia_source, the nine non-single-star tables and the two resolved-pair tables of wb_dr4.js.
Keeps every answer in data/wb-dr4/work/ (resumable), then writes data/wb-dr4/rows.tsv and prints the counts beside those of
code/wb_dr4_result.json (data/wb-dr4/fetch.json).  Needs numpy and healpy.  Run from the repository root:  .venv/bin/python code/wb_dr4_fetch.py
"""
import csv, hashlib, io, json, pathlib, sys, time, urllib.error, urllib.parse, urllib.request
from concurrent.futures import ThreadPoolExecutor
D = pathlib.Path('data/wb-dr4'); W = D / 'work'; W.mkdir(parents=True, exist_ok=True)
TAP = 'https://gea.esac.esa.int/tap-server/tap/sync'
SRC = ['source_id', 'ra', 'dec', 'parallax', 'parallax_error', 'pmra', 'pmdec', 'pmra_error', 'pmdec_error', 'phot_g_mean_mag', 'ruwe']
NSS = ['nss_two_body_orbit', 'nss_acceleration_astro', 'nss_non_linear_spectro', 'nss_multiple_orbits', 'nss_vim_fl', 'rvs_two_body_orbit',
       'nss_two_body_orbit_supp', 'nss_acceleration_astro_supp', 'nss_multiple_orbits_supp']
PAIRS = ['nss_resolved_pair', 'nss_resolved_pair_supp']


def tap(q, ids=(), tries=240):
    # multipart request; the IDs go up as a one-column VOTable, tap_upload.t1 (column sid)
    f = dict(REQUEST='doQuery', LANG='ADQL', FORMAT='csv', QUERY=q); b = 'x' * 20 + str(time.time_ns())
    if ids: f['UPLOAD'] = 't1,param:tab'
    parts = [f'--{b}\r\nContent-Disposition: form-data; name="{k}"\r\n\r\n{v}\r\n' for k, v in f.items()]
    if ids:
        vot = ('<?xml version="1.0"?><VOTABLE version="1.3" xmlns="http://www.ivoa.net/xml/VOTable/v1.3"><RESOURCE type="results"><TABLE><FIELD name="sid" datatype="long"/>'
               '<DATA><TABLEDATA>' + ''.join(f'<TR><TD>{i}</TD></TR>' for i in ids) + '</TABLEDATA></DATA></TABLE></RESOURCE></VOTABLE>')
        parts.append(f'--{b}\r\nContent-Disposition: form-data; name="tab"; filename="t1.vot"\r\nContent-Type: application/x-votable+xml\r\n\r\n{vot}\r\n')
    data = (''.join(parts) + f'--{b}--\r\n').encode()
    for k in range(tries):
        try:
            with urllib.request.urlopen(urllib.request.Request(TAP, data=data, headers={'User-Agent': 'research-client', 'Content-Type': f'multipart/form-data; boundary={b}'}), timeout=100) as r:
                return list(csv.DictReader(io.StringIO(r.read().decode())))
        except urllib.error.HTTPError as e:
            msg = e.read().decode('utf-8', 'replace')[:300]
            if e.code == 400: raise SystemExit(f'query refused: {msg}\n{q[:300]}')
            if k % 10 == 0: print(time.strftime('%H:%M:%S'), 'archive busy, HTTP', e.code, flush=True)   # 503 and 429: its queue is full
            time.sleep(10)
        except Exception as e:
            print(time.strftime('%H:%M:%S'), 'no answer:', type(e).__name__, flush=True); time.sleep(10)
    raise SystemExit('archive did not answer: ' + q[:200])


def cached(name, q, ids=()):
    f = W / f'{name}.json'
    if f.exists(): return json.loads(f.read_text())
    r = tap(q, ids); f.write_text(json.dumps(r)); return r


def parent():
    out = []
    for l in (D / 'parent.tsv').read_text().split('\n'):
        if not l or l[0] in '#-': continue
        r = [x.strip() for x in l.split('\t')]
        try: float(r[0])
        except ValueError: continue
        out.append(r)
    return out


def pieces(name, ids, q, ex, n=25000):
    jobs = [(f'{name}_{i // n:04d}', q, ids[i:i + n]) for i in range(0, len(ids), n)]
    t0 = time.time(); out = [x for r in ex.map(lambda j: cached(*j), jobs) for x in r]
    print(f'{name}: {len(jobs)} pieces, {len(out)} rows, {time.time() - t0:.0f} s', flush=True); return out


def pixel_ranges(astro, r=(6, 12)):
    # nss_resolved_pair lists pairs up to 4.00 arcsec apart, and a source_id starts with the level-12 HEALPix pixel (51 arcsec) of its source.
    # So the first star of any pair whose second star is ours has a source_id in one of the pixels within a few arcsec of ours.
    # Taken here: the pixels within 12 arcsec of each star, and the pixel of its own source_id. Of the 13,830 pairs found through their first star,
    # every one has its other star inside the ranges of the first star alone.
    import healpy as hp, numpy as np
    f = lambda k: np.array([float(o[k]) for o in astro]); ra, dec = f('ra'), f('dec'); s = np.array([int(o['source_id']) for o in astro])
    sets = [s >> 35, hp.ang2pix(4096, ra, dec, nest=True, lonlat=True)]
    for q in r:
        for a in np.radians(np.arange(0, 360, 30)):
            sets.append(hp.ang2pix(4096, ra + q / 3600 * np.cos(a) / np.cos(np.radians(dec)), dec + q / 3600 * np.sin(a), nest=True, lonlat=True))
    return [str(int(p) << 35) for p in np.unique(np.concatenate(sets))]


def whole(name, ex):
    # tables of up to a few hundred thousand rows: read the source_id column whole, in ranges of the identifier (the joins time out);
    # a range that comes back at the anonymous limit of 50,000 rows is cut in two
    q = 'SELECT source_id FROM gaiadr4.' + name + ' WHERE source_id >= {} AND source_id < {}'; t0 = time.time(); got = []
    step = 6917529027641081856 // (28 if name == 'rvs_two_body_orbit' else 1); todo = [(k, k + step) for k in range(0, 6917529027641081856, step)]
    while todo:
        res = list(ex.map(lambda x: cached(f'{name}_{x[0]}_{x[1]}', q.format(*x)), todo)); nxt = []
        for x, o in zip(todo, res):
            if len(o) >= 50000: m = (x[0] + x[1]) // 2; nxt += [(x[0], m), (m, x[1])]
            else: got += o
        todo = nxt
    print(f'{name}: whole column, {len(got)} rows, {time.time() - t0:.0f} s', flush=True); return got


def main():
    rows = parent(); ids3 = list(dict.fromkeys(s for r in rows for s in (r[25], r[26])))
    print('parent pairs', len(rows), 'stars', len(ids3), flush=True)
    with ThreadPoolExecutor(3) as ex:
        near = {}
        for o in pieces('neigh', ids3, 'SELECT n.dr3_source_id, n.source_id, n.angular_distance FROM tap_upload.t1 AS t JOIN gaiadr4.dr3_neighbourhood AS n ON n.dr3_source_id = t.sid', ex):
            k, d = o['dr3_source_id'], float(o['angular_distance'])
            if k not in near or d < near[k][1]: near[k] = (o['source_id'], d)
        ids4 = list(dict.fromkeys(v[0] for v in near.values()))
        astro = {o['source_id']: o for o in pieces('astro', ids4, f"SELECT {', '.join('g.' + c for c in SRC)} FROM tap_upload.t1 AS t JOIN gaiadr4.gaia_source AS g ON g.source_id = t.sid", ex)}
        flag = {s for s, o in astro.items() if o['ruwe'] and float(o['ruwe']) > 1.2}; n_ruwe = len(flag)
        have = {o['table_name'] for o in cached('schema', "SELECT table_name FROM TAP_SCHEMA.tables WHERE table_name LIKE 'gaiadr4.%'")}
        todo = [t for t in NSS if 'gaiadr4.' + t in have]; print('tables missing:', [t for t in NSS + PAIRS if 'gaiadr4.' + t not in have], flush=True)
        mine = set(ids4)
        for t in todo[5:]: flag |= mine & {o['source_id'] for o in whole(t, ex)}
        for t in todo[:5]:
            flag |= {o['source_id'] for o in pieces(t, ids4, f'SELECT DISTINCT n.source_id FROM tap_upload.t1 AS t JOIN gaiadr4.{t} AS n ON n.source_id = t.sid', ex)}
        partner = {}
        for r in rows:
            a, b = near.get(r[25]), near.get(r[26])
            if a and b: partner[a[0]] = b[0]; partner[b[0]] = a[0]
        for t in PAIRS:
            got = []
            S = f'SELECT n.source_id, n.source_id_secondary FROM tap_upload.t1 AS t JOIN gaiadr4.{t} AS n ON n.'
            got += pieces(f'{t}_source_id', ids4, S + 'source_id = t.sid', ex, 50000)
            if t.endswith('_supp'): got += pieces(f'{t}_source_id_secondary', ids4, S + 'source_id_secondary = t.sid', ex, 50000)
            else:   # 22.8 million rows and no index on the second star, so a search on it times out; pixel_ranges() turns it into ranges of the first
                lo = pixel_ranges(list(astro.values()))
                got += [o for o in pieces(f'{t}_ranges', lo, f'SELECT n.source_id, n.source_id_secondary FROM tap_upload.t1 AS t JOIN gaiadr4.{t} AS n '
                                          'ON n.source_id >= t.sid AND n.source_id < t.sid + 34359738368', ex, 4000) if o['source_id_secondary'] in mine]
            for o in got:
                v = [o['source_id'], o['source_id_secondary']]
                for s in v:
                    if s in astro and any(u != s and u != partner.get(s) for u in v): flag.add(s)
    lost = dict(noMatch=0, noAstro=0, same=0); out = []
    for r in rows:
        m1, m2 = near.get(r[25]), near.get(r[26])
        if not m1 or not m2: lost['noMatch'] += 1; continue
        if m1[0] == m2[0]: lost['same'] += 1; continue
        a, b = astro.get(m1[0]), astro.get(m2[0])
        if not a or not b or '' in (a['pmra'], b['pmra'], a['parallax'], b['parallax']): lost['noAstro'] += 1; continue
        g = lambda k: [a[k], b[k]]
        out.append([a['ra'], a['dec'], b['ra'], b['dec'], *g('parallax'), *g('parallax_error'), *g('pmra'), *g('pmdec'), *g('pmra_error'), *g('pmdec_error'),
                    *g('phot_g_mean_mag'), *g('ruwe'), *r[20:25], m1[0], m2[0], *r[27:31], '1' if m1[0] in flag or m2[0] in flag else '0'])
    txt = '\n'.join('\t'.join(x) for x in out) + '\n'; (D / 'rows.tsv').write_text(txt)
    was = json.loads(pathlib.Path('code/wb_dr4_result.json').read_text())
    now = dict(parent_pairs=len(rows), matched=len(near), with_astrometry=len(astro), flagged_stars=len(flag), rows=len(out), lost=lost)
    then = dict(parent_pairs=was['parent_pairs'], **{k: was['counterparts'][k] for k in ('matched', 'with_astrometry', 'flagged_stars')}, rows=was['layout']['rows'], lost=was['layout']['lost'])
    rec = dict(now=now, run_of_3_December=then, same=now == then, flagged_by_ruwe=n_ruwe, fetched=time.strftime('%Y-%m-%dT%H:%MZ', time.gmtime()),
               files={f: dict(bytes=(D / f).stat().st_size, sha256=hashlib.sha256((D / f).read_bytes()).hexdigest()) for f in ('parent.tsv', 'rows.tsv')})
    (D / 'fetch.json').write_text(json.dumps(rec, indent=1)); print(json.dumps(rec, indent=1))


if __name__ == '__main__':
    main()
