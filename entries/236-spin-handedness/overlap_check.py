# -*- coding: utf-8 -*-
"""Entry 236, amendment 2 (8 December 2026, before any score was read; reported only, run after the main run with the analysis):
the same galaxies through two cameras.  Test galaxies within 1 deg of the north/south imaging boundary (31.4 <= Dec < 33.4,
Galactic b > 0; 4,523 by position) are classified on ls-dr9-north (BASS/MzLS) and ls-dr9-south (DECaLS) cutouts, with the frozen
settings of spin_run.py.  Reported: (1) the call agreement r between the two independent images of the same galaxy, which gives
the classifier's dilution directly, k = sqrt(2r - 1) for independent errors (the rule's k = 0.78 came from Galaxy Zoo 1);
(2) the net clockwise excess of the north calls minus the south calls, which would reveal a handedness made by one camera.
Run from the repository root, after spin_run.py fetch has tried every galaxy:
  .venv/bin/python -I entries/236-spin-handedness/overlap_check.py fetch      (work/overlap_scores.jsonl)
  .venv/bin/python -I entries/236-spin-handedness/overlap_check.py analyse    (overlap.json)
"""
import io, json, os, sys, threading, time, urllib.error, urllib.request
from concurrent.futures import ThreadPoolExecutor
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
import spin_run as R  # noqa: E402
OUT = os.path.join(R.WORK, 'overlap_scores.jsonl')
CUT = 'https://www.legacysurvey.org/viewer/cutout.fits?ra={ra:.6f}&dec={dec:.6f}&layer={layer}&pixscale=0.262&size=127&bands=grz'


def galaxies():
    from astropy.coordinates import SkyCoord; import astropy.units as u
    S, _ = R.sample(); ra = np.array([x[1] for x in S]); de = np.array([x[2] for x in S])
    b = SkyCoord(ra * u.deg, de * u.deg).galactic.b.deg
    return [S[i] for i in np.where((de >= 31.4) & (de < 33.4) & (b > 0))[0]]


def one(args):
    gid, ra, dec, layer = args
    for k in range(8):
        try:
            from astropy.io import fits
            bts = urllib.request.urlopen(urllib.request.Request(CUT.format(ra=ra, dec=dec, layer=layer), headers={'User-Agent': 'research-client'}), timeout=120).read()
            d = fits.getdata(io.BytesIO(bts)).astype(float)
            if d.ndim != 3 or not np.isfinite(d).any() or np.nanmax(np.abs(d)) == 0:
                return dict(id=gid, layer=layer, status='no_image')
            img = np.nan_to_num(d).sum(axis=0); img = img - np.median(img)
            return dict(id=gid, layer=layer, status='ok', score=round(R.SC.score(img), 6))
        except urllib.error.HTTPError as e:
            time.sleep(15 * (k + 1) if e.code == 429 else 5)
        except Exception:
            time.sleep(5 * (k + 1))
    return dict(id=gid, layer=layer, status='fail')


def fetch():
    G = galaxies(); done = set()
    if os.path.exists(OUT):
        done = {(json.loads(l)['id'], json.loads(l)['layer']) for l in open(OUT)}
    todo = [(g[0], g[1], g[2], L) for g in G for L in ('ls-dr9-north', 'ls-dr9-south') if (g[0], L) not in done]
    lock = threading.Lock(); fo = open(OUT, 'a')
    def run(a):
        r = one(a)
        with lock:
            fo.write(json.dumps(r) + '\n'); fo.flush()
    with ThreadPoolExecutor(R.NTHREAD) as ex:
        list(ex.map(run, todo))


def analyse():
    rec = {}
    for l in open(OUT):
        r = json.loads(l)
        if r['status'] == 'ok':
            rec.setdefault(r['id'], {})[r['layer']] = r['score']
    pairs = [(v['ls-dr9-north'], v['ls-dr9-south']) for v in rec.values() if len(v) == 2]
    call = lambda s: 1 if s <= -R.TAU else (-1 if s >= R.TAU else 0)
    both = [(call(a), call(b)) for a, b in pairs if call(a) and call(b)]
    r_ = float(np.mean([a == b for a, b in both])) if both else None
    diff = [(call(a) - call(b)) / 2 for a, b in pairs]
    out = dict(galaxies_with_both_images=len(pairs), called_in_both=len(both), agreement=r_,
               k_from_agreement=float(np.sqrt(max(0.0, 2 * r_ - 1))) if r_ is not None else None, k_rule=R.K_CAL,
               north_minus_south_clockwise=float(np.mean(diff)) if diff else None,
               its_sd=float(np.std(diff, ddof=1) / np.sqrt(len(diff))) if len(diff) > 1 else None,
               score_correlation=float(np.corrcoef(np.array(pairs).T)[0, 1]) if len(pairs) > 2 else None)
    json.dump(out, open(os.path.join(HERE, 'overlap.json'), 'w'), indent=1); print(json.dumps(out, indent=1))


if __name__ == '__main__':
    {'fetch': fetch, 'analyse': analyse}[sys.argv[1]]()
