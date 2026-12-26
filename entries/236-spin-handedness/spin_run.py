# -*- coding: utf-8 -*-
"""Workbench Entry 236: galaxy spin handedness on the DESI Legacy Survey, with the inquiry's mirror-symmetric classifier.
Rule: Workbench section 236 (id spinhand), frozen 8 December 2026 before any galaxy of the test sample was classified.

Sample: Galaxy Zoo DESI (Walmsley et al. 2023), VizieR J/MNRAS/526/4768/catalog (CfA mirror), galaxies with spiral-arms-yes and
edge-on-no vote fractions both >= 0.8: data/gz-desi/clear_spirals_0p8.tsv (387,456 rows, 20,537,609 bytes, sha256 d41a7514...,
fetched 8 December 2026; query in its header), less the 966 calibration galaxies (within 3"), in a seeded random order.
Images: Legacy Survey viewer, cutout.fits, layer ls-dr9, 0.262"/pixel, 127 pixels, bands g, r, z summed (NaN as 0), median
subtracted; read in memory and not stored.  Score: spin_classifier.score with R_IN = 0.12, R_OUT = 0.6 (tuned on Galaxy Zoo 1
before the rule, tune_gz1.py).  Call: clockwise if score <= -0.1, counterclockwise if score >= +0.1 (negative = clockwise, from the
600 Galaxy Zoo 1 strong-vote galaxies; Shamir's SDSS labels agree).
Modes, from the repository root:
  .venv/bin/python -I entries/236-spin-handedness/spin_run.py fetch      (resumable; appends to work/spin_scores.jsonl)
  .venv/bin/python -I entries/236-spin-handedness/spin_run.py status     (counts done and failed only; reads no score)
  .venv/bin/python -I entries/236-spin-handedness/spin_run.py analyse    (the frozen statistic; run once, when every galaxy is tried)
"""
import io, json, os, sys, threading, time, urllib.error, urllib.request
from concurrent.futures import ThreadPoolExecutor
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); ROOT = os.path.abspath(os.path.join(HERE, '..', '..')); WORK = os.path.join(HERE, 'work')
os.makedirs(WORK, exist_ok=True)
sys.path.insert(0, HERE); import spin_classifier as SC  # noqa: E402
SC.R_IN, SC.R_OUT = 0.12, 0.6
TAU = 0.1; AXIS = (63.0, -39.0); D_CLAIM = 0.013; K_CAL = 2 * 0.89 - 1; NPERM = 1000; SEED = 20261236; NTHREAD = 4
CUT = 'https://www.legacysurvey.org/viewer/cutout.fits?ra={ra:.6f}&dec={dec:.6f}&layer=ls-dr9&pixscale=0.262&size=127&bands=grz'
OUT = os.path.join(WORK, 'spin_scores.jsonl')


def sample():
    rows = []
    for l in open(os.path.join(ROOT, 'data', 'gz-desi', 'clear_spirals_0p8.tsv'), encoding='utf-8'):
        if not l.strip() or l.startswith('#'):
            continue
        p = l.rstrip('\n').split('\t')
        try:
            rows.append((p[0].strip(), float(p[1]), float(p[2])))
        except ValueError:
            continue
    cal = []
    for g in json.load(open(os.path.join(WORK, 'gz1_sample.json')))['galaxies']:
        cal.append((g['ra'], g['dec']))
    for g in json.load(open(os.path.join(HERE, 'calibration.json')))['galaxies']:
        cal.append((g['ra'], g['dec']))
    cal = np.radians(np.array(cal)); ra = np.radians([r[1] for r in rows]); de = np.radians([r[2] for r in rows])
    keep = np.ones(len(rows), bool)
    for a, d in cal:
        c = np.sin(de) * np.sin(d) + np.cos(de) * np.cos(d) * np.cos(ra - a)
        keep &= c < np.cos(np.radians(3 / 3600))
    rows = [r for r, k in zip(rows, keep) if k]
    order = np.random.default_rng(SEED).permutation(len(rows))
    return [rows[i] for i in order], int((~keep).sum())


def fetch_one(ra, dec, tries=8):
    from astropy.io import fits
    for k in range(tries):
        try:
            b = urllib.request.urlopen(urllib.request.Request(CUT.format(ra=ra, dec=dec), headers={'User-Agent': 'research-client'}), timeout=120).read()
            d = fits.getdata(io.BytesIO(b)).astype(float)
            return d if d.ndim == 3 else None
        except urllib.error.HTTPError as e:
            if e.code == 429:
                time.sleep(15 * (k + 1)); continue
            if e.code in (400, 404):
                return None
            time.sleep(5 * (k + 1))
        except Exception:
            time.sleep(5 * (k + 1))
    return 'fail'


def fetch():
    S, nexcl = sample(); done = set()
    if os.path.exists(OUT):
        for l in open(OUT):
            try:
                done.add(json.loads(l)['i'])
            except Exception:
                pass
    lock = threading.Lock(); fo = open(OUT, 'a'); t0 = time.time(); n0 = len(done)

    def one(i):
        gid, ra, dec = S[i]
        d = fetch_one(ra, dec)
        if isinstance(d, str):
            rec = dict(i=i, id=gid, ra=ra, dec=dec, status='fail')
        elif d is None or not np.isfinite(d).any():
            rec = dict(i=i, id=gid, ra=ra, dec=dec, status='no_image')
        else:
            img = np.nan_to_num(d).sum(axis=0); img = img - np.median(img)
            rec = dict(i=i, id=gid, ra=ra, dec=dec, status='ok', score=round(SC.score(img), 6))
        with lock:
            fo.write(json.dumps(rec) + '\n'); fo.flush()
        return rec['status']

    todo = [i for i in range(len(S)) if i not in done]
    print(f'sample {len(S)} (calibration galaxies removed: {nexcl}); done {n0}; to do {len(todo)}', flush=True)
    with ThreadPoolExecutor(NTHREAD) as ex:
        for j, st in enumerate(ex.map(one, todo)):
            if j % 1000 == 0:
                print(time.strftime('%H:%M:%S'), n0 + j, round((j + 1) / max(1, time.time() - t0), 3), 'per s', flush=True)


def status():
    S, nexcl = sample(); c = {}
    if os.path.exists(OUT):
        for l in open(OUT):
            try:
                st = json.loads(l)['status']; c[st] = c.get(st, 0) + 1
            except Exception:
                pass
    print(json.dumps(dict(sample=len(S), attempted=sum(c.values()), by_status=c)))


def unit(ra, dec):
    ra, dec = np.radians(ra), np.radians(dec)
    return np.stack([np.cos(dec) * np.cos(ra), np.cos(dec) * np.sin(ra), np.sin(dec)], -1)


def dipole(s, n_hat, axis):
    c = n_hat @ unit(*axis); return float((s * c).sum() / (c * c).sum())


def analyse():
    R = [json.loads(l) for l in open(OUT)]
    ok = [r for r in R if r['status'] == 'ok']
    sc = np.array([r['score'] for r in ok]); ra = np.array([r['ra'] for r in ok]); de = np.array([r['dec'] for r in ok])
    call = np.abs(sc) >= TAU; s = np.where(sc <= -TAU, 1.0, -1.0)[call]       # +1 clockwise
    n_hat = unit(ra[call], de[call]); rng = np.random.default_rng(SEED + 1)
    d_obs = dipole(s, n_hat, AXIS)
    null = np.array([dipole(rng.permutation(s), n_hat, AXIS) for _ in range(NPERM)])
    sd = float(null.std(ddof=1)); d_true, sd_true = d_obs / K_CAL, sd / K_CAL
    z_rep, z_exc = d_true / sd_true, (D_CLAIM - d_true) / sd_true
    if z_rep >= 3:
        dec_ = 'replicated: a clockwise excess toward (63, -39) at %.1f sigma' % z_rep
    elif z_exc >= 3:
        dec_ = 'the claimed dipole (D = 0.013 toward (63, -39)) is excluded at %.1f sigma' % z_exc
    elif z_rep <= -3:
        dec_ = 'a dipole of the opposite sign at %.1f sigma' % -z_rep
    else:
        dec_ = 'unresolved'
    north = de[call] >= 32.375
    rep = dict(global_asymmetry=dict(n_cw=int((s > 0).sum()), n_ccw=int((s < 0).sum()), A=float(s.mean()), sd=float(1 / np.sqrt(len(s)))),
               north=dict(n=int(north.sum()), d_obs=dipole(s[north], n_hat[north], AXIS) if north.sum() > 100 else None),
               south=dict(n=int((~north).sum()), d_obs=dipole(s[~north], n_hat[~north], AXIS)))
    try:                                                                    # agreement with Galaxy Zoo 1 strong votes (a check on k)
        import calib_gz1 as G1
        S1 = G1.sample(); g = [(ra_, de_, +1) for _, ra_, de_ in S1['cw']] + [(ra_, de_, -1) for _, ra_, de_ in S1['acw']]
        gv = unit(np.array([x[0] for x in g]), np.array([x[1] for x in g])); gl = np.array([x[2] for x in g])
        tv = unit(ra[call], de[call]); agree = []
        for j0 in range(0, len(tv), 20000):
            cosm = tv[j0:j0 + 20000] @ gv.T; jj = cosm.argmax(1); hit = cosm[np.arange(len(jj)), jj] > np.cos(np.radians(3 / 3600))
            agree += list((s[j0:j0 + 20000][hit] == gl[jj[hit]]).astype(int))
        rep['galaxy_zoo_1_agreement'] = dict(n=len(agree), agree=float(np.mean(agree)) if agree else None)
    except Exception as e:
        rep['galaxy_zoo_1_agreement'] = dict(error=str(e)[:200])
    # Amendment 1 (8 December 2026, before any score was read): the chirality correlation of neighbours.
    from scipy.spatial import cKDTree
    chord = lambda arcmin: 2 * np.sin(np.radians(arcmin / 60) / 2)
    tree = cKDTree(n_hat); pr = tree.query_pairs(chord(60.0), output_type='ndarray')
    sep = np.degrees(2 * np.arcsin(np.linalg.norm(n_hat[pr[:, 0]] - n_hat[pr[:, 1]], axis=1) / 2)) * 60
    bins = [(47 / 60, 1.0), (1.0, 2.0), (2.0, 5.0), (5.0, 15.0), (15.0, 60.0)]
    def corr(sv):
        out_ = {}
        for lo, hi in bins + [(47 / 60, 5.0)]:
            m = (sep >= lo) & (sep < hi); out_[f'{lo:.3f}-{hi:.1f}'] = float((sv[pr[m, 0]] * sv[pr[m, 1]]).mean()) if m.any() else None
        return out_
    c_obs = corr(s); nulls = [corr(rng.permutation(s)) for _ in range(NPERM)]
    chir = {}
    for key, v in c_obs.items():
        nv = np.array([x[key] for x in nulls]); sd_c = float(nv.std(ddof=1))
        m = (sep >= float(key.split('-')[0])) & (sep < float(key.split('-')[1]))
        chir[key] = dict(pairs=int(m.sum()), c_obs=v, null_mean=float(nv.mean()), null_sd=sd_c, c_true=(v - float(nv.mean())) / K_CAL ** 2,
                         sd_true=sd_c / K_CAL ** 2, t=(v - float(nv.mean())) / sd_c)
    pk = chir['0.783-5.0']
    chir['decision'] = ('positive chirality correlation of neighbours seen (t = %.1f)' % pk['t'] if pk['t'] >= 3 else
                        'not seen: c_true below %.4f at 95%%' % (pk['c_true'] + 1.645 * pk['sd_true']))
    rep['amendment1_chirality_correlation'] = chir
    out = dict(rule='Workbench section 236 (spinhand), frozen 8 December 2026', attempted=len(R), ok=len(ok), called=int(call.sum()),
               d_obs=d_obs, null_sd=sd, k=K_CAL, d_true=d_true, sd_true=sd_true, z_replication=z_rep, z_exclusion=z_exc, decision=dec_, reported=rep)
    json.dump(out, open(os.path.join(HERE, 'results.json'), 'w'), indent=1); print(json.dumps(out, indent=1))


if __name__ == '__main__':
    {'fetch': fetch, 'status': status, 'analyse': analyse}[sys.argv[1]]()
