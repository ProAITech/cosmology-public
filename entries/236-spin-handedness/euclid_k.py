# -*- coding: utf-8 -*-
"""Entry 236, amendment 3: how often does the frozen classifier misread a galaxy of its own sample?  (the dilution k)

Rule: Workbench section 236 (spinhand), amendment 3, dated 25 December 2026, frozen before any Euclid image was opened.
Truth: each galaxy's winding sense read by eye (by the AI system, blind) on Euclid's sharper images of the same galaxies.
Data:
  data/gz-euclid-q1/cutouts_jpg_gz_arcsinh_vis_only.tar   Galaxy Zoo Euclid Q1 cutouts (Walmsley et al. 2025, Zenodo 15106473,
      CC BY 4.0), 3,653,918,720 bytes, md5 1acad78f1e9883e765beff508233894d (as on Zenodo), sha256 42cc77cb...
  data/gz-euclid-q1/morphology_catalogue.csv              its catalogue (positions, sizes, file names), sha256 1692900f...
  work/spin_scores.jsonl, work/gz1_cutouts.npz            Entry 236's frozen scores and the Galaxy Zoo 1 calibration cutouts
Modes, from the repository root (.venv/bin/python -I entries/236-spin-handedness/euclid_k.py MODE):
  selftest   JPEG decoding keeps orientation; the parity finder and the whole analysis on made-up inputs
  parity     which way up the JPGs are, from catalogued neighbours in cutouts of galaxies OUTSIDE Entry 236's sample
  practice   one sheet of Euclid galaxies outside the sample, to settle the display (no truth is known for them)
  val, test  write the contact sheets and their keys (work/euclid/val, work/euclid/test); the keys are not printed
  check_val  the gate: my readings of the Galaxy Zoo 1 sheets against its votes
  val2, check_val2   amendment 4: the one second attempt at the gate, larger tiles, 120 other galaxies, same thresholds
  analyse    the frozen numbers, once, after every reading is committed (euclid_read_val.txt, euclid_read_test.txt)
Readings: S or Z = clear, s or z = leaning, U = unclear; one line per sheet, tiles in order.
"""
import csv, json, os, shutil, struct, subprocess, sys, tempfile
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); ROOT = os.path.abspath(os.path.join(HERE, '..', '..')); sys.path.insert(0, HERE)
import spin_run as R  # noqa: E402  (sets the classifier's frozen radii)
import sheets as T  # noqa: E402
W = os.path.join(HERE, 'work', 'euclid'); TAR = os.path.join(ROOT, 'data', 'gz-euclid-q1', 'cutouts_jpg_gz_arcsinh_vis_only.tar')
SEED, PER, COLS, SIZE = 20261225, 20, 5, 280                         # amendment 4; the first gate used 30, 6, 236
NVAL, REPEAT, MATCH, NBOOT = 120, 1 / 3, 1.5, 4000
RES = json.load(open(os.path.join(HERE, 'results.json'))); D, SD = RES['d_obs'], RES['null_sd']
K3, K2 = (D + 3 * SD) / R.D_CLAIM, (D + 2 * SD) / R.D_CLAIM          # the k at which the claim is excluded at 3 and at 2 sigma
z_of_k = lambda k: (R.D_CLAIM * k - D) / SD
OTHER = {'S': 'Z', 'Z': 'S', 'U': 'U', 's': 'z', 'z': 's'}


# ---------- images ----------
def bmp(path):
    b = open(path, 'rb').read(); off, = struct.unpack('<I', b[10:14]); w, h = struct.unpack('<ii', b[18:26]); bits, = struct.unpack('<H', b[28:30])
    n = bits // 8; stride = (w * n + 3) // 4 * 4
    a = np.frombuffer(b, np.uint8, stride * abs(h), off).reshape(abs(h), stride)[:, :w * n].reshape(abs(h), w, n)
    a = a[:, :, :3].mean(2) if n >= 3 else a[:, :, 0].astype(float)
    return a[::-1] if h > 0 else a


def decode(files):
    """JPEG paths -> arrays, row 0 at the top, through macOS sips"""
    d = tempfile.mkdtemp(dir=W); out = []
    try:
        for i in range(0, len(files), 200):
            subprocess.run(['sips', '-s', 'format', 'bmp', *files[i:i + 200], '--out', d], check=True, capture_output=True)
        out = [bmp(os.path.join(d, os.path.basename(f).rsplit('.', 1)[0] + '.bmp')) for f in files]
    finally:
        shutil.rmtree(d)
    return out


def cutouts(names):
    ix = json.load(open(os.path.join(W, 'tar_index.json'))); d = tempfile.mkdtemp(dir=W)
    try:
        fs = []
        with open(TAR, 'rb') as t:
            for n in names:
                o, s = ix[n]; t.seek(o); p = os.path.join(d, n); open(p, 'wb').write(t.read(s)); fs.append(p)
        return decode(fs)
    finally:
        shutil.rmtree(d)


def catalogue():
    rows = list(csv.DictReader(open(os.path.join(W, 'cat_small.csv'))))
    return ([r['jpg'].split('/')[-1].replace('_generic.jpg', '_gz_arcsinh_vis_only.jpg') for r in rows],
            np.array([float(r['ra']) for r in rows]), np.array([float(r['dec']) for r in rows]), np.array([float(r['width']) for r in rows]),
            np.array([float(r['spiral'] or 0) for r in rows]), np.array([float(r['faceon'] or 0) for r in rows]))


# ---------- parity ----------
ORI = [(f, k) for f in (0, 1) for k in range(4)]                     # to_sky(im, (f, k)): flip columns if f, then turn k times by 90 deg
to_sky = lambda im, o: np.rot90(im[:, ::-1] if o[0] else im, o[1])


def parity_of(ims, de, dn, scale=0.1):
    """de, dn: arcsec east and north of the neighbour from the centre; returns the excess light at its place for each orientation"""
    E = np.zeros((len(ims), len(ORI)))
    for i, im in enumerate(ims):
        for j, o in enumerate(ORI):
            a = to_sky(im, o); c = (a.shape[0] - 1) / 2; y, x = c - dn[i] / scale, c - de[i] / scale       # north up, east left
            yy, xx = np.mgrid[:a.shape[0], :a.shape[1]]; r = np.hypot(yy - c, xx - c); r0 = np.hypot(y - c, x - c)
            E[i, j] = a[np.hypot(yy - y, xx - x) < 4].mean() - np.median(a[np.abs(r - r0) < 4])
    return E


def outside():
    """catalogue rows more than 3 arcsec from every galaxy of Entry 236's sample"""
    from scipy.spatial import cKDTree
    n, ra, de, w, sp, fo = catalogue(); S, _ = R.sample()
    s = R.unit(np.array([x[1] for x in S]), np.array([x[2] for x in S])); s = s[cKDTree(R.unit(ra, de)).query(s, distance_upper_bound=0.01)[0] < 0.01]
    far = ~np.isfinite(cKDTree(s).query(R.unit(ra, de), distance_upper_bound=np.radians(3 / 3600))[0])
    return n, ra, de, w, sp, fo, far


def parity():
    from scipy.spatial import cKDTree
    n, ra, de, w, sp, fo, far = outside(); v = R.unit(ra, de); rng = np.random.default_rng(SEED)
    pick = []
    for i in rng.permutation(np.where(far & (w > 150))[0])[:20000]:
        for j in cKDTree_cache(v).query_ball_point(v[i], np.radians(w[i] * 0.05 * 0.9 / 3600)):
            e, m = (ra[j] - ra[i]) * np.cos(np.radians(de[i])) * 3600, (de[j] - de[i]) * 3600
            if j != i and np.hypot(e, m) > 4 and max(abs(e), abs(m)) < w[i] * 0.05 - 1.5 and abs(abs(e) - abs(m)) > 2 and min(abs(e), abs(m)) > 1.5:
                pick.append((i, e, m)); break
        if len(pick) == 300:
            break
    ims = cutouts([n[p[0]] for p in pick]); shp = np.array([im.shape for im in ims]); ratio = shp[:, 0] / w[[p[0] for p in pick]]
    scale = 0.1 / np.median(ratio)
    E = parity_of(ims, [p[1] for p in pick], [p[2] for p in pick], scale); best = np.bincount(E.argmax(1), minlength=8); j = int(best.argmax())
    out = dict(pairs=len(pick), jpg_pixels_over_catalogue_width=[float(x) for x in np.quantile(ratio, [0, .5, 1])], arcsec_per_pixel=float(scale),
               wins={str(o): int(b) for o, b in zip(ORI, best)}, mean_excess={str(o): round(float(x), 2) for o, x in zip(ORI, E.mean(0))}, orientation=ORI[j], win_share=float(best[j] / len(pick)))
    json.dump(out, open(os.path.join(HERE, 'euclid_parity.json'), 'w'), indent=1); print(json.dumps(out, indent=1))
    assert out['win_share'] >= 0.8, 'no orientation wins 80% of the pairs: stop'


_T = {}


def cKDTree_cache(v):
    from scipy.spatial import cKDTree
    if 't' not in _T:
        _T['t'] = cKDTree(v)
    return _T['t']


# ---------- sheets ----------
def write(folder, tiles, key):
    d = os.path.join(W, folder); os.makedirs(d, exist_ok=True)
    for i in range(0, len(tiles), PER):
        T.sheet(os.path.join(d, f'sheet{i // PER + 1:02d}.png'), tiles[i:i + PER], COLS)
    json.dump(key, open(os.path.join(d, 'key.json'), 'w')); print(folder, len(tiles), 'tiles on', -(-len(tiles) // PER), 'sheets')


def val(second=False):
    im = np.load(os.path.join(HERE, 'work', 'gz1_cutouts.npz'))['imgs']; g = json.load(open(os.path.join(HERE, 'work', 'gz1_sample.json')))['galaxies']
    pool = np.random.default_rng(3).permutation(600)[200:]; rng = np.random.default_rng(SEED)      # the first 200 were for practice
    tl, key = [], []; pick = rng.choice(pool, NVAL, replace=False)
    if second:
        rng = np.random.default_rng(SEED + 4); pick = rng.choice(np.setdiff1d(pool, pick), NVAL, replace=False)
    for i in pick:
        a = np.nan_to_num(im[i]).sum(0)[64:191, 64:191]; s = R.SC.score(a - np.median(a)); f = bool(rng.integers(2)); a = a[::-1]
        tl.append(T.tile(a[:, ::-1] if f else a, SIZE)); key.append(dict(i=int(i), mirrored=f, truth='Z' if g[i]['label'] == 'cw' else 'S', score=round(float(s), 6)))
    write('val2' if second else 'val', tl, key)


def val2():
    val(True)


def matched():
    from scipy.spatial import cKDTree
    n, ra, de, *_ = catalogue(); q = [r for r in map(json.loads, open(R.OUT)) if r['status'] == 'ok' and abs(r['score']) >= R.TAU]
    d, j = cKDTree(R.unit(ra, de)).query(R.unit(np.array([r['ra'] for r in q]), np.array([r['dec'] for r in q])), distance_upper_bound=np.radians(MATCH / 3600))
    best = {}
    for r, dd, jj in zip(q, d, j):
        if np.isfinite(dd) and (jj not in best or dd < best[jj][0]):
            best[jj] = (dd, r)
    return [dict(id=r['id'], ra=r['ra'], dec=r['dec'], score=r['score'], jpg=n[jj]) for jj, (dd, r) in sorted(best.items())], np.abs([r['score'] for r in q])


def test():
    o = tuple(json.load(open(os.path.join(HERE, 'euclid_parity.json')))['orientation']); G, _ = matched(); rng = np.random.default_rng(SEED + 1)
    ims = [to_sky(x, o) for x in cutouts([g['jpg'] for g in G])]; f1 = rng.integers(2, size=len(G)).astype(bool)
    again = rng.choice(len(G), round(REPEAT * len(G)), replace=False); show = [(i, bool(f1[i]), 1) for i in range(len(G))] + [(int(i), not f1[i], 2) for i in again]
    show = [show[k] for k in rng.permutation(len(show))]
    write('test', [T.tile(ims[i][:, ::-1] if f else ims[i], SIZE, linear=False) for i, f, _ in show], [dict(G[i], galaxy=i, mirrored=f, showing=s) for i, f, s in show])


def practice():
    n, ra, de, w, sp, fo, far = outside(); o = tuple(json.load(open(os.path.join(HERE, 'euclid_parity.json')))['orientation'])
    p = np.random.default_rng(SEED + 2).choice(np.where(far & (sp > 0.8) & (fo > 0.8) & (w > 130) & (w < 400))[0], PER, replace=False)
    write('practice_euclid', [T.tile(to_sky(x, o), SIZE, linear=False) for x in cutouts([n[i] for i in p])], [n[i] for i in p])


# ---------- readings ----------
def readings(name, n):
    t = ''.join(l.split('#')[0] for l in open(os.path.join(HERE, f'euclid_read_{name}.txt'))).replace(' ', '').replace('\n', '')
    assert len(t) == n and set(t) <= set('SZszU'), (name, len(t), n, set(t))
    return t


def sky(labels, key):
    return [OTHER[l] if k['mirrored'] else l for l, k in zip(labels, key)]


call = lambda s: 'Z' if s <= -R.TAU else 'S' if s >= R.TAU else '-'       # the frozen call: negative = clockwise = Z on the sky


def gate(L, key):
    cl = [(l, k) for l, k in zip(L, key) if l in 'SZ']; le = [(l, k) for l, k in zip(L, key) if l in 'sz']
    wrong = sum(l != k['truth'] for l, k in cl); wl = sum(l.upper() != k['truth'] for l, k in le)
    both = [(l.upper(), k['truth'], call(k['score'])) for l, k in cl + le if call(k['score']) != '-']
    km, kt = (float(np.mean([1 if a == c else -1 for a, _, c in both])), float(np.mean([1 if t == c else -1 for _, t, c in both])))
    return dict(tiles=len(L), clear=len(cl), clear_wrong=wrong, eps_clear=wrong / max(1, len(cl)), lean=len(le), lean_wrong=wl, unclear=len(L) - len(cl) - len(le),
                called=len(both), k_with_my_readings=km, k_with_votes=kt, bias=km - kt, passed=bool(len(cl) >= 0.6 * len(L) and wrong <= 0.05 * len(cl)))


def check_val(v='val', out='euclid_validation.json'):
    key = json.load(open(os.path.join(W, v, 'key.json'))); g = gate(sky(readings(v, len(key)), key), key)
    json.dump(g, open(os.path.join(HERE, out), 'w'), indent=1); print(json.dumps(g, indent=1))


def check_val2():
    check_val('val2', 'euclid_validation2.json')


def estimate(lab, score, edges, eps, rng, nboot=NBOOT):
    """k_low: clear and leaning readings as they are, unclear ones as no information (0).  k_high: clear readings only, corrected for
    the reader's own error share eps.  Both weighted equally over the five |score| fifths of the whole called sample."""
    q = np.clip(np.digitize(np.abs(score), edges[1:-1]), 0, 4); c = np.array([call(s) for s in score]); u = np.array([l.upper() for l in lab])
    agree = np.where(u == c, 1.0, -1.0); has = u != 'U'; clear = np.array([l in 'SZ' for l in lab])
    lo = np.where(has, agree, 0.0)

    def stat(ix):
        a, b, m = [], [], []
        for i in range(5):
            j = ix[q[ix] == i]; a.append(lo[j].mean()); b.append(agree[j[clear[j]]].mean()); m.append(agree[j[has[j]]].mean())
        return np.mean(a), np.mean(b) / (1 - 2 * eps), np.mean(m)
    k = stat(np.arange(len(lab))); B = np.array([stat(np.concatenate([rng.choice(np.where(q == i)[0], (q == i).sum()) for i in range(5)])) for _ in range(nboot)])
    return dict(n=len(lab), clear=int(clear.sum()), lean=int((has & ~clear).sum()), unclear=int((~has).sum()), k_low=float(k[0]), k_low_se=float(B[:, 0].std()),
                k_high=float(k[1]), k_high_se=float(B[:, 1].std()), k_read=float(k[2]), k_read_se=float(B[:, 2].std()), by_fifth=[int((q == i).sum()) for i in range(5)],
                agree_clear=float((agree[clear] > 0).mean()), agree_lean=float((agree[has & ~clear] > 0).mean()) if (has & ~clear).any() else None)


def decide(e, bias):
    lo, hi = e['k_low'] - 1.645 * e['k_low_se'] - max(bias, 0), e['k_high'] + 1.645 * e['k_high_se'] + max(-bias, 0)
    t = ('the 3 sigma exclusion holds' if lo >= K3 else 'the 3 sigma exclusion does not hold' if hi < K3 else 'whether the 3 sigma exclusion holds is not decided')
    t += '; ' + ('still disfavoured at 2 sigma or more' if lo >= K2 else 'not disfavoured at 2 sigma' if hi < K2 else 'whether 2 sigma is reached is not decided')
    return dict(k_range=[lo, hi], z_range=[z_of_k(lo), z_of_k(hi)], k_needed_3_sigma=K3, k_needed_2_sigma=K2, decision=t)


def analyse():
    key = json.load(open(os.path.join(W, 'test', 'key.json'))); L = sky(readings('test', len(key)), key); v = json.load(open(os.path.join(HERE, 'euclid_validation2.json')))
    assert v['passed'], 'the validation gate was not passed'
    _, alls = matched(); edges = np.quantile(alls, np.linspace(0, 1, 6)); one = [(l, k) for l, k in zip(L, key) if k['showing'] == 1]
    lab, sc = [l for l, _ in one], np.array([k['score'] for _, k in one]); e = estimate(lab, sc, edges, v['eps_clear'], np.random.default_rng(SEED + 3))
    first = {k['galaxy']: l for l, k in one}; two = [(first[k['galaxy']], l) for l, k in zip(L, key) if k['showing'] == 2]
    cc = [(a, b) for a, b in two if a in 'SZ' and b in 'SZ']; raw = readings('test', len(key))
    out = dict(rule='Workbench section 236, amendments 3 and 4 (25 December 2026)', estimate=e, **decide(e, v['bias']),
               reported=dict(shown_twice=len(two), both_clear=len(cc), both_clear_disagree=sum(a != b for a, b in cc),
                             read_twice_same=sum(a.upper() == b.upper() for a, b in two), letters_as_shown={c: raw.count(c) for c in 'SZszU'},
                             z_at_k_read=z_of_k(e['k_read']), by_fifth_agree=None))
    json.dump(out, open(os.path.join(HERE, 'euclid_k.json'), 'w'), indent=1); print(json.dumps(out, indent=1))


def selftest():
    a = np.zeros((101, 101)); a[10:30, 10:20] = 200; a[70:75, 40:90] = 120; d = tempfile.mkdtemp(dir=W)
    try:
        T.png(os.path.join(d, 'a.png'), a); subprocess.run(['sips', '-s', 'format', 'jpeg', os.path.join(d, 'a.png'), '--out', os.path.join(d, 'a.jpg')], check=True, capture_output=True)
        b = decode([os.path.join(d, 'a.jpg')])[0]
    finally:
        shutil.rmtree(d)
    print('decode: shape', b.shape, 'correlation with the original', round(float(np.corrcoef(a.ravel(), b.ravel())[0, 1]), 4), 'with its mirror image', round(float(np.corrcoef(a[:, ::-1].ravel(), b.ravel())[0, 1]), 4))
    rng = np.random.default_rng(5); yy, xx = np.mgrid[:201, :201]
    for true in ORI:
        ims, de, dn = [], [], []
        for _ in range(12):
            e, n = rng.uniform(3, 8) * rng.choice([-1, 1]), rng.uniform(1.6, 2.4) * rng.choice([-1, 1]); s = 100 * np.exp(-np.hypot(yy - 100, xx - 100) / 15) + 80 * np.exp(-np.hypot(yy - 100 + n * 10, xx - 100 + e * 10) / 3) + rng.normal(0, 3, (201, 201))
            inv = np.rot90(s, -true[1]); ims.append(inv[:, ::-1] if true[0] else inv); de.append(e); dn.append(n)
        got = ORI[int(np.bincount(parity_of(ims, de, dn).argmax(1), minlength=8).argmax())]; assert got == true, (true, got)
    print('parity finder: all 8 orientations recovered')
    edges = np.array([.1, .156, .228, .324, .459, .95]); low, high, dec = [], [], {}
    for k_true in (0.5, 0.65, 0.72, 0.85):
        low, high, cov, dec = [], [], 0, {}
        for t in range(60):
            s = rng.choice([-1, 1], 498) * rng.uniform(.1, .7, 498); c = np.array([call(x) for x in s]); hard = rng.random(498) < .25
            kk = np.where(hard, k_true - .3, k_true + .1); truth = np.where(rng.random(498) < (1 + kk) / 2, c, [OTHER[x] for x in c])
            err = rng.random(498) < np.where(hard, .15, .02); r = np.where(err, [OTHER[x] for x in truth], truth); lab = [x if not h else (x.lower() if rng.random() < .5 else 'U') for x, h in zip(r, hard)]
            e = estimate(lab, s, edges, 0.02, rng, 200); x = decide(e, 0.0); low.append(e['k_low']); high.append(e['k_high']); cov += x['k_range'][0] <= k_true <= x['k_range'][1]; dec[x['decision']] = dec.get(x['decision'], 0) + 1
        print(f'made-up k {k_true}: low {np.mean(low):.3f} high {np.mean(high):.3f} range holds the truth {cov}/60', dec)


if __name__ == '__main__':
    {f.__name__: f for f in (selftest, parity, practice, val, val2, test, check_val, check_val2, analyse)}[sys.argv[1]]()
