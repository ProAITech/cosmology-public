# -*- coding: utf-8 -*-
"""Workbench Entry 234: does the Faraday growth with redshift appear on POSSUM's survey sight lines that SPICE-RACS DR2 never measured?

The union of Entries 171-174 (10,449 SPICE-RACS DR2 sight lines, 0.9 GHz) shows the rotation-measure scatter growing with redshift:
Entry 188's variance slope in Entry 196's configuration, G = 62.8 +/- 20.6 rad^2/m^4 per unit log10(1+z).  MIGHTEE-POL (Entry 223,
255 faint sources) did not see it and narrowly failed to exclude it.  CASDA holds 715 POSSUM (project AS203) pipeline polarisation
catalogues; the 540 EMU-field ones (943 MHz, the band SPICE-RACS used; quality GOOD or UNCERTAIN) cover about 7,200 square degrees
at |b| >= 20 deg (footprint.json, from file names only).  This script applies the frozen rule of Workbench section 234 to them.

Data (git-ignored, under data/possum-casda-as203/): the Selavy polarisation catalogues listed in casda_as203.csv (CASDA TAP, 8 December
2026), VOTable files named selavy-image.i.EMU_<tile>.SB<n>.cont.taylor.0.restored.conv.polarisation.xml, downloaded through a CASDA
account (https://data.csiro.au/domain/casdaObservation).  Redshifts: Milliquas v8 type Q, DESI DR1 QSO, Quaia G < 20.5, with Entry 174's
loaders (sources and checksums in entries/174-quaia-replication/README.md).  SPICE-RACS DR2 positions and rotation measures through
Entry 171's cache (entries/171-spice-faraday-redshift/README.md).

Modes (run from the repository root with .venv/bin/python -I):
  synthetic   power of the rule on skies built from the union's own residuals, and the whole chain on mock catalogues (no POSSUM file read)
  header      prints the column names, units and descriptions of one downloaded catalogue (structure only; no values)
  prepare     reads the rule's eight columns of every listed file (10 processes) into work/: positions, errors, fluxes and flags in
              columns.npz, the rotation measures apart in rm.npz; prints counts of files and rows only
  check_reader  compares the fast reader with astropy's on 20 files; prints counts only
  sample      positions, errors, fluxes, flags and redshift matches; writes sample.json (no rotation measure read)
  run         the frozen test with amendment 1; writes results.json
  limits      the primary test as first frozen and with an upper limit of 0.7; writes results_limits.json
"""
import csv, glob, json, os, re, sys, time
import numpy as np
from scipy.spatial import cKDTree
HERE = os.path.dirname(os.path.abspath(__file__)); ROOT = os.path.abspath(os.path.join(HERE, '..', '..'))
sys.path.insert(0, os.path.join(ROOT, 'entries', '174-quaia-replication'))
sys.path.insert(0, os.path.join(ROOT, 'entries', '196-depolarization-growth'))
import quaia_growth as q          # noqa: E402  (unit, galactic, chord, loaders, merge_sources)
import depol_growth as DG         # noqa: E402  (vslope: Entry 188's variance slope)

DATA = os.path.join(ROOT, 'data', 'possum-casda-as203')
LISTING = os.path.join(HERE, 'casda_as203.csv')
WORK = os.path.join(HERE, 'work')
SPICE_CACHE = os.path.join(ROOT, 'entries', '171-spice-faraday-redshift', 'work', 'spice_rm.npz')
UNION = os.path.join(ROOT, 'entries', '174-quaia-replication', 'work', 'union.npz')
# Selavy polarisation-catalogue columns expected for each quantity (ASKAPsoft); confirmed or replaced at the header read, before any value.
COLS = dict(ra='ra_deg_cont', dec='dec_deg_cont', rm='fd_peak_fit', rm_err='fd_peak_fit_err', snr='pol_peak_fit_snr',
            pfrac='pol_frac', I='flux_I_median', det='flag_is_detection')
CFG = dict(snr_min=8.0, pfrac_min=0.01, pfrac_max=0.3,  # pfrac_max: amendment 1, 26 December 2026, before any rotation measure was read
           rm_abs_max=500.0, bcut=20.0, dedupe_arcsec=5.0, spice_arcsec=15.0, match_arcsec=10.0,
           fg_deg=1.0, fg_min=10, nbins=8, nshuf=1000, seed=20261234, G=62.8, G_err=20.6, min_n=1000,
           dec_edges=[-60.0, -30.0, 0.0], b_edges=[35.0, 50.0], err_q=5, t_rep=2.0, z_excl=1.645)
CATS = ('milliquas_Q', 'desi_dr1_qso', 'quaia_G205')


# ---------------------------------------------------------------- the statistic, null and decision (shared with the synthetic tests)
def cells_of(e, dec, b, cat):
    eq = np.searchsorted(np.quantile(e, np.linspace(0, 1, CFG['err_q'] + 1)[1:-1]), e, side='right')
    db = np.searchsorted(CFG['dec_edges'], dec, side='right'); bb = np.searchsorted(CFG['b_edges'], np.abs(b), side='right')
    return ((eq * 4 + db) * 3 + bb) * 3 + cat


def shuffle_null(z, d, e, cells, rng, nshuf):
    groups = [np.nonzero(cells == g)[0] for g in np.unique(cells)]
    null = np.empty(nshuf)
    for s in range(nshuf):
        zz = z.copy()
        for g in groups:
            zz[g] = z[g][rng.permutation(len(g))]
        null[s] = DG.vslope(zz, d, e, CFG['nbins'])
    return null


def growth_test(z, d, e, cells, rng, nshuf=None):
    nshuf = nshuf or CFG['nshuf']
    s = DG.vslope(z, d, e, CFG['nbins']); null = shuffle_null(z, d, e, cells, rng, nshuf)
    mu, sd = float(null.mean()), float(null.std(ddof=1)); dlt = s - mu
    t = dlt / sd; excl = (CFG['G'] - dlt) / np.hypot(sd, CFG['G_err'])
    if len(z) < CFG['min_n']:
        dec = 'not tested: fewer than %d sight lines' % CFG['min_n']
    elif t >= CFG['t_rep']:
        dec = 'replicated: the scatter grows with redshift on new sight lines'
    elif excl >= CFG['z_excl']:
        dec = "a growth of the union's size is excluded on new sight lines"
    else:
        dec = 'unresolved'
    return dict(n=int(len(z)), s_V=float(s), null_mean=mu, null_sd=sd, excess=float(dlt), t=float(t), share=float(dlt / CFG['G']),
                upper95=float(dlt + 1.645 * sd), exclusion_z=float(excl), decision=dec)


def flux_split(z, d, e, I, rng, nshuf=None):
    """Secondary frozen test: within cells of z octile x error tercile, the fainter half (Stokes I at or below the cell median) against
    the brighter; D = s_V(faint) - s_V(bright) against random halves drawn within the same cells."""
    nshuf = nshuf or CFG['nshuf']
    zb = np.searchsorted(np.quantile(z, np.linspace(0, 1, CFG['nbins'] + 1)[1:-1]), z, side='right')
    et = np.searchsorted(np.quantile(e, [1 / 3, 2 / 3]), e, side='right'); c = zb * 3 + et
    faint = np.zeros(len(z), bool)
    for g in np.unique(c):
        m = np.nonzero(c == g)[0]; faint[m] = I[m] <= np.median(I[m])
    def D(f):
        return DG.vslope(z[f], d[f], e[f], CFG['nbins']) - DG.vslope(z[~f], d[~f], e[~f], CFG['nbins'])
    d0 = D(faint); groups = [np.nonzero(c == g)[0] for g in np.unique(c)]; null = np.empty(nshuf)
    for s in range(nshuf):
        f = np.zeros(len(z), bool)
        for g in groups:
            f[g[rng.permutation(len(g))[:int(faint[g].sum())]]] = True
        null[s] = D(f)
    mu, sd = float(null.mean()), float(null.std(ddof=1)); t = (d0 - mu) / sd
    return dict(n_faint=int(faint.sum()), D=float(d0), null_mean=mu, null_sd=sd, t=float(t),
                reading='faint-carried' if t >= 2 else ('bright-carried' if t <= -2 else 'even'))


# ---------------------------------------------------------------- catalogues
def listing():
    rows = list(csv.DictReader(open(LISTING)))
    return [r for r in rows if '.i.EMU_' in r['filename'] and r['quality_level'] in ('GOOD', 'UNCERTAIN')]


def tile_centre(fname):
    m = re.search(r'EMU_(\d\d)(\d\d)([+-])(\d\d)', fname)
    return (int(m.group(1)) + int(m.group(2)) / 60) * 15, int(m.group(4)) * (1 if m.group(3) == '+' else -1)


def read_votable(path, cols):
    """the named columns of one file.  CASDA's tables carry IDs (col_<name>) beside the names; the names are used (26 December 2026)"""
    from astropy.io.votable import parse_single_table
    ids = votable_ids(path); t = parse_single_table(path, columns=[ids[c] for c in cols.values()]).to_table(use_names_over_ids=True)
    return {k: np.ma.filled(np.ma.asarray(t[c]).astype(float), np.nan) for k, c in cols.items()}


def votable_ids(path):
    """{column name: column ID} from the header, before the first data row"""
    head = b''
    with open(path, 'rb') as f:
        while b'<TABLEDATA' not in head and b'<DATA' not in head:
            b = f.read(65536)
            if not b:
                break
            head += b
    out = {}
    for m in re.findall(r'<FIELD\b[^>]*>', head.decode('utf-8', 'replace')):
        a = dict(re.findall(r'(\w+)="([^"]*)"', m)); out[a['name']] = a.get('ID', a['name'])
    return out


def read_fast(path, cols):
    """read_votable's numbers straight from the table's text, about twenty times sooner; stops if the cells do not fill whole rows.
    check_reader compares it with read_votable"""
    names = list(votable_ids(path)); b = open(path, 'rb').read()
    b = b[b.index(b'<TABLEDATA>') + 11:b.index(b'</TABLEDATA>')]
    cells = re.findall(rb'<TD>([^<]*)</TD>', b); n, rest = divmod(len(cells), len(names))
    if rest or n != b.count(b'<TR>') or b.count(b'<TD') != len(cells):
        raise ValueError('cells do not fill whole rows in ' + os.path.basename(path))
    return {k: np.array([x.strip() or b'nan' for x in cells[names.index(c)::len(names)]]).astype(float) for k, c in cols.items()}


def _read_listed(job):
    k, p = job
    return k, read_fast(p, COLS)


def _same(p):
    a, b = read_votable(p, COLS), read_fast(p, COLS)
    return os.path.basename(p), len(a['ra']), all(np.array_equal(a[k], b[k], equal_nan=True) for k in COLS)


def check_reader():
    """every 27th listed file (20 of 540) read both ways"""
    from multiprocessing import Pool
    with Pool(10) as pool:
        out = pool.map(_same, [os.path.join(DATA, r['filename']) for r in listing()[::27]], chunksize=1)
    print('files compared %d, rows %d, identical %d' % (len(out), sum(o[1] for o in out), sum(o[2] for o in out)))


def prepare():
    from multiprocessing import Pool
    L = listing(); jobs = [(k, os.path.join(DATA, r['filename'])) for k, r in enumerate(L) if os.path.exists(os.path.join(DATA, r['filename']))]
    os.makedirs(WORK, exist_ok=True); t0 = time.time(); got = {}
    with Pool(10) as pool:
        for k, c in pool.imap_unordered(_read_listed, jobs):
            got[k] = c
            if len(got) % 100 == 0:
                print('%d files, %.0f s' % (len(got), time.time() - t0), flush=True)
    ks = sorted(got); num = np.concatenate([np.full(len(got[k]['ra']), k) for k in ks])
    np.savez(os.path.join(WORK, 'columns.npz'), fileno=num, **{c: np.concatenate([got[k][c] for k in ks]) for c in COLS if c != 'rm'})
    np.savez(os.path.join(WORK, 'rm.npz'), rm=np.concatenate([got[k]['rm'] for k in ks]))
    print('files %d of %d, rows %d, %.0f s' % (len(ks), len(L), len(num), time.time() - t0))


def header():
    files = sorted(glob.glob(os.path.join(DATA, '*.polarisation.xml')))
    if not files:
        sys.exit('no catalogue in ' + DATA)
    from astropy.io.votable import parse_single_table
    tab = parse_single_table(files[0])
    out = [dict(name=f.name, unit=str(f.unit), ucd=f.ucd, description=(f.description or '')[:160]) for f in tab.fields]
    print(json.dumps(dict(file=os.path.basename(files[0]), n_fields=len(out), fields=out), indent=1))
    missing = [k for k, c in COLS.items() if c not in [f['name'] for f in out]]
    print('expected columns missing:', missing or 'none')


def load_components(read_rm, pmax=None):
    """All listed EMU catalogues present on disk; components passing the selection; duplicates across files resolved by keeping the
    component nearest its own tile centre.  With read_rm False the RM column is not touched (its error is).  pmax: upper limit of the
    fractional polarisation (amendment 1; np.inf gives the rule as first frozen)."""
    pmax = CFG['pfrac_max'] if pmax is None else pmax
    L = listing(); parts, missing = [], []
    W = dict(np.load(os.path.join(WORK, 'columns.npz')))
    if read_rm:
        W['rm'] = np.load(os.path.join(WORK, 'rm.npz'))['rm']
    num = W.pop('fileno'); lo = np.searchsorted(num, np.arange(len(L)), side='left'); hi = np.searchsorted(num, np.arange(len(L)), side='right')
    for k, r in enumerate(L):
        if hi[k] == lo[k]:
            missing.append(r['filename']); continue
        c = {name: v[lo[k]:hi[k]] for name, v in W.items()}
        ra0, de0 = tile_centre(r['filename'])
        c['file'] = np.full(len(c['ra']), k); c['good'] = np.full(len(c['ra']), r['quality_level'] == 'GOOD')
        c['r_tile'] = np.degrees(np.arccos(np.clip(q.unit(c['ra'], c['dec']) @ q.unit([ra0], [de0])[0], -1, 1)))
        parts.append(c)
    C = {k: np.concatenate([p[k] for p in parts]) for k in parts[0]}
    C['l'], C['b'] = q.galactic(C['ra'], C['dec'])
    ok = (C['det'] > 0) & (C['snr'] >= CFG['snr_min']) & (C['pfrac'] >= CFG['pfrac_min']) & (C['pfrac'] <= pmax) & np.isfinite(C['rm_err']) & (C['rm_err'] > 0)
    if read_rm:
        ok &= np.isfinite(C['rm']) & (np.abs(C['rm']) < CFG['rm_abs_max'])
    C = {k: v[ok] for k, v in C.items()}
    o = np.argsort(C['r_tile']); u = q.unit(C['ra'][o], C['dec'][o]); keep = np.ones(len(o), bool)
    tree = cKDTree(u); fo = C['file'][o]
    for i, js in enumerate(tree.query_ball_point(u, q.chord(CFG['dedupe_arcsec'] / 3600))):
        if keep[i]:
            for j in js:
                if j > i and fo[j] != fo[i]:
                    keep[j] = False
    C = {k: v[o][keep] for k, v in C.items()}
    return C, dict(listed=len(L), on_disk=len(L) - len(missing), missing=missing[:20], n_missing=len(missing))


def redshifts(C):
    """Union order: Milliquas type Q, then DESI DR1 QSO, then Quaia; each quasar to its nearest component within 10 arcsec, each
    component to its nearest quasar; a component keeps the first catalogue that matches it."""
    mq = q.load_milliquas(); isQ = mq['cls'] == 'Q'
    cats = [{k: v[isQ] for k, v in mq.items()}, q.load_desi(), q.load_quaia()[0]]
    n = len(C['ra']); z = np.full(n, np.nan); cat = np.full(n, -1); sep = np.full(n, np.inf)
    tree = cKDTree(q.unit(C['ra'], C['dec'])); lim = q.chord(CFG['match_arcsec'] / 3600)
    for k, Q in enumerate(cats):
        ok = np.isfinite(Q['z']) & (Q['z'] > 0)
        dd, ii = tree.query(q.unit(Q['ra'][ok], Q['dec'][ok]), distance_upper_bound=lim)
        hit = np.isfinite(dd); zq = Q['z'][ok][hit]; ci = ii[hit]; dq = dd[hit]
        best = {}
        for j in np.argsort(dq):
            if ci[j] not in best:
                best[ci[j]] = j
        for c_i, j in best.items():
            if cat[c_i] < 0:
                z[c_i], cat[c_i], sep[c_i] = zq[j], k, dq[j]
    return z, cat


def foreground(C, radius_deg, same_file=True, want=None):
    """median RM of the other selected components within radius (same catalogue file if same_file), at least fg_min of them; computed
    only for the components in want (all by default)"""
    u = q.unit(C['ra'], C['dec']); tree = cKDTree(u); fg = np.full(len(u), np.nan); f, rm = C['file'], C['rm']
    ii = np.arange(len(u)) if want is None else np.nonzero(want)[0]
    for a in range(0, len(ii), 2000):
        for i, js in zip(ii[a:a + 2000], tree.query_ball_point(u[ii[a:a + 2000]], q.chord(radius_deg))):
            js = np.asarray(js); js = js[(js != i) & ((f[js] == f[i]) if same_file else True)]
            if len(js) >= CFG['fg_min']:
                fg[i] = np.median(rm[js])
    return fg


def build(C, z, cat, new, radius_deg=None, same_file=True):
    radius_deg = radius_deg or CFG['fg_deg']
    m = new & np.isfinite(z) & (np.abs(C['b']) >= CFG['bcut'])
    fg = foreground(C, radius_deg, same_file, m); m &= np.isfinite(fg)
    S = dict(z=z[m], d=(C['rm'] - fg)[m], e=C['rm_err'][m], dec=C['dec'][m], b=C['b'][m], cat=cat[m], I=C['I'][m], good=C['good'][m],
             idx=np.nonzero(m)[0])
    S['cells'] = cells_of(S['e'], S['dec'], S['b'], S['cat'])
    return S


def on_spice(C):
    s = np.load(SPICE_CACHE)
    d, i = cKDTree(q.unit(s['ra'], s['dec'])).query(q.unit(C['ra'], C['dec']))
    return d < q.chord(CFG['spice_arcsec'] / 3600), i, s


# ---------------------------------------------------------------- modes
def sample():
    C, info = load_components(read_rm=False)
    near, _, _ = on_spice(C); z, cat = redshifts(C)
    new = ~near; hz = np.isfinite(z)
    m = new & hz & (np.abs(C['b']) >= CFG['bcut'])
    out = dict(files=info, components_selected=int(len(C['ra'])), new=int(new.sum()), new_with_z=int((new & hz).sum()),
               new_with_z_b20=int(m.sum()), by_catalogue={CATS[k]: int((m & (cat == k)).sum()) for k in range(3)},
               on_spice_with_z=int((near & hz).sum()),
               z_quantiles=[float(x) for x in np.quantile(z[m], [0.1, 0.25, 0.5, 0.75, 0.9])] if m.any() else None,
               err_quantiles=[float(x) for x in np.quantile(C['rm_err'][m], [0.1, 0.5, 0.9])] if m.any() else None,
               note='no rotation measure read; the foreground count is not known until run')
    json.dump(out, open(os.path.join(HERE, 'sample.json'), 'w'), indent=1)
    print(json.dumps(out, indent=1))


def run():
    t0 = time.time(); rng = np.random.default_rng(CFG['seed'])
    C, info = load_components(read_rm=True)
    near, si, s = on_spice(C); z, cat = redshifts(C); new = ~near
    S = build(C, z, cat, new)
    res = dict(config=CFG, columns=COLS, files=info, primary=growth_test(S['z'], S['d'], S['e'], S['cells'], rng))
    res['flux_split'] = flux_split(S['z'], S['d'], S['e'], S['I'], rng)
    if not res['primary']['decision'].startswith('replicated'):
        res['flux_split']['reading'] = 'not decided (the primary test did not replicate); reported only'
    rep = {}
    g = S['good']
    rep['good_quality_only'] = growth_test(S['z'][g], S['d'][g], S['e'][g], cells_of(S['e'][g], S['dec'][g], S['b'][g], S['cat'][g]), rng, 300)
    for k in range(3):
        m = S['cat'] == k
        rep['only_' + CATS[k]] = growth_test(S['z'][m], S['d'][m], S['e'][m], cells_of(S['e'][m], S['dec'][m], S['b'][m], S['cat'][m]), rng, 300)
    S3 = build(C, z, cat, new, radius_deg=3.0, same_file=False)
    rep['foreground_3deg_all_files'] = growth_test(S3['z'], S3['d'], S3['e'], S3['cells'], rng, 300)
    m = np.abs(S['b']) >= 30
    rep['abs_b_ge_30'] = growth_test(S['z'][m], S['d'][m], S['e'][m], cells_of(S['e'][m], S['dec'][m], S['b'][m], S['cat'][m]), rng, 300)
    # catalogue check (Entry 202): components on SPICE-RACS sources with a redshift; D = RM_POSSUM - RM_SPICE cancels the sky
    mm = near & np.isfinite(z) & (np.abs(C['b']) >= CFG['bcut'])
    D = C['rm'][mm] - s['rm'][si[mm]]; eD = np.hypot(C['rm_err'][mm], s['rm_err'][si[mm]])
    k_err = float(1.4826 * np.median(np.abs(D - np.median(D)) / eD))
    rep['catalogue_check'] = dict(n=int(mm.sum()), median_D=float(np.median(D)), error_scale=k_err,
                                  growth_of_D=growth_test(z[mm], D, eD, cells_of(eD, C['dec'][mm], C['b'][mm], cat[mm]), rng, 300) if mm.sum() >= 50 else None)
    rep['errors_scaled_by_check'] = growth_test(S['z'], S['d'], S['e'] * max(k_err, 1.0), S['cells'], rng, 300)
    res['reported'] = rep; res['seconds'] = round(time.time() - t0)
    json.dump(res, open(os.path.join(HERE, 'results.json'), 'w'), indent=1, default=float)
    print(json.dumps(dict(primary=res['primary'], flux_split=res['flux_split']), indent=1))


def limits():
    """amendment 1, reported beside the run: the primary test with no upper limit on the fractional polarisation (the rule as first
    frozen) and with 0.7, the most synchrotron emission can reach"""
    out = {}
    for name, pmax in (('as_first_frozen_no_upper_limit', np.inf), ('upper_limit_0p7', 0.7)):
        rng = np.random.default_rng(CFG['seed']); C, _ = load_components(True, pmax); near, _, _ = on_spice(C); z, cat = redshifts(C)
        S = build(C, z, cat, ~near); out[name] = growth_test(S['z'], S['d'], S['e'], S['cells'], rng)
    json.dump(out, open(os.path.join(HERE, 'results_limits.json'), 'w'), indent=1)
    print(json.dumps(out, indent=1))


def synthetic():
    """(a) Power: skies drawn from the union's own residuals (z, d, e of 10,449 SPICE-RACS sight lines, Entry 174's union.npz), with the
    union's growth removed by permuting d across z, optionally errors inflated (POSSUM's sources are fainter), and a growth of G_inj added;
    the rule is applied with error-quintile cells (positions are not simulated).  (b) The chain: mock catalogues in the internal format,
    a plane-wave foreground per file plus noise plus growth, run through foreground, cells and test."""
    rng = np.random.default_rng(CFG['seed'] + 1)
    U = np.load(UNION); z0, d0, e0 = U['z'], U['d'], U['e']
    # the union's growth is removed by permuting d within RM-error quintiles across z: d stays tied to its own error, and the
    # relation of error to redshift is kept
    eq0 = np.searchsorted(np.quantile(e0, np.linspace(0, 1, 6)[1:-1]), e0, side='right')
    pools = [np.nonzero(eq0 == g)[0] for g in range(5)]
    def flat_d(i):
        """for each drawn row i, a residual drawn independently from a row of the same error quintile (no two draws share one)"""
        dd = np.empty(len(i))
        for g in range(5):
            m = eq0[i] == g; dd[m] = d0[rng.choice(pools[g], int(m.sum()))]
        return dd
    out = dict(power=[], chain=[], note='each sight line takes z and e from one union row and d from an independent row of the same RM-error '
                                         'quintile, so the union growth is removed and d keeps an error like its own')
    for N in (1000, 2000, 5000, 10000, 20000):
        for f_e in (1.0, 1.5):
            for G_inj in (0.0, 0.5 * CFG['G'], CFG['G']):
                rep = exc = 0; ts = []
                nsky = 40 if N <= 5000 else 24
                for _ in range(nsky):
                    i = rng.integers(0, len(z0), N); z = z0[i]; e = e0[i] * f_e
                    d = flat_d(i) + rng.normal(0, np.sqrt(f_e ** 2 - 1) * e0[i])
                    x = np.log10(1 + z); var = np.clip(G_inj * (x - x.min()), 0, None)
                    d = d + rng.normal(0, np.sqrt(var))
                    cells = np.searchsorted(np.quantile(e, np.linspace(0, 1, 6)[1:-1]), e, side='right')
                    r = growth_test(z, d, e, cells, rng, 100); ts.append(r['t'])
                    rep += r['decision'].startswith('replicated'); exc += r['decision'].startswith('a growth')
                out['power'].append(dict(N=N, err_factor=f_e, G_inj=G_inj, skies=nsky, replicated=rep / nsky, excluded=exc / nsky,
                                         t_median=float(np.median(ts)), t_sd=float(np.std(ts))))
                print(out['power'][-1], flush=True)
    for G_inj in (0.0, CFG['G']):
        for rep_i in range(5):
            nf, per = 60, 300
            C = dict(ra=[], dec=[], rm=[], rm_err=[], file=[], I=[], good=[])
            for f in range(nf):
                ra0, de0 = rng.uniform(0, 360), rng.uniform(-80, 0)
                r = np.sqrt(rng.uniform(0, 1, per)) * 3.0; th = rng.uniform(0, 2 * np.pi, per)
                ra = ra0 + r * np.cos(th) / np.cos(np.radians(de0)); de = de0 + r * np.sin(th)
                k = rng.normal(0, 1, 2); fgw = 20 * np.sin(k[0] * (ra - ra0) * np.cos(np.radians(de0)) / 3 + k[1] * (de - de0) / 3 + rng.uniform(0, 6.3))
                e = rng.lognormal(np.log(2.0), 0.5, per)
                C['ra'] += list(ra); C['dec'] += list(de); C['rm'] += list(fgw + rng.normal(0, np.hypot(e, 6.0)))
                C['rm_err'] += list(e); C['file'] += [f] * per; C['I'] += list(rng.lognormal(0, 1, per)); C['good'] += [True] * per
            C = {k: np.asarray(v) for k, v in C.items()}
            C['l'], C['b'] = q.galactic(C['ra'], C['dec'])
            n = len(C['ra']); zq = np.full(n, np.nan); hasq = rng.uniform(size=n) < 0.3
            zq[hasq] = rng.uniform(0.2, 3.0, hasq.sum()); x = np.log10(1 + np.nan_to_num(zq))
            C['rm'] = C['rm'] + np.where(hasq, rng.normal(0, np.sqrt(np.clip(G_inj * (x - np.log10(1.2)), 0, None))), 0)
            cat = np.where(hasq, rng.integers(0, 3, n), -1)
            S = build(C, zq, cat, np.ones(n, bool))
            r = growth_test(S['z'], S['d'], S['e'], S['cells'], rng, 200)
            out['chain'].append(dict(G_inj=G_inj, n=r['n'], t=r['t'], excess=r['excess'], null_sd=r['null_sd'], decision=r['decision']))
            print(out['chain'][-1], flush=True)
    json.dump(out, open(os.path.join(HERE, 'synthetic.json'), 'w'), indent=1)


if __name__ == '__main__':
    {'synthetic': synthetic, 'header': header, 'prepare': prepare, 'check_reader': check_reader, 'sample': sample, 'run': run, 'limits': limits}.get(sys.argv[1] if len(sys.argv) > 1 else '', lambda: print(__doc__))()
