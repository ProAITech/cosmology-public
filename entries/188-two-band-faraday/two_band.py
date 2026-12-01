"""Entry 188: do 144 MHz and 0.9 GHz see the same rotation, and does the rotation that 144 MHz misses grow with redshift?

The rule is frozen in the Workbench (section 188, "the rule, frozen first") before any LoTSS rotation measure is read.

Why.  At 0.9 GHz the scatter of quasar rotation measures grows with redshift (Entries 171-174: 18.9 +- 6.2 rad^2/m^4 of
added variance between z 0.7 and 2.4 on the union of 10,449 sight lines).  At 144 MHz Carretti et al. (2025) find a growth
about twelve times smaller in variance.  The usual reconciliation is that a source stays polarized at 144 MHz only if its
sight line adds little Faraday dispersion, so LOFAR never sees the screens that carry the growth.  For a component seen in
both surveys, D = RM(0.9 GHz) - RM(144 MHz) cancels the Milky Way and every screen that is smooth across the emission,
and keeps the rotation that 144 MHz misses: Faraday structure that depolarizes at 2 m but not at 33 cm, which the broad
0.9 GHz Faraday resolution (about 58 rad/m^2) averages into its RM.  Its noise is about 1.5 rad/m^2, five times below the
scatter that limits a single-band test.  If the 0.9 GHz growth lives in such structure, D's scatter grows with redshift.

Data (raw files are git-ignored under data/):
  data/lotss-dr2-rm/rmcat.tsv   LoTSS DR2 RM grid (O'Sullivan et al. 2023, MNRAS 519, 5723), VizieR J/MNRAS/519/5723/rmcat,
      fetched from https://vizier.cfa.harvard.edu/viz-bin/asu-tsv with -out.max=unlimited and the 18 columns in LOTSS_COLS,
      541,193 bytes when sized on 30 November 2026 (sha256 recorded in results.json and the README at download).
  data/spice-racs-dr2/spice-racs.dr2.fits.gz   SPICE-RACS DR2 (Thomson et al. 2026), as in Entries 171 and 176; read through
      Entry 176's component cache entries/176-cluster-faraday-profile/work/components.npz (coherence2.py extract), which keeps
      the rows passing Entry 171's four flags with finite rm and rm_err > 0.

Rule, in brief (section 188 has the full text):
  Components  SPICE-RACS: one per cat_id, repeat rows merged by inverse-variance weights (as coherence2.py).  LoTSS: each row.
  Match       each LoTSS component to the nearest SPICE-RACS component within 15 arcsec; one-to-one (a SPICE component
              claimed twice keeps the nearer LoTSS component); Galactic |b| >= 20 deg (LoTSS GLAT).
  D           RM_spice - RM_lotss; e_D^2 = rm_err_spice^2 + e_RM_lotss^2.
  Sample Z    matched components with zbest > 0.
  Statistic   Entry 171's: 8 equal-count bins in z; sigma = 1.4826 MAD of D, 500 bootstraps; weighted least-squares slope b
              of sigma against the bin's mean log10(1+z).  Calibration: 1,000 shuffles of z within cells (|b| 20-35-50-65-90
              x tercile of e_D); t = (b - mean)/sd.
  Share       from the same bins and shuffles: V = sigma^2 - mean e_D^2, slope s_V against mean log10(1+z), excess
              s_V - null mean.  Share = excess / 62.8, where 62.8 rad^2/m^4 per unit log10(1+z) is the union's growth
              (18.9 between z 0.7 and 2.4) carried to these redshifts; its 95% upper limit adds 1.645 null sd.
  Reported    level of D; no blazars; z >= 0.7 only; per LoTSS source; single-band 0.9 GHz and 144 MHz statistics with one
              SPICE-RACS foreground; D's scatter by angular size; chance matches with LoTSS moved 5 arcmin north.
  Decision    Z below 200: not tested.  t >= +3 and every decisive check t >= 1.5 (spectroscopic z only; the more compact
              and the more extended half by LoTSS-DR2 major axis; each Galactic hemisphere; a check with fewer than 80
              components fails): the rotation 144 MHz misses grows with redshift.  t <= -3: falls.  |t| < 2 and share's
              95% limit below 0.5: not here (that rotation carries less than half of the growth).  Otherwise unresolved.

Run from the repository root:
  .venv/bin/python -I entries/188-two-band-faraday/two_band.py synthetic   # synthetic matched samples; reads no LoTSS data
  .venv/bin/python -I entries/188-two-band-faraday/two_band.py run         # the test; writes results.json
"""
import hashlib, json, os, sys, time
import numpy as np
from scipy.spatial import cKDTree

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.abspath(os.path.join(HERE, '..', '..'))
sys.path.insert(0, os.path.join(ROOT, 'entries', '176-cluster-faraday-profile'))
import cluster_rm as c176                                   # noqa: E402  (Entry 176's SPICE-RACS reader, foreground and sample)

LOTSS = os.path.join(ROOT, 'data', 'lotss-dr2-rm', 'rmcat.tsv')
COMP = os.path.join(ROOT, 'entries', '176-cluster-faraday-profile', 'work', 'components.npz')
LOTSS_COLS = ['ID', 'RAJ2000', 'DEJ2000', 'RM', 'e_RM', 'errRM', 'GLON', 'GLAT', 'zbest', 'f_zbest', 'LDR2', 'MajDR2', 'LGZ',
              'SpeakTot', 'PIlin', 'FracP', 'Leak', 'Blazar']
CFG = dict(match_arcsec=15.0, bcut=20.0, nbins=8, nboot=500, nshuf=1000, nshuf_check=300, seed=20261188,
           bands=[20, 35, 50, 65, 90], pred_V_slope=62.8, pred_V_slope_err=20.6, share_cut=0.5, min_n=200, min_check=80,
           t_check=1.5, fg_radius=3.0, min_neigh=10, chance_shift_arcmin=5.0)
D2R = np.pi / 180
log = lambda s: print(s, flush=True)


def unit(ra, dec):
    a, d = np.asarray(ra, float) * D2R, np.asarray(dec, float) * D2R
    return np.c_[np.cos(d) * np.cos(a), np.cos(d) * np.sin(a), np.sin(d)]


def chord(arcsec):
    return 2 * np.sin(0.5 * arcsec / 3600 * D2R)


# ---------------------------------------------------------------- data
def load_lotss():
    """VizieR asu-tsv: '#' comment lines, then names, units and dashes lines, then tab-separated rows."""
    raw = open(LOTSS, 'rb').read()
    lines = [l for l in raw.decode('utf-8').split('\n') if l and not l.startswith('#')]
    names = lines[0].split('\t')
    units = lines[1].split('\t')
    rows = [l.split('\t') for l in lines[3:] if l.strip()]
    col = {n: [r[i].strip() if i < len(r) else '' for r in rows] for i, n in enumerate(names)}
    f = lambda n: np.array([float(v) if v not in ('', 'nan', 'NaN') else np.nan for v in col[n]])
    L = dict(id=np.array(col['ID']), ra=f('RAJ2000'), dec=f('DEJ2000'), rm=f('RM'), e=f('e_RM'), l=f('GLON'), b=f('GLAT'),
             z=f('zbest'), zspec=f('f_zbest') == 1, name=np.array(col['LDR2']), maj=f('MajDR2'), blazar=np.array([v != '' for v in col['Blazar']]))
    info = dict(rows=len(rows), bytes=len(raw), sha256=hashlib.sha256(raw).hexdigest(), columns=names,
                units=dict(zip(names, units)))
    return L, info


def load_components():
    """Entry 176 / coherence2.py: one component per cat_id, repeat measurements merged with inverse-variance weights."""
    z = np.load(COMP)
    cid = z['cat_id']
    uc, cinv = np.unique(cid, return_inverse=True)
    w = 1 / z['rm_err'] ** 2
    sw = np.bincount(cinv, weights=w)
    first = np.zeros(len(uc), int); first[cinv[::-1]] = np.arange(len(cid))[::-1]
    C = dict(rm=np.bincount(cinv, weights=w * z['rm']) / sw, e=1 / np.sqrt(sw), ra=z['ra'][first], dec=z['dec'][first],
             source_id=z['source_id'][first], cat_id=uc, nrow=np.bincount(cinv))
    return C


def match(L, C, shift_arcmin=0.0, tree=None):
    """Nearest SPICE-RACS component within match_arcsec of each LoTSS component; one-to-one by distance."""
    tree = tree if tree is not None else cKDTree(unit(C['ra'], C['dec']))
    dec = L['dec'] + shift_arcmin / 60.0
    d, j = tree.query(unit(L['ra'], dec), k=1, distance_upper_bound=chord(CFG['match_arcsec']))
    ok = np.isfinite(d)
    li = np.nonzero(ok)[0]; cj = j[ok]; dd = d[ok]
    order = np.argsort(dd, kind='stable')
    seen, keep = set(), []
    for k in order:
        if cj[k] in seen:
            continue
        seen.add(cj[k]); keep.append(k)
    keep = np.sort(np.array(keep, int))
    sep = 2 * np.arcsin(dd[keep] / 2) / D2R * 3600
    return li[keep], cj[keep], sep, tree


def build(L, C, li, cj):
    S = dict(D=C['rm'][cj] - L['rm'][li], e=np.sqrt(C['e'][cj] ** 2 + L['e'][li] ** 2), z=L['z'][li], b=L['b'][li], l=L['l'][li],
             zspec=L['zspec'][li], maj=L['maj'][li], blazar=L['blazar'][li], name=L['name'][li], rm_l=L['rm'][li],
             rm_s=C['rm'][cj], e_l=L['e'][li], e_s=C['e'][cj], ra=L['ra'][li], dec=L['dec'][li], sid=C['source_id'][cj])
    return S


def sub(S, keep):
    return {k: v[keep] for k, v in S.items()}


# ---------------------------------------------------------------- statistic (Entry 171's, with the variance slope beside it)
def jsround(x):
    return int(np.floor(x + 0.5))


def sig_mad(X):
    m = np.median(X, axis=-1, keepdims=True)
    return 1.4826 * np.median(np.abs(X - m), axis=-1)


def wls(x, y, e):
    x, y, w = np.asarray(x), np.asarray(y), 1 / np.asarray(e) ** 2
    S, Sx, Sy, Sxx, Sxy = w.sum(), (w * x).sum(), (w * y).sum(), (w * x * x).sum(), (w * x * y).sum()
    D = S * Sxx - Sx * Sx
    b = (S * Sxy - Sx * Sy) / D
    a = (Sy - b * Sx) / S
    return dict(a=a, b=b, eb=np.sqrt(S / D), chi2=float((((y - a - b * x) / np.asarray(e)) ** 2).sum()))


def bins_fit(z, d, e2, rng):
    n, K = len(z), CFG['nbins']
    idx = np.argsort(z, kind='stable')
    x, sg, er, V, eV, cn = [], [], [], [], [], []
    for k in range(K):
        lo, hi = jsround(k * n / K), jsround((k + 1) * n / K)
        q = idx[lo:hi]; m = len(q)
        dv = d[q]; noise = float(e2[q].mean())
        s0 = float(sig_mad(dv))
        bs = sig_mad(dv[rng.integers(0, m, size=(CFG['nboot'], m))])
        x.append(float(np.log10(1 + z[q]).mean())); sg.append(s0); er.append(float(bs.std(ddof=1))); cn.append(m)
        V.append(s0 ** 2 - noise); eV.append(float((bs ** 2).std(ddof=1)))
    f = wls(x, sg, er)
    g = wls(x, V, eV)
    return dict(b=float(f['b']), a=float(f['a']), eb=float(f['eb']), chi2=f['chi2'], sV=float(g['b']), aV=float(g['a']),
                esV=float(g['eb']), x=x, sigma=sg, err=er, V=V, eV=eV, n=cn)


def cells_for(S):
    n = len(S['z'])
    es = np.sort(S['e'])
    t1, t2 = es[int(np.floor(n / 3))], es[int(np.floor(2 * n / 3))]
    ab = np.abs(S['b'])
    band = np.zeros(n, int)
    for j in range(3):
        band += ab >= CFG['bands'][j + 1]
    ter = np.where(S['e'] < t1, 0, np.where(S['e'] < t2, 1, 2))
    return band * 3 + ter


def analyse(S, nshuf, label, seed=None, log=log, d_key='D'):
    seed = CFG['seed'] if seed is None else seed
    t0 = time.time()
    z, d, e2 = S['z'], S[d_key], S['e'] ** 2
    real = bins_fit(z, d, e2, np.random.default_rng(seed))
    cell = cells_for(S)
    groups = [np.nonzero(cell == c)[0] for c in np.unique(cell)]
    R = np.random.default_rng(seed + 7)
    nb, nv = np.empty(nshuf), np.empty(nshuf)
    for s in range(nshuf):
        z2 = z.copy()
        for g in groups:
            z2[g] = z[g][R.permutation(len(g))]
        f = bins_fit(z2, d, e2, np.random.default_rng(seed + 1000 + s))
        nb[s], nv[s] = f['b'], f['sV']
    mu, sd = float(nb.mean()), float(nb.std(ddof=1))
    muV, sdV = float(nv.mean()), float(nv.std(ddof=1))
    exV = real['sV'] - muV
    out = dict(label=label, n=int(len(z)), cells=len(groups), b=real['b'], eb_fit=real['eb'], chi2=real['chi2'],
               bins=dict(x=real['x'], sigma=real['sigma'], err=real['err'], V=real['V'], eV=real['eV'], n=real['n']),
               null=dict(mean=mu, sd=sd, n=nshuf), t=float((real['b'] - mu) / sd),
               sV=real['sV'], nullV=dict(mean=muV, sd=sdV), excess_sV=float(exV), excess_sV_err=sdV,
               share=float(exV / CFG['pred_V_slope']), share_err=float(sdV / CFG['pred_V_slope']),
               share95=float((exV + 1.645 * sdV) / CFG['pred_V_slope']),
               z_median=float(np.median(z)), z_range=[float(z.min()), float(z.max())], e_median=float(np.median(S['e'])))
    log('%s: n %d, b %+.3f, null %+.3f +- %.3f, t %+.2f; V slope excess %+.1f +- %.1f, share %+.2f (95%% < %.2f); %.0f s' % (
        label, out['n'], out['b'], mu, sd, out['t'], exV, sdV, out['share'], out['share95'], time.time() - t0))
    return out


def decide(A, checks):
    if A is None:
        return 'not tested (sample Z below %d)' % CFG['min_n']
    t = A['t']
    if t >= 3:
        failed = [k for k, v in checks.items() if v is None or v['t'] < CFG['t_check']]
        if not failed:
            return 'grows: the rotation 144 MHz misses grows with redshift (t >= +3, every decisive check t >= 1.5)'
        return 'unresolved: t >= +3 but decisive checks fail (%s)' % ', '.join(failed)
    if t <= -3:
        return 'falls with redshift (t <= -3)'
    if abs(t) < 2 and A['share95'] < CFG['share_cut']:
        return 'not here: the rotation 144 MHz misses carries less than half of the 0.9 GHz growth (|t| < 2, share 95%% limit %.2f)' % A['share95']
    return 'unresolved'


# ---------------------------------------------------------------- the decisive checks and the reported-only numbers
def checks_for(Z, nshuf, log=log):
    out = {}
    med = float(np.nanmedian(Z['maj']))
    sets = dict(spec_z=Z['zspec'], compact_half=Z['maj'] <= med, extended_half=Z['maj'] > med, north=Z['b'] > 0, south=Z['b'] < 0)
    for k, m in sets.items():
        m = m & np.isfinite(Z['z'])
        if m.sum() < CFG['min_check']:
            log('check %s: %d components, below %d' % (k, m.sum(), CFG['min_check'])); out[k] = None; continue
        out[k] = analyse(sub(Z, m), nshuf, 'check ' + k, seed=CFG['seed'] + 11 * (len(out) + 1), log=log)
    return out, med


def level(S):
    d, e2 = S['D'], S['e'] ** 2
    s = float(sig_mad(d))
    return dict(n=int(len(d)), median_D=float(np.median(d)), sigma_D=s, mean_e2=float(e2.mean()), V_D=float(s ** 2 - e2.mean()),
                frac_beyond_5e=float((np.abs(d - np.median(d)) > 5 * S['e']).mean()), median_e=float(np.median(S['e'])))


# ---------------------------------------------------------------- synthetic matched samples (no LoTSS value is read)
def synthetic():
    """Real SPICE-RACS component errors from the LoTSS declination band (+15 to +49 deg, structure only, no RM used);
    LoTSS errors 0.05-0.3 rad/m^2; redshifts log-normal with median 0.6 (O'Sullivan et al. 2023 give 0.6 for the grid);
    intrinsic D from a Student t with 4 degrees of freedom; growth added as a Gaussian term whose variance rises by
    g * log10(1+z).  g = 0, half and all of 62.8."""
    C = load_components()
    band = (C['dec'] > 15) & (C['dec'] < 49)
    eS_pool = C['e'][band]
    res = []
    for N in (300, 600):
        for V0 in (8.0, 30.0):
            for g in (0.0, 31.4, 62.8):
                for rep in range(3):
                    rng = np.random.default_rng(1000 * N + 10 * int(V0) + int(g) + 100000 * rep)
                    z = np.clip(np.exp(np.log(0.6) + 0.7 * rng.standard_normal(N)), 0.01, 3.5)
                    eS = rng.choice(eS_pool, N); eL = rng.uniform(0.05, 0.3, N)
                    scale = np.sqrt(V0 / 2.0)                     # Student t(4) has variance 2 scale^2
                    D = scale * rng.standard_t(4, N) + np.sqrt(g * np.log10(1 + z)) * rng.standard_normal(N)
                    D = D + eS * rng.standard_normal(N) + eL * rng.standard_normal(N) + 0.3
                    sb = np.where(rng.random(N) < 0.6, 1, -1)
                    b = sb * np.degrees(np.arcsin(rng.uniform(np.sin(20 * D2R), 1, N)))
                    S = dict(D=D, e=np.sqrt(eS ** 2 + eL ** 2), z=z, b=b)
                    A = analyse(S, 300, 'N %d V0 %.0f g %.1f rep %d' % (N, V0, g, rep), seed=CFG['seed'] + rep)
                    res.append(dict(N=N, V0=V0, g=g, rep=rep, t=A['t'], share=A['share'], share_err=A['share_err'],
                                    share95=A['share95'], b=A['b'], null_sd=A['null']['sd'], median_e=A['e_median']))
    summary = {}
    for N in (300, 600):
        for V0 in (8.0, 30.0):
            for g in (0.0, 31.4, 62.8):
                r = [x for x in res if x['N'] == N and x['V0'] == V0 and x['g'] == g]
                summary['N%d_V0%d_g%.1f' % (N, V0, g)] = dict(t=[round(x['t'], 2) for x in r], share=[round(x['share'], 2) for x in r],
                                                               share_err=round(float(np.mean([x['share_err'] for x in r])), 3),
                                                               share95=[round(x['share95'], 2) for x in r])
    out = dict(cfg=CFG, note='synthetic matched samples; real SPICE-RACS component errors from Dec +15 to +49 deg; no LoTSS value read',
               e_spice_median=float(np.median(eS_pool)), runs=res, summary=summary)
    json.dump(out, open(os.path.join(HERE, 'synthetic.json'), 'w'), indent=1)
    for k, v in summary.items():
        log('%s: t %s, share %s +- %.2f, 95%% < %s' % (k, v['t'], v['share'], v['share_err'], v['share95']))


# ---------------------------------------------------------------- the test
def fg_single_band(Z, which):
    """Reported only: Entry 171's statistic on the single-band RMs of sample Z, foreground = median RM of the other SPICE-RACS
    sources (Entry 176's source sample) within 3 deg, the matched source itself excluded."""
    rows, src, _ = c176.load_spice()
    tree = cKDTree(unit(src['ra'], src['dec']))
    us = np.unique(np.load(os.path.join(ROOT, 'entries', '171-spice-faraday-redshift', 'work', 'spice_rm.npz'))['source_id'])
    own = np.searchsorted(us, Z['sid'])
    v = unit(Z['ra'], Z['dec'])
    fg = np.full(len(v), np.nan); nn = np.zeros(len(v), int)
    for i in range(len(v)):
        js = tree.query_ball_point(v[i], c176.chord(CFG['fg_radius']))
        js = [j for j in js if j != own[i]]
        nn[i] = len(js)
        if len(js) >= CFG['min_neigh']:
            fg[i] = np.median(src['rm'][js])
    rm = Z['rm_s'] if which == 'spice' else Z['rm_l']
    e = Z['e_s'] if which == 'spice' else Z['e_l']
    keep = np.isfinite(fg)
    S = dict(d=(rm - fg)[keep], e=e[keep], z=Z['z'][keep], b=Z['b'][keep])
    return S


def run():
    t0 = time.time()
    L, info = load_lotss()
    log('LoTSS: %d rows, %d bytes, sha256 %s' % (info['rows'], info['bytes'], info['sha256']))
    C = load_components()
    log('SPICE-RACS components: %d' % len(C['rm']))
    li, cj, sep, tree = match(L, C)
    S = build(L, C, li, cj)
    hi = np.abs(S['b']) >= CFG['bcut']
    M = sub(S, hi)
    Z = sub(M, np.isfinite(M['z']) & (M['z'] > 0))
    log('matched %d (%d at |b| >= %.0f), sample Z %d' % (len(li), hi.sum(), CFG['bcut'], len(Z['z'])))
    R = dict(cfg=CFG, lotss=info, counts=dict(lotss=info['rows'], spice_components=int(len(C['rm'])), matched=int(len(li)),
             matched_hi_b=int(hi.sum()), Z=int(len(Z['z'])), Z_spec=int(Z['zspec'].sum()), sep_median_arcsec=float(np.median(sep))))
    li5, _, _, _ = match(L, C, shift_arcmin=CFG['chance_shift_arcmin'], tree=tree)
    R['counts']['chance_matches_5arcmin_north'] = int(len(li5))
    if len(Z['z']) < CFG['min_n']:
        A, checks, med = None, {}, None
    else:
        A = analyse(Z, CFG['nshuf'], 'decision: D against redshift')
        checks, med = checks_for(Z, CFG['nshuf_check'])
    R['decision_stat'] = A
    R['checks'] = checks
    R['maj_median'] = med
    R['decision'] = decide(A, checks)
    log('DECISION: ' + R['decision'])
    # reported only
    rep = dict(level_all_matched=level(M), level_Z=level(Z))
    if A is not None:
        nb = ~Z['blazar']
        rep['no_blazars'] = analyse(sub(Z, nb), CFG['nshuf_check'], 'reported: no blazars', seed=CFG['seed'] + 101)
        hz = Z['z'] >= 0.7                                  # where the 0.9 GHz growth was measured
        rep['z_at_least_0.7'] = (analyse(sub(Z, hz), CFG['nshuf_check'], 'reported: z >= 0.7', seed=CFG['seed'] + 109)
                                 if hz.sum() >= CFG['min_check'] else dict(n=int(hz.sum()), note='below %d' % CFG['min_check']))
        # per LoTSS source: components of one LDR2 source merged with inverse-variance weights
        un, inv = np.unique(Z['name'], return_inverse=True)
        w = 1 / Z['e'] ** 2; sw = np.bincount(inv, weights=w)
        first = np.zeros(len(un), int); first[inv[::-1]] = np.arange(len(inv))[::-1]
        Zs = dict(D=np.bincount(inv, weights=w * Z['D']) / sw, e=1 / np.sqrt(sw), z=Z['z'][first], b=Z['b'][first])
        rep['per_source'] = analyse(Zs, CFG['nshuf_check'], 'reported: per LoTSS source', seed=CFG['seed'] + 103)
        for which in ('spice', 'lotss'):
            Sb = fg_single_band(Z, which)
            rep['single_band_' + which] = analyse(dict(D=Sb['d'], e=Sb['e'], z=Sb['z'], b=Sb['b']), CFG['nshuf_check'],
                                                  'reported: single band %s, foreground-subtracted' % which, seed=CFG['seed'] + 107)
        ok = np.isfinite(Z['maj']) & (Z['maj'] > 0)
        lm = np.log10(Z['maj'][ok]); d = Z['D'][ok]
        idx = np.argsort(lm); K = 6; xs, Vs = [], []
        for k in range(K):
            q = idx[jsround(k * len(idx) / K):jsround((k + 1) * len(idx) / K)]
            xs.append(float(lm[q].mean())); Vs.append(float(sig_mad(d[q]) ** 2 - (Z['e'][ok][q] ** 2).mean()))
        rep['V_D_by_angular_size'] = dict(log10_maj=xs, V=Vs)
        rep['z_vs_size_corr'] = float(np.corrcoef(np.log10(1 + Z['z'][ok]), lm)[0, 1])
    R['reported_only'] = rep
    R['seconds'] = round(time.time() - t0)
    json.dump(R, open(os.path.join(HERE, 'results.json'), 'w'), indent=1)
    log('wrote results.json, %.0f s' % (time.time() - t0))


if __name__ == '__main__':
    {'synthetic': synthetic, 'run': run}[sys.argv[1]]()
