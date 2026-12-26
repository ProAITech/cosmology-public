# -*- coding: utf-8 -*-
"""Workbench Entry 244: does the Faraday growth with redshift appear behind radio galaxies, on sight lines the quasar union never used?

The union of Entries 171-174 (10,449 SPICE-RACS DR2 sight lines behind quasars, 0.9 GHz) shows the rotation-measure scatter growing
with redshift: Entry 188's variance slope in Entry 196's configuration, G = 62.8 +/- 20.6 rad^2/m^4 per unit log10(1+z).  Its cause
is open: gas along the path (intergalactic, intervening haloes) or something that comes with being a quasar at high redshift.  The
LoTSS DR2 value-added catalogue (Hardcastle et al. 2023, v1.2 with DESI DR1 redshifts) gives optical hosts and redshifts
(spectroscopic, or Duncan's photometric) for 2.4 million LOFAR sources at Dec +16 to +70.  SPICE-RACS sources matched to them,
and to no quasar of the union's three catalogues, are new sight lines behind mostly radio galaxies at z = 0.05-1.2.  If the growth
is made along the path, it must appear behind them too.

Data (git-ignored):
  data/lotss-dr2-vac/combined-release-v1.2-LM_opt_mass.fits  https://lofar-surveys.org/public/DR2/catalogues/
      combined-release-v1.2-LM_opt_mass.fits, 3,934,056,960 bytes, sha256 70573335a486832f47c4f6fbd48975df8cd36341e65057335752ebaf28bfcad7
      (downloaded 8 December 2026); columns RA, DEC (radio), z_best, z_source, zphot, zphot_err, flag_qual, zspec_sdss, z_desi, LAS.
  SPICE-RACS DR2 through Entry 171's cache and Entry 176's loader; Milliquas v8, DESI DR1 QSO and Quaia through Entry 174's loaders;
  Entry 180's 10,151 clusters through its background.py (sources and checksums in those entries' READMEs).
Modes (run from the repository root with .venv/bin/python -I):
  sample      the sight lines (positions, errors, redshifts; no rotation measure set beside a redshift); writes sample.json
  power       the rule on skies built from the union's own residuals at this sample's redshifts and errors; writes power.json
  run         the frozen test (Workbench section 244); writes results.json
"""
import json, os, sys
import numpy as np
from astropy.io import fits
from scipy.spatial import cKDTree
HERE = os.path.dirname(os.path.abspath(__file__)); ROOT = os.path.abspath(os.path.join(HERE, '..', '..'))
for _p in ('180-cluster-faraday-background', '176-cluster-faraday-profile', '174-quaia-replication', '196-depolarization-growth'):
    sys.path.insert(0, os.path.join(ROOT, 'entries', _p))
import cluster_rm as C     # noqa: E402  (Entry 176: load_spice, unit, chord, galactic, scaled_distance, gal_unit)
import background as BG    # noqa: E402  (Entry 180: all_clusters)
import quaia_growth as Q   # noqa: E402  (Entry 174: load_milliquas, load_desi, load_quaia, beta_of)
import depol_growth as DG  # noqa: E402  (Entry 196: vslope)

VAC = os.path.join(ROOT, 'data', 'lotss-dr2-vac', 'combined-release-v1.2-LM_opt_mass.fits')
UNION = os.path.join(ROOT, 'entries', '174-quaia-replication', 'work', 'union.npz')
CFG = dict(match_arcsec=10.0, quasar_arcsec=10.0, bcut=20.0, fg_radius=3.0, min_neigh=10, cluster_excl=2.0, zmin=0.02,
           phot_err_max=0.10, nbins=8, nshuf=1000, seed=20261244, G=62.8, G_err=20.6, min_n=1000, err_q=5, dec_split=30.0,
           b_edges=[35.0, 50.0], t_rep=2.0, z_excl=1.645)
SPEC = ('SDSS', 'DESI', 'HETDEX')


def read_vac():
    d = fits.open(VAC, memmap=True)[1].data
    cols = ['RA', 'DEC', 'z_best', 'z_source', 'zphot', 'zphot_err', 'flag_qual', 'LAS', 'Total_flux']
    out = {c: np.asarray(d[c]) for c in cols}
    out['z_source'] = np.char.strip(out['z_source'].astype(str))
    return out


def quasar_marks(rows, src):
    """True for SPICE sources with a union-catalogue quasar (Milliquas classes of Entry 171, DESI DR1 QSO, Quaia) within 10" of any
    of their components: those sight lines belong to the union or could have"""
    tree = cKDTree(C.unit(rows['row_ra'], rows['row_dec'])); mark = np.zeros(len(src['ra']), bool)
    mq = Q.load_milliquas(); de = Q.load_desi(); qa, _ = Q.load_quaia()
    for q in (mq, de, qa):
        dd, j = tree.query(C.unit(q['ra'], q['dec']), k=1, distance_upper_bound=C.chord(CFG['quasar_arcsec'] / 3600))
        mark[rows['row_src'][j[np.isfinite(dd)]]] = True
    return mark


def build_sample():
    """Each SPICE source to the nearest LoTSS DR2 source (radio position) within 10" of any of its components, with a usable
    redshift; then |b| >= 20 deg, a 3-deg foreground of >= 10 other sources, and >= 2 theta500 from Entry 180's clusters."""
    rows, src, info = C.load_spice()
    V = read_vac()
    zs = V['z_source']; spec = np.isin(zs, SPEC); phot = zs == 'Phot'
    good_phot = phot & (V['flag_qual'] == 1) & (V['zphot_err'] / (1 + V['zphot']) <= CFG['phot_err_max'])
    usable = np.isfinite(V['z_best']) & (V['z_best'] >= CFG['zmin']) & (spec | good_phot)
    vi = np.nonzero(usable)[0]
    vt = cKDTree(C.unit(V['RA'][vi], V['DEC'][vi]))
    dd, j = vt.query(C.unit(rows['row_ra'], rows['row_dec']), k=1, distance_upper_bound=C.chord(CFG['match_arcsec'] / 3600))
    hit = np.isfinite(dd)
    s_of = rows['row_src'][hit]; v_of = vi[j[hit]]; sep = dd[hit]
    order = np.lexsort((sep, s_of)); s_of, v_of, sep = s_of[order], v_of[order], sep[order]
    first = np.r_[True, s_of[1:] != s_of[:-1]]
    s_of, v_of = s_of[first], v_of[first]
    counts = dict(spice_sources=int(len(src['ra'])), lotss_usable=int(len(vi)), matched=int(len(s_of)))
    qm = quasar_marks(rows, src)
    keep = ~qm[s_of]; counts['dropped_union_catalogue_quasar'] = int((~keep).sum()); s_of, v_of = s_of[keep], v_of[keep]
    lat = np.abs(src['b'][s_of]) >= CFG['bcut']; counts['dropped_latitude'] = int((~lat).sum()); s_of, v_of = s_of[lat], v_of[lat]
    tree = cKDTree(C.unit(src['ra'], src['dec']))
    nn = np.array([len(L) - 1 for L in tree.query_ball_point(C.unit(src['ra'][s_of], src['dec'][s_of]), C.chord(CFG['fg_radius']))])
    ok = nn >= CFG['min_neigh']; counts['dropped_neighbours'] = int((~ok).sum()); s_of, v_of = s_of[ok], v_of[ok]
    cl, _ = BG.all_clusters()
    x, _ = C.scaled_distance(cKDTree(C.gal_unit(src['l'][s_of], src['b'][s_of])), len(s_of), cl)
    far = x >= CFG['cluster_excl']; counts['near_cluster'] = int((~far).sum())
    S = dict(src=s_of, vac=v_of, z=V['z_best'][v_of].astype(float), spec=np.isin(V['z_source'][v_of], SPEC), e=src['e'][s_of],
             b=src['b'][s_of], dec=src['dec'][s_of], far=far, zphot=V['zphot'][v_of].astype(float),
             zphot_err=V['zphot_err'][v_of].astype(float), las=V['LAS'][v_of].astype(float))
    counts['kept_primary'] = int(far.sum())
    return S, src, tree, counts, V


def beta_photo(V):
    """dilution of a slope against log10(1+z) by photometric errors: least-squares slope of log10(1+z_spec) on log10(1+zphot) for
    LoTSS hosts with both (zphot passing the quality cut), Entry 174's beta_of"""
    zs = V['z_source']; spec = np.isin(zs, SPEC)
    m = spec & np.isfinite(V['zphot']) & (V['flag_qual'] == 1) & (V['zphot_err'] / (1 + V['zphot']) <= CFG['phot_err_max']) & \
        (V['z_best'] >= CFG['zmin']) & (V['zphot'] > 0)
    return float(Q.beta_of(V['z_best'][m], V['zphot'][m])), int(m.sum())


def cells_of(e, dec, b, spec):
    eq = np.searchsorted(np.quantile(e, np.linspace(0, 1, CFG['err_q'] + 1)[1:-1]), e, side='right')
    db = (dec >= CFG['dec_split']).astype(int); bb = np.searchsorted(CFG['b_edges'], np.abs(b), side='right')
    return ((eq * 2 + db) * 3 + bb) * 2 + spec.astype(int)


def growth_test(z, d, e, cells, rng, beta, nshuf=None):
    nshuf = nshuf or CFG['nshuf']
    s = DG.vslope(z, d, e, CFG['nbins'])
    groups = [np.nonzero(cells == g)[0] for g in np.unique(cells)]
    null = np.empty(nshuf)
    for k in range(nshuf):
        zz = z.copy()
        for g in groups:
            zz[g] = z[g][rng.permutation(len(g))]
        null[k] = DG.vslope(zz, d, e, CFG['nbins'])
    mu, sd = float(null.mean()), float(null.std(ddof=1)); dlt = s - mu; t = dlt / sd
    corr, sdc = dlt / beta, sd / beta                              # the slope against true redshift
    excl = (CFG['G'] - corr) / np.hypot(sdc, CFG['G_err'])
    if len(z) < CFG['min_n']:
        dec = 'not tested: fewer than %d sight lines' % CFG['min_n']
    elif t >= CFG['t_rep']:
        dec = 'replicated: the scatter grows with redshift behind radio galaxies'
    elif excl >= CFG['z_excl']:
        dec = "a growth of the union's size is excluded behind radio galaxies"
    else:
        dec = 'unresolved'
    return dict(n=int(len(z)), s_V=float(s), null_mean=mu, null_sd=sd, excess=float(dlt), t=float(t), beta=beta,
                excess_true_z=float(corr), sd_true_z=float(sdc), share=float(corr / CFG['G']), upper95=float(corr + 1.645 * sdc),
                exclusion_z=float(excl), decision=dec)


def sample():
    S, src, tree, counts, V = build_sample()
    beta, nb = beta_photo(V)
    p = S['far']; z = S['z'][p]
    out = dict(counts=counts, beta=beta, beta_n=nb, n_primary=int(p.sum()), spec_share=float(S['spec'][p].mean()),
               z_quantiles=np.round(np.quantile(z, [0.05, 0.25, 0.5, 0.75, 0.95]), 3).tolist(),
               sd_log1pz=float(np.std(np.log10(1 + z))), e_median=float(np.median(S['e'][p])),
               dec_range=[float(S['dec'][p].min()), float(S['dec'][p].max())],
               note='positions, errors and redshifts only; no rotation measure set beside a redshift')
    json.dump(out, open(os.path.join(HERE, 'sample.json'), 'w'), indent=1); print(json.dumps(out, indent=1))
    np.savez(os.path.join(HERE, 'work', 'work_sample.npz'), **{k: v for k, v in S.items()})


def power():
    """each sight line keeps its redshift and error; its residual comes from an independent union row of the same RM-error quintile
    (the union's growth removed, d tied to an error like its own); a growth G_inj (x_true - x_min) added in variance, with x_true from
    the redshift plus a draw of its photometric error for photometric hosts; the rule then applied to the catalogue redshift"""
    rng = np.random.default_rng(CFG['seed'] + 1)
    S = dict(np.load(os.path.join(HERE, 'work', 'work_sample.npz'))); p = S['far']
    z, e, dec, b, spec, zerr = S['z'][p], S['e'][p], S['dec'][p], S['b'][p], S['spec'][p], S['zphot_err'][p]
    beta = json.load(open(os.path.join(HERE, 'sample.json')))['beta']
    U = np.load(UNION); d0, e0 = U['d'], U['e']
    edges = np.quantile(e0, np.linspace(0, 1, 6)[1:-1]); eq0 = np.searchsorted(edges, e0, side='right')
    pools = [np.nonzero(eq0 == g)[0] for g in range(5)]; eqs = np.searchsorted(edges, e, side='right')
    cells = cells_of(e, dec, b, spec); out = []
    for G_inj in (0.0, 0.5 * CFG['G'], CFG['G']):
        res = []
        for _ in range(30):
            d = np.empty(len(z))
            for g in range(5):
                m = eqs == g; d[m] = d0[rng.choice(pools[g], int(m.sum()))]
            d = d + rng.normal(0, np.sqrt(np.clip(e ** 2 - e0[rng.integers(0, len(e0), len(e))] ** 2, 0, None)))
            zt = np.where(spec, z, np.clip(z + rng.normal(0, np.nan_to_num(zerr)), 0.0, None))
            x = np.log10(1 + zt); d = d + rng.normal(0, np.sqrt(np.clip(G_inj * (x - x.min()), 0, None)))
            res.append(growth_test(z, d, e, cells, rng, beta, 150))
        ts = [r['t'] for r in res]
        out.append(dict(G_inj=G_inj, skies=len(res), t_median=float(np.median(ts)), t_sd=float(np.std(ts)),
                        null_sd_median=float(np.median([r['null_sd'] for r in res])),
                        replicated=float(np.mean([r['decision'].startswith('replicated') for r in res])),
                        excluded=float(np.mean([r['decision'].startswith('a growth') for r in res])),
                        share_median=float(np.median([r['share'] for r in res]))))
        print(out[-1], flush=True)
    json.dump(dict(power=out, n=int(len(z)), beta=beta), open(os.path.join(HERE, 'power.json'), 'w'), indent=1)


# ---------------------------------------------------------------- the combined sample: Legacy Survey DR10 hosts (Dec < +35) and LoTSS
LSJ = os.path.join(HERE, 'work', 'lsmatch.jsonl')
CFG.update(ls_radius_arcsec=3.0, ls_bad_types=('PSF', 'DUP'), ls_phot_err=0.10)


def ls_hosts(src):
    """per queried SPICE source: the nearest Legacy Survey DR10 object within 3" that is not a point source, with a spectroscopic
    redshift from the photo-z table or a photometric one with z_phot_std <= 0.1 (1 + z); z >= 0.02"""
    best = {}
    for line in open(LSJ):
        B = json.loads(line)
        if not B['rows']:
            continue
        sids = np.array(B['src']); v = C.unit(src['ra'][sids], src['dec'][sids])
        for r in B['rows']:
            if r['type'] in CFG['ls_bad_types']:
                continue
            zsp, zph, zsd = float(r['z_spec']), float(r['z_phot_median']), float(r['z_phot_std'])
            spec = zsp > 0
            z = zsp if spec else zph
            if not np.isfinite(z) or z < CFG['zmin'] or (not spec and not (zsd <= CFG['ls_phot_err'] * (1 + zph))):
                continue
            w = C.unit(np.array([float(r['ra'])]), np.array([float(r['dec'])]))[0]
            sep = 2 * np.degrees(np.arcsin(np.clip(np.linalg.norm(v - w, axis=1) / 2, 0, 1))) * 3600
            k = int(np.argmin(sep))
            if sep[k] > CFG['ls_radius_arcsec'] + 0.05:
                continue
            sid = int(sids[k])
            if sid not in best or sep[k] < best[sid]['sep']:
                best[sid] = dict(sep=float(sep[k]), z=z, spec=spec, zphot=zph, zspec=zsp, zstd=zsd, type=r['type'], ls_id=r['ls_id'])
    return best


def combined(return_all=False):
    """LoTSS hosts wherever LoTSS has one (its likelihood-ratio and visual IDs use the radio morphology), Legacy Survey DR10 hosts for
    the other sources; then Entry 244's cuts (|b| >= 20, 3-deg foreground of >= 10, >= 2 theta500 from Entry 180's clusters)"""
    S, src, tree, counts, V = build_sample()
    L = ls_hosts(src)
    lot = {int(s): k for k, s in enumerate(S['src'])}
    sid, z, spec, cat, zerr = [], [], [], [], []
    for s_, k in lot.items():
        sid.append(s_); z.append(S['z'][k]); spec.append(bool(S['spec'][k])); cat.append(1); zerr.append(S['zphot_err'][k])
    for s_, h in L.items():
        if s_ in lot:
            continue
        sid.append(s_); z.append(h['z']); spec.append(h['spec']); cat.append(0); zerr.append(h['zstd'])
    sid = np.array(sid); z = np.array(z); spec = np.array(spec); cat = np.array(cat); zerr = np.array(zerr)
    lat = np.abs(src['b'][sid]) >= CFG['bcut']
    nn = np.array([len(Lx) - 1 for Lx in tree.query_ball_point(C.unit(src['ra'][sid], src['dec'][sid]), C.chord(CFG['fg_radius']))])
    cl, _ = BG.all_clusters()
    x, _ = C.scaled_distance(cKDTree(C.gal_unit(src['l'][sid], src['b'][sid])), len(sid), cl)
    keep = lat & (nn >= CFG['min_neigh'])
    far = x >= CFG['cluster_excl']
    # dilution: least-squares slope of log10(1+z_spec) on log10(1+z_phot) for Legacy Survey hosts with both (k-fold photo-z for
    # spectroscopic training objects), and LoTSS's own (beta_photo); spectroscopic hosts carry none
    hs = [h for h in L.values() if h['zspec'] > 0 and np.isfinite(h['zphot']) and h['zphot'] > 0]
    b_ls = float(Q.beta_of(np.array([h['zspec'] for h in hs]), np.array([h['zphot'] for h in hs]))) if len(hs) > 50 else 1.0
    b_lot, _ = beta_photo(V)
    m = keep & far
    f_spec = float(spec[m].mean()); f_lot_phot = float(((cat == 1) & ~spec)[m].mean()); f_ls_phot = float(((cat == 0) & ~spec)[m].mean())
    beta = f_spec + f_lot_phot * b_lot + f_ls_phot * b_ls
    if return_all:
        k = keep
        return dict(src=sid[k], z=z[k], spec=spec[k], cat=cat[k], zerr=zerr[k], e=src['e'][sid[k]], b=src['b'][sid[k]],
                    dec=src['dec'][sid[k]], far=far[k]), beta, src, tree
    return dict(src=sid[m], z=z[m], spec=spec[m], cat=cat[m], zerr=zerr[m], e=src['e'][sid[m]], b=src['b'][sid[m]],
                dec=src['dec'][sid[m]]), dict(counts, ls_hosts=len(L), combined=int(len(sid)), kept_cuts=int(keep.sum()),
                near_cluster=int((keep & ~far).sum()), primary=int(m.sum()), beta=beta, beta_ls=b_ls, beta_ls_n=len(hs),
                beta_lotss=b_lot, f_spec=f_spec, f_lotss_phot=f_lot_phot, f_ls_phot=f_ls_phot), src, tree


def cells2(e, b, spec, cat):
    eq = np.searchsorted(np.quantile(e, np.linspace(0, 1, CFG['err_q'] + 1)[1:-1]), e, side='right')
    bb = np.searchsorted(CFG['b_edges'], np.abs(b), side='right')
    return ((eq * 3 + bb) * 2 + spec.astype(int)) * 2 + cat.astype(int)


def sample2():
    S, info, src, tree = combined()
    z = S['z']
    info.update(z_quantiles=np.round(np.quantile(z, [0.05, 0.25, 0.5, 0.75, 0.95]), 3).tolist(), sd_log1pz=float(np.std(np.log10(1 + z))),
                e_median=float(np.median(S['e'])), n_dec_ge_35=int((S['dec'] >= 35).sum()),
                note='positions, errors and redshifts only; no rotation measure set beside a redshift')
    json.dump(info, open(os.path.join(HERE, 'sample2.json'), 'w'), indent=1); print(json.dumps(info, indent=1))
    np.savez(os.path.join(HERE, 'work', 'work_sample2.npz'), **S)


def power2():
    rng = np.random.default_rng(CFG['seed'] + 2)
    S = dict(np.load(os.path.join(HERE, 'work', 'work_sample2.npz'))); beta = json.load(open(os.path.join(HERE, 'sample2.json')))['beta']
    z, e, b, spec, cat, zerr = S['z'], S['e'], S['b'], S['spec'], S['cat'], S['zerr']
    U = np.load(UNION); d0, e0 = U['d'], U['e']
    edges = np.quantile(e0, np.linspace(0, 1, 6)[1:-1]); eq0 = np.searchsorted(edges, e0, side='right')
    pools = [np.nonzero(eq0 == g)[0] for g in range(5)]; eqs = np.searchsorted(edges, e, side='right')
    cells = cells2(e, b, spec, cat); out = []
    for G_inj in (0.0, 0.5 * CFG['G'], CFG['G']):
        res = []
        for _ in range(30):
            d = np.empty(len(z))
            for g in range(5):
                mm = eqs == g; d[mm] = d0[rng.choice(pools[g], int(mm.sum()))]
            d = d + rng.normal(0, np.sqrt(np.clip(e ** 2 - e0[rng.integers(0, len(e0), len(e))] ** 2, 0, None)))
            sig = np.where(cat == 1, zerr, zerr)
            zt = np.where(spec, z, np.clip(z + rng.normal(0, np.nan_to_num(sig)), 0.0, None))
            x = np.log10(1 + zt); d = d + rng.normal(0, np.sqrt(np.clip(G_inj * (x - x.min()), 0, None)))
            res.append(growth_test(z, d, e, cells, rng, beta, 150))
        ts = [r['t'] for r in res]
        out.append(dict(G_inj=G_inj, skies=len(res), t_median=float(np.median(ts)), t_sd=float(np.std(ts)),
                        null_sd_median=float(np.median([r['null_sd'] for r in res])),
                        replicated=float(np.mean([r['decision'].startswith('replicated') for r in res])),
                        excluded=float(np.mean([r['decision'].startswith('a growth') for r in res])),
                        share_median=float(np.median([r['share'] for r in res]))))
        print(out[-1], flush=True)
    json.dump(dict(power=out, n=int(len(z)), beta=beta), open(os.path.join(HERE, 'power2.json'), 'w'), indent=1)


def run():
    """the frozen test (Workbench section 244)"""
    A, beta, src, tree = combined(return_all=True)
    info = json.load(open(os.path.join(HERE, 'sample2.json')))
    assert abs(beta - info['beta']) < 1e-9 and int(A['far'].sum()) == info['primary'], 'sample changed since the rule was frozen'
    fg, nn = C.foreground(src, A['src'], CFG['fg_radius'], CFG['min_neigh'], tree)
    d_all = src['rm'][A['src']] - fg
    fg1, nn1 = C.foreground(src, A['src'], 1.0, 5, tree)
    d1_all = src['rm'][A['src']] - fg1
    rng = np.random.default_rng(CFG['seed'])
    def T(m, d=None, nshuf=None, b_=None):
        d = d_all if d is None else d
        m = m & np.isfinite(d)
        return growth_test(A['z'][m], d[m], A['e'][m], cells2(A['e'][m], A['b'][m], A['spec'][m], A['cat'][m]), rng,
                           beta if b_ is None else b_, nshuf)
    P = A['far']
    out = dict(rule='Workbench section 244 (rghosts), frozen before any rotation measure was set beside a host redshift', config=CFG,
               sample=info, primary=T(P))
    v = out['variants'] = {}
    v['Legacy Survey hosts only'] = T(P & (A['cat'] == 0), nshuf=300, b_=info['f_spec'] + (1 - info['f_spec']) * info['beta_ls'])
    v['LoTSS hosts only'] = T(P & (A['cat'] == 1), nshuf=300, b_=info['beta_lotss'])
    v['spectroscopic hosts only'] = T(P & A['spec'], nshuf=300, b_=1.0)
    v['1-deg foreground (>= 5 neighbours)'] = T(P, d=d1_all, nshuf=300)
    v['with sight lines near clusters'] = T(np.ones(len(P), bool), nshuf=300)
    v['z <= 1.0'] = T(P & (A['z'] <= 1.0), nshuf=300)
    v['photometric error <= 0.05 (1+z)'] = T(P & (A['spec'] | (A['zerr'] <= 0.05 * (1 + A['z']))), nshuf=300)
    json.dump(out, open(os.path.join(HERE, 'results.json'), 'w'), indent=1)
    print(json.dumps(out['primary'], indent=1))
    for k, r in v.items():
        print(k, r['n'], round(r['excess'], 1), round(r['null_sd'], 1), round(r['t'], 2), round(r['share'], 2), r['decision'])


if __name__ == '__main__':
    {'sample': sample, 'power': power, 'sample2': sample2, 'power2': power2, 'run': run}[sys.argv[1]]()
