"""Workbench Entry 251: do clusters depolarize, at 144 MHz, the LoTSS sources that have no redshift? An independent replication
of Entry 250 (inside R500, and its post hoc 1-2 R500 reading) on sources Entry 250 never used.

Data (as Entry 250):
  data/lotss-dr2-vac/combined-release-v1.2-LM_opt_mass.fits  LoTSS DR2 value-added catalogue v1.2 (Hardcastle et al. 2023),
      https://lofar-surveys.org/public/DR2/catalogues/, 3,934,056,960 bytes, sha256 70573335a486832f47c4f6fbd48975df8cd36341e65057335752ebaf28bfcad7;
      columns Source_Name, RA, DEC, Peak_flux, LAS, z_best, Legacy_Coverage.
  data/lotss-dr2-rm/rmcat.tsv  LoTSS DR2 RM grid (O'Sullivan et al. 2023), VizieR J/MNRAS/519/5723, 541,193 bytes,
      sha256 fadda6dedea1c5105ffb792d7b7ccc36e5c5bb1b6e4857656c2ccf992fe51210; column LDR2 (source name).
  data/wen-han-2024/table2_dec_lt50.tsv, table2_dec_ge50.tsv  Wen & Han (2024) clusters, VizieR J/ApJS/272/39/table2
      (sizes and checksums in entries/204-cluster-field-evolution/README.md and entries/207-desi-grz/README.md).
Sample: VAC sources with Peak_flux >= 3 mJy/beam, no z_best at all, inside the Legacy Survey coverage, and not within 60 arcsec
of a member radio source (a VAC source with a redshift at a test cluster's redshift within 2 R500 of it; lobes the association
missed). Polarized: the source's name is in the RM grid. Clusters: Wen & Han with M500 >= 1e14 Msun; the test uses those at
z <= 0.4, where a source with no optical redshift is almost always behind. x = smallest theta/theta500 among them. Field: sample
sources beyond 4 R500 of every M500 >= 1e14 cluster at any redshift. Expected polarized count of a group = sum of field shares of
its sources' cells (region x Dec band x peak flux x size); sd = binomial and field-share sampling in quadrature.
Modes:  power (positions, fluxes, sizes and the global polarized share only; no polarized flag is set beside a cluster)
        synthetic (made-up flags)   run (after the rule is frozen in Workbench section 251)
Run from the repository root:  .venv/bin/python -I entries/251-lofar-noz/lofar_noz.py power|synthetic|run
"""
import json, os, sys, time
import numpy as np
from astropy.io import fits
from scipy.spatial import cKDTree
HERE = os.path.dirname(os.path.abspath(__file__)); ROOT = os.path.dirname(os.path.dirname(HERE))
sys.path.insert(0, os.path.join(ROOT, 'entries', '250-lofar-depolarization'))
import lofar_depol as L   # noqa: E402  (Entry 250: readers, Wen-Han loader)
c = L.c
CFG = dict(peak_min=3.0, zcl_max=0.4, member_radius_arcsec=60.0, kept250=dict(A=0.37, B=0.66), m500_min_1e13=10.0, field_x=4.0, xmax=4.0,
           ranges=dict(A=[0.0, 1.0], B=[1.0, 2.0], C=[2.0, 4.0]),
           flux_edges=[3, 10, 30, 100, 300, 1e9], las_edges=[10.0, 30.0], dec_edges=[35.0, 50.0],
           nrot=200, seed=20261251, min_expected=10.0, t_seen=-3.0, t_not=-2.0, chunk=40000)


WORK = os.path.join(HERE, 'work')
CACHE = os.path.join(WORK, 'vac_cache.npz')


def build_cache():
    """read the VAC once, in row chunks (the full table is 3.9 GB), keeping only the columns used here"""
    d = fits.open(L.P.VAC, memmap=True)[1].data
    keep = dict(name=[], ra=[], dec=[], pk=[], las=[], z=[], ze=[], spec=[], cov=[], hasid=[])
    for i in range(0, len(d), 250000):
        q = d[i:i + 250000]
        keep['name'].append(np.char.strip(np.asarray(q['Source_Name']).astype(str)))
        for k, col in (('ra', 'RA'), ('dec', 'DEC'), ('pk', 'Peak_flux'), ('las', 'LAS'), ('z', 'z_best'), ('ze', 'zphot_err')):
            keep[k].append(np.asarray(q[col], float))
        keep['spec'].append(np.isin(np.char.strip(np.asarray(q['z_source']).astype(str)), L.P.SPEC))
        keep['cov'].append(np.asarray(q['Legacy_Coverage']).astype(bool))
        keep['hasid'].append(np.isfinite(np.asarray(q['ID_RA'], float)))   # corrected 9 Dec after the run: the catalogue writes '--', not '-'
    os.makedirs(WORK, exist_ok=True)
    np.savez(CACHE, **{k: np.concatenate(v) for k, v in keep.items()})


def vac():
    if not os.path.exists(CACHE):
        build_cache()
    return dict(np.load(CACHE))


def sources(V=None):
    V = vac() if V is None else V
    ok = (V['pk'] >= CFG['peak_min']) & ~np.isfinite(V['z']) & V['cov']
    S = dict(name=V['name'][ok], ra=V['ra'][ok], dec=V['dec'][ok], pk=V['pk'][ok], las=V['las'][ok], hasid=V['hasid'][ok])
    S['l'], S['b'] = c.galactic(S['ra'], S['dec'])
    region = ((S['ra'] > 300) | (S['ra'] < 60)).astype(int)
    dband = np.digitize(S['dec'], CFG['dec_edges'])
    fb = np.digitize(S['pk'], CFG['flux_edges'][1:-1])
    sb = np.digitize(np.nan_to_num(S['las'], nan=0.0), CFG['las_edges'])
    S['cell'] = ((region * 3 + dband) * 5 + fb) * 3 + sb
    return S


def members(V, cl):
    """VAC sources (any flux) with a redshift at a test cluster's redshift (|dz| <= 0.02 + 2 sigma_z) within 2 R500 of it"""
    ok = np.isfinite(V['z']) & (V['z'] >= 0.02)
    ze = np.where(V['spec'], 0.0, np.nan_to_num(V['ze'], nan=9.0))[ok]
    l, b = c.galactic(V['ra'][ok], V['dec'][ok]); vec = c.gal_unit(l, b)
    x, w = scaled(vec, cl, xmax=2.0)
    m = (w >= 0) & (np.abs(V['z'][ok] - cl['z'][np.maximum(w, 0)]) <= 0.02 + 2 * ze)
    return vec[m]


def near_member(vec, mvec, radius_arcsec):
    if len(mvec) == 0:
        return np.zeros(len(vec), bool)
    d, _ = cKDTree(mvec).query(vec, k=1, distance_upper_bound=c.chord(radius_arcsec / 3600.0))
    return np.isfinite(d)


def scaled(vec, cl, shift=0.0, xmax=None):
    """smallest theta/theta500 (inf beyond xmax) and that cluster's index, for every source; clusters taken in chunks"""
    xmax = CFG['xmax'] if xmax is None else xmax
    tree = cKDTree(vec); x = np.full(len(vec), np.inf); w = np.full(len(vec), -1)
    cv = c.gal_unit(np.mod(cl['l'] + shift, 360.0), cl['b'])
    for s0 in range(0, len(cv), CFG['chunk']):
        v = cv[s0:s0 + CFG['chunk']]; th = cl['th'][s0:s0 + CFG['chunk']]
        lists = tree.query_ball_point(v, c.chord(np.minimum(xmax * th, 60.0)))
        lens = np.fromiter((len(q) for q in lists), int, len(lists))
        if lens.sum() == 0:
            continue
        ci = np.repeat(np.arange(len(v)), lens); si = np.fromiter((j for q in lists for j in q), int, lens.sum())
        del lists
        xs = 2 * np.arcsin(np.clip(np.linalg.norm(vec[si] - v[ci], axis=1) / 2, 0, 1)) / c.D2R / th[ci]
        better = xs < x[si]
        si, ci, xs = si[better], ci[better], xs[better]
        o = np.lexsort((xs, si)); si, ci, xs = si[o], ci[o], xs[o]; f = np.r_[True, si[1:] != si[:-1]]
        x[si[f]] = xs[f]; w[si[f]] = ci[f] + s0
    return x, w


def clusters():
    cl = L.wen_han()                                   # M500 >= 1e14, both tables
    near = cl['z'] <= CFG['zcl_max']
    return cl, {k: v[near] for k, v in cl.items()}


def field_shares(pol, cell, field):
    K = cell.max() + 1
    n = np.bincount(cell[field], minlength=K).astype(float); k = np.bincount(cell[field], weights=pol[field].astype(float), minlength=K)
    with np.errstate(invalid='ignore', divide='ignore'):
        p = np.where(n > 0, k / n, np.nan)
    return p, n


def expect(pol, cell, sel, p, nf):
    """observed and expected polarized counts in sel; variance = binomial + field-share sampling"""
    sel = sel & np.isfinite(p[cell])
    e = float(p[cell[sel]].sum()); vb = float((p[cell[sel]] * (1 - p[cell[sel]])).sum())
    nk = np.bincount(cell[sel], minlength=len(p)).astype(float)
    with np.errstate(invalid='ignore', divide='ignore'):
        vf = float(np.nansum(np.where(nf > 0, nk ** 2 * p * (1 - p) / nf, 0.0)))
    o = int(pol[sel].sum()); sd = float(np.sqrt(vb + vf))
    return dict(n=int(sel.sum()), polarized=o, expected=e, sd=sd, sd_binomial=float(np.sqrt(vb)), sd_field=float(np.sqrt(vf)),
                ratio=float(o / e) if e > 0 else float('nan'), t=float((o - e) / sd) if sd > 0 else float('nan'),
                ratio_95_high=float((o + 1.645 * sd) / e) if e > 0 else float('nan'))


def decide(R):
    out = {}
    for k, name in (('A', 'inside R500'), ('B', 'at 1-2 R500')):
        r = R[k]
        out[k] = ('not tested: fewer than %g polarized sources expected' % CFG['min_expected'] if r['expected'] < CFG['min_expected'] else
                  'depolarized %s: sources with no redshift lose their 144 MHz polarization behind clusters (t <= -3)' % name if r['t'] <= CFG['t_seen'] else
                  'no deficit %s (t > -2)' % name if r['t'] > CFG['t_not'] else 'unresolved %s (-3 < t <= -2)' % name)
    return out


def prepare(zcl_max=None):
    zcl_max = CFG['zcl_max'] if zcl_max is None else zcl_max
    V = vac(); S = sources(V); vec = c.gal_unit(S['l'], S['b'])
    allcl = L.wen_han(); cl = {k: v[allcl['z'] <= zcl_max] for k, v in allcl.items()}
    xall, _ = scaled(vec, allcl, xmax=CFG['field_x'])
    x, w = scaled(vec, cl)
    nm = near_member(vec, members(V, cl), CFG['member_radius_arcsec'])
    del V
    return dict(S=S, vec=vec, cl=cl, allcl=allcl, field=~np.isfinite(xall) & ~nm, x=x, w=w, keep=~nm)


def masks(P, x=None):
    x = P['x'] if x is None else x
    out = {k: P['keep'] & (x >= a) & (x < b) for k, (a, b) in CFG['ranges'].items()}
    out['AB'] = P['keep'] & (x < 2.0)
    return out


def analyse(pol, P, x=None):
    p, nf = field_shares(pol, P['S']['cell'], P['field'])
    return {k: expect(pol, P['S']['cell'], m, p, nf) for k, m in masks(P, x).items()}


def excl(r, k):
    """(observed - Entry 250's kept fraction x expected) / sd: >= 1.645 puts the kept fraction above Entry 250's at 95%"""
    return float((r['polarized'] - CFG['kept250'][k] * r['expected']) / r['sd']) if r['sd'] > 0 else float('nan')


def decide2(R):
    out = {}
    for k, name in (('A', 'inside R500'), ('B', 'at 1-2 R500')):
        r = R[k]; u = excl(r, k)
        out[k] = ('not tested: fewer than %g polarized sources expected' % CFG['min_expected'] if r['expected'] < CFG['min_expected'] else
                  'replicated %s: sources with no redshift lose polarization behind clusters (t <= -2)' % name if r['t'] <= -2.0 else
                  "not replicated %s: kept fraction above Entry 250's %.2f at 95%%" % (name, CFG['kept250'][k]) if u >= 1.645 else
                  'unresolved %s' % name)
    return out


def power():
    t0 = time.time(); P = prepare(); S = P['S']
    pol = L.polarized(S)       # global share per cell only: no position relative to any cluster is used
    K = S['cell'].max() + 1
    n = np.bincount(S['cell'], minlength=K).astype(float); k = np.bincount(S['cell'], weights=pol.astype(float), minlength=K)
    pg = np.where(n > 0, k / np.maximum(n, 1), 0.0)[S['cell']]; del pol
    nfield = np.bincount(S['cell'][P['field']], minlength=K).astype(float)
    out = dict(n_sources=int(len(pg)), removed_near_members=int((~P['keep']).sum()), n_clusters_test=int(len(P['cl']['z'])),
               field_sources=int(P['field'].sum()), field_expected=float(pg[P['field']].sum()))
    for r, m in masks(P).items():
        e = float(pg[m].sum()); vb = float((pg[m] * (1 - pg[m])).sum())
        nk = np.bincount(S['cell'][m], minlength=K).astype(float); pk = np.where(n > 0, k / np.maximum(n, 1), 0.0)
        vf = float(np.sum(np.where(nfield > 0, nk ** 2 * pk * (1 - pk) / np.maximum(nfield, 1), 0.0)))
        sd = float(np.sqrt(vb + vf)); kk = CFG['kept250'].get(r, None)
        out[r] = dict(n=int(m.sum()), expected=e, sd=sd, sd_binomial=float(np.sqrt(vb)), sd_field=float(np.sqrt(vf)),
                      t_if_kept250=float(-(1 - kk) * e / sd) if kk else None)
    a, b = out['A'], out['B']
    out['AB']['t_if_kept250'] = float(-((1 - 0.37) * a['expected'] + (1 - 0.66) * b['expected']) / out['AB']['sd'])
    out['seconds'] = round(time.time() - t0)
    json.dump(out, open(os.path.join(HERE, 'power.json'), 'w'), indent=1)
    print(json.dumps(out, indent=1))


def synthetic(ndraw=300):
    """made-up flags from the sample's own cell shares (no position relative to a cluster): a null sky, and a sky where sources
    inside R500 keep 0.37 and at 1-2 R500 0.66 of their polarization"""
    P = prepare(); S = P['S']; g = np.random.default_rng(CFG['seed'] + 7)
    pol = L.polarized(S); K = S['cell'].max() + 1
    n = np.bincount(S['cell'], minlength=K).astype(float); k = np.bincount(S['cell'], weights=pol.astype(float), minlength=K)
    ps = np.where(n > 0, k / np.maximum(n, 1), 0.0)[S['cell']]; del pol
    M = masks(P); out = {}
    for lab, keepA, keepB in (('null', 1.0, 1.0), ('entry250', 0.37, 0.66)):
        T = {r: [] for r in ('A', 'B', 'C', 'AB')}; U = {'A': [], 'B': []}; D = []
        q = ps.copy(); q[M['A']] *= keepA; q[M['B']] *= keepB
        for i in range(ndraw):
            f = g.random(len(q)) < q
            R = analyse(f, P)
            for r in T:
                T[r].append(R[r]['t'])
            for r in U:
                U[r].append(excl(R[r], r))
            D.append(decide2(R))
        out[lab] = {r: dict(mean_t=float(np.mean(v)), sd_t=float(np.std(v)), frac_t_le_m2=float(np.mean(np.array(v) <= -2))) for r, v in T.items()}
        out[lab]['frac_excluded'] = {r: float(np.mean(np.array(v) >= 1.645)) for r, v in U.items()}
        out[lab]['decisions'] = {r: {s: int(sum(d[r] == s for d in D)) for s in set(d[r] for d in D)} for r in ('A', 'B')}
        print(lab, json.dumps(out[lab]), flush=True)
    json.dump(out, open(os.path.join(HERE, 'synthetic.json'), 'w'), indent=1)


def run():
    t0 = time.time(); P = prepare(); S = P['S']
    pol = L.polarized(S)
    R = analyse(pol, P)
    res = dict(generated=time.strftime('%Y-%m-%dT%H:%M:%SZ', time.gmtime()), config=CFG, n_sources=int(len(pol)),
               n_polarized=int(pol.sum()), field_sources=int(P['field'].sum()), field_polarized=int(pol[P['field']].sum()),
               removed_near_members=int((~P['keep']).sum()), n_clusters_test=int(len(P['cl']['z'])), ranges=R,
               exclusion_u={k: excl(R[k], k) for k in ('A', 'B')}, decision=decide2(R))
    print(json.dumps(dict(ranges={k: (v['polarized'], round(v['expected'], 1), round(v['ratio'], 2), round(v['t'], 2)) for k, v in R.items()},
                          decision=res['decision']), indent=1), flush=True)
    rep = {}
    # reported only
    keep0 = P['keep']; P['keep'] = np.ones(len(pol), bool)
    rep['no_member_cut'] = analyse(pol, P); P['keep'] = keep0
    for lab, sel in (('with_id', S['hasid']), ('no_id', ~S['hasid'])):
        p, nf = field_shares(pol, S['cell'], P['field'] & sel)
        rep[lab] = {k: expect(pol, S['cell'], m & sel, p, nf) for k, m in masks(P).items()}
    m5 = P['cl']['m500'][np.maximum(P['w'], 0)]; mA = masks(P)
    med = float(np.median(m5[mA['A']]))
    p, nf = field_shares(pol, S['cell'], P['field'])
    rep['mass_A'] = dict(median_m500_1e13=med, low=expect(pol, S['cell'], mA['A'] & (m5 <= med), p, nf), high=expect(pol, S['cell'], mA['A'] & (m5 > med), p, nf))
    medb = float(np.median(m5[mA['B']]))
    rep['mass_B'] = dict(median_m500_1e13=medb, low=expect(pol, S['cell'], mA['B'] & (m5 <= medb), p, nf), high=expect(pol, S['cell'], mA['B'] & (m5 > medb), p, nf))
    P3 = prepare(0.3); rep['clusters_z_le_0p3'] = analyse(pol, P3); del P3
    print('reported', json.dumps({k: {r: (v[r]['polarized'], round(v[r]['expected'], 1), round(v[r]['ratio'], 2), round(v[r]['t'], 2)) for r in v if isinstance(v[r], dict) and 'expected' in v[r]}
                                  for k, v in rep.items()}), flush=True)
    g = np.random.default_rng(CFG['seed']); rot = []
    for i in range(CFG['nrot']):
        xr, _ = scaled(P['vec'], P['cl'], shift=float(g.uniform(20, 340)))
        Rr = analyse(pol, P, xr); rot.append({k: (Rr[k]['ratio'], Rr[k]['t']) for k in Rr})
    rep['rotation_null'] = {k: dict(mean_ratio=float(np.nanmean([r[k][0] for r in rot])), sd_ratio=float(np.nanstd([r[k][0] for r in rot])),
                                    mean_t=float(np.nanmean([r[k][1] for r in rot])), sd_t=float(np.nanstd([r[k][1] for r in rot])),
                                    frac_t_le_obs=float(np.mean([r[k][1] <= R[k]['t'] for r in rot])))
                            for k in ('A', 'B', 'C', 'AB')}
    print('rotation null', json.dumps(rep['rotation_null']), flush=True)
    res['reported_only'] = rep; res['seconds'] = round(time.time() - t0)
    json.dump(res, open(os.path.join(HERE, 'results.json'), 'w'), indent=1)


if __name__ == '__main__':
    mode = sys.argv[1] if len(sys.argv) > 1 else 'power'
    {'power': power, 'synthetic': synthetic, 'run': run}[mode]()
