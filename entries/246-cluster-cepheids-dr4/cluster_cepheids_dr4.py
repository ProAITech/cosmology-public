# -*- coding: utf-8 -*-
"""Workbench Entry 246: the Cepheid anchor of H0 from open-cluster parallaxes on Gaia DR4, and DPAC's parallax recipe tested on
bright Cepheids against their own clusters.  Rule: Workbench section 246 (id clusterceph), frozen before any DR4 value of these
stars was read.

Inputs
- Riess et al. 2022 (ApJL 938, 36; arXiv:2208.01045) Tables 1-2: data/riess2022/ (arXiv source tarball, sha256 ac09697a...;
  bigtable_cluster.tex, bigtable_cc2.tex), read by fit.py.
- Hunt & Reffert 2023 members (VizieR J/A+A/673/A114/members, CfA mirror): data/hunt-reffert-2023/members_<cluster>.tsv,
  cluster table clusters.tsv (sha256 796f955d...), fetched 8 December 2026.
- Cepheid positions: Groenewegen 2018 (data/riess2021/groenewegen2018_table1_names.tsv, Entry 243) and VSX (V340 Nor, V367 Sct).
- Lindegren et al. 2021 zero point for DR3 (l21.py, from the paper's tables); DPAC's tentative_parallax_bias for DR4.
- Gaia archive TAP (https://gea.esac.esa.int/tap-server/tap/sync): gaiadr3.gaia_source; gaiadr4.dr3_neighbourhood joined to
  gaiadr4.gaia_source.
Modes, from the repository root:  .venv/bin/python -I entries/246-cluster-cepheids-dr4/cluster_cepheids_dr4.py sample | run"""
import json, os, sys, time, urllib.parse, urllib.request
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); ROOT = os.path.abspath(os.path.join(HERE, '..', '..'))
sys.path.insert(0, HERE); import fit as F, clusters as C, l21  # noqa: E402
TAP = 'https://gea.esac.esa.int/tap-server/tap/sync'
CFG = dict(H0_cl=72.9, H0_cl_err=1.3, M_cl=-5.902, M_cl_err=0.026, planck=(67.4, 0.5), szp=0.005, gmin_member=9.0, cep_excl_arcsec=3.0,
           weights='1/e', members='inrt', batch=400, dr4_err_scale_variant=1.95)
REST = float(np.sqrt(CFG['H0_cl_err'] ** 2 - (CFG['H0_cl'] * 0.4605 * CFG['M_cl_err']) ** 2))
POS = {'V340-NOR': (243.32249, -54.23489), 'V367-SCT': (278.39682, -10.42726)}       # VSX


def tap(query):
    data = urllib.parse.urlencode(dict(REQUEST='doQuery', LANG='ADQL', FORMAT='json', QUERY=query)).encode()
    for k in range(6):
        try:
            with urllib.request.urlopen(urllib.request.Request(TAP, data=data, headers={'User-Agent': 'research-client'}), timeout=180) as r:
                j = json.loads(r.read()); names = [c['name'] for c in j['metadata']]
                return [dict(zip(names, x)) for x in j['data']]
        except Exception as e:  # noqa: BLE001
            print('retry', k, str(e)[:200], flush=True); time.sleep(10 * (k + 1))
    raise RuntimeError('TAP failed')


def cepheid_positions():
    import re
    G = {}
    for l in open(os.path.join(ROOT, 'data', 'riess2021', 'groenewegen2018_table1_names.tsv')):
        p = l.rstrip('\n').split('\t')
        if len(p) >= 4:
            try:
                G[re.sub(r'[\s_-]', '', p[0]).upper()] = (float(p[2]), float(p[3]))
            except ValueError:
                pass
    out = {}
    for c in C.HOST:
        out[c] = POS.get(c) or G[re.sub(r'[\s_-]', '', c).upper()]
    return out


def sep_arcsec(ra1, de1, ra2, de2):
    r1, d1, r2, d2 = map(np.radians, (ra1, de1, ra2, de2))
    c = np.sin(d1) * np.sin(d2) + np.cos(d1) * np.cos(d2) * np.cos(r1 - r2)
    return np.degrees(np.arccos(np.clip(c, -1, 1))) * 3600


def member_sel(m, cpos):
    return m['inrt'] & (m['g'] >= CFG['gmin_member']) & (sep_arcsec(m['ra'], m['dec'], *cpos) > CFG['cep_excl_arcsec'])


def wmean(p, e):
    s = np.isfinite(p) & np.isfinite(e) & (e > 0); w = 1 / e[s]
    return float((w * p[s]).sum() / w.sum()), float(np.sqrt((w ** 2 * e[s] ** 2).sum()) / w.sum()), int(s.sum())


def sample():
    """positions, members and DR3 only: DR3 cluster parallaxes (L21) and the Cepheids' own DR3 rows; the DR3 fit"""
    ce = F.tables(); cpos = cepheid_positions(); S = {}
    for c, cl in C.HOST.items():
        m = C.members(cl); sel = member_sel(m, cpos[c])
        p = m['plx'] - l21.zpt(m['g'], m['nueff'], m['pscol'], m['elat'], m['solved'])
        mu, es, n = wmean(p[sel], m['eplx'][sel])
        S[c] = dict(cluster=cl, cep_pos=cpos[c], member_ids=[int(x) for x in m['id'][sel]], n_members=n, plx_dr3=mu, stat_dr3=es,
                    ac=ce[c]['ac'], riess_plx=ce[c]['plx'], sample=ce[c]['sample'])
    for c in S:                                                              # the Cepheid itself in DR3 (brightest within 3")
        ra, de = S[c]['cep_pos']
        R = tap("SELECT source_id, ra, dec, parallax, parallax_error, phot_g_mean_mag, nu_eff_used_in_astrometry, pseudocolour, "
                "ecl_lat, astrometric_params_solved, ruwe FROM gaiadr3.gaia_source WHERE 1 = CONTAINS(POINT('ICRS', ra, dec), "
                f"CIRCLE('ICRS', {ra}, {de}, {CFG['cep_excl_arcsec'] / 3600}))")
        R = [r for r in R if r['phot_g_mean_mag'] is not None]
        r = min(R, key=lambda x: x['phot_g_mean_mag']) if R else None
        if r:
            r['zp_l21'] = float(l21.zpt(r['phot_g_mean_mag'], r['nu_eff_used_in_astrometry'] or 1.5, r['pseudocolour'] or 1.5, r['ecl_lat'],
                                        r['astrometric_params_solved']))
        S[c]['cep_dr3'] = r
    names = sorted(S)
    fitr = F.fit(names, [S[c]['plx_dr3'] for c in names], [np.hypot(S[c]['stat_dr3'], S[c]['ac']) for c in names], ce)
    d = [((S[c]['cep_dr3']['parallax'] - S[c]['cep_dr3']['zp_l21']) - S[c]['plx_dr3'], np.hypot(S[c]['cep_dr3']['parallax_error'], np.hypot(S[c]['stat_dr3'], S[c]['ac'])))
         for c in names if S[c]['cep_dr3'] and S[c]['cep_dr3']['parallax'] is not None]
        
    dd, de = np.array([x[0] for x in d]), np.array([x[1] for x in d]); w = 1 / de ** 2
    off = dict(n=len(d), mean_uas=float((w * dd).sum() / w.sum() * 1e3), err_uas=float(np.sqrt(1 / w.sum()) * 1e3),
               chi2=float((w * (dd - (w * dd).sum() / w.sum()) ** 2).sum()))
    out = dict(note='positions, members and DR3 only; no DR4 value read', fit_dr3=fitr, cepheid_minus_cluster_dr3=off,
               riess2022_reported='Cepheid minus cluster +8 +- 5 uas (EDR3, 17 pairs); M = -5.902 +- 0.026 (fit 2, G+S)', clusters=S)
    json.dump(out, open(os.path.join(HERE, 'sample.json'), 'w'), indent=1)
    print(json.dumps(dict(fit_dr3=fitr, cepheid_minus_cluster_dr3=off, n_members={c: S[c]['n_members'] for c in names}), indent=1))


def dr4_rows(ids):
    rows = []
    for k in range(0, len(ids), CFG['batch']):
        q = ("SELECT n.dr3_source_id, n.source_id, n.angular_distance, n.magnitude_difference, n.probable_match, g.parallax, g.parallax_error, "
             "g.tentative_parallax_bias, g.ruwe, g.phot_g_mean_mag FROM gaiadr4.dr3_neighbourhood AS n JOIN gaiadr4.gaia_source AS g "
             f"ON g.source_id = n.source_id WHERE n.dr3_source_id IN ({','.join(str(i) for i in ids[k:k + CFG['batch']])})")
        rows += tap(q)
    best = {}
    for r in rows:                                     # Entry 243's rule: the probable match if flagged, else the nearest with |dG| < 0.5
        good = r.get('probable_match') in (True, 1, 'true', 'True')
        if not (good or (r['magnitude_difference'] is not None and abs(r['magnitude_difference']) < 0.5)):
            continue
        key = (0 if good else 1, r['angular_distance'] if r['angular_distance'] is not None else 9e9)
        if r['dr3_source_id'] not in best or key < best[r['dr3_source_id']][0]:
            best[r['dr3_source_id']] = (key, r)
    return {k: v[1] for k, v in best.items()}, rows


def verdict_H0(M4, sM4, M3):
    H = CFG['H0_cl'] * 10 ** (0.2 * (M4 - M3)); sA = H * 0.4605 * sM4
    n = (H - CFG['planck'][0]) / np.sqrt(sA ** 2 + REST ** 2 + CFG['planck'][1] ** 2)
    v = ('the DR4 cluster anchor keeps the tension' if n >= 3 else 'the DR4 cluster anchor weakens the tension' if n >= 2 else
         'the DR4 cluster anchor removes the tension')
    return dict(H0=float(H), anchor_err=float(sA), rest_err=REST, n_sigma=float(n), verdict=v)


def run():
    """the frozen test (Workbench section 246)"""
    S0 = json.load(open(os.path.join(HERE, 'sample.json'))); S = S0['clusters']; ce = F.tables(); names = sorted(S)
    M3 = S0['fit_dr3']['M']
    ids = sorted({i for c in names for i in S[c]['member_ids']} | {S[c]['cep_dr3']['source_id'] for c in names if S[c]['cep_dr3']})
    D, raw = dr4_rows(ids); json.dump(raw, open(os.path.join(HERE, 'work_dr4_rows.json'), 'w'))
    cl4 = {}
    for c in names:
        R = [D[i] for i in S[c]['member_ids'] if i in D and D[i]['parallax'] is not None and D[i]['tentative_parallax_bias'] is not None]
        p = np.array([r['parallax'] - r['tentative_parallax_bias'] for r in R]); e = np.array([r['parallax_error'] for r in R])
        mu, es, n = wmean(p, e); cl4[c] = dict(plx=mu, stat=es, n=n)
        cr = D.get(S[c]['cep_dr3']['source_id']) if S[c]['cep_dr3'] else None
        cl4[c]['cep'] = None if not cr or cr['parallax'] is None else dict(plx=cr['parallax'], bias=cr['tentative_parallax_bias'], err=cr['parallax_error'],
                                                                         ruwe=cr['ruwe'], g=cr['phot_g_mean_mag'])

    def fit_with(nm, ac_scale=1.0, szp=CFG['szp'], fix_zp=None):
        return F.fit(nm, [cl4[c]['plx'] for c in nm], [np.hypot(cl4[c]['stat'], ac_scale * S[c]['ac']) for c in nm], ce, szp=szp, fix_zp=fix_zp)
    prim = fit_with(names); v = verdict_H0(prim['M'], prim['e_M'], M3)

    def offset(scale=1.0):
        d = [((cl4[c]['cep']['plx'] - (cl4[c]['cep']['bias'] or 0.0)) - cl4[c]['plx'], np.hypot(scale * cl4[c]['cep']['err'], np.hypot(cl4[c]['stat'], S[c]['ac'])))
             for c in names if cl4[c]['cep'] and cl4[c]['cep']['bias'] is not None]
        if not d:
            return dict(n=0)
        dd, de = np.array([x[0] for x in d]), np.array([x[1] for x in d]); w = 1 / de ** 2; mu = (w * dd).sum() / w.sum()
        return dict(n=len(d), mean_uas=float(mu * 1e3), err_uas=float(np.sqrt(1 / w.sum()) * 1e3), chi2=float((w * (dd - mu) ** 2).sum()))
    off = offset(); z = off['mean_uas'] / off['err_uas'] if off.get('n') else None
    off['decision'] = ('no Cepheid has a DR4 parallax with a bias' if z is None else
                       "DPAC's recipe holds for these bright Cepheids" if abs(z) < 2 else
                       'a residual offset for bright Cepheids of %+.0f uas' % off['mean_uas'] if abs(z) >= 3 else 'unresolved')
    var = {}
    gold = [c for c in names if S[c]['sample'] == 'Gold']
    var['Gold only'] = fit_with(gold)
    var['zp prior 10 uas'] = fit_with(names, szp=0.010)
    var['zp fixed at 0'] = fit_with(names, fix_zp=0.0)
    var['angular covariance halved'] = fit_with(names, ac_scale=0.5)
    for k in var:
        var[k]['H0'] = float(CFG['H0_cl'] * 10 ** (0.2 * (var[k]['M'] - M3)))
    out = dict(rule='Workbench section 246 (clusterceph), frozen before any DR4 value of these stars was read', config=CFG, M_DR3_same_code=M3,
               primary=prim, dM=float(prim['M'] - M3), verdict=v, cepheid_minus_cluster=off,
               cepheid_minus_cluster_dr4_errors_x1p95=offset(CFG['dr4_err_scale_variant']), variants=var,
               clusters={c: dict(dr3=S[c]['plx_dr3'], dr4=cl4[c]['plx'], n3=S[c]['n_members'], n4=cl4[c]['n'], cep=cl4[c]['cep']) for c in names})
    json.dump(out, open(os.path.join(HERE, 'results.json'), 'w'), indent=1); print(json.dumps({k: out[k] for k in ('primary', 'dM', 'verdict', 'cepheid_minus_cluster', 'cepheid_minus_cluster_dr4_errors_x1p95', 'variants')}, indent=1))


if __name__ == '__main__':
    {'sample': sample, 'run': run}[sys.argv[1]]()
