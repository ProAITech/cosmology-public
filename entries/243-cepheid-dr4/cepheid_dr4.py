# -*- coding: utf-8 -*-
"""Workbench Entry 243: the Milky Way Cepheid anchor of the Hubble constant on Gaia DR4.

Riess et al. 2021 (ApJL 908, L6; arXiv:2012.08534; Workbench ref. 754+1) calibrated the Cepheid period-luminosity relation with
HST photometry of 75 Milky Way Cepheids and Gaia EDR3 parallaxes: with the slope and metallicity term fixed to the extragalactic
values (b_W = -3.26, Z_W = -0.17 mag/dex), a joint fit of the zero point M_H,1^W and a residual parallax offset zp gave
M = -5.915 +- 0.022 mag and zp = -14 +- 6 uas (chi^2 68.2 for 66 Cepheids), and through the SH0ES ladder H0 = 73.0 +- 1.4 km/s/Mpc.
Gaia DR4 (2 December 2026) measures the same stars with 66 months of data and a new parallax-bias recipe.

Data (git-ignored; README.md gives sizes and checksums):
  data/riess2021/arxiv_2012.08534_src.tgz          arXiv source of Riess et al. 2021; Table 1 is bigtable_redux3.tex inside
  data/riess2021/groenewegen2018_table1_names.tsv  Groenewegen 2018 (VizieR J/A+A/619/A8/table1): names and SIMBAD positions
  CR Car's position from VSX (VizieR B/vsx/vsx), the one star not in Groenewegen's table.
  Gaia DR3 and DR4 through the ESA Gaia TAP service (gea.esac.esa.int/tap-server/tap/sync).
Modes (run from the repository root):
  sample      Table 1 -> positions -> Gaia DR3 source_id (cone 3", brightest G < 12.5); writes sample.json (no DR4 value read)
  rehearse    the published fit reproduced from Table 1's EDR3 parallaxes; writes rehearsal.json
  synthetic   the decision rule on mock DR4 parallaxes drawn around the rehearsal fit; writes synthetic.json
  run         the frozen test (Workbench section 243): DR4 parallaxes; writes results.json
"""
import io, json, os, re, sys, tarfile, time, urllib.parse, urllib.request
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__)); ROOT = os.path.abspath(os.path.join(HERE, '..', '..'))
DATA = os.path.join(ROOT, 'data', 'riess2021')
TAP = 'https://gea.esac.esa.int/tap-server/tap/sync'
CFG = dict(b_W=-3.26, Z_W=-0.17, sig_int=0.06, err_inflate=1.10, H0_R21=73.0, H0_R21_err=1.4, M_R21=-5.915, M_R21_err=0.022,
           zp_prior_mas=0.010, planck=(67.4, 0.5), cone_arcsec=3.0, gmax=12.5, seed=20261243)
CR_CAR = (158.22530, -58.52103)      # VSX


def table1():
    with tarfile.open(os.path.join(DATA, 'arxiv_2012.08534_src.tgz')) as tf:
        t = tf.extractfile('bigtable_redux3.tex').read().decode()
    rows, sec = [], None
    for line in t.splitlines():
        m = re.match(r'\\multicolumn\{1\}\{l\}\{(.*?)\}', line)
        if m:
            sec = m.group(1); continue
        if '&' not in line or 'colhead' in line:
            continue
        c = [x.strip() for x in line.replace('\\\\', '').split('&')]
        if len(c) != 15:
            continue
        name = c[0]; flag = name.count('$^*$'); name = re.sub(r'\$\^[*e]\$', '', name).strip()
        f = lambda s: None if 'nd' in s else float(s)
        rows.append(dict(name=name, set=sec, flag=flag, logP=f(c[1]), mHW=f(c[8]), e_mHW=f(c[9]), feh=f(c[10]),
                         pi_R16=f(c[11]), pi_EDR3=f(c[13]), e_pi_EDR3=f(c[14])))
    return rows


def norm(s):
    return re.sub(r'[^A-Z0-9]', '', re.sub(r'^V0+(\d)', r'V\1', s.strip().upper().replace(' ', '-')))


def tap(query, fmt='json'):
    data = urllib.parse.urlencode(dict(REQUEST='doQuery', LANG='ADQL', FORMAT=fmt, QUERY=query)).encode()
    for k in range(5):
        try:
            with urllib.request.urlopen(urllib.request.Request(TAP, data=data, headers={'User-Agent': 'research-client'}), timeout=120) as r:
                return json.loads(r.read())
        except Exception as e:  # noqa: BLE001
            print('retry', k, e, flush=True); time.sleep(5 * (k + 1))
    raise RuntimeError('TAP failed')


def rows_of(j):
    names = [c['name'] for c in j['metadata']]
    return [dict(zip(names, r)) for r in j['data']]


def sample():
    T = table1()
    G = {}
    for l in open(os.path.join(DATA, 'groenewegen2018_table1_names.tsv')):
        p = l.rstrip('\n').split('\t')
        if len(p) >= 4 and re.match(r'^[+-]?\d', p[3].strip() or 'x') and re.match(r'^\d', p[2].strip() or 'x'):
            G[norm(p[0])] = (float(p[2]), float(p[3]))
    out = []
    for t in T:
        ra, dec = CR_CAR if norm(t['name']) == 'CRCAR' else G[norm(t['name'])]
        q = (f"SELECT source_id, ra, dec, phot_g_mean_mag, bp_rp, parallax, parallax_error, ruwe, astrometric_params_solved, nu_eff_used_in_astrometry, "
             f"pseudocolour, ecl_lat FROM gaiadr3.gaia_source WHERE 1=CONTAINS(POINT('ICRS', ra, dec), CIRCLE('ICRS', {ra}, {dec}, {CFG['cone_arcsec'] / 3600}))"
             f" AND phot_g_mean_mag < {CFG['gmax']} ORDER BY phot_g_mean_mag")
        r = rows_of(tap(q))
        t.update(ra_cat=ra, dec_cat=dec, n_dr3=len(r), dr3=r[0] if r else None)
        print(t['name'], len(r), r[0]['source_id'] if r else None, r[0]['phot_g_mean_mag'] if r else None, flush=True)
        out.append(t)
    json.dump(out, open(os.path.join(HERE, 'sample.json'), 'w'), indent=1)


# ---------------------------------------------------------------- the fit
def pi_phot(M, rows):
    """photometric parallax (mas) for zero point M: mu = m_H^W - (M + b_W (logP - 1) + Z_W [Fe/H])"""
    mu = rows['mHW'] - (M + CFG['b_W'] * (rows['logP'] - 1) + CFG['Z_W'] * rows['feh'])
    return 10 ** (-0.2 * (mu - 10))


def fit(rows, plx, eplx, inflate=None, zp_fixed=None, zp_prior=None, zp_errors=True):
    """2-parameter chi^2 fit of (M, zp) as Riess et al. 2021: chi^2 = sum (plx - pi_phot(M) + zp)^2 / s_i^2 + (zp / zp_prior)^2 with
    s_i^2 = (pi_phot 0.4605 e_mHW)^2 + (pi_phot 0.4605 sig_int)^2 + (inflate eplx)^2.  plx, zp, zp_prior in mas.  Their a priori
    uncertainty of the recipe's offset, 10 uas, enters as the Gaussian prior on zp.  Grid in M; zp analytic at each M.  Errors from
    Delta chi^2 = 1 with the other parameter profiled."""
    f = CFG['err_inflate'] if inflate is None else inflate
    pri = CFG['zp_prior_mas'] if zp_prior is None else zp_prior
    Ms = np.arange(-6.20, -5.60, 0.0005)

    def at(M, z=None):
        pp = pi_phot(M, rows); s2 = (pp * 0.4605 * rows['e_mHW']) ** 2 + (pp * 0.4605 * CFG['sig_int']) ** 2 + (f * eplx) ** 2
        w = 1 / s2; pw = 0.0 if not pri else 1 / pri ** 2
        if z is None:
            z = -np.sum(w * (plx - pp)) / (np.sum(w) + pw) if zp_fixed is None else zp_fixed
        return float(np.sum(w * (plx - pp + z) ** 2) + pw * z ** 2), z

    prof = [at(M) for M in Ms]; chi = np.array([c for c, _ in prof]); k = int(np.argmin(chi)); ok = chi <= chi[k] + 1
    out = dict(M=float(Ms[k]), M_err=float((Ms[ok].max() - Ms[ok].min()) / 2), zp_uas=float(1000 * prof[k][1]), chi2=float(chi[k]),
               chi2_data=float(chi[k] - (0 if not pri else (prof[k][1] / pri) ** 2)), n=int(len(plx)), zp_prior_uas=None if not pri else 1000 * pri)
    if zp_fixed is None and zp_errors:
        zg = np.arange(prof[k][1] - 0.03, prof[k][1] + 0.03, 0.0002)
        sub = Ms[max(0, k - 160):k + 160:2]
        best = np.array([min(at(M, z)[0] for M in sub) for z in zg]); okz = best <= best.min() + 1
        out['zp_err_uas'] = float(1000 * (zg[okz].max() - zg[okz].min()) / 2)
    return out


def arr(rows, keys=('logP', 'mHW', 'e_mHW', 'feh')):
    return {k: np.array([r[k] for r in rows], float) for k in keys}


def h0_from(M, M_ref, H_ref):
    """H0 scales as 10^(0.2 (M - M_ref)): a brighter zero point (more negative M) puts the hosts farther away"""
    return H_ref * 10 ** (0.2 * (M - M_ref))


def rehearse():
    T = table1()
    best = [t for t in T if t['flag'] == 0 and t['pi_EDR3'] is not None]
    wout = [t for t in T if t['flag'] in (0, 2) and t['pi_EDR3'] is not None]
    res = {}
    for name, S in (('best (flag 0)', best), ('with S Vul and SV Vul', wout)):
        a, p, e = arr(S), np.array([t['pi_EDR3'] for t in S]), np.array([t['e_pi_EDR3'] for t in S]) / 1.1
        res[name] = dict(two_parameter=fit(a, p, e), no_prior=fit(a, p, e, zp_prior=0.0), one_parameter=fit(a, p, e, zp_fixed=0.0))
        print(name, json.dumps(res[name]), flush=True)
    res['published'] = dict(best=dict(M=-5.915, M_err=0.022, zp=-14, zp_err=6, chi2=68.2, n=66),
                            with_outliers=dict(M=-5.910, M_err=0.022, zp=-15, zp_err=6, chi2=81.2, n=68),
                            one_parameter=dict(M=-5.865, M_err=0.013, chi2=74.5, n=66))
    res['note'] = ('Table 1 in the arXiv source holds 74 rows (the paper says 75); the best fit there used 66 Cepheids, '
                   'flag-0 rows with EDR3 parallaxes here number %d' % len(best))
    json.dump(res, open(os.path.join(HERE, 'rehearsal.json'), 'w'), indent=1)


# ---------------------------------------------------------------- decision
REST = float(np.sqrt(CFG['H0_R21_err'] ** 2 - (CFG['H0_R21'] * 0.4605 * CFG['M_R21_err']) ** 2))   # the ladder beyond the anchor


def verdict(M4, sM4, M3):
    """H0 from the DR4 zero point, scaled from Riess et al. 2021's 73.0 by the same-code DR3 zero point M3, and its distance from
    Planck: n = (H0 - 67.4) / sqrt(anchor^2 + rest-of-ladder^2 + 0.5^2)"""
    H = h0_from(M4, M3, CFG['H0_R21']); sA = H * 0.4605 * sM4
    n = (H - CFG['planck'][0]) / np.sqrt(sA ** 2 + REST ** 2 + CFG['planck'][1] ** 2)
    v = ('the DR4 anchor keeps the tension' if n >= 3 else 'the DR4 anchor weakens the tension' if n >= 2 else
         'the DR4 anchor removes the tension')
    return dict(H0=float(H), anchor_err=float(sA), rest_err=REST, n_sigma=float(n), verdict=v)


def synthetic(nsim=400):
    """mock DR3 and DR4 parallaxes of the 65 stars: the same intrinsic offsets (0.06 mag) and photometry in both; DR4 noise shares
    34/66 of DR3's data (n4 = (34 n3 + 32 n_new) / 66, sd e3 sqrt(34/66)); residual offsets zp3 = -14 uas, zp4 ~ N(0, 10 uas).
    Truths: the rehearsal's M (H0 = 73.0) and the M that gives Planck's 67.4."""
    T = table1(); S = [t for t in T if t['flag'] == 0 and t['pi_EDR3'] is not None]
    a = arr(S); e3 = np.array([t['e_pi_EDR3'] for t in S]) / 1.1 * 1.1          # take the inflated errors as the true noise
    e4 = e3 * np.sqrt(34 / 66); g = np.random.default_rng(CFG['seed'])
    M3ref = json.load(open(os.path.join(HERE, 'rehearsal.json')))['best (flag 0)']['two_parameter']['M']
    out = {}
    for label, Mt in (('truth H0 = 73.0', M3ref), ('truth H0 = 67.4 (Planck)', M3ref + 5 * np.log10(67.4 / 73.0))):
        M3s, M4s, s4s, ns, vs = [], [], [], [], []
        for k in range(nsim):
            eps = g.normal(0, CFG['sig_int'], len(S)); dm = g.normal(0, a['e_mHW'])
            pt = pi_phot(Mt, a) * 10 ** (0.2 * eps)                       # true parallax of each star
            aa = dict(a); aa['mHW'] = a['mHW'] + dm                          # observed photometry
            n3 = g.normal(0, e3); n4 = (34 * n3 + 32 * g.normal(0, e3 * np.sqrt(34 / 32))) / 66
            r3 = fit(aa, pt - 0.014 + n3, e3 / 1.1, zp_errors=False)
            r4 = fit(aa, pt + g.normal(0, 0.010) + n4, e4 / 1.1, zp_errors=False)
            v = verdict(r4['M'], r4['M_err'], M3ref)
            M3s.append(r3['M']); M4s.append(r4['M']); s4s.append(r4['M_err']); ns.append(v['n_sigma']); vs.append(v['verdict'])
        M3s, M4s, ns = map(np.array, (M3s, M4s, ns))
        out[label] = dict(M_true=float(Mt), M4_mean=float(M4s.mean()), M4_sd=float(M4s.std()), M4_err_mean=float(np.mean(s4s)),
                          dM_sd=float((M4s - M3s).std()), dM_mean=float((M4s - M3s).mean()), n_sigma_median=float(np.median(ns)),
                          verdicts={v: vs.count(v) / nsim for v in sorted(set(vs))})
        print(label, json.dumps(out[label]), flush=True)
    out['nsim'] = nsim
    json.dump(out, open(os.path.join(HERE, 'synthetic.json'), 'w'), indent=1)


def dr4_match(S):
    """DR4 rows for the sample's DR3 source_ids through gaiadr4.dr3_neighbourhood: the probable match if flagged, else the nearest
    row with |magnitude difference| < 0.5"""
    ids = ','.join(str(s['dr3']['source_id']) for s in S if s['dr3'])
    q = ("SELECT n.dr3_source_id, n.source_id, n.angular_distance, n.magnitude_difference, n.probable_match, g.parallax, g.parallax_error, "
         "g.tentative_parallax_bias, g.ruwe, g.astrometric_gof_al, g.phot_g_mean_mag, g.astrometric_params, g.nu_eff_used_in_astrometry, "
         "g.pseudocolour FROM gaiadr4.dr3_neighbourhood AS n JOIN gaiadr4.gaia_source AS g ON g.source_id = n.source_id "
         f"WHERE n.dr3_source_id IN ({ids})")
    R = rows_of(tap(q)); json.dump(R, open(os.path.join(HERE, 'dr4_rows.json'), 'w'), indent=1)
    best = {}
    for r in R:
        k = r['dr3_source_id']; good = r.get('probable_match') in (True, 1, 'true', 'True')
        ok = good or (r['magnitude_difference'] is not None and abs(r['magnitude_difference']) < 0.5)
        if not ok:
            continue
        key = (0 if good else 1, r['angular_distance'] if r['angular_distance'] is not None else 9e9)
        if k not in best or key < best[k][0]:
            best[k] = (key, r)
    return {k: v[1] for k, v in best.items()}


def run():
    """the frozen test (Workbench section 243)"""
    S = json.load(open(os.path.join(HERE, 'sample.json'))); D = dr4_match(S)
    syn = json.load(open(os.path.join(HERE, 'synthetic.json')))['truth H0 = 73.0']
    M3 = json.load(open(os.path.join(HERE, 'rehearsal.json')))['best (flag 0)']['two_parameter']['M']
    for s in S:
        s['dr4'] = D.get(s['dr3']['source_id']) if s['dr3'] else None

    def take(cond, bias=True):
        rows = [s for s in S if cond(s) and s['dr4'] and s['dr4']['parallax'] is not None and (not bias or s['dr4']['tentative_parallax_bias'] is not None)]
        plx = np.array([s['dr4']['parallax'] - (s['dr4']['tentative_parallax_bias'] if bias else 0.0) for s in rows])
        return rows, arr(rows), plx, np.array([s['dr4']['parallax_error'] for s in rows])

    prim = lambda s: s['flag'] == 0 and s['pi_EDR3'] is not None
    rows, a, p, e = take(prim)
    r = fit(a, p, e); v = verdict(r['M'], r['M_err'], M3)
    dM = r['M'] - M3
    out = dict(rule='Workbench section 243 (cepheiddr4), frozen before any DR4 value of these stars was read', config=CFG,
               n_sample=len([s for s in S if prim(s)]), n_used=len(rows), missing=[s['name'] for s in S if prim(s) and s not in rows],
               M_DR3_same_code=M3, primary=r, verdict=v, dM=float(dM), dM_sd_synthetic=syn['dM_sd'],
               dM_null_mean_synthetic=syn['dM_mean'], z_dM=float((dM - syn['dM_mean']) / syn['dM_sd']), variants={})
    var = out['variants']
    var['inflate 1.0'] = fit(a, p, e, inflate=1.0); var['inflate 1.3'] = fit(a, p, e, inflate=1.3)
    var['no prior on zp'] = fit(a, p, e, zp_prior=0.0); var['one parameter (zp = 0)'] = fit(a, p, e, zp_fixed=0.0)
    _, a2, p2, e2 = take(prim, bias=False); var['raw DR4 parallax, zp free, no prior'] = fit(a2, p2, e2, zp_prior=0.0)
    _, a3, p3, e3 = take(lambda s: s['flag'] in (0, 2) and s['pi_EDR3'] is not None); var['with S Vul and SV Vul'] = fit(a3, p3, e3)
    _, a4, p4, e4 = take(lambda s: s['dr4'] is not None and s['dr4']['astrometric_gof_al'] is not None and s['dr4']['astrometric_gof_al'] <= 12.5)
    var['DR4 own selection (all 74, DR4 GOF <= 12.5)'] = fit(a4, p4, e4)
    _, a5, p5, e5 = take(lambda s: prim(s) and s['dr4'] is not None and s['dr4']['ruwe'] is not None and s['dr4']['ruwe'] < 1.4)
    var['primary with DR4 RUWE < 1.4'] = fit(a5, p5, e5)
    for k in var:
        var[k]['H0'] = h0_from(var[k]['M'], M3, CFG['H0_R21'])
    out['per_star'] = [dict(name=s['name'], dr3=s['dr3']['source_id'], dr4=s['dr4']['source_id'], G=s['dr4']['phot_g_mean_mag'],
                            plx_dr4=s['dr4']['parallax'], bias=s['dr4']['tentative_parallax_bias'], e_dr4=s['dr4']['parallax_error'],
                            ruwe=s['dr4']['ruwe'], gof=s['dr4']['astrometric_gof_al'], pi_EDR3=s['pi_EDR3'], e_EDR3=s['e_pi_EDR3'],
                            pi_phot_M3=float(pi_phot(M3, arr([s]))[0])) for s in rows]
    json.dump(out, open(os.path.join(HERE, 'results.json'), 'w'), indent=1)
    print(json.dumps({k: out[k] for k in ('n_used', 'missing', 'primary', 'verdict', 'dM', 'dM_sd_synthetic', 'z_dM')}, indent=1))
    for k, x in var.items():
        print(k, round(x['M'], 4), round(x['M_err'], 4), round(x.get('zp_uas', 0), 1), round(x['H0'], 2), x['n'])


if __name__ == '__main__':
    {'sample': sample, 'rehearse': rehearse, 'synthetic': synthetic, 'run': run}[sys.argv[1]]()
