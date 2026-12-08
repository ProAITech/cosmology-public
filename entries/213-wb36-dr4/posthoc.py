# -*- coding: utf-8 -*-
"""Workbench Entry 213, post hoc (after the frozen result; nothing here changes the decision).
Three questions about the 36 clean pairs of Chae et al. (2026), using Gaia DR4 alone where it can stand on its own:
 (a) Size of the pulls.  For each clean star with a DR4 acceleration solution (nss_acceleration_astro), the acceleration in
     km/s per year, a = 4.74047 |acc| / parallax, and the least orbital speed of the star it implies if the companion's period is
     at least the DR4 baseline T = 5.5 yr (circular orbit: v = a P / 2 pi), compared with the speed the pair exceeds escape by.
 (b) Radial velocities.  DR4 radial velocities give each pair an independent v_r = RV_A - RV_B (66 months of RVS spectra),
     compared with the authors' v_r (Zenodo table, before their gravitational-redshift and convective-blueshift correction;
     both are raw spectroscopic differences).  For the four pairs faster than escape the 3D speed is recomputed with the
     DR4 v_r plus the authors' own gravitational-redshift and convective-blueshift correction for that pair (their corrected table
     minus their uncorrected one), with the sky-plane speed and escape speed of their corrected table.
 (d) For HD 189760, the star in one of the two named systems with a DR4 acceleration: the speed a companion of mass m gives it,
     v = G^(1/4) a^(1/4) m^(3/4) / sqrt(M + m), and the period, for the sky-plane acceleration (a lower bound on the true one).
 (c) Proper motions.  The sky-plane relative speed v_p = 4.74047 |mu_A - mu_B| d_A from DR4 against the same formula on the
     DR3 values in the authors' table (no perspective correction in either, so the formula cancels in the difference).
Data: entries/213-wb36-dr4/wb36_sample.json and results.json; data/chae2026-wb36/gaia_purewb_3D_valueadded_basic75.csv and
..._basic75_corrected.csv
(Zenodo doi:10.5281/zenodo.22803893, README); Gaia DR4 through https://gea.esac.esa.int/tap-server/tap/sync.
Run from the repository root:  .venv/bin/python -I entries/213-wb36-dr4/posthoc.py   (writes posthoc.json)
"""
import csv, io, json, math, os, time, urllib.parse, urllib.request
HERE = os.path.dirname(os.path.abspath(__file__)); ROOT = os.path.abspath(os.path.join(HERE, '..', '..'))
TAP = 'https://gea.esac.esa.int/tap-server/tap/sync'
K = 4.74047
T_BASE = 5.5


def tap(q):
    data = urllib.parse.urlencode(dict(REQUEST='doQuery', LANG='ADQL', FORMAT='csv', QUERY=q)).encode()
    for k in range(4):
        try:
            with urllib.request.urlopen(urllib.request.Request(TAP, data=data), timeout=120) as r:
                return list(csv.DictReader(io.StringIO(r.read().decode())))
        except Exception as e:                                 # noqa: BLE001
            err = e; time.sleep(5 * (k + 1))
    raise SystemExit('TAP failed: %s' % err)


f = lambda x: float(x) if x not in (None, '') else None
S = json.load(open(os.path.join(HERE, 'wb36_sample.json'), encoding='utf-8'))
R = json.load(open(os.path.join(HERE, 'results.json'), encoding='utf-8'))
F = R['stars']; P = {p['id']: p for p in R['pairs']}
Z = {(r['source_id_A'], r['source_id_B']): r for r in csv.DictReader(open(os.path.join(ROOT, 'data', 'chae2026-wb36', 'gaia_purewb_3D_valueadded_basic75.csv'), encoding='utf-8'))}
ZC = {(r['source_id_A'], r['source_id_B']): r for r in csv.DictReader(open(os.path.join(ROOT, 'data', 'chae2026-wb36', 'gaia_purewb_3D_valueadded_basic75_corrected.csv'), encoding='utf-8'))}
m = {F[s]['dr4']: s for s in F}
ids4 = ','.join(m)
G = {}
for r in tap(f"SELECT source_id, parallax, pmra, pmdec, pmra_error, pmdec_error, radial_velocity, radial_velocity_error, rv_nb_transits, "
             f"rv_renormalised_gof, grvs_mag FROM gaiadr4.gaia_source WHERE source_id IN ({ids4})"):
    G[m[r['source_id']]] = {k: f(v) for k, v in r.items() if k != 'source_id'}
ACC = {}
for r in tap(f"SELECT source_id, solution_type, parallax, pmra, pmdec, acceleration_ra, acceleration_dec, acceleration_ra_error, "
             f"acceleration_dec_error, significance FROM gaiadr4.nss_acceleration_astro WHERE source_id IN ({ids4})"):
    ACC[m[r['source_id']]] = {k: (v if k == 'solution_type' else f(v)) for k, v in r.items() if k != 'source_id'}
NSSPM = {}
for t in ('nss_two_body_orbit', 'nss_two_body_orbit_supp', 'nss_acceleration_astro_supp'):
    for r in tap(f"SELECT source_id, parallax, pmra, pmdec, pmra_error, pmdec_error FROM gaiadr4.{t} WHERE source_id IN ({ids4})"):
        NSSPM.setdefault(m[r['source_id']], {k: f(v) for k, v in r.items() if k != 'source_id'})

out = dict(accelerations=[], rv=[], pm=[], escapers=[])
for o in S:
    if not o['clean']:
        continue
    z = Z[(o['A'], o['B'])]; zc = ZC[(o['A'], o['B'])]
    vesc = math.sqrt(2) * f(zc['vc[km/s]']); v = f(zc['v[km/s]']); vp = f(zc['vp[km/s]']); vr = f(zc['vr[km/s]'])
    corr = f(zc['vr[km/s]']) - f(z['vr[km/s]'])
    for s in (o['A'], o['B']):
        if s in ACC:
            a = ACC[s]; acc = math.hypot(a['acceleration_ra'], a['acceleration_dec']); ae = math.hypot(a['acceleration_ra_error'], a['acceleration_dec_error'])
            akms = K * acc / a['parallax']
            out['accelerations'].append(dict(pair=o['id'], star=s, named=o['named'], solution_type=a['solution_type'], acc_mas_yr2=round(acc, 4),
                acc_err=round(ae, 4), acc_kms_per_yr=round(akms, 4), v_orb_min_kms=round(akms * T_BASE / (2 * math.pi), 3),
                pair_excess_over_escape_kms=round(v - vesc, 3), significance=a['significance']))
    # (b) radial velocities
    gA, gB = G.get(o['A'], {}), G.get(o['B'], {})
    rvA, rvB = gA.get('radial_velocity'), gB.get('radial_velocity')
    if rvA is not None and rvB is not None:
        e = math.hypot(gA['radial_velocity_error'], gB['radial_velocity_error'])
        auth = f(z['RV_A[km/s]']) - f(z['RV_B[km/s]'])
        ea = math.hypot(f(z['RV_A_err[km/s]']), f(z['RV_B_err[km/s]']))
        out['rv'].append(dict(pair=o['id'], vr_dr4=round(rvA - rvB, 3), err_dr4=round(e, 3), vr_authors_raw=round(auth, 3), err_authors=round(ea, 3),
                              z=round((rvA - rvB - auth) / math.hypot(e, ea), 2), grvs=(gA.get('grvs_mag'), gB.get('grvs_mag'))))
    # (c) proper motions
    def pm(s, g):
        if g.get('pmra') is not None:
            return g['pmra'], g['pmdec'], g['pmra_error'], g['pmdec_error']
        if s in NSSPM:
            n = NSSPM[s]; return n['pmra'], n['pmdec'], n['pmra_error'], n['pmdec_error']
        if s in ACC:
            a = ACC[s]; return a['pmra'], a['pmdec'], None, None
        return None
    pA, pB = pm(o['A'], gA), pm(o['B'], gB)
    d = f(z['d_A[pc]']) / 1000.0
    vp3 = K * math.hypot(f(z['pmra_A[mas/yr]']) - f(z['pmra_B[mas/yr]']), f(z['pmdec_A[mas/yr]']) - f(z['pmdec_B[mas/yr]'])) * d
    vp4 = K * math.hypot(pA[0] - pB[0], pA[1] - pB[1]) * d if pA and pB else None
    out['pm'].append(dict(pair=o['id'], vp_dr3=round(vp3, 4), vp_dr4=round(vp4, 4) if vp4 is not None else None, vp_authors=vp,
                          from_nss=[s for s in (o['A'], o['B']) if G.get(s, {}).get('pmra') is None]))
    if v > vesc:
        rvrow = [x for x in out['rv'] if x['pair'] == o['id']]
        v4 = math.hypot(vp, rvrow[0]['vr_dr4'] + corr) if rvrow else None
        vp4b = out['pm'][-1]['vp_dr4']
        out['escapers'].append(dict(pair=o['id'], named=o['named'], v_over_vesc=round(v / vesc, 3), vp=vp, vr_authors_corrected=vr, authors_correction=round(corr, 3),
                                    vr_authors_raw=round(f(z['RV_A[km/s]']) - f(z['RV_B[km/s]']), 3), vesc=round(vesc, 3),
                                    vr_dr4=rvrow[0]['vr_dr4'] if rvrow else None, vr_dr4_err=rvrow[0]['err_dr4'] if rvrow else None,
                                    v_over_vesc_with_dr4_vr=round(v4 / vesc, 3) if v4 else None,
                                    vp_dr3_formula=out['pm'][-1]['vp_dr3'], vp_dr4_formula=vp4b,
                                    flagged=P[o['id']]['flagged']))
# (d) HD 189760's companion
G_SI, MSUN, YR, AU = 6.674e-11, 1.989e30, 3.15576e7, 1.496e11
for x in out['accelerations']:
    if x['named']:
        o = [s for s in S if s['id'] == x['pair']][0]; zc = ZC[(o['A'], o['B'])]
        M = f(zc['M_B[Msun]']) if x['star'] == o['B'] else f(zc['M_A[Msun]'])
        a = x['acc_kms_per_yr'] * 1e3 / YR
        rows = []
        for mc in (0.02, 0.05, 0.1, 0.2, 0.5):
            r = math.sqrt(G_SI * mc * MSUN / a)
            v = (G_SI ** 0.25) * (a ** 0.25) * ((mc * MSUN) ** 0.75) / math.sqrt((M + mc) * MSUN)
            P = 2 * math.pi * math.sqrt(r ** 3 / (G_SI * (M + mc) * MSUN)) / YR
            rows.append(dict(m_msun=mc, r_au=round(r / AU, 1), v_star_kms=round(v / 1e3, 3), period_yr=round(P, 1),
                             sep_arcsec=round(r / AU / f(zc['d_B[pc]'] if x['star'] == o['B'] else zc['d_A[pc]']), 3)))
        out['companion_' + x['star']] = dict(star_mass_msun=M, rows=rows, excess_over_escape_kms=round(f(zc['v[km/s]']) - math.sqrt(2) * f(zc['vc[km/s]']), 3))
zs = [x['z'] for x in out['rv']]
out['rv_summary'] = dict(n=len(zs), median_abs_z=sorted(abs(x) for x in zs)[len(zs) // 2] if zs else None, n_abs_z_gt3=sum(abs(x) > 3 for x in zs),
                         median_err_dr4=sorted(x['err_dr4'] for x in out['rv'])[len(zs) // 2] if zs else None)
dv = [x['vp_dr4'] - x['vp_dr3'] for x in out['pm'] if x['vp_dr4'] is not None]
out['pm_summary'] = dict(n=len(dv), median_change=sorted(dv)[len(dv) // 2], max_abs_change=max(abs(x) for x in dv))
json.dump(out, open(os.path.join(HERE, 'posthoc.json'), 'w', encoding='utf-8'), indent=1, ensure_ascii=False)
print(json.dumps(dict(accelerations=out['accelerations'], escapers=out['escapers'], rv_summary=out['rv_summary'], pm_summary=out['pm_summary'],
                      companion={k: v for k, v in out.items() if k.startswith('companion_')}), indent=1, ensure_ascii=False))
print('rv |z|>3:', [x for x in out['rv'] if abs(x['z']) > 3])
