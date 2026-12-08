"""Workbench Entry 213: do the 36 wide binaries hide companions?  Gaia DR4's binary and acceleration solutions for the sample of
Chae et al. (2026), which reads gamma = 1.60 from it, against Saad & Ting's Newtonian reading of the same pairs.

Entry 114 showed that hidden companions in about a third of the pairs reproduce both the 60% boost and the stars faster than
escape; the authors screened with speckle imaging, repeated radial velocities and Hipparcos-Gaia proper motions.  Gaia DR4 adds
66 months of epoch astrometry and spectroscopy: orbits, accelerations, non-linear radial velocities and resolved pairs.
Flag (Entry 114's, unchanged): a star is flagged if its DR4 counterpart (the nearest DR4 source listed for its DR3 id in
gaiadr4.dr3_neighbourhood) appears in any of nss_two_body_orbit, nss_acceleration_astro, nss_non_linear_spectro,
nss_multiple_orbits, nss_vim_fl, rvs_two_body_orbit, nss_two_body_orbit_supp, nss_acceleration_astro_supp,
nss_multiple_orbits_supp; or is in nss_resolved_pair(_supp) with any source other than its wide partner; or has RUWE > 1.2 in
gaiadr4.gaia_source.  A pair is flagged if either star is.  A star with no DR4 counterpart counts as not flagged and is listed.
Decision (frozen in Workbench section 213):  N = flagged pairs among the 36 clean pairs.
  N >= 12 (a third or more): DR4 finds companions in a third of the clean pairs, the contamination Entry 114 showed can make
          the boost.
  N <= 6: DR4 does not find companions in a third of the pairs (a third would give 6 or fewer about 2% of the time); the
          contamination reading then needs companions DR4 cannot see, with periods of centuries.
  otherwise: some contamination; unresolved for the boost.
  And, separately: each of the two systems the paper says dominate its anomaly (TYC 259-236-1/906-1, HD 189739/189760) is
  reported as flagged or not; a flagged one is a system whose escape-speed excess DR4 can explain.
Reported, not deciding: the 39 pairs the authors rejected (their flag rate against the clean pairs'); RUWE > 1.4 in place of
1.2; radial-velocity variability (rv_renormalised_gof > 4 with rv_nb_transits >= 10; has_systemic_rv; rv_assumed_sb2); the four
clean pairs faster than escape at their projected separation; Entry 114's rate among 49,940 Gaia wide binaries, 11.5% of pairs.
Mode 'dr3' (rehearsal, run before the rule): the same flag from Gaia DR3's tables (four NSS tables, RUWE > 1.2), to check the
code on values the authors could already see.

Data: entries/213-wb36-dr4/wb36_sample.json (from sample.py); Gaia DR3 and DR4 through the ESA archive's TAP service,
      https://gea.esac.esa.int/tap-server/tap/sync (no download).
Run from the repository root:  .venv/bin/python -I entries/213-wb36-dr4/wb36_dr4.py dr3 | run
"""
import json, os, sys, time, urllib.parse, urllib.request, csv, io, math
HERE = os.path.dirname(os.path.abspath(__file__))
TAP = 'https://gea.esac.esa.int/tap-server/tap/sync'
NSS4 = ['nss_two_body_orbit', 'nss_acceleration_astro', 'nss_non_linear_spectro', 'nss_multiple_orbits', 'nss_vim_fl', 'rvs_two_body_orbit',
        'nss_two_body_orbit_supp', 'nss_acceleration_astro_supp', 'nss_multiple_orbits_supp']
PAIR4 = ['nss_resolved_pair', 'nss_resolved_pair_supp']
NSS3 = ['nss_two_body_orbit', 'nss_acceleration_astro', 'nss_non_linear_spectro', 'nss_vim_fl']
RUWE = 1.2


def tap(q):
    data = urllib.parse.urlencode(dict(REQUEST='doQuery', LANG='ADQL', FORMAT='csv', QUERY=q)).encode()
    for k in range(4):
        try:
            with urllib.request.urlopen(urllib.request.Request(TAP, data=data), timeout=120) as r:
                return list(csv.DictReader(io.StringIO(r.read().decode())))
        except Exception as e:                                 # noqa: BLE001
            err = e; time.sleep(5 * (k + 1))
    raise SystemExit('TAP failed: %s' % err)


def flags(ids, release):
    """ids: list of DR3 source ids (str).  Returns {dr3_id: dict(dr4_id, ruwe, in_tables, pair_with, rv...)}."""
    out = {i: dict(dr4=None, ruwe=None, tables=[], pairs=[]) for i in ids}
    lst = ','.join(ids)
    if release == 'dr4':
        nb = tap(f"SELECT dr3_source_id, source_id, angular_distance FROM gaiadr4.dr3_neighbourhood WHERE dr3_source_id IN ({lst})")
        best = {}
        for r in nb:
            d = float(r['angular_distance'] or 1e9)
            if r['dr3_source_id'] not in best or d < best[r['dr3_source_id']][1]:
                best[r['dr3_source_id']] = (r['source_id'], d)
        for k, (s4, d) in best.items():
            out[k]['dr4'] = s4; out[k]['match_mas'] = d
        m = {v['dr4']: k for k, v in out.items() if v['dr4']}
        ids4 = ','.join(m)
        for r in tap(f"SELECT source_id, ruwe, rv_renormalised_gof, rv_nb_transits, has_systemic_rv, rv_assumed_sb2, phot_g_mean_mag "
                     f"FROM gaiadr4.gaia_source WHERE source_id IN ({ids4})"):
            o = out[m[r['source_id']]]
            o.update(ruwe=float(r['ruwe']) if r['ruwe'] else None, rv_gof=float(r['rv_renormalised_gof']) if r['rv_renormalised_gof'] else None,
                     rv_n=int(r['rv_nb_transits']) if r['rv_nb_transits'] else 0, has_systemic_rv=r['has_systemic_rv'], rv_assumed_sb2=r['rv_assumed_sb2'],
                     g=float(r['phot_g_mean_mag']) if r['phot_g_mean_mag'] else None)
        for t in NSS4:
            for r in tap(f"SELECT DISTINCT source_id FROM gaiadr4.{t} WHERE source_id IN ({ids4})"):
                out[m[r['source_id']]]['tables'].append(t)
        for t in PAIR4:
            for r in tap(f"SELECT source_id, source_id_secondary FROM gaiadr4.{t} WHERE source_id IN ({ids4}) OR source_id_secondary IN ({ids4})"):
                for a, b in ((r['source_id'], r['source_id_secondary']), (r['source_id_secondary'], r['source_id'])):
                    if a in m:
                        out[m[a]]['pairs'].append(b)
        return out
    # DR3 rehearsal
    for r in tap(f"SELECT source_id, ruwe, phot_g_mean_mag FROM gaiadr3.gaia_source WHERE source_id IN ({lst})"):
        out[r['source_id']].update(dr4=r['source_id'], ruwe=float(r['ruwe']) if r['ruwe'] else None)
    for t in NSS3:
        for r in tap(f"SELECT DISTINCT source_id FROM gaiadr3.{t} WHERE source_id IN ({lst})"):
            out[r['source_id']]['tables'].append(t)
    return out


def pair_flag(S, F, pair_ids, ruwe=RUWE):
    """S: sample rows; F: flags; pair_ids: {dr4 id of A: dr4 id of B, ...} for partner exclusion."""
    res = []
    for o in S:
        st = []
        for a, b in ((o['A'], o['B']), (o['B'], o['A'])):
            fa, fb = F[a], F[b]
            why = []
            if fa['tables']:
                why.append('nss:' + '+'.join(sorted(set(fa['tables']))))
            others = [p for p in fa['pairs'] if p != fb['dr4']]
            if others:
                why.append('resolved pair with %d other' % len(set(others)))
            if fa['ruwe'] is not None and fa['ruwe'] > ruwe:
                why.append('ruwe %.2f' % fa['ruwe'])
            st.append(why)
        res.append(dict(id=o['id'], clean=o['clean'], named=o['named'], v_over_vesc_proj=round(o['v_over_vesc_proj'], 3),
                        flagged=bool(st[0] or st[1]), why_A=st[0], why_B=st[1],
                        no_counterpart=[x for x in (o['A'], o['B']) if not F[x]['dr4']]))
    return res


def decide(N):
    if N >= 12:
        return 'DR4 finds companions in a third or more of the clean pairs: contamination that can make the boost (Entry 114)'
    if N <= 6:
        return 'DR4 does not find companions in a third of the pairs: the contamination reading needs companions DR4 cannot see'
    return 'some contamination; unresolved for the boost'


def main(mode):
    S = json.load(open(os.path.join(HERE, 'wb36_sample.json'), encoding='utf-8'))
    ids = sorted({x for o in S for x in (o['A'], o['B'])})
    rel = 'dr4' if mode == 'run' else 'dr3'
    F = flags(ids, rel)
    P = pair_flag(S, F, None)
    clean = [p for p in P if p['clean']]; rej = [p for p in P if not p['clean']]
    N = sum(p['flagged'] for p in clean)
    out = dict(release=rel, n_stars=len(ids), counterparts=sum(1 for v in F.values() if v['dr4']), N_clean_flagged=N, n_clean=len(clean),
               N_rejected_flagged=sum(p['flagged'] for p in rej), n_rejected=len(rej), decision=decide(N) if rel == 'dr4' else 'rehearsal',
               named={p['named']: dict(flagged=p['flagged'], why_A=p['why_A'], why_B=p['why_B'], v_over_vesc_proj=p['v_over_vesc_proj'])
                      for p in clean if p['named']},
               escapers=[dict(id=p['id'], v=p['v_over_vesc_proj'], flagged=p['flagged'], why=p['why_A'] + p['why_B'])
                         for p in clean if p['v_over_vesc_proj'] > 1])
    if rel == 'dr4':
        P14 = pair_flag(S, F, None, ruwe=1.4)
        rv = lambda f: (f.get('rv_gof') or 0) > 4 and (f.get('rv_n') or 0) >= 10
        out['reported'] = dict(
            ruwe_1p4=dict(clean=sum(p['flagged'] for p in P14 if p['clean']), rejected=sum(p['flagged'] for p in P14 if not p['clean'])),
            rv_variable_pairs_clean=sum(1 for o in S if o['clean'] and (rv(F[o['A']]) or rv(F[o['B']]))),
            has_systemic_rv_pairs_clean=sum(1 for o in S if o['clean'] and ('true' in (str(F[o['A']].get('has_systemic_rv')).lower(), str(F[o['B']].get('has_systemic_rv')).lower()))),
            rv_assumed_sb2_pairs_clean=sum(1 for o in S if o['clean'] and ('true' in (str(F[o['A']].get('rv_assumed_sb2')).lower(), str(F[o['B']].get('rv_assumed_sb2')).lower()))),
            entry114_pair_rate=0.115)
    out['pairs'] = P
    out['stars'] = F
    json.dump(out, open(os.path.join(HERE, 'results.json' if rel == 'dr4' else 'rehearsal_dr3.json'), 'w'), indent=1)
    print(json.dumps({k: v for k, v in out.items() if k not in ('pairs', 'stars')}, indent=1))


if __name__ == '__main__':
    main(sys.argv[1] if len(sys.argv) > 1 else 'dr3')
