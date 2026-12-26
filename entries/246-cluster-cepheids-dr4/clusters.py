# -*- coding: utf-8 -*-
"""Entry 246 (in preparation): cluster parallaxes of the Cepheid hosts from Hunt & Reffert (2023) members.
Members: VizieR J/A+A/673/A114/members (CfA mirror), one file per cluster in data/hunt-reffert-2023/members_<name>.tsv (fetched
8 December 2026); clusters.tsv is the cluster table.  DR3 rehearsal: weighted mean of (Plx - Z_L21) against Riess et al. 2022's
Table 1, for membership and weighting choices fixed here before any DR4 value is read.
Run from the repository root:  .venv/bin/python -I entries/246-cluster-cepheids-dr4/clusters.py rehearse"""
import json, os, sys
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); ROOT = os.path.abspath(os.path.join(HERE, '..', '..'))
sys.path.insert(0, HERE); import l21, fit as F  # noqa: E402
HOST = {'CG-CAS': 'Berkeley_58', 'DL-CAS': 'NGC_129', 'RS-ORI': 'FSR_0951', 'CV-MON': 'vdBergh_1', 'WX-PUP': 'UBC_231',
        'CS-VEL': 'Ruprecht_79', 'XZ-CAR': 'NGC_3496', 'V-CEN': 'NGC_5662', 'TW-NOR': 'Lynga_6', 'V340-NOR': 'NGC_6067',
        'S-NOR': 'NGC_6087', 'U-SGR': 'IC_4725', 'V367-SCT': 'NGC_6649', 'SV-VUL': 'UBC_130', 'X-VUL': 'UBC_129', 'CF-CAS': 'NGC_7790'}


def members(name):
    L = [l.rstrip('\n').split('\t') for l in open(os.path.join(ROOT, 'data', 'hunt-reffert-2023', f'members_{name}.tsv')) if l.strip() and not l.startswith('#')]
    hdr = [h.strip() for h in L[0]]; rows = [r for r in L[3:] if len(r) == len(hdr)]
    col = lambda k: [r[hdr.index(k)].strip() for r in rows]
    f = lambda k: np.array([float(x) if x else np.nan for x in col(k)])
    return dict(id=np.array([int(x) for x in col('GaiaDR3')]), inrt=np.array([x == 'True' for x in col('inrt')]), prob=f('Prob'),
                ra=f('RA_ICRS'), dec=f('DE_ICRS'), plx=f('Plx'), eplx=f('e_Plx'), pscol=f('pscol'), solved=f('Solved').astype(int),
                elat=f('ELAT'), nueff=f('nueff'), ruwe=f('RUWE'), g=f('Gmag'))


def mean_plx(m, sel, w_pow=2, zp=True):
    p = m['plx'] - (l21.zpt(m['g'], m['nueff'], m['pscol'], m['elat'], m['solved']) if zp else 0.0)
    w = 1.0 / m['eplx'] ** w_pow; s = sel & np.isfinite(p) & np.isfinite(w)
    mu = float((w[s] * p[s]).sum() / w[s].sum())
    e = float(np.sqrt((w[s] ** 2 * m['eplx'][s] ** 2).sum()) / w[s].sum())
    return mu, e, int(s.sum())


SELECTIONS = {
    'all members': lambda m: np.ones(len(m['plx']), bool),
    'in tidal radius': lambda m: m['inrt'],
    'in tidal radius, prob>=0.5': lambda m: m['inrt'] & (m['prob'] >= 0.5),
    'in tidal radius, prob>=0.7, RUWE<1.4': lambda m: m['inrt'] & (m['prob'] >= 0.7) & (m['ruwe'] < 1.4),
    'in tidal radius, RUWE<1.4, G>=10': lambda m: m['inrt'] & (m['ruwe'] < 1.4) & (m['g'] >= 10),
}


def rehearse():
    ce = F.tables(); out = {}
    for sname, sf in SELECTIONS.items():
        for wp in (1, 2):
            d = []; rows = {}
            for c, cl in HOST.items():
                m = members(cl); mu, e, n = mean_plx(m, sf(m) & (m['g'] >= 9), wp)
                d.append(mu - ce[c]['plx']); rows[c] = dict(ours=round(mu * 1e3, 1), riess=round(ce[c]['plx'] * 1e3, 1), n=n, n_riess=ce[c]['n'])
            d = np.array(d) * 1e3
            out[f'{sname} | weights 1/e^{wp}'] = dict(mean_diff_uas=round(float(d.mean()), 2), rms_diff_uas=round(float(np.sqrt((d ** 2).mean())), 2),
                                                       max_abs=round(float(np.abs(d).max()), 1), rows=rows)
    best = min(out, key=lambda k: out[k]['rms_diff_uas'])
    summary = {k: (v['mean_diff_uas'], v['rms_diff_uas'], v['max_abs']) for k, v in out.items()}
    json.dump(dict(summary=summary, best=best, detail=out[best]), open(os.path.join(HERE, 'rehearsal_clusters.json'), 'w'), indent=1)
    for k, v in summary.items():
        print(k.ljust(55), v)
    print('best:', best); print(json.dumps(out[best]['rows'], indent=0)[:2500])


if __name__ == '__main__':
    {'rehearse': rehearse}[sys.argv[1]]()
