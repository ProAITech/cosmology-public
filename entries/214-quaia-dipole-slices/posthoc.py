# -*- coding: utf-8 -*-
"""Entry 214, post hoc (after the frozen result; nothing here changes the decision).  From results.json:
 (1) goodness of fit of each reading; (2) the scatter across slices of the two dipole components perpendicular to the CMB
 direction, which no reading predicts, against the quoted errors; (3) the decision quantities with the errors scaled by that
 scatter (the spread about the slices' mean perpendicular dipole; the chi2 about zero, which also counts a common offset, is
 reported); (4) the direction of the whole-sample and slice dipoles in Galactic coordinates, for every reported variant.
Run from the repository root:  .venv/bin/python -I entries/214-quaia-dipole-slices/posthoc.py   (writes posthoc.json)
"""
import json, math, os
import numpy as np
from scipy.stats import chi2
from astropy.coordinates import SkyCoord; import astropy.units as u
HERE = os.path.dirname(os.path.abspath(__file__))
R = json.load(open(os.path.join(HERE, 'results.json'), encoding='utf-8'))
P = R['primary']
ra0, de0 = math.radians(167.94190), math.radians(-6.94426)
ncmb = np.array([math.cos(de0) * math.cos(ra0), math.cos(de0) * math.sin(ra0), math.sin(de0)])


def gal(v):
    v = np.asarray(v); r = np.linalg.norm(v)
    c = SkyCoord(ra=math.degrees(math.atan2(v[1], v[0])) % 360 * u.deg, dec=math.degrees(math.asin(v[2] / r)) * u.deg).galactic
    return [round(float(c.l.deg), 1), round(float(c.b.deg), 1)]


ang = lambda a, b: round(math.degrees(math.acos(float(np.dot(a, b) / np.linalg.norm(a) / np.linalg.norm(b)))), 1)
e1 = np.cross(ncmb, [0, 0, 1]); e1 /= np.linalg.norm(e1); e2 = np.cross(ncmb, e1)
D = np.array([s['d'] for s in P['slices']]); e = np.array([s['e_par'] for s in P['slices']])
perp = np.stack([D @ e1, D @ e2], 1)
perp_chi2 = (perp / e[:, None]) ** 2
scale0 = float(math.sqrt(perp_chi2.sum() / perp_chi2.size))
scale = float(np.mean(perp.std(axis=0, ddof=1) / e.mean()))
h = P['hyp']
out = dict(
    fit=dict(chi2_fast=[h['chi2_fast'], 7, float(chi2.sf(h['chi2_fast'], 7))], chi2_add=[h['chi2_add'], 7, float(chi2.sf(h['chi2_add'], 7))],
             chi2_kin=[h['chi2_kin'], 8, float(chi2.sf(h['chi2_kin'], 8))]),
    perpendicular=dict(sd_over_err=[float(x) for x in perp.std(axis=0, ddof=1) / e.mean()], chi2_per_dof=[float(x) for x in perp_chi2.sum(0) / 8], error_scale=scale, scale_about_zero=scale0),
    scaled=dict(Delta=h['Delta'] / scale ** 2, a=h['a'], e_a=h['e_a'] * scale, a_sigma=h['a'] / (h['e_a'] * scale),
                p_kin=float(chi2.sf(h['chi2_kin'] / scale ** 2, 8)), k=h['k'], e_k=h['e_k'] * scale),
    directions=dict(primary_whole=dict(lb=gal(P['whole']['d']), to_cmb=ang(P['whole']['d'], ncmb), amp=P['whole']['amp']),
                    slices=[dict(z=[s['z1'], s['z2']], lb=gal(s['d']), to_cmb=ang(s['d'], ncmb), amp=s['amp']) for s in P['slices']],
                    variants={k: dict(lb=gal(v['whole']['d']), to_cmb=ang(v['whole']['d'], ncmb), amp=float(np.linalg.norm(v['whole']['d'])),
                                      d_par=v['whole']['d_par'], e_par=v['whole']['e_par']) for k, v in R['reported'].items()}))
json.dump(out, open(os.path.join(HERE, 'posthoc.json'), 'w', encoding='utf-8'), indent=1)
print(json.dumps(out, indent=1)[:2500])
