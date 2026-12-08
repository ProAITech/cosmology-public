"""Entry 176, after the fact (30 November 2026): what the measured cluster field does to hydrostatic masses.

No frozen rule; a calculation from Entry 176's own results.  Hydrostatic X-ray masses assume the gas is held up by its thermal
pressure alone.  A magnetic field that also pushes makes them come out low by the field's share of the total support.  With a
pressure ratio beta = P_th / P_B that is the same at every radius (Entry 176 found it the same across a factor of five in mass),
M_HE / M_true = 1 - s, with s = P_B / (P_th + P_B) = 1 / (1 + beta) if the field acts as a pressure B^2/8pi.  A field tangled
isotropically on scales well below the radius exerts on average an isotropic pressure B^2/24pi (its tension cancels two thirds),
so then s = 1 / (1 + 3 beta).

Inputs (Entry 176, files in this folder):
  model.json        beta at 0.75 R500 for the median cluster and a 10 kpc reversal length, three field-density indices eta
  coherence2.json   the 95% upper bound on the reversal length from pairs of components of the same source (117 kpc)
  B scales as Lambda^-1/2 (Entry 176), so beta scales as Lambda; the lower end, Lambda = 7 kpc, is the size bound of coherence.py.
Compared with:
  Planck 2015 SZ counts with the CMB's cosmology: 1 - b = 0.58 +- 0.04 (Planck Collaboration XXIV 2016)
  X-COP: total non-thermal pressure at R500 from the gas fraction, median 5.9% (Eckert et al. 2019, A&A 621, A40; Entry 118)
Run from the repository root:  .venv/bin/python -I entries/176-cluster-faraday-profile/hydrostatic.py   (writes hydrostatic.json)
"""
import json
import os

HERE = os.path.dirname(os.path.abspath(__file__))
model = json.load(open(os.path.join(HERE, 'model.json')))
coh = json.load(open(os.path.join(HERE, 'coherence2.json')))
LAM_REF, LAM_LO = 10.0, 7.0
LAM_HI = coh['pairs']['lambda_upper_kpc_95']

rows = []
for f in model['field']['fits']:
    b10 = f['plasma_beta_at_0p75_R500']
    for lam in (LAM_LO, LAM_REF, 30.0, LAM_HI):
        beta = b10 * lam / LAM_REF
        rows.append(dict(eta=f['eta'], lambda_kpc=round(lam, 1), B_uG=f['B_at_0p75_R500'] * (LAM_REF / lam) ** 0.5, beta=beta,
                         share_pressure=1 / (1 + beta), share_tangled=1 / (1 + 3 * beta)))
smax = max(r['share_pressure'] for r in rows)
smin = min(r['share_tangled'] for r in rows)
ref = [r for r in rows if r['eta'] == 0.5 and r['lambda_kpc'] == LAM_REF][0]
# the reversal length at which the field's pressure share equals X-COP's whole non-thermal share (eta = 0.5, full pressure)
xcop = 0.059
beta_x = 1 / xcop - 1
lam_x = LAM_REF * beta_x / ref['beta']
planck_b, planck_err = 1 - 0.58, 0.04
out = dict(note=__doc__.strip().split('\n')[0], rows=rows,
           share_range=[smin, smax],
           reference=dict(eta=0.5, lambda_kpc=LAM_REF, beta=ref['beta'], share_pressure=ref['share_pressure'], share_tangled=ref['share_tangled']),
           planck_needed_bias=planck_b,
           largest_field_bias=smax,
           largest_field_plus_xcop=smax + xcop,
           sigma_from_planck_needed=(planck_b - (smax + xcop)) / planck_err,
           xcop_total_nonthermal_R500=xcop,
           lambda_where_field_alone_equals_xcop_kpc=lam_x)
json.dump(out, open(os.path.join(HERE, 'hydrostatic.json'), 'w'), indent=1)
for r in rows:
    print('eta %.1f  Lambda %6.1f kpc  B %.2f uG  beta %6.1f  share %5.1f%% (pressure)  %4.1f%% (tangled)' % (
        r['eta'], r['lambda_kpc'], r['B_uG'], r['beta'], 100 * r['share_pressure'], 100 * r['share_tangled']))
print('field share of support at 0.75 R500: %.1f%% to %.1f%%' % (100 * smin, 100 * smax))
print('largest field bias + X-COP total: %.3f against the %.2f +- %.2f the 2015 counts needed (%.1f sigma short)' % (
    smax + xcop, planck_b, planck_err, out['sigma_from_planck_needed']))
print('field alone equals X-COP total non-thermal share when Lambda = %.1f kpc (eta 0.5, full pressure)' % lam_x)
