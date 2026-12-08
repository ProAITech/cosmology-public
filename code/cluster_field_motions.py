# -*- coding: utf-8 -*-
"""Workbench Entry 219 (a calculation, no frozen rule): are cluster fields as strong as the gas motions XRISM measures?

Entry 176 measured the field at 0.75 R500 of eRASS1 clusters from the Faraday-rotation excess: B = 2.02 uG (68% 1.70-2.35) for a
reversal length Lambda = 10 kpc and B ~ n_e^0.5, with plasma beta (thermal over magnetic pressure) 10.8; the rotation fixes B^2 Lambda,
so beta ~ Lambda.  Its coherence checks bound Lambda below 117 kpc and above about 16-18 kpc for the median polarized source (7-8 kpc
for 2" emission).  XRISM measures the gas motions as a kinetic-to-thermal pressure share f = rho sigma_los^2 / P_th:
  Abell 2029: non-thermal pressure at most 2% of the total out to R2500 (670 kpc, about 0.5 R500) (XRISM Collaboration 2025);
  Coma centre: sigma_z = 208 +- 12 km/s, f = 3.1 +- 0.4% (XRISM Collaboration 2025);
  simulations predict f rising outward; 10% is used here as an outskirts value of that kind (illustrative, not a measurement).
Relations (gamma = 5/3, isotropic motions): sigma_3D^2 = 3 sigma_los^2, c_s^2 = gamma P/rho, v_A^2 = B^2/(4 pi rho):
  M_A = sigma_3D / v_A = sqrt(1.5 f beta);  E_B / E_kin = (B^2/8pi) / (1.5 rho sigma_los^2) = 1 / M_A^2.
A turbulent dynamo saturates with E_B / E_kin of order 0.1-0.5; E_B/E_kin <= 0.5 needs Lambda >= 2 / (1.5 f beta_per_kpc).
Coma's centre, where both are measured: B0 = 4.7 uG (Bonafede et al. 2010, with eta = 0.5), n_e0 = 3.44e-3 cm^-3, kT = 8.2 keV.
Reads entries/176-cluster-faraday-profile/hydrostatic.json, model_errors.json and coherence2.json.  Writes code/cluster_field_motions.json.
Run from code/:  ../.venv/bin/python -I cluster_field_motions.py
"""
import json, math, os
HERE = os.path.dirname(os.path.abspath(__file__)); E176 = os.path.join(HERE, '..', 'entries', '176-cluster-faraday-profile')
H = json.load(open(os.path.join(E176, 'hydrostatic.json'))); ME = json.load(open(os.path.join(E176, 'model_errors.json')))
C2 = json.load(open(os.path.join(E176, 'coherence2.json')))
rows = [r for r in H['rows'] if r['eta'] == 0.5]
beta10 = [r['beta'] for r in rows if r['lambda_kpc'] == 10.0][0]; bpk = beta10 / 10.0          # beta per kpc of Lambda
B10 = ME['fits']['eta_0.5']['corrected']['B_0p75']; B68 = ME['fits']['eta_0.5']['corrected']['B_0p75_68']
beta_range10 = [beta10 * (B10 / B68[1]) ** 2, beta10 * (B10 / B68[0]) ** 2]
lam_lo = C2['sizes']['lambda_at_least_kpc_median_source']; lam_hi = 117.2
F = dict(A2029_le=0.02, Coma_centre=0.031, outskirts_illustrative=0.10)


def MA(f, lam, bpk=bpk):
    return math.sqrt(1.5 * f * bpk * lam)


out = dict(beta_at_10kpc=beta10, beta_per_kpc=bpk, beta_range_at_10kpc_68=beta_range10, B_0p75_10kpc=B10, B_68=B68,
           lambda_lower_median_source=lam_lo, lambda_upper=lam_hi, f=F, grid={}, lambda_equipartition={}, lambda_for_dynamo_ratio_0p5={})
for k, f in F.items():
    out['grid'][k] = [[lam, MA(f, lam), 1 / MA(f, lam) ** 2] for lam in (7, 10, 17, 30, 60, 117.2)]
    out['lambda_equipartition'][k] = 1.0 / (1.5 * f * bpk)                    # M_A = 1
    out['lambda_for_dynamo_ratio_0p5'][k] = 2.0 / (1.5 * f * bpk)              # E_B/E_kin = 0.5
# Coma centre
n0, kT, B0 = 3.44e-3, 8.2 * 1.602e-9, 4.7e-6
P_th = 1.93 * n0 * kT; P_B = B0 ** 2 / (8 * math.pi); beta_c = P_th / P_B
mu_e, mp = 1.17, 1.6726e-24; rho = mu_e * mp * n0; sig = 208e5
f_c = rho * sig ** 2 / P_th; vA = B0 / math.sqrt(4 * math.pi * rho); cs = math.sqrt(5 / 3 * P_th / rho)
out['coma_centre'] = dict(beta=beta_c, f_from_sigma=f_c, M_A=math.sqrt(3) * sig / vA, E_B_over_E_kin=P_B / (1.5 * rho * sig ** 2),
                          v_A_kms=vA / 1e5, c_s_kms=cs / 1e5, M_3D=math.sqrt(3) * sig / cs)
# Alfven speed at 0.75 R500 relative to sound speed, Lambda = 10 kpc
out['vA_over_cs_10kpc'] = math.sqrt(2 / (5 / 3 * beta10))
json.dump(out, open(os.path.join(HERE, 'cluster_field_motions.json'), 'w'), indent=1)
print(json.dumps({k: v for k, v in out.items() if k != 'grid'}, indent=1))
for k, g in out['grid'].items():
    print(k, [(lam, round(m, 2), round(r, 2)) for lam, m, r in g])
