# -*- coding: utf-8 -*-
"""Dated note in Workbench section 239 (8 December 2026): a second halo measurement, toward Mkn 501, set beside Entry 239's.

Sotomayor Webar, Abed & Horns (arXiv:2509.11996, revised 24 November 2026; Workbench ref. 754) find extended cascade emission around
Mkn 501 (z = 0.034) at >= 5 sigma in 14 years of Fermi-LAT data: B_rms = 1.5 (+2.0, -1.3) fG with coherence length 10 (+490, -5) kpc
(statistical), and 1.5 (+8.5, -1.1) fG at fixed 10 kpc with instrumental systematics.  Entry 239 used the 2026 jet-aligned stack
(Zhang, Chen & Errando, ref. 692): 2.8e-16 G (99% 0.9-8.9e-16) for a field coherent over 1 Mpc.
 1. Same footing.  For lambda < D_e the halo depends on B sqrt(lambda / D_e) (Neronov & Semikoz 2009), so the Mkn 501 field read
    for coherence >= D_e is B sqrt(lambda / D_e).  The Fermi-LAT halo photons of 1-10 GeV come from pairs of about 1.1-3.6 TeV
    (E_gamma ~ 0.77 GeV (E_e / TeV)^2), whose cooling length D_e = 3 (m_e c^2)^2 / (4 sigma_T u_CMB E_e) is 0.10-0.32 Mpc.
 2. Against the Hubble-tension field.  Entry 239's 5-10 pG comoving field gives 1.7-10 pG in voids (1 + delta = 0.2-1).  At the
    measured coherence length the Mkn 501 field is at most 10 fG (systematics).  B scales as lambda^(-1/2) at fixed halo, so the
    void field could reach 1.7 pG only for lambda below 10 kpc x (10 fG / 1.7 pG)^2.
Run from code/:  python3 void_halo_mkn501.py   (writes void_halo_mkn501.json)
"""
import json
import numpy as np

me_c2 = 8.187e-7                                     # erg
sigma_T, u_cmb, Mpc, TeV = 6.652e-25, 4.17e-13, 3.086e24, 1.602   # cm^2, erg/cm^3 (T = 2.725 K), cm, erg
E_gamma = np.array([1.0, 10.0])                       # GeV, Fermi-LAT halo photons
E_e = np.sqrt(E_gamma / 0.77)                         # TeV (E_gamma ~ 0.77 GeV (E_e/TeV)^2, the convention of Entry 239)
D_e = 3 * me_c2 ** 2 / (4 * sigma_T * u_cmb * E_e * TeV) / Mpc   # Mpc: 0.37 Mpc at 1 TeV
lam = 0.010                                           # Mpc, the paper's fixed coherence length
fac = np.sqrt(lam / D_e)                              # 1 GeV and 10 GeV ends
B10 = dict(best=1.5e-15, stat_lo=0.2e-15, stat_hi=3.5e-15, syst_lo=0.4e-15, syst_hi=10e-15)   # G at lambda = 10 kpc
eq = {k: [float(v * f) for f in fac] for k, v in B10.items()}   # field coherent beyond D_e that makes the same halo
zhang = dict(best=2.8e-16, lo99=0.9e-16, hi99=8.9e-16)
B_void = np.array([1.7e-12, 1.0e-11])                 # Entry 239: the 5-10 pG Hubble-tension field in voids
lam_needed_pc = 1e4 * (B10['syst_hi'] / B_void[0]) ** 2   # B sqrt(lambda) fixed by the halo, lambda < D_e
out = dict(E_e_TeV=E_e.tolist(), D_e_Mpc=D_e.tolist(), sqrt_lam_over_De=fac.tolist(), mkn501_at_10kpc_G=B10,
           mkn501_coherent_beyond_De_G=eq, zhang_2026_G=zhang,
           ratio_mkn501_best_to_zhang_best=[x / zhang['best'] for x in eq['best']],
           pmf_void_G=B_void.tolist(), pmf_over_mkn501_at_10kpc=dict(vs_best=(B_void / B10['best']).tolist(), vs_syst_hi=(B_void / B10['syst_hi']).tolist()),
           coherence_needed_for_1p7pG_pc=float(lam_needed_pc), banerjee_jedamzik_range_kpc=[0.1, 10.0])
json.dump(out, open('void_halo_mkn501.json', 'w'), indent=1)
print(json.dumps(out, indent=1))
