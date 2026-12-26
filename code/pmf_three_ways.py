# -*- coding: utf-8 -*-
"""Workbench Entry 239: one primordial field for the Hubble tension, the clusters and the voids?  A calculation, no frozen rule.

The claim: Jedamzik, Pogosian & Abel (2025, Nature Astronomy 10, 317; arXiv:2503.09599; Workbench ref. 58) prefer a non-helical
primordial field with a Batchelor spectrum of present-day total strength 5-10 pG (1.8 sigma Planck + DESI, 3 sigma with SH0ES) and
write that this 'aligns closely with' what cluster fields need to be 'entirely primordial, without additional dynamo amplification',
citing Banerjee & Jedamzik (2003, PRL 91, 251301), whose 4 pG rests on collapse simulations (Dolag, Bartelmann & Lesch 2002).
Three checks against numbers the inquiry has measured or adopted:
 1. Clusters.  Flux-frozen compression B = B0 (1+z)^2 (n / n_mean(z))^(2/3) of the comoving field into Entry 176's median cluster
    gas at 0.75 R500 (beta model, n0 = 2.468e-3 cm^-3, r_c = 0.2 R500: entries/176-cluster-faraday-profile/model.json) at the
    sample's median z = 0.295 (results.json), against the measured field there: 2.02 uG (68% 1.70-2.35; Entry 178's corrected
    errors) for a 10 kpc reversal length, 0.6-2.4 uG over the allowed reversal lengths (Entry 176's coherence2 bound).
 2. Voids.  The same field in voids, B0 (1+delta)^(2/3) with 1 + delta = 0.2-1, against the 2026 anisotropic-halo measurement
    (Zhang, Chen & Errando 2026, arXiv:2604.19916, ref. 692): 2.8e-16 G, 99% 0.9-8.9e-16 G, for a random field coherent over
    1 Mpc.  For a coherence length lambda below the pairs' cooling length D_e the deflection, and so the halo, depends on
    B sqrt(lambda / D_e) (Neronov & Semikoz 2009), so the halo's field read for small-scale coherence is B_halo sqrt(D_e / lambda).
    lambda = 0.1-10 kpc (Banerjee & Jedamzik's range for such fields); D_e = 10 kpc (the paper's value) to 330 kpc (pairs of
    1.1 TeV, which make 1 GeV cascade photons; D_e = 3 (m_e c^2)^2 / (4 sigma_T c u_CMB E_e) gives 0.36 Mpc at 1 TeV).
 3. The Faraday growth.  Entry 201's primordial reading needs 0.18-0.59 nG rms; RM variance scales as B^2.
Run from code/:  python3 pmf_three_ways.py   (writes pmf_three_ways.json)
"""
import json
import numpy as np

B0 = np.array([5e-12, 10e-12])                     # comoving present-day total field, G
CMB_LIMITS = dict(scale_invariant=47e-12, blue_batchelor=8.9e-12)   # Jedamzik & Saveliev 2019 (Workbench ref. 89; Entry 109)

# 1. clusters
n0, rc_frac, x, z = 2.468e-3, 0.2, 0.75, 0.2953
n_cl = n0 / (1 + (x / rc_frac) ** 2)               # cm^-3 at 0.75 R500
n_mean = 2.2e-7 * (1 + z) ** 3                     # mean electron density at z (fully ionized, Omega_b h^2 = 0.0224)
comp = (n_cl / n_mean) ** (2 / 3)
B_comp = B0 * (1 + z) ** 2 * comp                  # G
B_meas = dict(central=2.02e-6, lo68=1.70e-6, hi68=2.35e-6, lam_lo=0.6e-6, lam_hi=2.4e-6)
need_amp = dict(central=[B_meas['central'] / b for b in B_comp][::-1], range=[B_meas['lam_lo'] / B_comp[1], B_meas['lam_hi'] / B_comp[0]])
B0_needed = dict(central=B_meas['central'] / ((1 + z) ** 2 * comp), lam_lo=B_meas['lam_lo'] / ((1 + z) ** 2 * comp))

# 2. voids
onepd = np.array([0.2, 1.0])
B_void = dict(lo=B0[0] * onepd[0] ** (2 / 3), hi=B0[1] * onepd[1] ** (2 / 3))
H = dict(best=2.8e-16, lo99=0.9e-16, hi99=8.9e-16)
lam = np.array([0.1, 10.0]); De = np.array([10.0, 330.0])   # kpc
fac_max = np.sqrt(De.max() / lam.min()); fac_min = 1.0      # lambda >= D_e needs no correction
halo_small_coh = dict(best_max=H['best'] * fac_max, hi99_max=H['hi99'] * fac_max, hi99_min=H['hi99'] * fac_min)
ratio_min = B_void['lo'] / halo_small_coh['hi99_max']       # the most forgiving comparison
ratio_typ = (B0.mean() * 0.34) / (H['best'] * np.sqrt(30.0 / 1.0))   # 7.5 pG in a void at 1+delta = 0.2; D_e 30 kpc, lambda 1 kpc

# 3. the Faraday growth (Entry 201)
need_growth = np.array([0.18e-9, 0.59e-9])
var_share = dict(max=(B0[1] / need_growth[0]) ** 2, min=(B0[0] / need_growth[1]) ** 2)

out = dict(
    clusters=dict(n_e_0p75R500=n_cl, n_mean_z=n_mean, density_ratio=n_cl / n_mean, compression_factor=comp,
                  B_compressed_G=list(B_comp), B_measured_uG=B_meas, amplification_beyond_compression=need_amp,
                  comoving_B0_needed_by_compression_alone_G=B0_needed,
                  times_above_CMB_limits=dict(central_vs_scale_invariant=B0_needed['central'] / CMB_LIMITS['scale_invariant'],
                                              lam_lo_vs_scale_invariant=B0_needed['lam_lo'] / CMB_LIMITS['scale_invariant'])),
    voids=dict(B_void_G=B_void, halo_measured_G=H, halo_read_for_small_coherence_G=halo_small_coh, sqrt_De_over_lambda_max=fac_max,
               conflict_factor_most_forgiving=ratio_min, conflict_factor_typical=ratio_typ,
               isotropic_above_G=1e-12),
    faraday_growth=dict(needed_G=list(need_growth), variance_share_of_growth=var_share))
json.dump(out, open('pmf_three_ways.json', 'w'), indent=1)
print(json.dumps(out, indent=1))
