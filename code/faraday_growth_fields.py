"""faraday_growth_fields.py - Workbench Entry 201 (a calculation; no frozen rule, no new data)
If the growth of Faraday rotation with redshift at 0.9 GHz (Entries 171-174, 188, 196, 200) is made by magnetized plasma in the
cosmic web, what field does it take, and is that field allowed?

Inputs (all published or already in the Workbench):
  0.9 GHz:  added RM variance between z = 0.7 and 2.4 on the union of 10,449 sight lines, 18.9 +- 6.2 rad^2/m^4 (Entry 188).
  144 MHz:  Carretti et al. (2025, A&A 693, A208), rms of LoTSS RRMs rising by 0.25 +- 0.08 rad/m^2 per unit z, about
            1.5 rad^2/m^4 over the same span (Entry 188); error scaled with the slope's (32%).
  Fields LOFAR fits to its growth:  primordial stochastic, comoving B_Mpc = 0.04-0.11 nG (Carretti et al. 2023, MNRAS 518,
            2273); filaments at z = 0, B_f,0 = 11-15 +- 4 nG (Carretti et al. 2025), 8-26 nG for overdensity 10 (2023).
  Limits on primordial fields (rms unless said):  21-cm cosmic dawn halved at 0.068 nG and erased at 0.20 nG (Entry 138);
            reionization optical depth 0.18-0.27 nG and Lyman-alpha 0.3 nG (Entry 131); Planck heating 0.69 nG (Entry 138);
            NVSS RMs 1.7 nG for Jeans-length coherence (Pshirkov, Tinyakov & Urban 2016, PRL 116, 191302).
            Clumping at recombination: a nearly scale-invariant 45 pG field (on 1 Mpc) gives b = 0.12 against the 2026 limit
            b < 0.08-0.21 (Entries 105, 115); 30 pG and 76 pG reach the clumping band at tilts n = -3.1 and -2.9 (Entry 115).
Method:  within any one screen model the RM variance scales as B^2, so the field that makes the 0.9 GHz growth is LOFAR's
  field times sqrt(V_0.9 / V_144).  Errors by Monte Carlo (Gaussian, both growths kept positive).  Rms from B_Mpc with the factor
  1.25-1.5 Entry 138 found for a nearly scale-invariant spectrum (45 pG on 1 Mpc is 56-68 pG rms).
  Burn depolarization  p/p0 = exp(-2 s^2 lambda^4)  for an RM spread s inside the source, at 144 MHz and at the SPICE-RACS
  band centre (943.5 MHz); the source size above which a Kolmogorov screen of the growth's amplitude spreads enough
  inside the source to depolarize at 144 MHz:  s^2 = sigma^2 (size/l)^(5/3); and, the other way round, the largest cell size
  for which a polarized region of size r (a hotspot of a few kpc, or a lobe) is still depolarized at 144 MHz.
Run from code/:  python3 faraday_growth_fields.py   (numpy only; writes faraday_growth_fields.json)
"""
import json, math, os
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__))
rng = np.random.default_rng(20261201)
V09, eV09 = 18.9, 6.2
V144, eV144 = 1.5, 1.5 * 0.08 / 0.25
N = 200000
a = rng.normal(V09, eV09, N); b = rng.normal(V144, eV144, N)
ok = (a > 0) & (b > 0)
k = np.sqrt(a[ok] / b[ok])
K = dict(median=float(np.median(k)), p16=float(np.percentile(k, 16)), p84=float(np.percentile(k, 84)),
         p2p5=float(np.percentile(k, 2.5)), p97p5=float(np.percentile(k, 97.5)), central=math.sqrt(V09 / V144),
         kept=float(ok.mean()))
out = dict(inputs=dict(V09=V09, eV09=eV09, V144=V144, eV144=eV144), field_ratio=K)
c = K['central']; lo, hi = K['p16'], K['p84']
# primordial stochastic field (Carretti 2023's model), on 1 Mpc and as rms
pm = (0.04, 0.11)
out['primordial_B_Mpc_nG'] = dict(central=[pm[0] * c, pm[1] * c], range68=[pm[0] * lo, pm[1] * hi])
out['primordial_rms_nG'] = dict(central=[pm[0] * c * 1.25, pm[1] * c * 1.5], range68=[pm[0] * lo * 1.25, pm[1] * hi * 1.5])
# filaments (Carretti 2025, z = 0)
fl = (11.0, 15.0)
out['filament_Bf0_nG'] = dict(central=[fl[0] * c, fl[1] * c], range68=[(fl[0] - 4) * lo, (fl[1] + 4) * hi])
out['filament_Bf0_delta10_nG_2023'] = dict(central=[8 * c, 26 * c])
# limits, for the record
lim = dict(cosmic_dawn_half=0.068, cosmic_dawn_erased=0.20, tau_nBp2=0.18, tau_nBm2=0.27, lyman_alpha=0.30, planck_heating=0.69,
           nvss_jeans=1.7)
out['limits_nG'] = lim
r = out['primordial_rms_nG']['central']
out['primordial_vs_limits'] = {kk: dict(limit=v, low_end_over=r[0] / v, high_end_over=r[1] / v) for kk, v in lim.items()}
# clumping at recombination: field in the clumping band = B_Mpc * X^((n+3)/2), X from Entry 115's two tilts; b = 0.12 (B/45 pG)^p
X1 = math.exp(2 * math.log(76 / 45) / 0.1); X2 = math.exp(2 * math.log(45 / 30) / 0.1)
X = math.sqrt(X1 * X2)
clump = {}
for p in (2, 4):
    for blim in (0.08, 0.21):
        Bband_max = 45.0 * (blim / 0.12) ** (1 / p)
        for B in (pm[0] * c * 1000, pm[1] * c * 1000):            # pG on 1 Mpc
            nmax = -3 + 2 * math.log(Bband_max / B) / math.log(X)
            clump['b_prop_B%d_blim%.2f_B%.0fpG' % (p, blim, B)] = dict(B_band_max_pG=Bband_max, tilt_must_be_below=nmax)
        # same check for LOFAR's own field
        for B in (pm[0] * 1000, pm[1] * 1000):
            clump['LOFAR_b_prop_B%d_blim%.2f_B%.0fpG' % (p, blim, B)] = dict(tilt_must_be_below=-3 + 2 * math.log(Bband_max / B) / math.log(X))
out['clumping'] = dict(X=X, X_from_minus3p1=X2, X_from_minus2p9=X1, cases=clump)
# Burn depolarization windows
lam = lambda f: (2.998e8 / f) ** 2
L144, L09 = lam(144e6), lam(943.5e6)
s144 = math.sqrt(1 / (2 * L144 ** 2))           # spread that leaves 1/e at 144 MHz
s09_10 = math.sqrt(-math.log(0.9) / (2 * L09 ** 2))   # spread that costs 10% at 0.94 GHz
sigma = math.sqrt(V09)
sizes = {}
for ell in (0.3, 1.0, 3.0):
    sizes['l=%.1fMpc' % ell] = dict(size_kpc_depol_144=1000 * ell * (s144 / sigma) ** (6 / 5),
                                    size_kpc_depol10pct_09=1000 * ell * min(1.0, (s09_10 / sigma) ** (6 / 5)))
# the largest cell size for which a polarized region of size r (at the screen) is still depolarized at 144 MHz
cells_max = {'r=%gkpc' % r: r * (sigma / s144) ** (6 / 5) for r in (1, 3, 10, 30)}
out['burn'] = dict(largest_cell_kpc_that_depolarizes_region_at_144=cells_max, lambda2_144=L144, lambda2_0p94=L09, spread_1e_at_144=s144, spread_10pct_at_0p94=s09_10, sigma_growth=sigma,
                   critical_sizes=sizes)
# near-source reading: rest-frame spread that the added observed variance needs at z = 2.4 (with nothing added at z = 0.7)
out['near_source_rest_frame_rms_at_z2p4'] = sigma * (1 + 2.4) ** 2
json.dump(out, open(os.path.join(HERE, 'faraday_growth_fields.json'), 'w'), indent=1)
print(json.dumps(out, indent=1))
