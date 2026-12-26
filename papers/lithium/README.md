# Comment on "Possible explanation of primordial ⁷Li deficit": nucleons from evaporating black holes cannot deplete lithium

Tony Tong (Pro AI Technology)

> **Working paper, version of 25 December 2026.** Not peer reviewed and not yet on arXiv. The author has not finished reviewing it. Comments and corrections are welcome as [issues](https://github.com/ProAITech/cosmology-public/issues).

© 2026 Pro AI Technology, LLC. Text and figures: [CC BY-NC-ND 4.0](https://creativecommons.org/licenses/by-nc-nd/4.0/). Share them with credit, unchanged and not for commercial use.

## Abstract

Arbuzova and Dolgov (Eur. Phys. J. C 85, 1362; arXiv:2606.03316) propose that primordial black holes of about 10¹³ g, evaporating when the plasma is at 1.8 eV, release baryons whose neutrons destroy two thirds of the primordial ⁷Li through ⁷Li(n,γ)⁸Li. We show that the proposal fails for three independent reasons. (i) The depletion exponent of their Eq. (30) is overestimated by a factor between 6.5 × 10⁹ and 1.05 × 10¹⁴: free neutrons decay in 879 s, not in the 1.5 × 10¹¹ s assumed, and the capture cross-section at 1.8 eV is 5.4 mb, not the 0.2 b it reaches only at about 1 meV. (ii) Even with an unlimited neutron supply, 86% of thermal neutron captures are on protons. Removing two thirds of ⁷Li would take about 9.4 captures per hydrogen atom and turn most of the gas into deuterium. (iii) The antibaryons released with the neutrons annihilate at z ≈ 7,700 and distort the CMB spectrum by y ≈ 2.6 × 10⁻⁴, 17 times the FIRAS limit, at the smallest density the proposal can use. Proton capture, which the version of record names beside neutron capture, fails as well. Thermal protons cannot pass the Coulomb barrier. Protons below the break-up threshold of ⁴He stop before they meet a lithium nucleus: even at the strong-absorption limit of the cross-section, 40 of them would be needed for every hydrogen atom. Faster protons would destroy about half of the ⁴He for the same lithium. We also scan neutron injection during nucleosynthesis in two independent codes (a small reaction network and the public code PRyMordial), with three compilations of nuclear rates and several injection histories. Any injection that cuts ⁷Li to a third raises D/H by at least 36.7%, to 3.3 × 10⁻⁵ or more, at least 27 standard deviations above the measured value, in line with earlier studies of non-standard neutron sources.

## 1. The proposal

The standard prediction for ⁷Li/H exceeds the plateau in metal-poor stars by a factor of about three. Ref. [1] proposes a late remedy. Black holes of temperature about 1 GeV evaporate at τ ≈ 1.54 × 10¹¹ s, when the plasma is at T ≈ 1.8 eV (their Eq. 13), emitting baryons and antibaryons. The antibaryons are bounded by requiring that they destroy no more than 10% of ⁴He, which gives a density of evaporated baryons (their Eq. 25)

  n_B ≲ 10³ (c / v) cm⁻³,

with v the antiproton–helium relative velocity. Neutrons among these baryons then deplete lithium by a factor e^(−K), with (their Eqs. 29–30)

  K = σ(⁷Li) n_B τ v_Li,n = 2 × 10⁻²⁵ cm² × 10³ cm⁻³ × 1.54 × 10¹¹ s × 3 × 10¹⁰ cm/s × (v_Li,n / v_He,p̄) ≈ 0.92 (v_Li,n / v_He,p̄),

and the ratio of velocities is taken to be about one, so that lithium falls to 1/e ≈ 0.37.

The version of record names radiative proton capture, ⁷Li(p,γ)⁸Be, beside neutron capture, as possibly less efficient because of the Coulomb barrier, and gives no estimate for it; its estimate, Eqs. (27)–(30), is for neutrons. The arXiv version, posted after the journal version, has the same equations with the same numbers and names only neutron capture in its abstract and introduction. Sections 2 to 4 follow the neutron estimate. Section 3.1 treats protons, and Section 4.1 the photons that Ref. [1] proposes for cooler black holes.

## 2. The depletion exponent

Two inputs to K are not what the physics at 1.8 eV gives.

**Neutron lifetime.** Eq. (28) of Ref. [1] integrates the capture rate over the cosmological time τ with the full density n_B. A free neutron decays with a mean life of 879 s. If n_B neutrons per cm³ are released over the time τ, the density present at any moment is n_B τ_n/τ, and the exposure is n_B τ_n, not n_B τ. The ratio τ/τ_n is 1.75 × 10⁸. Capture on protons does not shorten this further: at the cosmic baryon density at 1.8 eV, 1.13 × 10⁵ cm⁻³, the capture rate is 6.2 × 10⁻¹⁵ s⁻¹, so only 5.5 × 10⁻¹² of the neutrons are captured before they decay.

**Cross-section.** ⁷Li(n,γ)⁸Li follows the 1/v law below the keV range, with 45.4 mb at 0.0253 eV [6]. Then ⟨σv⟩ = 1.0 × 10⁻²⁰ cm³/s at any temperature of interest, and σ = 5.4 mb at 1.8 eV. Ref. [1] uses 0.2 b, 37 times larger, from the calculation of Ref. [16]. In that calculation's figure, which the arXiv version of Ref. [1] reproduces as its Fig. 3, the cross-section follows 1/v; it reaches 0.2 b only near 1–2 meV, at the low-energy end of the figure, and is about 5–6 mb at 1.8 eV.

With these two corrections K = ⟨σv⟩ n_B τ_n, counting every evaporated baryon as a neutron:

| reading of Eq. (25) | n_B (cm⁻³) | K | shortfall against 0.92 |
|---|---|---|---|
| A: v = c | 10³ | 8.8 × 10⁻¹⁵ | 1.05 × 10¹⁴ |
| B: thermal velocities, ratio 1 | 1.6 × 10⁷ | 1.4 × 10⁻¹⁰ | 6.5 × 10⁹ |

Reading B is the one the paper's "v_Li,n / v_He,p̄ ≈ 1" implies once both species have thermalised, as its Section 3 argues they do. It requires 143 evaporated antibaryons for every baryon in the universe. In either reading lithium is depleted by less than one part in 10⁹.

## 3. Where captured neutrons go

Suppose neutrons were supplied without limit and all were captured. At thermal energies every capture cross-section of interest follows 1/v, so the branching is fixed by abundances times thermal cross-sections [6]: 0.3326 b for p(n,γ)D, 5,333 b for ³He(n,p)³H, 45.4 mb for ⁷Li(n,γ). With standard abundances, 86% of captures are on protons and a share of order 10⁻¹⁰ on ⁷Li. Reducing ⁷Li by a factor of three needs a neutron fluence Φ with σ(⁷Li) Φ = ln 3. At that fluence the gas absorbs 9.4 neutrons per hydrogen atom, of which 8.0 make deuterium on the first capture alone. The measured D/H is 2.5 × 10⁻⁵. No late thermal-neutron route to lithium depletion exists at any supply. By this epoch the ⁷Be made in nucleosynthesis has already become ⁷Li, by electron capture near z ≈ 30,000 [10]. Any that remained would only be converted to ⁷Li by ⁷Be(n,p)⁷Li, which removes no mass-7 nuclei.

### 3.1 Protons

The version of record of Ref. [1] names radiative proton capture, ⁷Li(p,γ)⁸Be, beside neutron capture, and gives no estimate for it. Protons fail for reasons of the same kind as neutrons (`code/neutron_li_protons.py`). We treat the strong branch of ⁷Li + p, ⁷Li(p,α)⁴He, which ends in the same two ⁴He nuclei; the radiative branch passes the same Coulomb barrier.

**Thermal protons.** At 1.8 eV the Coulomb barrier closes ⁷Li + p. The Gamow peak lies at 0.18 keV, a hundred times the temperature, and with S(0) = 55 keV b for ⁷Li(p,α)⁴He [17] the exponent that takes the place of K is about 10⁻¹²⁹. Evaporated protons that have thermalised are also indistinguishable from the 8.5 × 10⁴ cm⁻³ of ambient protons, which outnumber them 85 to one in reading A and leave lithium intact.

**Energetic protons below 23 MeV.** Below the laboratory threshold for breaking up ⁴He, 23.0 MeV, a proton can remove a mass-7 nucleus without touching ⁴He, through ⁷Li(p,α)⁴He or a break-up of ⁷Li; ⁷Li(p,n)⁷Be only makes ⁷Be, which returns to ⁷Li. The proton slows down on the plasma electrons and crosses a column of 3.2 × 10²² hydrogen nuclei per cm² before it stops (Coulomb logarithm 28). We bound the cross-section from above by the strong-absorption limit for all reactions on ⁷Li, π(R + ƛ)²(1 − V_C/E), with a generous radius R = 4.1 fm; it is 0.8 to 0.9 b along the path. Even so, each energetic proton per ambient hydrogen atom destroys at most 2.8% of the lithium. Reading A allows 0.012 evaporated baryons per hydrogen atom, so at most 3 × 10⁻⁴ of the lithium is destroyed. Removing two thirds would take 40 energetic protons for every hydrogen atom in the universe, 3,400 times what reading A allows.

**Protons above 23 MeV.** These break up ⁴He as well as ⁷Li, and the same fluence acts on both. The destroyed shares are therefore tied by the ratio r of the helium to the lithium cross-section, whatever the number of protons: if a share f of the lithium is destroyed, the share of helium destroyed is 1 − (1 − f)^r. A black hole at 1 GeV emits protons of about 1 GeV, and 98% of the path a proton from 1 GeV covers above 23 MeV lies above 100 MeV. At high energy the Glauber-model inelastic cross-sections tabulated by the Particle Data Group [18] are 94 mb for ⁴He and 162 mb for lithium, so r = 0.58. Cutting lithium to a third then destroys 47% of the ⁴He, almost five times the 10% that Ref. [1] allows itself; even r = 0.2 destroys 20%. The break-up products include deuterium and ³He [15]. If only one break-up in a hundred ended in a deuteron, D/H would rise by 3.9 × 10⁻⁴, fifteen times the measured value (1.6 × 10⁻⁴, six times, for r = 0.2). This is the constraint known from studies of hadronic injection [13, 14]. Read the other way, with the same one deuteron per hundred break-ups, the measured D/H allows fast protons to destroy at most 0.2% of the lithium (0.6% for r = 0.2).

## 4. The antibaryons and the CMB spectrum

Ref. [1] (its Section 5) argues that the evaporated antibaryons annihilate on cosmic baryons. Each annihilation releases 1.88 GeV at z ≈ 7,700, far too late to thermalise, so the energy appears as a Compton y distortion, y ≈ ¼ Δρ/ρ. In reading A, 10³ antibaryons per cm³ are 0.9% of the baryons. With half the energy in photons and electrons, Δρ/ρ = 1.0 × 10⁻³ and y = 2.6 × 10⁻⁴, against the FIRAS limit |y| < 1.5 × 10⁻⁵ [2]. This is 17 times the limit. Reading B exceeds it by a further four orders of magnitude. Ref. [1] concludes that the annihilation lifts its helium bound. The annihilation is itself what the CMB spectrum limits: the evaporated baryons must stay below about 60 cm⁻³ at this epoch, which lowers K to about 5 × 10⁻¹⁶. Ref. [1] notes that a distortion of the CMB spectrum might be observable; this estimate shows that it would already exceed the existing limit. The estimate is conservative. It counts only the rest energy of the antibaryons, whereas a black hole at 1 GeV radiates mostly photons, leptons and mesons, and nucleons are a small part of its output. Black holes of this mass are in any case limited by the light elements and by the CMB spectrum [11, 12].

### 4.1 Photons from cooler black holes

Section 6 of Ref. [1] suggests that black holes cooler than about 100 MeV, evaporating after recombination, could lower lithium with photons, and gives no estimate. By then the mass-7 nuclei are ⁷Li [10], whose lowest photodisintegration threshold, ⁷Li(γ,t)⁴He at 2.47 MeV, lies above that of deuterium, 2.22 MeV (from the AME2020 masses [20]). Every photon able to break ⁷Li can therefore break deuterium too, and, as for protons above 23 MeV, the destroyed shares are tied by the ratio of the two cross-sections whatever the number of photons. Purely electromagnetic solutions of the lithium problem have been reopened for photons injected below the threshold for pair production [19], but of the mass-7 nuclei only ⁷Be, at 1.59 MeV, has a photodisintegration threshold below deuterium's, and it has become ⁷Li long before recombination. We do not pursue this route further.

## 5. Neutron injection during nucleosynthesis

The remaining possibility is injection early enough for ⁷Be(n,p)⁷Li(p,α)⁴He to act, which is not the proposal of Ref. [1] but is the nearest working mechanism. We added a neutron source to a reaction network (Kawano rates, η₁₀ = 6.124; standard run: Y_p = 0.2423, D/H = 2.58 × 10⁻⁵, ⁷Li/H = 4.34 × 10⁻¹⁰, 93% as ⁷Be). The source is a Gaussian in ln T of width 0.15, and the dose is solved so that mass 7 falls to one third.

| injection temperature | neutrons per baryon | D/H change | note |
|---|---|---|---|
| 86 keV | no solution | +21% at Li × 0.73 | helium rises, Y_p + 0.016 |
| 60 keV | 3.3 × 10⁻⁴ | +63.5% | |
| 43 keV | 2.2 × 10⁻⁵ | **+37.5%** | minimum; 32σ |
| 34.5 keV | 1.5 × 10⁻⁵ | +40.3% | |
| 30 keV | 1.6 × 10⁻⁵ | +48.3% | |
| 26 keV | 2.3 × 10⁻⁵ | +75.3% | |
| 21.5 keV | no solution | D × 8.7 at Li × 0.37 | ⁷Li + p has stopped |
| 13 keV, 4.3 keV | no solution | | Li × 0.94, × 0.99 at any dose tried |

Lithium can be cut to a third only for injection between about 26 and 60 keV, and never with less than a 37.5% rise in deuterium, against a measurement good to 1.2% [3]. Our minimum corresponds to D/H = 3.55 × 10⁻⁵. Coc et al. [4] found, with a full network, that bringing Li/H to 1.9 × 10⁻¹⁰ or below by neutron injection alone forces D/H ≥ 3.6 × 10⁻⁵; the two agree. Jedamzik [5] first showed that nucleons injected near 10³ s, about 40 keV, lower ⁷Li by a factor of 2 to 3, which is the window found here; Ref. [4] showed that the measured deuterium no longer allows it. The tension is therefore established in the literature; what is new here is its application to Ref. [1]. The window closes below about 25 keV because ⁷Li(p,α) freezes out: neutrons then only turn ⁷Be into ⁷Li that survives.

### 5.1 Other nuclear rates and other injection histories

**Rates.** The scan was repeated with the tabulated rates of the PRIMAT compilation [7] and with the NACRE II set [9] for the twelve key reactions, both as distributed with the public code PRyMordial [8]. Two reactions the small network lacked were added, t(p,γ)⁴He and ⁷Be(n,α)⁴He, the second being another neutron channel that destroys ⁷Be.

| rates | standard D/H | standard ⁷Li/H | least D/H rise | at | D/H there | above the measured D/H |
|---|---|---|---|---|---|---|
| Kawano fits (above) | 2.58 × 10⁻⁵ | 4.34 × 10⁻¹⁰ | +37.5% | 43 keV | 3.55 × 10⁻⁵ | 34σ |
| PRIMAT, two reactions added | 2.41 × 10⁻⁵ | 5.49 × 10⁻¹⁰ | +38.5% | 43 keV | 3.34 × 10⁻⁵ | 27σ |
| NACRE II, two reactions added | 2.47 × 10⁻⁵ | 5.19 × 10⁻¹⁰ | +36.9% | 43 keV | 3.37 × 10⁻⁵ | 28σ |

The least rise moves by less than two percentage points between a 1993 compilation and two modern ones, and stays at 43 keV. The last column sets the D/H reached against the measured (2.527 ± 0.030) × 10⁻⁵ [3].

**Injection history.** With PRIMAT's rates, the source was varied. A burst three times narrower in ln T (width 0.05) gives a least rise of +38.5% at 39 keV, the same as the width 0.15 used above. Wider bursts do worse: +40.3% at 52 keV for width 0.3, and +46% or more for width 0.6 at every centre tried from 34 to 86 keV. The source a decaying particle would make, (A/τ_X) e^(−t/τ_X), gives +40.6% at τ_X = 300 s and more at every other lifetime tried from 100 s to 20,000 s (+43% at 200 s, +44% at 600 s, +87% at 2,500 s). No history tried lowers the deuterium cost below that of a narrow burst near 40 keV.

### 5.2 An independent code

The scan was repeated in PRyMordial [8], run unmodified except for a neutron source term added to dY_n/dt in its mid- and low-temperature networks (`code/neutron_li_prymordial.py`). PRyMordial has its own background, with incomplete neutrino decoupling and QED plasma corrections. It has its own n ↔ p rates, with radiative, finite-nucleon-mass and thermal corrections, and a 63-reaction network. The two codes share the question and nothing else.

Three checks came first:
- PRyMordial's default run reproduces the output stored in the package's demonstration notebook to within 0.26%.
- The injected source integrates to the requested number of neutrons to within 3 × 10⁻⁵.
- Tightening the solver tolerances changes D/H at the minimum by 0.05%.

At Ω_b h² = 0.02237 the standard values with PRIMAT's rates are Y_p = 0.2469, D/H = 2.445 × 10⁻⁵ and ⁷Li/H = 5.47 × 10⁻¹⁰; with NACRE II, D/H = 2.502 × 10⁻⁵ and ⁷Li/H = 5.17 × 10⁻¹⁰.

| source | rates | least D/H rise, PRyMordial | at | small network (§5.1) |
|---|---|---|---|---|
| Gaussian in ln T, width 0.15 | PRIMAT | +38.4% | 43 keV | +38.5% |
| Gaussian in ln T, width 0.15 | NACRE II | +36.7% | 43 keV | +36.9% |
| Gaussian in ln T, width 0.05 | PRIMAT | +38.3% | 39 keV | +38.5% |
| Gaussian in ln T, width 0.3 | PRIMAT | +40.9% | 47–60 keV | +40.3% |
| decaying particle, τ_X = 300 s | PRIMAT | +40.5% | | +40.6% |

The two codes agree to within 0.6 percentage points in every case. Centred at 86 keV, neither code can cut ⁷Li to a third. In PRyMordial ⁷Li falls to 0.72 of its standard value at most, with D/H already up by 22% and Y_p by 0.018. The smallest D/H reached anywhere is 3.38 × 10⁻⁵ (PRIMAT) or 3.42 × 10⁻⁵ (NACRE II), 29–30 standard deviations above the measured value [3].

## 6. Conclusion

The mechanism of Ref. [1] depletes ⁷Li by less than 10⁻⁹ of itself. The cause is the neutron's 879 s lifetime and a capture cross-section 37 times smaller than assumed. Independently, thermal neutrons are captured by protons 10¹⁰ times more often than by lithium, and the accompanying antibaryons would violate the FIRAS limit by a factor of 17 or more. Protons do no better: thermal ones cannot pass the Coulomb barrier, slow ones stop before they reach a lithium nucleus, and fast ones destroy about half of the helium and overproduce deuterium long before they deplete lithium. Photons, the route Ref. [1] proposes for cooler black holes, cannot break ⁷Li without exposing deuterium, whose threshold is lower. Neutrons injected during nucleosynthesis can lower lithium, but only by overproducing deuterium by at least 37%, whichever code, rate compilation and injection history is used.

## Limits of this analysis

- The small network's weak rates lack radiative and finite-mass corrections. With PRIMAT's rates it gives Y_p = 0.2425 where PRIMAT itself gives 0.2471 [7]. The independent run in PRyMordial (§5.2), which gives Y_p = 0.2469, reproduces its deuterium cost to within 0.6 percentage points, so the conclusion does not depend on that simplification.
- In both codes the injected neutrons are thermal on arrival. Their kinetic energy at injection is ignored.
- Source shapes tried: Gaussians in ln T of width 0.05 to 0.6 and an exponential decay. Other histories (two bursts, power laws) were not tried; the result above suggests they cannot beat a narrow burst, but that is not proved.
- Epithermal neutrons before thermalisation are ignored. Ref. [1] argues thermalisation is fast, and resonances in ⁷Li(n,γ) lie at 255 keV, far above 1.8 eV.
- The electromagnetic share of annihilation energy is taken as 0.5.
- Section 3.1 takes the ratio r from Glauber-model cross-sections at 200 GeV/c [18], which the tables give as nearly independent of momentum; it was not taken from measurements at each energy between 100 MeV and 1 GeV. Its conclusion holds for any r of 0.2 or more. Below 23 MeV only an upper bound on the cross-section is used. The deuteron yield per break-up is not taken from measurements; only a floor of one in a hundred is used. Section 4.1 uses thresholds only, no photonuclear cross-sections.

## Declaration of AI use

This work was done with an AI system, Claude, made by Anthropic; the author calls it Kristy AI Birkeland, in honour of Kristian Birkeland. The author chose the questions and directed the work. The AI system searched and summarised the literature, wrote and ran the analysis code, made the figures and drafted the text. The AI system is not an author, because it cannot take responsibility for the work. This is a working version: the author has not finished reviewing the text or checking its references, and takes full responsibility for its content, including any errors. Anthropic took no part in the work and has not reviewed it. So that every number can be checked independently, the code and the derived results are public (see Code availability).

## Code availability

The nuclear rate tables used are those distributed with PRyMordial and PRIMAT. The network code, the scripts that add a neutron source to it and to PRyMordial, the proton calculation and their outputs are at https://github.com/ProAITech/cosmology-public (`code/bbn_net.py` and `code/neutron_li*.py`).

## References

1. Arbuzova, E. V. & Dolgov, A. D. (2025). Possible explanation of primordial ⁷Li deficit. *Eur. Phys. J. C* 85, 1362. doi:10.1140/epjc/s10052-025-15089-7. arXiv:2606.03316.
2. Fixsen, D. J. et al. (1996). The cosmic microwave background spectrum from the full COBE FIRAS data set. *Astrophys. J.* 473, 576.
3. Cooke, R. J., Pettini, M. & Steidel, C. C. (2018). One percent determination of the primordial deuterium abundance. *Astrophys. J.* 855, 102.
4. Coc, A., Pospelov, M., Uzan, J.-P. & Vangioni, E. (2014). Modified big bang nucleosynthesis with nonstandard neutron sources. *Phys. Rev. D* 90, 085018. arXiv:1405.1718.
5. Jedamzik, K. (2004). Did something decay, evaporate, or annihilate during big bang nucleosynthesis? *Phys. Rev. D* 70, 063524. arXiv:astro-ph/0402344.
6. Sears, V. F. (1992). Neutron scattering lengths and cross sections. *Neutron News* 3(3), 29–37 (thermal values as tabulated by NIST); Koehler, P. E. et al. (1988). ⁷Be(n,p)⁷Li total cross section from 25 meV to 13.5 keV. *Phys. Rev. C* 37, 917.
7. Pitrou, C., Coc, A., Uzan, J.-P. & Vangioni, E. (2018). Precision big bang nucleosynthesis with improved helium-4 predictions. *Phys. Rep.* 754, 1. arXiv:1801.08023.
8. Burns, A.-K., Tait, T. M. P. & Valli, M. (2024). PRyMordial: the first three minutes, within and beyond the standard model. arXiv:2307.07061; code at github.com/vallima/PRyMordial.
9. Xu, Y. et al. (2013). NACRE II: an update of the NACRE compilation of charged-particle-induced thermonuclear reaction rates for nuclei with mass number A < 16. *Nucl. Phys. A* 918, 61.
10. Khatri, R. & Sunyaev, R. A. (2011). Time of primordial ⁷Be conversion into ⁷Li, energy release and doublet of narrow cosmological neutrino lines. *Astron. Lett.* 37, 367. arXiv:1009.3932.
11. Carr, B. J., Kohri, K., Sendouda, Y. & Yokoyama, J. (2010). New cosmological constraints on primordial black holes. *Phys. Rev. D* 81, 104019. arXiv:0912.5297.
12. Carr, B., Kohri, K., Sendouda, Y. & Yokoyama, J. (2021). Constraints on primordial black holes. *Rep. Prog. Phys.* 84, 116902. arXiv:2002.12778.
13. Kawasaki, M., Kohri, K. & Moroi, T. (2005). Big-bang nucleosynthesis and hadronic decay of long-lived massive particles. *Phys. Rev. D* 71, 083502. arXiv:astro-ph/0408426.
14. Jedamzik, K. (2006). Big bang nucleosynthesis constraints on hadronically and electromagnetically decaying relic neutral particles. *Phys. Rev. D* 74, 103509. arXiv:hep-ph/0604251.
15. Meyer, J. P. (1972). Deuterons and ³He formation and destruction in proton induced spallation of light nuclei (Z ≤ 8). *Astron. Astrophys. Suppl.* 7, 417.
16. Dubovichenko, S. B., Dzhazairov-Kakhramanov, A. V. & Burkova, N. A. (2013). The radiative neutron capture on ²H, ⁶Li, ⁷Li, ¹²C and ¹³C at astrophysical energies. *Int. J. Mod. Phys. E* 22, 1350028. arXiv:1209.1702.
17. Lattuada, M. et al. (2001). The bare astrophysical S(E) factor of the ⁷Li(p,α)α reaction. *Astrophys. J.* 562, 1076.
18. Navas, S. et al. (Particle Data Group) (2024). Review of particle physics. *Phys. Rev. D* 110, 030001; Atomic and Nuclear Properties of Materials, helium and lithium (pdg.lbl.gov).
19. Poulin, V. & Serpico, P. D. (2015). A loophole to the universal photon spectrum in electromagnetic cascades: application to the "cosmological lithium problem". *Phys. Rev. Lett.* 114, 091101. arXiv:1502.01250.
20. Wang, M. et al. (2021). The AME 2020 atomic mass evaluation (II). Tables, graphs and references. *Chin. Phys. C* 45, 030003.
