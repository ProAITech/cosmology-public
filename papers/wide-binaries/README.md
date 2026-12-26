# Gaia DR4 wide binaries exclude galaxy-calibrated MOND: a pre-registered forward-model test

Tony Tong, Pro AI Technology. Working paper, version 2\
First drafted 8 December 2026, updated 26 December 2026

Comments and corrections are welcome as [issues](https://github.com/ProAITech/cosmology-public/issues).

© 2026 Pro AI Technology, LLC. Text and figures: [CC BY-NC-ND 4.0](https://creativecommons.org/licenses/by-nc-nd/4.0/). Share them with credit, unchanged and not for commercial use.

## Abstract

Wide binary stars test gravity at accelerations below 10⁻¹⁰ m s⁻², where Milgromian dynamics (MOND) calibrated on galaxy rotation curves predicts orbital velocities 17–19% above Newtonian in the Milky Way's external field. Analyses of Gaia DR3 disagree, largely over how hidden companions are treated. Gaia DR4, released on 2 December 2026, identifies many such companions directly from epoch astrometry. Before its release we fixed a test in dated records. The test uses 49,940 nearby main-sequence pairs, flags any star with a DR4 non-single-star solution, a resolved third companion or a renormalised unit weight error above 1.2, removes flagged pairs, and fits a forward model of orbits, noise, selection and residual hidden companions. The model scales Newtonian gravity by 1 + μ(B − 1), where B is the galaxy-calibrated MOND boost. DR4 flags 11.6% of the pairs. With them removed, the velocity boost is 0.00% (68% interval 0–0.94%) for 36,050 pairs with noise below 25% of the circular speed and 2.05% (0.74–3.49%) for 30,899 pairs with noise below 50 m s⁻¹. Galaxy-calibrated MOND is excluded at 9.9σ and 8.1σ, after the χ² profiles are scaled for an imperfect fit (reduced χ² 2.2 and 2.7). The pre-registered rule names no reading between Newton and a boost of a few per cent, because the two samples disagree. MOND with a sharper interpolation function, predicting 3–4%, is disfavoured at 2.5–3.2σ in the first sample and allowed in the second. Raising every DR4 parallax by 0.046 mas changes none of this. A recheck made after the result, under a rule fixed before it ran, replaces the model's mass table by a published one and widens the velocity scale: the exclusion stands, at 8.9σ and 7.9σ.

## 1. Introduction

In MOND the gravitational acceleration departs from Newton's law below an acceleration a₀ [1], which galaxy rotation curves put at about 1.2 × 10⁻¹⁰ m s⁻² [15]. Pairs of stars more than a few thousand AU apart orbit at such accelerations. Inside the Milky Way, its own field (about 1.8a₀ at the Sun) suppresses the effect, but MOND with the interpolation function fitted to those rotation curves [15] still predicts relative velocities 17–19% faster than Newton's at separations of 10,000 AU and more, by our calculation (Appendix A); Banik and Zhao [2] found about 20% with a simpler function. Gaia's proper motions and parallaxes give the sky-projected relative velocity of tens of thousands of such pairs within 200 pc.

Studies of Gaia DR3 reach opposite conclusions. Chae [3, 4] and Hernandez [5] report a boost consistent with MOND, γ ≈ 1.4–1.5 in terms of an effective gravitational constant (as compiled in [9]). Banik et al. [6] and Cookson et al. [7] find Newton preferred, the former at 19σ. On a sample of 36 pairs with accurate 3D velocities, Chae et al. [8] report γ = 1.60, while Saad & Ting [9] reanalyse the same pairs and find γ = 1.00 (+0.24, −0.19). Chae & Yoon [10] argue that data-quality cuts and multiple-star modelling explain the disagreements in their favour. The common thread is that undetected companions inflate relative velocities, and that the fraction of pairs hiding one, perhaps 10–40%, has had to be modelled rather than measured.

Gaia DR4 [11] publishes 66 months of epoch astrometry. Its non-single-star tables give orbital and acceleration solutions for many unresolved companions, its resolved-pair tables list close companions, and its astrometric goodness-of-fit flags others. This paper reports a test of galaxy-calibrated MOND against Newton on DR4 whose sample, flags, model, statistic and decision lines were fixed in dated records before DR4 was released.

## 2. Pre-registration

The test has three dated records (working-notebook section 114 of the author's records).

- **13 November 2026.** A commitment: rerun the forward model of Section 3 on DR4 with the companion fraction DR4 measures. A boost below 2% favours Newton, 3–4% matches MOND with a sharp interpolation, and 12% or more revives galaxy-calibrated MOND.
- **26 November 2026, six days before DR4 (amendment 1).** It fixed the parent sample, the counterpart and flag definitions, the fitting and the read-off of the boost, and what is reported when results fall between readings. It also corrected the companion step, after a rehearsal on DR3 (Section 4) showed that the commitment read literally is biased. Fixing the model's companion fraction at the share Gaia flags makes the model attribute the undetected companions' fast tail to gravity.
- **2 December 2026, at DR4's release and before any pair was matched.** A schema check found one renamed column (`dr3_neighbourhood` names the DR4 identifier `source_id`). That single name was substituted.

The decision run and its check run were then executed once, on 3 December 2026. Neither the code nor the rule changed after the result.

## 3. Data and method

### 3.1 Pairs

The parent sample is the El-Badry, Rix & Heintz catalogue of wide binaries from Gaia EDR3 [12]. We keep pairs with both stars on the main sequence, a chance-alignment probability below 1%, EDR3 RUWE below 1.2 for both stars and a parallax of the first star above 5 mas: 49,940 pairs.

Each star's DR4 counterpart is the nearest source listed for it in DR4's `dr3_neighbourhood` table. Positions, parallaxes, proper motions, their errors and G magnitudes are then taken from DR4's `gaia_source`. The selection cuts are applied to the DR4 values:
- the two parallaxes agree within 3σ;
- the distance is under 200 pc;
- both masses can be estimated from absolute G with a main-sequence mass–luminosity table;
- the projected separation is 200–30,000 AU.

Two samples follow, by the noise of the relative tangential velocity: below 25% of the circular speed √(GM/s), and below 50 m s⁻¹.

### 3.2 Companion flags

A star is flagged if any of these holds:
- DR4 gives it a non-single-star solution, in `nss_two_body_orbit`, `nss_acceleration_astro`, `nss_non_linear_spectro`, `nss_multiple_orbits`, `nss_vim_fl`, `rvs_two_body_orbit` or their supplementary tables;
- it forms a resolved pair in `nss_resolved_pair` with any source other than its wide partner;
- its DR4 RUWE exceeds 1.2.

A pair is flagged if either star is.

### 3.3 Forward model

The model is unchanged from the version first applied to EDR3; Appendix A gives it in full. For each pair it draws random Keplerian orbits with that pair's masses and projected separation.

- **Orbits.** Eccentricities follow a power law, f(e) ∝ e to the power α, with α = 1 below 1,000 AU and α_w beyond 3,000 AU [13], interpolated between. Orbital phases are uniform in mean anomaly and orientations isotropic.
- **Hidden companions.** A fraction f_c of pairs carries an unseen third star. It adds up to 40% to the mass and kicks the measured star by a velocity drawn log-normally around v_k.
- **Noise and selection.** Each simulated pair passes through its own Gaia noise, the catalogue's bound-orbit cut and the same noise debiasing as the data.
- **Gravity.** Newton's law multiplied by 1 + μ(B − 1). B is the boost of galaxy-calibrated MOND in the Milky Way's external field [2], so μ = 0 is Newton and μ = 1 is galaxy-calibrated MOND, a velocity boost of 16.8% in this sample.

The data and the model are compared through three statistics in ten bins of projected separation: the median of ṽ = v_t/√(GM/s), with v_t the sky-projected relative velocity, its 90th percentile, and the fraction above √2. That makes 30 numbers. With no noise and no companions, the model's Newtonian median ṽ is 0.548; close pairs measure 0.549.

### 3.4 Decision

- **Decision run B.** Flagged pairs are removed. The model is fitted with the residual companion fraction (0–40%), the kick (0.15–1.2 km s⁻¹), α_w (1–2) and an overall velocity scale κ (0.95–1.03, which absorbs an error in the mass calibration) free, at each μ on a grid: 0 to 0.3 in steps of 0.025, then 0.4, 0.5, 0.7 and 1. Each pair gets 16 random orbits, and the run is repeated with an independent draw of 17. The decision uses the mean of the two χ² profiles. When the reduced χ² (25 degrees of freedom) exceeds 1, the profile is divided by it. The boost is the vertex of a parabola through the lowest grid point and its neighbours. Its 68% interval is where the scaled profile rises by 1.
- **Readings.** Below 2% favours Newton; 3–4% matches MOND with the sharper ("standard") interpolation; 12% or more revives galaxy-calibrated MOND. A reading is named only if both noise samples, and both draws of each, give it. No reading is named from a fit with reduced χ² above 5.
- **Check run A.** Every pair is kept, with the companion fraction fixed at the flagged share, as the commitment first read. It is reported beside B and expected to be biased upward (Section 4).

## 4. Rehearsal on DR3

The whole chain was run on the same pairs' DR3 values before DR4 existed. Stand-in flags marked close resolved companions: `ipd_frac_multi_peak` above 2 or `ipd_gof_harmonic_amplitude` above 0.1 for either star, which flag 8.7% and 6.8% of the two samples.

- **Reproduction.** With the EDR3 grid and four orbits per pair, the rebuilt sample gives boosts of 6.9% and 2.6%, against the earlier 6.0% and 2.4%. Five extra pairs moved the first value by 0.9%. Going from 4 to 16 orbits per pair moved the decision run's first value from 4.7% to 3.3%. That is Monte Carlo noise of about 1%, as wide as the 3–4% band, hence the two draws of 16 and 17 orbits.
- **The amended rule.** Run B gave 3.3% (1.2–6.1%) and 0.7% (0–4.3%). Galaxy-calibrated MOND was 5.3σ and 5.4σ away.
- **The rule as first read.** Fixing the companion fraction at the flagged share gave 14% and 10.7%, with reduced χ² 7.8 and 5.4. That is the bias the amendment removed.

## 5. Results

**Counts.**
- All 49,940 parent pairs and 99,880 stars are recovered. 99,868 stars have a listed DR4 counterpart, all with DR4 astrometry.
- 10,184 stars are flagged.
- 11 pairs are lost because a star has no counterpart, and 3,224 (6.5%) because one star's nearest listed counterpart has no parallax or proper motion. 46,705 pairs remain.
- After the model's cuts, 40,774 pairs have noise below 25% of the circular speed, of which 4,724 are flagged (11.6%), leaving 36,050 for run B; 34,877 have noise below 50 m s⁻¹, of which 3,978 are flagged (11.4%), leaving 30,899.
- On EDR3 the same cuts left 39,602 and 22,942 pairs. DR4's smaller errors let half again as many through the absolute cut.

**Decision run B** (Figure 1, Table 1).

| sample | pairs | boost (68%) | reduced χ² | Newton | galaxy-calibrated MOND | draws (16 / 17 orbits) |
|---|---|---|---|---|---|---|
| noise < 0.25 v_c | 36,050 | 0.00% (0–0.94) | 2.20 | 0σ | excluded at 9.9σ | 0.00 (0–0.78) / 0.00 (0–1.13) |
| noise < 50 m s⁻¹ | 30,899 | 2.05% (0.74–3.49) | 2.70 | 1.5σ | excluded at 8.1σ | 2.25 (0.98–3.55) / 1.87 (0.48–3.39) |

- **Readings.** The first sample reads Newton in both draws. The second falls between the named readings (2–3%); its draws read "between" and Newton.
- **Rule outcome.** The rule names no reading, because the samples disagree. Both fits can be read (reduced χ² below 5).
- **Fitted parameters.** At the best fits the residual companion fraction is 15% and 10%, the kick 0.3 km s⁻¹, α_w = 1.3 and κ = 0.95–0.96.

**Reported with the rule.** MOND with the sharper interpolation (3–4%) has a scaled Δχ² of 6.3 at 3% and about 10 at 4% in the first sample, so it is disfavoured at 2.5–3.2σ. In the second sample the values are 0.5 and 1.5, so it is allowed.

**Check run A.** It gives 5.87% (3.16–7.65%; reduced χ² 4.18) and 4.04% (2.39–6.47%; 3.23). Both lie between the readings and both sit 2–6 points above run B, as the rehearsal predicted.

**After the decision: published star masses.** The model's mass table was written with the code, and its source was not recorded. Against a published dwarf sequence [14] it makes the predicted speeds 2.3% too high on average (Appendix A), and the velocity scale κ, which absorbs such an error, sat on the lower edge of its grid in the first sample. We therefore fixed a recheck in a further dated record, on 26 December 2026, before running it. It repeats decision run B with the published masses and κ from 0.85 to 1.08. The claim against galaxy-calibrated MOND would stand if both samples still exclude it at 5σ or more, and be withdrawn if either gave less than 3σ. It stands, at 8.9σ and 7.9σ (Table 2). κ settles at 0.97–1.00, inside the original grid. The boost still names no reading: 0.00% (0–0.51%) and 2.51% (0.99–3.97%), with Newton 0.6σ from the best fit in the second sample. With the parallaxes raised as well (next paragraph), both samples read Newton; that fit was reported and does not decide. This is a check on data already seen. It removes a doubt about the result; it is not new evidence for it.

| fit | noise < 0.25 v_c | MOND | noise < 50 m s⁻¹ | MOND | κ |
|---|---|---|---|---|---|
| decision run, 3 December | 0.00% (0–0.94) | 9.9σ | 2.05% (0.74–3.49) | 8.1σ | 0.95–0.97 |
| **recheck: published masses, κ 0.85–1.08** | 0.00% (0–0.51) | 8.9σ | 2.51% (0.99–3.97) | 7.9σ | 0.97–1.00 |
| old masses, same row order as the recheck | 0.00% (0–1.09) | 9.6σ | 2.27% (0.96–3.69) | 7.7σ | 0.94–0.96 |
| published masses, parallaxes +0.046 mas | 0.00% (0–0.75) | 8.3σ | 1.24% (0–3.96) | 8.1σ | 0.96–0.99 |
| published masses, α_w up to 3 | 0.00% (0–0.51) | 8.7σ | 2.51% (0.99–3.97) | 7.9σ | 0.97–1.00 |

*Table 2. The recheck and the fits reported beside it. The published masses change the first sample's cut, which is relative to the circular speed: 35,974 pairs in place of 36,050.*

**After the decision: the parallax zero point.** DR4 parallaxes run about 0.03 mas below DR3's, and quasars put DR4's zero point near −0.047 mas. With every DR4 parallax raised by 0.046 mas, run B gives 0.00% (0–0.39%) and 2.07% (0.68–3.37%), and galaxy-calibrated MOND is excluded at 8.9σ and 8.8σ. Within 200 pc the shift is under 1% of the parallax. The free scale κ absorbs any uniform velocity scaling, and the boost is read from how velocities change with separation.

![Figure 1](figure1.svg)

*Figure 1. Scaled Δχ² of decision run B against the velocity boost, for noise below 25% of the circular speed and below 50 m s⁻¹; dots mark the best fits. Dotted: check run A, biased upward by design. Shaded: the readings fixed before DR4.*

## 6. Discussion

**Galaxy-calibrated MOND.** Galaxy-calibrated MOND fails this test in both samples, at 8–10σ after scaling for the imperfect fit. On EDR3 the same model disfavoured it at 4.8–5.6σ, with the companion fraction left wholly to the fit. DR4's flags remove 11–12% of pairs outright, and the fits then need a residual 10–15% of companions rather than 15–20%. In terms of an effective gravitational constant, galaxy-calibrated MOND corresponds to γ ≈ 1.37–1.42. Larger values, such as the γ = 1.6 reported for 36 pairs [8], lie further from these data, although converting a velocity boost that varies with separation into a single γ is approximate.

**Newton against a small boost.** The test does not separate Newton from a boost of a few per cent. The clean-noise sample (noise below 25% of v_c) gives exactly zero, with an upper end of about 1%. The absolute-noise sample, which keeps more distant pairs, gives 2.05 ± 1.4%. Both fits leave a reduced χ² of 2.2–2.7, so the model misses structure at about 1.5 times the noise, and the quoted intervals are already widened for that. On EDR3 the same model gave 6% and 2.4% for these two samples. With DR4's flags the larger value has fallen to zero. That points to unmodelled companions or noise, rather than gravity, as the source of the earlier excess.

**What would settle it.** A boost of 1–3% needs a model whose residuals fall to the noise in both samples. Two further steps would help: DR4 radial velocities for the brighter pairs, giving 3D relative velocities, and Gaia DR5's longer baseline for companions with periods beyond DR4's reach.

**Limitations.**
- The parent sample was selected on EDR3, so pairs that EDR3 rejected for poor astrometry and DR4 would keep are missing.
- Masses come from absolute G through a main-sequence table, with no metallicity term. The free scale κ absorbs an overall offset but not a mass-dependent one; exchanging the model's table for a published one moves the exclusion of galaxy-calibrated MOND by 0.2–0.7σ (Table 2).
- The simulated orbits are drawn in the order of the pairs, and the row order of the decision run was not kept. Refetching the same rows reproduces every count and every measured statistic exactly, but each pair then gets other random orbits, and χ² moves by 2–7 (standard deviation over seven orders).
- The model's companion population is parametric: one kick scale and up to 40% extra mass.
- The run was made through the Gaia archive's anonymous service in a browser page. A wrapper retried throttled jobs and pre-submitted identical queries. No query text changed, and the record of the run gives the code's checksums.

## Appendix A. The forward model

**Data.** For each pair the parallax is the inverse-variance mean of the two stars' parallaxes ϖ, and the distance is d = 1/ϖ. Each star's proper motion is turned into a velocity in a common Cartesian frame, and the relative velocity is projected onto the plane perpendicular to the pair's mean line of sight. The projected separation is s = θd, where θ is the angle between the stars. Each mass follows from absolute G through Table A1, interpolated linearly in log mass. The circular speed is v_c = √(GM/s), with M the sum of the two masses.

**Noise and debiasing.** The noise σ on each component of the relative velocity has two parts, added in quadrature. The first comes from the proper-motion errors: d times the square root of half the sum of the squares of the four proper-motion errors (two components for each star). The second is the perspective effect of the stars' common radial velocity, taken as 35 km s⁻¹ times θ/√2. The observed relative speed v_obs is debiased as ṽ = √(max(v_obs² − 2σ², 0))/v_c. Only ṽ < 3 enters the statistics.

**Selection.** The parent catalogue keeps only pairs whose proper-motion difference is consistent with a bound orbit: below the speed of a circular orbit of total mass 5 M☉ at the projected separation, 2.1 km s⁻¹ × √(1,000 AU/s), plus twice its error [12]. The model drops each simulated pair that exceeds the same limit, plus 2σ, before debiasing.

**Orbits.** Each pair gets R random Keplerian orbits with semi-major axis and GM set to 1. The eccentricity is u to the power 1/(α + 1) for uniform u, which gives f(e) ∝ e to the power α. Here α = 1 below 1,000 AU, α_w beyond 3,000 AU, and α changes linearly in log s between them. The mean anomaly is uniform and the orientation isotropic. The projected relative speed times the square root of the projected separation gives the Newtonian ṽ of that orbit, which does not depend on the semi-major axis.

**Gravity.** The model velocity is ṽ κ β(y), where y = GM/(s² a₀). For galaxy-calibrated MOND, β is the angle-averaged QUMOND boost of a point mass in an external field of 1.8a₀. It uses the interpolation function ν(y) = 1/(1 − exp(−√y)) fitted to galaxy rotation curves [15], and passes from the isolated limit to the field-dominated one. The test scales the boost as 1 + μ(β − 1).

**Companions.** With probability f_c a simulated pair carries a hidden companion. Its velocity is multiplied by √(1 + 0.4u) for uniform u, which adds up to 40% unseen mass. A kick of size (v_k/v_c) exp(z), with z standard normal, is then added at a random angle in the sky plane.

**Measurement.** Gaussian noise of σ/v_c is added to each sky-plane component. The bound-orbit limit and the debiasing are then applied as for the data.

**Statistics and χ².** In each of ten bins of s (edges 200, 500, 1,000, 2,000, 3,500, 5,000, 7,000, 10,000, 14,000, 20,000 and 30,000 AU), the data and each model give the median ṽ, the 90th percentile and the fraction above √2. The data's errors come from 200 bootstrap resamples for the median and the 90th percentile, and are binomial for the fraction, with a floor of 0.004. Each error is inflated by (1 + 1/R) for the model's own Monte Carlo noise. The random numbers are common to every grid point, so profiles over μ are smooth.

| M_G | M (M☉) | M_G | M (M☉) |
|---|---|---|---|
| 1.0 | 2.40 | 5.8 | 0.85 |
| 2.0 | 1.90 | 7.0 | 0.70 |
| 2.6 | 1.60 | 8.4 | 0.57 |
| 3.4 | 1.35 | 9.6 | 0.45 |
| 4.3 | 1.10 | 11.6 | 0.23 |
| 4.6 | 1.00 | 12.7 | 0.16 |
| 4.9 | 0.95 | 14.3 | 0.10 |

*Table A1. Main-sequence masses against absolute G, as used by the model (interpolated linearly in log mass; stars outside 1.0 ≤ M_G ≤ 14.3 are dropped).*

**The masses and the velocity scale (checked on 25 December 2026, after the result).** Table A1 was written with the model and its source was not recorded. Against the dwarf sequence of Pecaut & Mamajek [14] (table version 2022.04.16) its masses run from 2% too low (at M_G = 4.9) to 11% too high (at M_G = 11.6). Between M_G = 4 and 12 the predicted velocities are 2.3% too high on average, and between 1% too low and 7% too high at a given M_G. The free scale κ absorbs the average, but not a change of the mix of stellar masses with separation. In the decision run κ is 0.95–0.97, below 1 as this offset would make it, and in the sample with noise below 25% of the circular speed it lies on the lower edge of its grid, 0.95, for every boost up to 6.7%. The recheck of Section 5 therefore repeats the fit with the published masses, interpolated linearly in log mass between all the entries of [14] in the same range of M_G, and with a wider κ. The decision of 3 December and Table A1 are left as they were.

## Declaration of AI use

This work was done with an AI system, Claude, made by Anthropic; the author calls it Kristy AI Birkeland, in honour of Kristian Birkeland. The author chose the questions and directed the work. The AI system searched and summarised the literature, wrote and ran the analysis code, made the figures and drafted the text. It also wrote each test's decision rule, which was fixed in a dated commit before the data were combined. The AI system is not an author, because it cannot take responsibility for the work. This is a working version: the author has not finished reviewing the text or checking its references, and takes full responsibility for its content, including any errors. Anthropic took no part in the work and has not reviewed it. So that every number can be checked independently, the code and the derived results are public (see Data and code availability).

## Data and code availability

The El-Badry, Rix & Heintz catalogue is public (VizieR J/MNRAS/506/2269), and Gaia DR4 is public through the ESA archive. The analysis code (`code/wb_dr4.js`, `code/wide_binaries_model.js`), the DR3 rehearsal, the DR4 results and the recheck (`code/wb_refit.js`, `code/wb_refit_result.json`) are at https://github.com/ProAITech/cosmology-public. The dated pre-registration records (13 and 26 November 2026, before Gaia DR4 was released, 2 December 2026, before any pair was matched, and 26 December 2026, before the recheck was run) are kept in a private working repository of the author and are available from the author on request.

## References

1. Milgrom, M. (1983). A modification of the Newtonian dynamics as a possible alternative to the hidden mass hypothesis. *Astrophys. J.* 270, 365.
2. Banik, I. & Zhao, H. (2018). Testing gravity with wide binary stars like α Centauri. *Mon. Not. R. Astron. Soc.* 480, 2660. arXiv:1805.12273.
3. Chae, K.-H. (2023). Breakdown of the Newton–Einstein standard gravity at low acceleration in internal dynamics of wide binary stars. *Astrophys. J.* 952, 128. arXiv:2305.04613.
4. Chae, K.-H. (2024). Robust evidence for the breakdown of standard gravity at low acceleration from statistically pure binaries free of hidden companions. *Astrophys. J.* 960, 114. arXiv:2309.10404.
5. Hernandez, X. (2023). Internal kinematics of Gaia DR3 wide binaries: anomalous behaviour in the low acceleration regime. *Mon. Not. R. Astron. Soc.* 525, 1401. arXiv:2304.07322.
6. Banik, I. et al. (2024). Strong constraints on the gravitational law from Gaia DR3 wide binaries. *Mon. Not. R. Astron. Soc.* 527, 4573. arXiv:2311.03436.
7. Cookson, S. A., Banik, I., El-Badry, K., Sutherland, W. et al. (2026). A quality framework for testing gravity with wide binaries: no evidence for MOND. *Mon. Not. R. Astron. Soc.* 547, stag342. arXiv:2602.24035.
8. Chae, K.-H. et al. (2026). Detection of gravitational anomaly at low acceleration from a highest-quality sample of 36 wide binaries with accurate 3D velocities. *Astrophys. J.* 1013, 133. doi:10.3847/1538-4357/aec134. arXiv:2601.21728.
9. Saad, S. M. & Ting, Y.-S. (2026). No gravitational anomaly in wide binaries from forward modeling of 3D orbits. *Open J. Astrophys.* 9. doi:10.33232/001c.170182. arXiv:2603.11015.
10. Chae, K.-H. & Yoon, Y. (2026). Revisiting data quality control and multiple-star modeling in wide binary gravity tests: confirmation of MOND-type gravitational anomaly at low acceleration. arXiv:2607.14450.
11. Gaia Collaboration (2026). Gaia Data Release 4. Content and properties. arXiv:2612.06191.
12. El-Badry, K., Rix, H.-W. & Heintz, T. M. (2021). A million binaries from Gaia eDR3: sample selection and validation of Gaia parallax uncertainties. *Mon. Not. R. Astron. Soc.* 506, 2269. arXiv:2101.05282.
13. Hwang, H.-C., Ting, Y.-S. & Zakamska, N. L. (2022). The eccentricity distribution of wide binaries and their individual measurements. *Mon. Not. R. Astron. Soc.* 512, 3383. arXiv:2111.01789.
14. Pecaut, M. J. & Mamajek, E. E. (2013). Intrinsic colors, temperatures, and bolometric corrections of pre-main-sequence stars. *Astrophys. J. Suppl.* 208, 9. arXiv:1307.2657.
15. McGaugh, S. S., Lelli, F. & Schombert, J. M. (2016). Radial acceleration relation in rotationally supported galaxies. *Phys. Rev. Lett.* 117, 201101. arXiv:1609.05917.
