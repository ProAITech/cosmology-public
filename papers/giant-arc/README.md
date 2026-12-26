# A pre-registered test of the Giant Arc with DESI DR1 Mg II absorbers

Tony Tong, Pro AI Technology. Working paper, version 2\
First drafted 20 November 2026, updated 26 December 2026

Comments and corrections are welcome as [issues](https://github.com/ProAITech/cosmology-public/issues).

© 2026 Pro AI Technology, LLC. Text and figures: [CC BY-NC-ND 4.0](https://creativecommons.org/licenses/by-nc-nd/4.0/). Share them with credit, unchanged and not for commercial use.

## Abstract

The Giant Arc is a reported gigaparsec-scale structure of Mg II absorbers at z ≈ 0.8, found in quasar spectra from the Sloan survey and quoted at about 4.5σ. We test it with the DESI DR1 Mg II absorber catalogue, which holds 270,529 absorbers, most on sightlines the discovery did not use. The test was fixed in a dated record before any absorber near the field was counted. In a band 1,000 by 200 comoving Mpc through the Arc's reported position, in the discovery's redshift slice 0.742 ≤ z ≤ 0.862, DESI holds 78 absorbers where 82.8 are expected from absorbers at other redshifts on the same sightlines: an excess of −0.06 ± 0.12. The same band at 52 other places in the DESI footprint gives +0.01 ± 0.14, and 34 of the 52 are higher than the Arc's. An excess above +18% is excluded at 95% confidence. An earlier count in an independent Sloan-based catalogue had found +34% ± 19%; DESI does not confirm it. Two further counts were fixed in a dated record after this result and before they were made. With only absorbers of rest equivalent width W₂₇₉₆ ≥ 0.6 Å the excess is −0.09, against +0.01 ± 0.15 in the null bands, so weak lines do not hide an excess. And DESI finds the Arc's own absorbers: 37 of its 44 published members have a DESI quasar within 1′, where 4.9 would match by chance, and on 21 of them DESI lists an Mg II absorber in the slice, against 0.7% of the field's other quasars. The band that holds these absorbers is not overdense in DESI's denser sampling. The published member positions put 37 of the Arc's 44 members inside this band, and the published overdensity then predicts an excess of +41% to +52%, 3.3 to 4.0 standard deviations above the DESI count (2.9 to 4.4 across the quoted error and the wider band). That overdensity was measured on members picked out by the linking itself and is biased high for that reason, so the gap adds little to the count. The companion structure, the Big Ring, lies outside the DR1 footprint and cannot yet be tested.

## 1. Introduction

Lopez, Clowes and Williger [1] reported the Giant Arc: a chain of Mg II absorbers about 1 Gpc long at z ≈ 0.8, centred near RA 215.4°, Dec +38.4°, found by linking absorbers in the Sloan-based catalogues of Zhu and Ménard. They quoted about 4.5σ from single-linkage clustering, 3.0σ from the Cuzick–Edwards test and 4.8σ from a power-spectrum analysis, and an overdensity δρ/ρ ≈ 1.3 ± 0.3 within the structure. The same authors later reported a Big Ring about 12° to the north [2] and joined both into a larger "Giant Ring" [3]. Structures of this size would exceed the scale at which the standard model expects homogeneity. Sawala et al. [7] and Sawala and Teeriaho [4] showed that the discovery's linking algorithm finds similar patterns in uniform random points and in simulations of the standard model. Lopez and Clowes [8] replied that an enhanced analysis of the same simulation finds no gigaparsec structures. Both sides worked with simulated or random points, not with new absorbers along the Arc.

Two difficulties attend any test. Absorbers can be found only on sightlines to background quasars, which are unevenly spread and of uneven quality. And a structure found by looking at one catalogue should be tested on data that played no part in finding it. DESI's first data release supplies such data [5].

An earlier step in this inquiry (Entry 66) ran the discovery's recipe on a second Sloan-based catalogue [6]. It found a linked group at the Arc's position at 4.3σ by the published test. But the same test gave 4.3σ or more in six of 53 other volumes of the survey, and a plain count in a band through the Arc gave 36 absorbers against 26.8 expected, +34% with ±19% counting noise. That left the question open.

## 2. Data and pre-registration

We use the DESI DR1 Mg II absorber value-added catalogue v1.0: 270,529 absorbers on 204,019 quasar sightlines. The catalogue lists absorbers only. Quasars searched and found to have none are not in it. The expected count in any region is therefore built from absorbers at other redshifts on the same sightlines (Section 3).

The decision rule (sample, slice, band, expected count, null, thresholds and checks) was written into a dated record and committed (commit `96074ac`, 14 November 2026) before any value in the table was read. The first read of values was a whole-table summary that the rule specified. No amendment was needed. Deviations are listed in Section 6. Two further counts, asked for by a review after the result, were fixed in a dated follow-up rule (commit `ba0886c`, 23 November 2026) before either was made (Section 4).

## 3. Method

**Sample.** Redshift warnings clear (ZWARN = 0); background quasar at 0.862 < z ≤ 3.1, beyond the slice; minimum line signal-to-noise at least 3; duplicates removed. This leaves 191,538 absorbers.

**Slice and projection.** The discovery's: 0.742 ≤ z_MgII ≤ 0.862, projected about the cluster at RA 215.405°, Dec +38.361° with gnomonic offsets times 2,837 Mpc (flat, Ω_m = 0.27, H₀ = 70).

**Band and statistic.** The band is |x| ≤ 500 Mpc east–west and |y| ≤ 100 Mpc north–south, along the Arc's reported run. N is the number of sample absorbers in the slice inside the band. N_oth counts sample absorbers in the same band of sky at comoving distances 1,815–2,515 or 3,153–3,853 Mpc, in front of and behind the slice. R is the ratio of slice to outer absorbers over the whole table with the Arc's field left out, 0.2696. The expected count is R × N_oth and the excess is E = N/(R N_oth) − 1. Because N_oth is measured on the same sightlines, E is insensitive to where the quasars are and how good their spectra are.

**Null.** The same band, slice and statistic at lattice nodes over the DESI footprint (Dec −10° to +80° in steps of 5°; RA in steps of 22°/cos Dec). A node is kept if each of its band's five 200 Mpc cells holds at least half the median outer count per cell, and if its band does not overlap the Arc's. 52 nodes remain.

**Decision.** *Supported*: E ≥ +0.20 and above every null value. *No excess*: (E − mean)/sd < 2, with the one-sided 95% limit E + 1.645 sd. Otherwise *unresolved*.

## 4. Results

| | |
|---|---|
| absorbers in the band, N | 78 |
| expected, R × N_oth = 0.2696 × 307 | 82.8 |
| excess E | −0.058 ± 0.119 (Poisson) |
| 52 null bands | mean +0.013, sd 0.145; maximum +0.28 |
| (E − mean)/sd | −0.49; 34 of 52 null bands are higher |
| one-sided 95% limit on E | +0.18 |
| outcome by the frozen rule | **no excess** |

The earlier +0.34 ± 0.19 from the second Sloan-based catalogue lies 1.7 of its errors above the DESI value.

**Checks fixed in advance, not decisive.**
- *A band 300 Mpc wide:* 118 against 126.4, E = −0.07.
- *The neighbouring slices.* The slice just below (0.630–0.742) holds 80 against 59, E = +0.36, with rank probability 0.037 among the null bands; the slice above (0.862–0.991) has E = −0.14. Allowing for two slices examined, the lower one is at about p = 0.07. The second Sloan-based catalogue had shown the same pattern, 33 against 22.8. The two catalogues share sightlines, so these are not independent. We report it as a feature to test in DESI DR2, not as a detection.
- *Linking.* The discovery's linking test is uninformative on DESI: at the scaled linking length the field is near percolation, and the largest group holds 78% of the field's absorbers.

**The Big Ring.** We froze a second rule for the Big Ring (annulus 140–260 Mpc about RA 216°, Dec +50°, with a search over 81 centres). The DR1 footprint ends near Dec +48° to +50° at that right ascension and the annulus holds one absorber, so by the rule's coverage requirement it is *not tested*. A release that covers it would measure the annulus excess to about ±0.14. The southern half of the Giant Ring's shell, which is covered, shows +0.03 ± 0.13.

**Two further counts, fixed after the result.** A review of this manuscript asked whether the weaker absorbers that DESI finds dilute an excess traced by strong ones, and whether DESI finds the Arc's own absorbers at all. Both counts were fixed in a dated follow-up rule before either was made. Only one whole-table number had been read for the power estimate: 88% of the sample has W₂₇₉₆ ≥ 0.6 Å, and 68% has W₂₇₉₆ ≥ 1.0 Å, where W₂₇₉₆ is the catalogue's rest-frame equivalent width of the 2796 Å line [9]. DESI's sample is already mostly strong, so the first count can differ little from the main one.

*Strong absorbers.* The same band, estimator and 52 null bands, keeping absorbers with W₂₇₉₆ ≥ 0.6 Å, the cut at which the second Sloan-based catalogue's linked group was largest; W₂₇₉₆ ≥ 1.0 Å and the slice below are reported only.

| sample | N | expected | E | null mean ± sd | (E − mean)/sd | 95% limit |
|---|---|---|---|---|---|---|
| all absorbers (main result) | 78 | 82.8 | −0.06 | +0.01 ± 0.14 | −0.49 | +0.18 |
| W₂₇₉₆ ≥ 0.6 Å (decides) | 69 | 75.4 | −0.09 | +0.01 ± 0.15 | −0.64 | +0.17 |
| W₂₇₉₆ ≥ 1.0 Å | 49 | 59.9 | −0.18 | +0.02 ± 0.17 | −1.17 | +0.10 |
| W₂₇₉₆ ≥ 0.6 Å, slice 0.630–0.742 | 78 | 54.2 | +0.44 | −0.01 ± 0.15 | +2.94 | |

By the follow-up rule the outcome is again **no excess**. Keeping only strong lines lowers E rather than raising it, and the excess the published overdensity implies (Section 5) lies 3.0 to 4.3 null standard deviations above the strong count. In the slice below, E rises from +0.36 to +0.44 with the cut; one of the 52 null bands is higher (rank probability 0.038). These are mostly the same absorbers as in the check above, so this is not a new result.

*The published members.* For each of the Arc's 44 main members (positions as in Section 5) we took the nearest DESI DR1 quasar with ZWARN = 0 and 0.862 < z ≤ 3.1 [5]. 37 lie within 1′, at a median separation of 0.23′, where 4.9 would match by chance (from the member positions moved 0.3° in 100 random directions each); three members have no DESI quasar within 10′. On 21 of the 37 matched sightlines DESI lists an absorber in the slice (z = 0.773 to 0.850, median W₂₇₉₆ = 1.07 Å), against 0.7% of the 80,701 DESI quasars in the field (binomial probability about 2 × 10⁻³⁵). By the rule the members are **recovered**: DESI finds about two thirds of the Arc's absorbers where it has a spectrum (0.65 after allowing for chance matches). Inside the band, 30 of the 37 members have a DESI quasar and 16 are recovered, 15 of them at W₂₇₉₆ ≥ 0.6 Å.

So the strong count above already includes 15 of the Arc's own absorbers, and it is still six below expectation. The null of the main result is not a failure to see the Arc's absorbers. They are there; what DESI does not see is the excess they were taken to mark. DESI's other sightlines through the same band, about three times as many as the Sloan-based count's, find absorbers at the mean rate.

![Figure 2](figure2.svg)

*Figure 2. (a) The Arc's 44 published main members on DESI DR1: an absorber in the slice found again (filled), a DESI quasar within 1′ with no absorber listed (open), no DESI quasar within 1′ (cross); the shaded strip is the test band. (b) The band's excess E for all absorbers and for strong ones, against the 52 null bands (grey: ±1 and ±2 standard deviations), with the excess the published overdensity implies (red). Made by `followup_figure.py` from `followup.json`.*

## 5. What the published Arc predicts for the band

This section was added after the result was known and is not part of the frozen rule.

The discovery's numbers predict a band excess, and its Figure 5 fixes how much of the Arc the band holds.

**Members.** The main linked group has 44 members at δρ/ρ = 1.3 ± 0.3 [1], so 44 × δ/(1 + δ) = 25 of them (22 to 27 across the quoted error) are in excess of the mean density. We read the members' positions from the vector graphic of the discovery's Figure 5 (`ga_members.py`) and projected them as in Section 3. **37 of the 44 lie inside the 200 Mpc band, and 41 inside the 300 Mpc band**: f = 0.84 and 0.93. The members span −404 to +348 Mpc along the band and −104 to +200 Mpc across it.

**Field count.** Sawala et al. [7] report that the discovery's field of 1,541 by 1,615 by 338 Mpc contains 504 absorbers, of which the Arc is 44; we take that as the count. The discovery paper itself says only that the Arc is about 7% of the field's absorbers, which for 44 members would imply about 630, and we carry that as a conservative alternative. The 200 Mpc band then expects 40.5 to 50.6 absorbers at the mean density, and the 300 Mpc band 60.8 to 76.

**Prediction against measurement,** if DESI's absorbers trace the same structure:

| band | members inside | predicted E (δ = 1.3) | measured E | null sd | prediction above DESI |
|---|---|---|---|---|---|
| 200 Mpc wide | 37 of 44 | +0.41 to +0.52 | −0.06 | 0.145 | 3.3 to 4.0 sd |
| 300 Mpc wide | 41 of 44 | +0.30 to +0.38 | −0.07 | 0.117 | 3.2 to 3.8 sd |

Letting δ range over its quoted error as well, 1.0 to 1.6, the prediction lies 3.0 to 4.4 standard deviations above the DESI value in the narrow band and 2.9 to 4.1 in the wide one. The DESI absorbers therefore disagree with the published overdensity at about 3 to 4σ. The band does contain the Arc, so dilution does not explain the null.

**What this comparison can and cannot show.** The published overdensity was measured inside a hull drawn around members that the linking algorithm had selected, and Sawala et al. [7] found such values to be typical of linked groups in random and simulated points. A number obtained this way is biased high, and independent data are expected to fall short of it whether or not a real structure is present. The gap of 3 to 4σ therefore shows that DESI does not reproduce the published overdensity. It is not a second measurement against the Arc: the evidence against an excess is the count of Section 4.

![Figure 1](figure1.svg)

*Figure 1. (a) The Giant Arc's published members in the test's tangent plane, with the bands 200 and 300 Mpc wide. (b) The excess E in 52 null bands across the DESI footprint (grey), in the Arc's band (blue line), and as the published overdensity predicts for δ = 1.3 (dark red) and δ = 1.0 to 1.6 (light red). Made by `figure.py`.*

**Assumptions.**
- The positions are read from the figure's vector graphic, whose axes are labelled RA 200 to 225 and Dec 30 to 45 in degrees (confirmed on the rendered figure). They are as accurate as the plotted circles, about 0.01°; the 37 members matched to DESI quasars lie a median 0.23′ (0.004°) from them (Section 4).
- The Arc's excess members are assumed to be spread among its members evenly.
- DESI's Mg II sample, which reaches weaker lines on more sightlines, finds the members themselves again (21 of the 37 it observes; Section 4). That it would respond to a real overdensity as the Sloan-based sample did is assumed.
- The secondary group of 11 absorbers, 4 of them in the narrow band, is left out; including it raises the prediction.

## 6. Discussion

The DESI absorbers show no excess at the Giant Arc's reported position in its reported redshift slice. The limit, +18% at 95%, excludes the +34% that a second Sloan-based catalogue suggested, though at only 1.7σ, and is well above the roughly 3% that the standard model expects for a volume of this size. The test therefore removes the support the Arc had from plain counts. Section 5 shows that the band holds 84% of the Arc's published members and that the published overdensity would predict a count about 3 to 4 standard deviations above what DESI finds. Because that overdensity is biased high by the way its members were selected, we do not count this as separate evidence. It does not show that no modest structure exists there. The two further counts close the two obvious escapes. The null holds for strong absorbers alone, and DESI lists the Arc's own absorbers: the band lacks an excess not because DESI misses the members but because its other sightlines through the same volume find absorbers at the mean rate.

Five limits apply:
- **Shared sightlines.** DESI sightlines shared with the discovery's catalogue were not removed. That would matter for a confirmation; it does not weaken a null. The band count includes 16 of the Arc's own members and is at the mean with them.
- **Precision.** The band's counting noise is ±12%, not the ±7% the rule's introduction projected from the catalogue's overall size, because DESI's gain in this field is a factor of three in expected count and not eight.
- **Dilution.** The published overdensity, δρ/ρ ≈ 1.3, refers to the volume the linked members enclose, not to the band. Section 5 converts between them using the published member positions; the conversion rests on a field count the discovery paper does not state.
- **Scope.** The test is of an overdensity in a fixed band, not of the discovery's linked-group statistic, which cannot be applied at DESI's density.
- **After the result.** The two counts of Section 4 were fixed after the main result was known, though before they were made. The strong cut removes only 12% of the sample, so it could not have differed much from the main count.

**Deviations from the frozen text.** The median used for the coverage rule was taken over lattice cells with at least one outer absorber, since most of the lattice lies outside DESI. The rule did not say this.

## Declaration of AI use

This work was done with an AI system, Claude, made by Anthropic; the author calls it Kristy AI Birkeland, in honour of Kristian Birkeland. The author chose the questions and directed the work. The AI system searched and summarised the literature, wrote and ran the analysis code, made the figures and drafted the text. It also wrote each test's decision rule, which was fixed in a dated commit before the data were combined. The AI system is not an author, because it cannot take responsibility for the work. This is a working version: the author has not finished reviewing the text or checking its references, and takes full responsibility for its content, including any errors. Anthropic took no part in the work and has not reviewed it. So that every number can be checked independently, the code and the derived results are public (see Data and code availability).

## Data and code availability

The DESI DR1 Mg II absorber catalogue is public. The analysis code and the derived results are at https://github.com/ProAITech/cosmology-public (the folders for Entries 167 and 169 under `entries/`). The dated pre-registration record (fixed before the catalogue was opened) is kept in a private working repository of the author and is available from the author on request.

## References

1. Lopez, A. M., Clowes, R. G. & Williger, G. M. (2022). A Giant Arc on the Sky. *Mon. Not. R. Astron. Soc.* 516, 1557. doi:10.1093/mnras/stac2204. arXiv:2201.06875.
2. Lopez, A. M., Clowes, R. G. & Williger, G. M. (2024). A Big Ring on the Sky. *J. Cosmol. Astropart. Phys.* 2024(07), 055. doi:10.1088/1475-7516/2024/07/055. arXiv:2402.07591.
3. Lopez, A. M. & Clowes, R. G. (2026). Evidence for a Giant Ring enveloping the Big Ring. *Mon. Not. R. Astron. Soc.*, stag2450. doi:10.1093/mnras/stag2450. arXiv:2604.17534.
4. Sawala, T. & Teeriaho, M. (2025). The Giant Arc – filament or figment? *Open J. Astrophys.* 8. doi:10.33232/001c.145931. arXiv:2505.11072.
5. DESI Collaboration (2025). Data Release 1 of the Dark Energy Spectroscopic Instrument. arXiv:2503.14745; Mg II absorber catalogue v1.0, https://data.desi.lbl.gov/doc/releases/dr1/vac/mgii-absorber/.
6. Seyffert, E. N. et al. (2013). Precious metals in SDSS quasar spectra II: tracking the evolution of strong, 0.4 < z < 2.3 Mg II absorbers with thousands of systems. *Astrophys. J.* 779, 161.
7. Sawala, T. et al. (2025). The Emperor's New Arc: gigaparsec patterns abound in a ΛCDM universe. *Mon. Not. R. Astron. Soc. Lett.* 541, L22. arXiv:2502.03515.
8. Lopez, A. M. & Clowes, R. G. (2025). Gigaparsec structures are nowhere to be seen in ΛCDM: an enhanced analysis of LSS in FLAMINGO-10K simulations. arXiv:2504.14940.
9. Napolitano, L. et al. (2023). Detecting and Characterizing Mg II Absorption in DESI Survey Validation Quasar Spectra. *Astron. J.* 166, 99. arXiv:2305.20016.
