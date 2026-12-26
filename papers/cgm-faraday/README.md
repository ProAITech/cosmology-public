# The minor-axis Faraday excess around nearby galaxies at 0.9 GHz: absent in the south, not specific to the minor axis in the north

Tony Tong (Pro AI Technology)

> **Working paper, version of 25 December 2026.** Not peer reviewed and not yet on arXiv. The author has not finished reviewing it. Comments and corrections are welcome as [issues](https://github.com/ProAITech/cosmology-public/issues).

© 2026 Pro AI Technology, LLC. Text and figures: [CC BY-NC-ND 4.0](https://creativecommons.org/licenses/by-nc-nd/4.0/). Share them with credit, unchanged and not for commercial use.

## Abstract

Heesen et al. reported magnetic fields in the circumgalactic medium of nearby galaxies: at 144 MHz, 29 LOFAR sight lines that pass within 100 kpc of inclined galaxies, close to their minor axes, show a median |RRM| larger by 3.7 ± 0.9 rad m⁻² than sight lines farther out. We repeated their definitions on the SPICE-RACS DR2 rotation measures at 0.9 GHz, about ten times denser and covering the southern sky, with the test, its null and its decision fixed in a dated record before any galaxy was placed on the rotation-measure sky. Around 249 inclined RC3 galaxies, 308 minor-axis sight lines within 100 kpc give an excess of −0.36 rad m⁻² against −0.38 ± 0.44 for the galaxy list turned in Galactic longitude (t = +0.05). By the frozen rule the excess is not seen, and 3.7 rad m⁻² is excluded at 4.0σ (3.0σ with the published conservative error); the data allow a circumgalactic rotation of at most 2.9 rad m⁻² rms, against about 9.8 implied by the published medians. The null result is carried by the southern sky, which the original sample did not cover: its 204 sight lines give t = −0.88. In the north, where the original galaxies lie, an analysis made after the result finds an excess of 1.3 rad m⁻² (t = +3.1) on 104 minor-axis sight lines, consistent with the published value at 1.6σ. It is not specific to the minor axis: it appears on the major axis and around all northern galaxies (t = +4.0), where the original work found none, and it sits in the sight lines with the larger rotation-measure errors (t = +5.9 against +1.7). A separate pre-registered test finds that bright radio sources do not disturb nearby rotation measures enough to produce it. We conclude that the minor-axis excess is not a general property of nearby galaxies, and that the northern signal, whatever its origin, does not show the minor-axis geometry that would mark outflows.

## 1. Introduction

Magnetic fields in the gas around galaxies are expected from outflows, which carry the fields of the disc into the halo, and from accretion. Faraday rotation of polarized background sources is one of the few ways to detect them. Heesen et al. [1] used the 2,461 rotation measures of the LOFAR Two-metre Sky Survey (LoTSS) DR2 grid at 144 MHz [2] around 183 galaxies of the Palomar sample (B_T ≤ 12.5, north of the equator). Around galaxies in general they found no excess. For galaxies inclined by 55° or more, and sight lines within 45° of the minor axis, the median |RRM| within 100 kpc was 7.8 ± 0.9 rad m⁻², against 4.1 ± 0.2 rad m⁻² between 100 and 1,000 kpc: an excess of 3.7 ± 0.9 rad m⁻² (4.1σ), or ± 1.3 rad m⁻² (2.8σ) with a running-median background, from 29 sight lines. They read it as outflows magnetizing the halo to a few tenths of a microgauss.

The geometry fits what simulations predict, but its size does not. In TNG50 the circumgalactic field is stronger along the minor axis, as outflows require, yet the predicted minor-to-major contrast in rotation measure is about 0.05 rad m⁻², two orders of magnitude below the reported excess [3]. A stack of MeerKAT rotation measures around star-forming galaxies in the MIGHTEE field probed the same gas at higher redshift [4]. The 144 MHz result rests on 29 sight lines, and its inclination and azimuth cuts were chosen after the full sample showed nothing. That makes it a natural target for a replication fixed in advance on independent data.

The SPICE-RACS DR2 catalogue [5], from ASKAP at 799.5–1087.5 MHz, offers about ten times the density of the LoTSS grid over the southern sky and up to Dec +49°. Rotation measure does not depend on frequency, so magnetized gas around a galaxy gives the same rotation at 0.9 GHz as at 144 MHz. Fewer such sight lines are lost to depolarization at the higher frequency, so if anything the excess should be larger.

## 2. Data

**Galaxies.** The Third Reference Catalogue of Bright Galaxies (RC3) [6], with B_T ≤ 12.5 (the Palomar sample's limit), Dec ≤ +45° and |b| ≥ 20°. Distances are from the Cosmicflows-4 distance moduli [7] where the PGC number matches (458 galaxies), otherwise V_GSR/70 Mpc for V_GSR > 500 km s⁻¹ (157); galaxies are kept for 1 < d ≤ 110 Mpc. Of the 615 galaxies kept (median distance 20.2 Mpc), 249 have an inclination of 55° or more and a position angle, 131 of them south of the equator. Inclination comes from log R25 with an intrinsic axis ratio of 0.2.

**Rotation measures.** SPICE-RACS DR2 rows with its four quality flags (signal-to-noise, leakage, channel and Stokes I fit) all clear, finite RM and positive error, merged per source with inverse-variance weights, and |b| ≥ 20°: 92,169 sources from 333,174 usable rows. The residual RM is RRM = RM − the median RM of the other sources within 3° (at least 10).

All three catalogues were read into browser memory from the VizieR mirror at CfA; the analysis code was checked against its committed hash in the page before it ran.

## 3. Method

The test was fixed in a dated record (commit `fd0f1f4`, 30 November 2026) before any galaxy was placed on the SPICE-RACS sky, with the code and a synthetic test.

**Geometry**, as in [1]. Each source is assigned to the galaxy that gives the smallest impact parameter b = 17.453 θ(°) d(Mpc) kpc. The azimuth φ is the angle between the source's direction from that galaxy and the galaxy's minor axis, folded to 0–90°.

**Statistic.** Sample M is the sources whose galaxy has i ≥ 55° and a position angle, with φ < 45°. E is the median |RRM| of M at b < 100 kpc minus the mean of the nine median |RRM| of M in 100 kpc bins from 100 to 1,000 kpc.

**Null.** The galaxy list is turned in Galactic longitude by 200 angles drawn uniformly in 10°–350°, each galaxy keeping its latitude, distance, inclination and position angle, and E is recomputed each time. t = (E − null mean)/null sd.

**Decision.** Fewer than 30 sight lines: not tested. t ≥ 3: seen (replicated if E lies within 2√(sd² + 0.9²) of 3.7). |t| < 2 and E + 3 sd < 3.7: not seen. Otherwise unresolved. The tension with 3.7 rad m⁻² is reported with each published error, 0.9 and 1.3 rad m⁻².

**Synthetic test.** On 500 random galaxies and sources at the survey's density and scatter, the statistic gave E ≈ 0 with a null scatter of 0.30–0.33 rad m⁻² and read *not seen* in three of three skies. A circumgalactic rotation of 10 rad m⁻² rms added on the minor-axis sight lines gave E = 2.9–3.5 at t = 10–13, read *replicated* in three of three.

## 4. Results

**The frozen test.** 308 sight lines lie within 100 kpc on the minor axes of 249 inclined galaxies. Their median |RRM| is 4.70 rad m⁻², against a background of 5.06 rad m⁻², so E = −0.36 rad m⁻². The rotated galaxy lists give −0.38 ± 0.44, so t = +0.05: *not seen*. The 95% upper limit on E is +0.37 rad m⁻². The published 3.7 rad m⁻² is excluded at 4.0σ with its bootstrap error and at 3.0σ with its conservative one, as the rule computes them; measured from the null mean instead of from zero, the exclusion is 3.7σ and 2.7σ. The rule's reported rows agree: the major axis gives E = −0.23, all galaxies with no cuts E = −0.01 (1,575 sight lines), galaxies inclined below 55° E = +0.45, and the southern galaxies alone, which the original sample did not cover, t = −0.88 on 204 sight lines.

![Figure 1](draft_figure.svg)

*Figure 1. The excess of median |RRM| within 100 kpc over the rotated-sky null, with ±1σ from the rotations. Red: the published 144 MHz value and, open, what injecting the published medians into these 308 sight lines gives. Filled blue: the frozen test and the rows reported with it. Open blue: rows computed after the result.*

**The size the data allow** (after the result). Adding a Gaussian rotation of rms s to the 308 sight lines raises E along a curve that reaches the observed upper limit at s = 2.9 rad m⁻². The published medians, 7.8 against 4.1 rad m⁻², imply s ≈ 9.8 rad m⁻², which would give E = +4.2 here. Within 50 kpc, t = −0.7.

**North and south** (after the result; none of this changes the decision). The 308 sight lines come from 109 galaxies, two thirds of them south of the equator; NGC 55 at 2 Mpc alone contributes 54. Split by hemisphere, Table 1 shows a clear difference.

*Table 1. The statistic E by hemisphere, against each subset's own rotated null (rad m⁻²). All rows after the result.*

| subset | sight lines | E | null | t |
|---|---|---|---|---|
| north, minor axis | 104 | +1.26 | −0.65 ± 0.61 | +3.1 |
| north, minor axis, d < 8 Mpc | 25 | +4.33 | −0.47 ± 1.32 | +3.6 |
| north, minor axis, d ≥ 8 Mpc | 79 | +0.83 | −0.64 ± 0.76 | +1.9 |
| north, major axis | 126 | +0.36 | −0.68 ± 0.64 | +1.6 |
| north, all galaxies | 611 | +0.58 | −0.62 ± 0.30 | +4.0 |
| north, all, without 67 galaxies near M87 | 546 | +0.55 | −0.57 ± 0.34 | +3.3 |
| north, all, RM error ≤ 1.5 rad m⁻² | 288 | +0.01 | −0.69 ± 0.41 | +1.7 |
| north, all, RM error > 1.5 rad m⁻² | 323 | +1.46 | −0.56 ± 0.35 | +5.9 |
| south, minor axis | 204 | −0.80 | −0.18 ± 0.70 | −0.9 |
| south, all galaxies | 964 | −0.28 | −0.16 ± 0.44 | −0.3 |

In the north, where the galaxies of [1] lie, the minor-axis excess over the null is 1.9 ± 0.6 rad m⁻², which does not exclude 3.7 rad m⁻² (1.6σ). The nearest northern galaxies give an excess of the published size, on 25 sight lines. But the northern excess has none of the geometry that would mark outflows. It is present around all northern galaxies, on the major axis as well as the minor, at 30–100 kpc (t = +3.8) more than within 30 kpc (t = +1.8), and it does not depend on Virgo. It sits in the sight lines with the larger rotation-measure errors: those above 1.5 rad m⁻² give t = +5.9, those at or below it t = +1.7. The northern sight lines near galaxies are not worse measured than the background (median error 1.58 against 1.79 rad m⁻²), and the number of sources near galaxies is as the null predicts in both hemispheres and both error classes (|t| ≤ 1.4). The south shows nothing in any subset.

**Bright sources.** An excess carried by poorly measured sources, strongest at the declinations ASKAP observes at low elevation, suggests an instrumental cause. The most obvious is bright radio sources whose sidelobes or residual leakage corrupt the rotation measures of faint sources near them. We tested this separately, with its own rule fixed in advance (Entry 193). Faint sources 1.5′–8′ from a source of 0.3 Jy or more, away from galaxy clusters, show an excess RM variance of +10.3 ± 6.0 rad² m⁻⁴ (t = +1.7) over the bright list turned in longitude, and +4.3 ± 7.5 rad² m⁻⁴ at Dec ≥ +15°. Raising the northern median |RRM| by 1.3 rad m⁻² needs about 29 rad² m⁻⁴ of added variance, above the 95% limit of 16.6 at those declinations. Bright neighbours do not explain the northern excess.

## 5. Discussion

**What the test shows.** Over the sky as a whole, inclined nearby galaxies show no minor-axis Faraday excess at 0.9 GHz, and a rotation of the size reported at 144 MHz would have been seen at about 4σ. The southern sky, independent of the original sample in both galaxies and sight lines, gives nothing. A minor-axis excess of a few rad m⁻² within 100 kpc is therefore not a general property of nearby galaxies at this sensitivity.

**The north.** The northern excess is the part of the result that could rescue the original claim, and it does not. An outflow-driven field should favour the minor axis and should not appear around galaxies in general; [1] found no excess around galaxies in general at 144 MHz. The northern excess at 0.9 GHz is about as strong on the major axis, appears around all northern galaxies, and is carried by the sight lines with the larger errors. That pattern points to a systematic of the northern SPICE-RACS sky that correlates with the positions of bright galaxies, or to a feature of the northern Galactic foreground on the scale of galaxy haloes, more than to circumgalactic fields. We have not identified it. It is not bright neighbouring sources, not Virgo, and not a deficit or excess of sources near galaxies. Because the original galaxies are all northern, we cannot exclude that their 144 MHz excess shares this northern origin; the 25 sight lines near the nearest northern galaxies that reproduce its size were found after the result and carry the same caveats.

**Frequency.** Rotation measure is independent of frequency, but the samples are not. At 144 MHz, sources behind gas whose rotation varies across them depolarize and drop out, so the LoTSS grid favours quiet sight lines. A magnetized halo would therefore show more readily at 0.9 GHz, not less. The rotation measures at the two frequencies agree on sources detected in both surveys to about 1 rad m⁻² rms (Entry 188), so a frequency-dependent error of the size at issue is unlikely.

**Simulations.** The absence of a general excess is what TNG50 predicts: a minor-to-major contrast near 0.05 rad m⁻² [3], far below what a stack of a few hundred sight lines can detect. The 0.9 GHz bound of 2.9 rad m⁻² rms on the added rotation corresponds, for an electron density of 10⁻⁴ cm⁻³ along a path of 100 kpc and a field reversing every 10 kpc, to a line-of-sight field of about 1.1 μG, so the few tenths of a microgauss that [1] inferred remain open.

**What would decide the northern excess.** The same test on the full POSSUM survey [8], on LoTSS DR3 with its larger grid, or on VLASS rotation measures in the north, fixed in advance with these definitions. A northern excess that follows the survey's error structure rather than the galaxies' axes would confirm a systematic.

## 6. Conclusions

1. Around 249 inclined nearby galaxies, 308 minor-axis sight lines within 100 kpc show no Faraday excess at 0.9 GHz (t = +0.05). The published 3.7 rad m⁻² is excluded at 3.0–4.0σ by a test fixed in advance; the added rotation is below 2.9 rad m⁻² rms at 95%.
2. The southern sky, not covered by the original sample, shows nothing in any subset.
3. The northern sky shows an excess of 1–2 rad m⁻² that is not specific to the minor axis, appears around all galaxies, and sits in the less well-measured sight lines. It is not caused by bright neighbouring sources. Its origin is open, and it is more likely a survey or foreground systematic than circumgalactic fields.

## Declaration of AI use

This work was done with an AI system, Claude, made by Anthropic; the author calls it Kristy AI Birkeland, in honour of Kristian Birkeland. The author chose the questions and directed the work. The AI system searched and summarised the literature, wrote and ran the analysis code, made the figures and drafted the text. It also wrote each test's decision rule, which was fixed in a dated commit before the data were combined. The AI system is not an author, because it cannot take responsibility for the work. This is a working version: the author has not finished reviewing the text or checking its references, and takes full responsibility for its content, including any errors. Anthropic took no part in the work and has not reviewed it. So that every number can be checked independently, the code and the derived results are public (see Data and code availability).

## Data and code availability

SPICE-RACS DR2, RC3 and Cosmicflows-4 are public and were read from VizieR; the queries, the checksums of the data held in memory and the derived results are at https://github.com/ProAITech/cosmology-public (the folders for Entries 190 and 193 under `entries/`). The dated pre-registration records (fixed before any galaxy, and later any bright source, was placed on the rotation-measure sky) are kept in a private working repository of the author and are available from the author on request.

## References

1. Heesen, V. et al. (2023). Detection of magnetic fields in the circumgalactic medium of nearby galaxies using Faraday rotation. *Astron. Astrophys.* 670, L23. arXiv:2302.06617.
2. O'Sullivan, S. P. et al. (2023). The Faraday rotation measure grid of the LOFAR Two-metre Sky Survey: data release 2. *Mon. Not. R. Astron. Soc.* 519, 5723. arXiv:2301.07697.
3. Ramesh, R., Nelson, D., Heesen, V. & Brüggen, M. (2023). Azimuthal anisotropy of magnetic fields in the circumgalactic medium driven by galactic feedback processes. *Mon. Not. R. Astron. Soc.* arXiv:2305.11214.
4. Böckmann, K. et al. (2023). Probing magnetic fields in the circumgalactic medium using polarization data from MIGHTEE. *Astron. Astrophys.* 678, A56. arXiv:2308.11391.
5. Thomson, A. J. M. et al. (2026). The Rapid ASKAP Continuum Survey VII: SPICE-RACS second data release. arXiv:2605.16917.
6. de Vaucouleurs, G. et al. (1991). *Third Reference Catalogue of Bright Galaxies*. Springer, New York.
7. Tully, R. B. et al. (2023). Cosmicflows-4. *Astrophys. J.* 944, 94. arXiv:2209.11238.
8. Gaensler, B. M. et al. (2025). The Polarisation Sky Survey of the Universe's Magnetism (POSSUM): science goals and survey description. *Publ. Astron. Soc. Aust.* 42, e091. arXiv:2505.08272.
