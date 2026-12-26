# The large-scale alignment of quasar optical polarizations: Galactic where the dust points along it, not repeated where it does not. Two pre-registered tests

Tony Tong (Pro AI Technology)

> **Working paper, version of 25 December 2026.** Not peer reviewed and not yet on arXiv. The author has not finished reviewing it. Comments and corrections are welcome as [issues](https://github.com/ProAITech/cosmology-public/issues).

© 2026 Pro AI Technology, LLC. Text and figures: [CC BY-NC-ND 4.0](https://creativecommons.org/licenses/by-nc-nd/4.0/). Share them with credit, unchanged and not for commercial use.

## Abstract

The optical polarization vectors of quasars have been reported to align over regions about a gigaparsec across, in a sample of 355 objects. Polarization by aligned Galactic dust is the main mundane explanation, and has been judged insufficient. We test it by subtraction. Planck's map of polarized dust emission at 353 GHz predicts, through the measured ratio of submillimetre to visible polarization, the Stokes vector that Galactic dust adds to each quasar, with no free parameter. The test, its statistic and its thresholds were fixed in a dated record before the dust map was opened, and the angle conventions were verified on stars before any quasar was corrected. Before correction, the quasar polarization angles follow the predicted foreground direction (mean cos 2Δ = +0.230 ± 0.038), and the alignment statistic stands at 3.2σ after allowing for the choice of neighbourhood size. After subtracting the predicted foreground it falls to 1.85σ (p = 0.032). That is below the 2σ line set in advance, by a margin that the 10% uncertainty of the foreground's amplitude spans (1.61σ to 2.04σ). Subtracting the same vectors turned in random directions leaves it at 3.6–4.7σ. The foreground is small, 0.16% in the median against 1.4% for the quasars, but the sample was selected at p ≥ 0.6% and a fifth of it has a predicted foreground above a quarter of the measured polarization. A simulation with randomly oriented quasars, the predicted foreground and the sample's cut reproduces the observed alignment, the link, and the residual left after correction, with no cosmological alignment. The same simulation accounts for the link that strongly polarized quasars retain to the foreground direction. The two regions in which the alignment was first found behave differently. In the southern region A3 the quasar angles, the foreground and the angles of nearby stars share one direction (126–132°). There the correction lowers the count of aligned quasars measured after the region was defined from 14 of 18 to 12, and dust alone reproduces the region's alignment in 6–11% of simulated samples. In the northern high-redshift region A1 the foreground and the stars point at 58°, 50° away from the quasars. There the correction leaves the count unchanged: 27 of 40 quasars measured after the region was defined fall in the predicted sector (P = 0.0028). Dust alone gives as many in 0.1–0.2% of samples. A second pre-registered test took the 20 quasars in A1 measured after 2005, in two later catalogues, which no alignment study had used. After the correction 9 of them fall in the sector, where uniform angles give 8.9 (P = 0.57). Their corrected angles have no preferred direction. The 2005 rate, taken as exact, is excluded at 97% confidence; compared directly, the two samples differ at P = 0.08, so a weaker alignment in A1 is not excluded. We conclude that no part of the alignment has so far been shown both to survive the removal of the Galactic foreground and to repeat on new quasars.

## 1. Introduction

Hutsemékers and collaborators found that quasar optical polarization vectors are not randomly oriented over very large regions of the sky and redshift [1, 2], and reported the effect again on further measurements [10]. Proposed readings include cosmic rotation, mixing of photons with light pseudoscalars, and large-scale order in the structures hosting the quasars. The Galactic interstellar medium polarizes starlight by a few tenths of a percent at high latitude, along the local magnetic field, which is itself coherent over large angles. The original authors restricted the sample to p ≥ 0.6% and |b| ≥ 30° to limit this, and found no correlation with stellar polarization [2]. Pelgrims [3] compared the sample with Planck's 353 GHz polarization and found signatures of dust contamination at 2σ for about 30% of the quasars, argued that dust cannot fully account for the alignments, and recommended either a correction or a quality criterion. He did not attempt the subtraction, which he left to future work. Here the correction is applied and the alignment test repeated.

## 2. Data

- **Quasars.** The 355 quasars of [2] (VizieR J/A+A/441/915): polarization degree p ≥ 0.6%, angle error ≤ 14°, |b| ≥ 30°.
- **Dust.** The Planck PR3 GNILC thermal dust map at 353 GHz, Stokes Q and U at a uniform 80′ resolution [4].
- **Stars.** Heiles's compilation of stellar polarizations [5], used only to verify angle conventions.

## 3. Method

**Predicted foreground.** Dust emission is polarized perpendicular to the plane-of-sky field and dust extinction parallel to it. Planck measured the ratio of polarized emission at 353 GHz to the degree of visible polarization on the same sight lines, P₃₅₃/p_V = 5.4 MJy sr⁻¹ [6]. The visible Stokes vector added by the Galaxy is then (q, u) = −(Q, U)₃₅₃ / 5.4 MJy sr⁻¹ with Q and U in MJy sr⁻¹ in the IAU convention, rotated from the Galactic to the equatorial frame. We average Q and U within 0.5° of each quasar. This is the foreground at f = 1; f scales its amplitude.

**Convention check.** For 144 stars at |b| ≥ 30°, beyond 300 pc, with polarization detected at 3σ, the mean cos 2Δ between the measured and predicted angles is +0.72 ± 0.06, and the measured polarization is 1.2 times the predicted one in the median. The frame rotation reproduces the catalogue's Galactic and equatorial angles to 0.3°.

**Statistic.** As in [1, 2], the S_D statistic of Jain et al. [11]: for each quasar the polarization angles of its n nearest neighbours in comoving space are parallel-transported to its position, D_i is the length of their mean unit vector in 2θ, and S_D is the mean of D_i. Its significance is measured against 10,000 shuffles of the angles over the positions, for n = 10, 20, 30, 50 and 80; a global p-value from the same shuffles allows for the choice of n.

**Pre-registration.** The following rule was committed to a dated record (commit `7f866dd`, 21 November 2026, 09:47 UTC) before the dust map was opened. Subtract f times the predicted foreground from all 355 quasars. Let S(f) be the significance of the global p-value. If S(1) < 2σ, the alignment is Galactic. If S(1) ≥ 3σ and the alignment also stays above 3σ at the amplitude f* where the link between corrected angles and the foreground direction vanishes, the alignment survives. Intermediate cases are unresolved or, if f* ≤ 1.5, Galactic within the template's uncertainty. The quasar and star tables had been analysed before, with a stellar foreground and a fitted amplitude; that analysis found the alignment falling from about 5σ to 2σ in the 243 quasars with enough stars, and motivated this test.

## 4. Results

| foreground removed | σ for n = 10, 20, 30, 50, 80 | global p | S |
|---|---|---|---|
| none | 3.20, 3.60, 4.24, 4.23, 3.33 | 0.0006 | 3.24σ |
| predicted (f = 1) | 1.77, 1.85, 2.38, 2.51, 1.74 | 0.032 | **1.85σ** |
| f* = 2.05 | 0.50, 0.73, 0.87, 0.60, 0.56 | 0.36 | 0.37σ |

By the rule, S(1) < 2σ: the alignment is classed as Galactic. The margin is small; the uncertainty of the foreground's amplitude spans the line (Limits, below). A second set of 10,000 shuffles gives 3.06σ, 1.84σ and 0.31σ for f = 0, 1 and 2.

The predicted foreground has a median of 0.16% (quartiles 0.10–0.30%). Its ratio to the measured quasar polarization has a median of 0.12; it exceeds 0.25 for 21% of the sample and 0.5 for 6%.

**The link.** The mean cos 2Δ between quasar angles and the predicted foreground direction is +0.230 ± 0.038 before correction, +0.150 at f = 1, and crosses zero at f* = 2.05 (Figure 1, right).

**Controls.** Subtracting the same vectors, each turned by an independent random angle, leaves the n = 30 alignment at 3.56–4.73σ at f = 1 (ten trials; 2.38σ with the true directions) and at 2.45–4.11σ at f* (0.87σ with the true directions). The fall is therefore produced by the direction of the foreground, not by the noise the subtraction adds (Figure 1, left).

**Variants listed in advance.** Re-applying p ≥ 0.6% after the f = 1 correction removes 29 quasars and gives 1.30σ for the remaining 326. With neighbours on the sky only, the alignment is 3.00σ before correction and 1.47σ after. The link is +0.29 ± 0.07 for p = 0.6–1.0%, +0.23 ± 0.07 for 1.0–1.6%, +0.18 ± 0.09 for 1.6–3% and +0.19 ± 0.08 above 3%.

![Figure 1](figure1.svg)

*Figure 1. Left: significance of the alignment against the amplitude of the subtracted foreground, in units of Planck's prediction: 30 neighbours (points), the global value over five neighbourhood sizes (dotted), and the range of eight trials with randomly turned foreground vectors (grey). Right: the link between corrected quasar angles and the foreground direction, with its 1σ band. The scan in f was made after the pre-registered result.*

## 5. Discussion

**Why a 0.16% foreground matters.** The sample was cut at 0.6%, and most quasars are intrinsically polarized below 1%. A foreground of 0.1–0.3% rotates such vectors by several degrees and, more importantly, decides which of them pass the cut: a weakly polarized quasar passes more easily when the foreground adds to its polarization than when it subtracts. The survivors therefore lean toward the foreground's angle even after the true foreground is removed. This selection effect is a natural reason for the link to persist to f* ≈ 2 and for the 1.85σ that remains at f = 1.

**A simulation without cosmic alignment.** We placed synthetic quasars at the 355 positions with random polarization angles and a log-normal intrinsic polarization, added the predicted foreground and the catalogued measurement errors, and redrew each until it passed p ≥ 0.6% (120 samples per case; made after the pre-registered result).

| parent median p | foreground | link before | link after f = 1 | f* | alignment, n = 30 (σ) | after f = 1 (σ) |
|---|---|---|---|---|---|---|
| data | | 0.230 | 0.150 | 2.05 | 4.24 | 2.38 |
| 0.5% | predicted | 0.247 ± 0.039 | 0.129 | 1.72 ± 0.21 | 4.45 ± 1.73 | 1.48 ± 1.42 |
| 0.8% | predicted | 0.184 ± 0.034 | 0.083 | 1.61 ± 0.25 | 2.74 ± 1.50 | 0.70 ± 1.11 |
| 0.3% | predicted | 0.312 ± 0.034 | 0.184 | 1.84 ± 0.17 | 6.64 ± 1.68 | 2.85 ± 1.39 |
| 0.5% | twice predicted | 0.409 ± 0.036 | 0.326 | 2.79 ± 0.20 | 9.56 ± 1.92 | 6.84 ± 1.80 |
| 0.5% | none | 0.001 ± 0.039 | −0.115 | 0.28 ± 0.21 | 0.01 ± 1.07 | 1.22 ± 1.23 |

A foreground of the predicted size, acting on a sample cut at 0.6%, produces an alignment of 3–6σ and a link of 0.18–0.31 by itself, and the link then ends at 1.6–1.8 times the predicted amplitude. The observed values lie in that range. A foreground twice as large is excluded. With the parent whose observed median matches the sample's (0.8%), the simulated values are 1–1.8σ below the data, so the simple parent accounts for most but perhaps not all of the signal; the true parent is unlikely to be a single log-normal.

**Strongly polarized quasars.** For the 80 quasars polarized above 3% the link is +0.19 ± 0.08, which at first sight exceeds what a 0.16% foreground can do. The simulation gives +0.14 ± 0.16, +0.12 ± 0.11 and +0.08 ± 0.09 in that band for parents with median 0.5%, 0.8% and a two-part parent (80% with median 0.4%, 20% with median 2.5%), and 37%, 25% and 12% of simulated samples reach the observed value. The foreground is far from uniform, and where it is large it raises a quasar's observed polarization as well as setting its angle. The two-part parent reproduces the link in all four bands of polarization and overall (0.228 against 0.230).

**The original regions (made after the pre-registered result).** Hutsemékers et al. [2] tested two regions defined by eye in the first paper [1] with a binomial count of angles in a sector 80° wide: A1, at B1950 right ascension 11h15m–14h29m and 1.0 ≤ z ≤ 2.3, sector 146°–46°; A3, at 21h20m–24h00m and 0.7 ≤ z ≤ 1.5, sector 84°–164°. Their 'new sample' leaves out the quasars of [1], from which the regions and sectors were chosen. It is therefore the fair test. Our reading of the catalogue reproduces all four of their counts: 42 of 56 and 27 of 40 in A1 (full and new), 24 of 29 and 14 of 18 in A3.

| region, sample | n | in sector: measured | after f = 1 | at f* | dust alone (parent 0.5%, 0.8%) | share of dust-only samples reaching the measured count | V toward sector centre: measured, after f = 1 |
|---|---|---|---|---|---|---|---|
| A1, new | 40 | 27 (P = 0.0028) | 27 (0.0028) | 27 | 16.5 ± 3.1, 17.0 ± 3.1 | 0.1–0.2% | 1.99, 2.18 (P = 0.015) |
| A1, full | 56 | 42 (3.3 × 10⁻⁶) | 41 (1.2 × 10⁻⁵) | 41 | 23.0 ± 3.6, 23.6 ± 3.6 | < 0.05% | 3.41, 3.62 |
| A3, new | 18 | 14 (0.0043) | 12 (0.049) | 11 (0.12) | 11.1 ± 2.0, 10.3 ± 2.1 | 6–11% | 2.62, 2.19 |
| A3, full | 29 | 24 (2.6 × 10⁻⁵) | 22 (5.9 × 10⁻⁴) | 21 | 17.4 ± 2.6, 16.4 ± 2.6 | 0.3–0.9% | 4.36, 3.84 |

Uniform angles put 44% of a region's quasars in its sector. The V statistic is √(2n) times the mean of cos 2(θ − μ), with μ the sector's centre (6° for A1, 124° for A3); it is distributed as a unit normal for random angles.

In A3 the predicted foreground has a median of 0.21% and a mean angle of 130°, with 93% of its angles inside the sector; 17 stars from [5] in the same patch (|b| ≥ 30°, beyond 300 pc) have a mean angle of 132°, and the quasars 126–132°. The A3 alignment points along the Galactic polarization, and among the quasars measured after its definition it is reduced by the correction to what dust alone gives.

In A1 the predicted foreground has a median of 0.14% and a mean angle of 58°, with only 16% of its angles inside the sector, and 50 stars in the patch have a mean angle of 58°. The quasars point at 8–18°. Dust there pushes angles out of the sector: dust alone puts fewer quasars in it than uniform angles would (16.5–17.0 against 17.8). Correcting for it does not lower the count, and slightly raises the directional statistic. The A1 alignment is therefore not Galactic. In the new sample its significance is P = 0.0028 for the binomial count that [2] defined, 0.015 for the directional test after correction, and 0.09 for a test that ignores the sector (Rayleigh). Of the two regions defined in advance, one survives the correction at this level.

**Region A1 on quasars measured later (a second pre-registered test).** Two catalogues published after the alignment studies give 278 further quasar polarizations, from EFOSC2 at La Silla in 2003 and 2007 [8] and from FORS at the VLT in 2008 and 2015 [9]. The rule was fixed in a dated record before any row was read. It used A1's limits and sector, the 2005 cuts (p ≥ 0.6%, angle error ≤ 14°, |b| ≥ 30°), quasars more than 10″ from any of the 355, and the same correction. The decision on the binomial count was set in advance: *confirmed* at P ≤ 0.00135; *not repeated* if the one-sided 95% upper bound on the in-sector share fell below the 2005 rate, 27/40; *supported* at P ≤ 0.05; otherwise *unresolved*. Twenty quasars qualify. Nine fall in the sector after the correction, the same nine as before it; uniform angles give 8.9 (P = 0.57). The upper bound on the share is 0.653, so the 2005 rate is not repeated. At that rate nine or fewer would occur 3.1% of the time. That treats the 2005 rate as exact. It is itself a count of 27 in 40, in a region and sector chosen on earlier data; compared directly, 27 of 40 against 9 of 20 gives P = 0.08 (Fisher's exact test, one-sided; 0.11 two-sided). The test also had limited power. Had the 2005 rate been the true one, the rule would have returned *supported* or better in 51% of samples of 20 and *not repeated* in 3%; with no alignment it returns *not repeated* in 61%. The corrected angles show no preferred direction (Rayleigh R = 0.13, P = 0.73), and their mean, 58°, is the direction of the dust and stars in this patch. Three of the 20 belong to one large quasar group; without them the count is 8 of 17. Combined with the 40 quasars of 2005 it is 36 of 60 (P = 0.011). The A1 alignment therefore rests on the measurements made up to 2005 [2, 10], in a region and sector chosen by eye from earlier data, and the first sample measured since does not show it. A weaker alignment, with an in-sector share near 0.55 to 0.6, is not excluded. Only three new quasars fall in A3, too few to read.

![Figure 2](figure2.svg)

*Figure 2. Polarization angles in region A1 after removing the predicted dust foreground. Top: the 40 quasars of [2] measured after A1 was defined. Bottom: the 20 measured later [8, 9]. Shaded: the sector fixed in [1]. Dashed: uniform angles. Red: the mean direction of the predicted foreground and of nearby stars in the patch.*

**Relation to earlier work.** Pelgrims [3] used the Planck 353 GHz maps at 15′ and the same ratio of submillimetre to visible polarization. He found the quasar vectors perpendicular to the dust emission vectors more often than chance allows, which is the signature of dust, and found that the excess disappears once the 20–40% of sight lines with the largest ratio of dust emission to quasar polarization are set aside. His threshold, 4.4 mK_CMB, corresponds to a predicted foreground of about 23% of the measured polarization, and so to the fifth of our sample with a foreground above a quarter. He found the departure somewhat stronger in the less polarized half of the sample, as the selection effect described above requires. He did not subtract the foreground, and judged that dust cannot fully account for the alignments on two grounds: the high-redshift quasars of the northern cap do not show the perpendicularity, and his criterion does not empty region A1 (46 of its 56 quasars pass). Our results agree with both observations: in A1 the dust points 50° from the quasars and the correction changes nothing. They differ for the full sample, whose alignment statistic falls below 2σ once the foreground is subtracted. And A1, which neither his criterion nor our correction touches, is not repeated by the quasars measured since. The 2014 report that quasar polarizations align with the axes of large quasar groups [7] concerns a different sample and scale and is not addressed.

**Limits.** The template has 80′ resolution, and a pencil beam through the same dust may be more or less polarized; averaging the map over 0.25° to 2° instead of 0.5° changes the corrected significance by 0.02σ. The conversion ratio is known to about 10% and was verified here on stars to about 20%. Within that 10% the corrected significance runs from 1.61σ (foreground 10% stronger) to 2.04σ (10% weaker), so the result sits close to the 2σ line we set; the stars suggest the foreground is, if anything, stronger than predicted (1.42σ at 1.2 times). The sample has not grown since 2005. The 20 later quasars in A1 exclude the 2005 rate at about 97% confidence. A further 60–100 would settle whether any weaker alignment remains there.

## Declaration of AI use

This work was done with an AI system, Claude, made by Anthropic; the author calls it Kristy AI Birkeland, in honour of Kristian Birkeland. The author chose the questions and directed the work. The AI system searched and summarised the literature, wrote and ran the analysis code, made the figures and drafted the text. It also wrote each test's decision rule, which was fixed in a dated commit before the data were combined. The AI system is not an author, because it cannot take responsibility for the work. This is a working version: the author has not finished reviewing the text or checking its references, and takes full responsibility for its content, including any errors. Anthropic took no part in the work and has not reviewed it. So that every number can be checked independently, the code and the derived results are public (see Data and code availability).

## Data and code availability

The quasar samples (VizieR J/A+A/441/915, J/A+A/606/A101, J/A+A/620/A68), the stellar catalogue (VizieR II/226) and the Planck GNILC dust map (PR3) are public. The analysis code and the derived results are at https://github.com/ProAITech/cosmology-public (the folders for Entries 175 and 182 under `entries/`). The dated pre-registration records (fixed before the dust map, and later the two newer catalogues, were opened) are kept in a private working repository of the author and are available from the author on request.

## References

1. Hutsemékers, D. (1998). Evidence for very large-scale coherent orientations of quasar polarization vectors. *Astron. Astrophys.* 332, 410.
2. Hutsemékers, D., Cabanac, R., Lamy, H. & Sluse, D. (2005). Mapping extreme-scale alignments of quasar polarization vectors. *Astron. Astrophys.* 441, 915.
3. Pelgrims, V. (2019). Cosmological-scale coherent orientations of quasar optical polarization vectors in the Planck era: investigating the Galactic dust contamination scenario. *Astron. Astrophys.* 622, A145. arXiv:1709.10271.
4. Planck Collaboration (2020). Planck 2018 results. XII. Galactic astrophysics using polarized dust emission. *Astron. Astrophys.* 641, A12. arXiv:1807.06212.
5. Heiles, C. (2000). 9286 stars: an agglomeration of stellar polarization catalogs. *Astron. J.* 119, 923.
6. Planck Collaboration (2015). Planck intermediate results. XXI. Comparison of polarized thermal emission from Galactic dust at 353 GHz with interstellar polarization in the visible. *Astron. Astrophys.* 576, A106. arXiv:1405.0873.
7. Hutsemékers, D., Braibant, L., Pelgrims, V. & Sluse, D. (2014). Alignment of quasar polarizations with large-scale structures. *Astron. Astrophys.* 572, A18. arXiv:1409.6098.
8. Hutsemékers, D., Hall, P. B. & Sluse, D. (2017). Optical linear polarization measurements of quasars obtained with the 3.6 m telescope at the La Silla Observatory. *Astron. Astrophys.* 606, A101. arXiv:1709.01309.
9. Hutsemékers, D., Borguet, B., Sluse, D. & Pelgrims, V. (2018). Optical linear polarization measurements of quasars obtained with the Very Large Telescope at Paranal Observatory. *Astron. Astrophys.* 620, A68. arXiv:1809.03922.
10. Hutsemékers, D. & Lamy, H. (2001). Confirmation of the existence of coherent orientations of quasar polarization vectors on cosmological scales. *Astron. Astrophys.* 367, 381. arXiv:astro-ph/0012182.
11. Jain, P., Narain, G. & Sarala, S. (2004). Large-scale alignment of optical polarizations from distant QSOs using coordinate-invariant statistics. *Mon. Not. R. Astron. Soc.* 347, 394. doi:10.1111/j.1365-2966.2004.07169.x. arXiv:astro-ph/0301530.
