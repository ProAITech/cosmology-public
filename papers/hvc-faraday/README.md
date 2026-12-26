# A stacked Faraday rotation limit on magnetic fields in the Milky Way's high-velocity clouds

Tony Tong, Pro AI Technology. Working paper, version 2\
First drafted 1 December 2026, updated 26 December 2026

Comments and corrections are welcome as [issues](https://github.com/ProAITech/cosmology-public/issues).

© 2026 Pro AI Technology, LLC. Text and figures: [CC BY-NC-ND 4.0](https://creativecommons.org/licenses/by-nc-nd/4.0/). Share them with credit, unchanged and not for commercial use.

## Abstract

Magnetic fields of several microgauss have been reported in individual high-velocity clouds of the Milky Way's halo from the Faraday rotation of background radio sources, but each of those clouds was studied because it showed rotation. We ask instead whether the clouds typically carry fields. We stacked the SPICE-RACS DR2 rotation measures at 0.9 GHz over the 1,159 clouds of the HIPASS high-velocity cloud catalogue at |b| ≥ 20° outside the Magellanic Clouds and Bridge, with the statistic, the foreground, the null and the decision fixed in a dated record before any rotation measure was placed against a cloud. The 1,774 sight lines through 585 clouds have a median |RRM| larger by 2.01 rad m⁻² than control sight lines within 3° of the clouds, against 1.44 ± 0.59 rad m⁻² when the cloud list is turned in Galactic longitude (t = +0.98): the clouds add no rotation that the rotated skies do not also give. The added rotation is below 6.8 rad m⁻² rms at 95% confidence. Through the clouds' median peak column, ionized to the same column, that corresponds to a line-of-sight field below about 3 μG. A typical field of 6 μG, the value reported for a Leading Arm cloud, is excluded at 6.5σ. No subset — the Magellanic Stream, the Leading Arm, dense or faint clouds, large clouds, or the cloud edges where a draped field would sit — reaches 2σ. Fields of several microgauss are therefore not a general property of the halo's clouds; fields near the 0.5–1 μG at which they would balance the clouds' gas pressure remain open, and the full POSSUM survey should reach them.

## 1. Introduction

High-velocity clouds (HVCs) are neutral hydrogen clouds in the Galactic halo moving at velocities the disc's rotation cannot give them. The largest system, the Magellanic Stream, trails the Magellanic Clouds across more than 100° of sky; the gas pulled out of the Clouds holds, as a whole, more than twice as much ionized mass as neutral [1]. The clouds are thought to feed the disc with fresh gas, and whether they survive the journey through the hot halo depends partly on magnetic fields: simulations of clouds moving through a magnetized halo find a field draped around them that suppresses the instabilities which break them up, and suggest that a clumpy cloud's field may show as added scatter in Faraday rotation rather than as a rotation of one sign [2].

Faraday rotation of background sources has found fields in a few clouds, one at a time: more than 6 μG along the line of sight in a cloud of the Leading Arm, from 48 NVSS rotation measures [3], a value a later study attributed instead to the foreground Antlia supernova remnant [4]; several microgauss in the Smith Cloud [5, 6]; and a coherent 0.3 μG across the Magellanic Bridge [7]. A study of the Faraday sky of TNG50 expects the POSSUM survey to raise the number of magnetized halo clouds from about four to about forty [8].

Each of these clouds was studied because it showed rotation, so the results say little about the clouds in general. We found no test that stacks rotation measures over a catalogue of clouds. A field of 1 μG along a sight line through a cloud of the HIPASS catalogue's median peak column, 8 × 10¹⁸ cm⁻², ionized to the same column, adds 2.1 rad m⁻². One sight line cannot show that against SPICE-RACS's scatter of 7–8 rad m⁻²; a stack of a few thousand can.

## 2. Data

**Clouds.** The HIPASS high-velocity cloud catalogue [9]: 1,997 clouds south of Dec +2°, with position, velocity, the semi-axes of the half-power ellipse and the peak H I column. Forty-one rows that name a galaxy are dropped. We keep clouds with positive semi-axes a and b, at |b| ≥ 20°, and outside a zone around the Magellanic Clouds and Bridge, which carry their own rotation: in the Magellanic Stream frame of Nidever et al. [10], −22° ≤ L_MS ≤ +12° with |B_MS| ≤ 20°. That leaves 1,159 clouds, 376 of them in the Stream's region and 189 in the Leading Arm's. A cloud's radius is r = √(ab).

**Rotation measures.** SPICE-RACS DR2 [11], from ASKAP at 799.5–1087.5 MHz, with its four quality flags clear, merged per source with inverse-variance weights: 87,271 sources at |b| ≥ 20° outside the Magellanic zone, from 333,174 usable rows.

Both catalogues were read into browser memory from the VizieR mirror at CfA; the analysis code was checked against its committed hash in the page before it ran.

## 3. Method

The test was fixed in a dated record (commit `4ad5dfd`, 30 November 2026) before any SPICE-RACS rotation measure was placed against a cloud. Only the cloud catalogue had been read, to size the test.

**Classes.** With d the angle to a cloud's centre, a source is *on* if d ≤ r for some cloud, *edge* if it is not on and d ≤ max(2r, r + 0.5°), and *off* otherwise. *Control* sources are off sources within 3° of a cloud's edge.

**Foreground.** For on, edge and control sources, the median RM of the off sources within 3° (within 6° if fewer than 10; otherwise the source is dropped). Only off sources set the foreground, so a cloud's own rotation is not subtracted from it. RRM = RM − foreground.

**Statistic.** E = median |RRM| of the on sources − median |RRM| of the control sources.

**Null.** The cloud list is turned in Galactic longitude by 200 angles drawn uniformly in 10°–350°, each cloud keeping its latitude, radius and labels; classes, foregrounds and E are recomputed each time. t = (E − null mean)/null sd.

**Decision.** Fewer than 100 on sources: not tested. t ≥ 3: seen. |t| < 2: not seen, with a 95% bound on the added rotation. Otherwise unresolved. Reported with the rule, not deciding: the Magellanic Stream and Leading Arm clouds, clouds above and below the median column, clouds of radius 0.5° or more, the edge class, and for each the signed difference of median RRM, which a coherent field would move.

**Conversion.** If RRM is Gaussian, median |RRM| = 0.6745 σ, so the added rotation has rms σ_c = √(m_on² − m_control²)/0.6745, with m_on raised by the excess of E over the null mean. With an ionized column equal to the clouds' median peak H I column (2.59 cm⁻³ pc), σ_c = 0.812 N_e B∥ gives an illustrative field.

**Synthetic test.** On the real cloud list and a synthetic sky with a Galactic foreground and SPICE-RACS's heavy-tailed scatter, about 1,600 sight lines fell on clouds. With no cloud rotation the rule read *not seen* (bounds of 2.6–3.1 rad m⁻², about 1.2–1.5 μG); with 6 rad m⁻² per cloud (about 2.8 μG) it read *seen* twice (t = +5.8 and +7.9).

## 4. Results

**Counts.** 2,500 sources fall on the 1,159 clouds, 8,387 on their edges and 28,176 are controls. 726 on-cloud sources have no ten off-cloud sources within 6° and are dropped, as the rule says; they lie inside the largest clouds and the densest parts of the Stream, which are therefore sampled mostly near their edges.

**The decision.** 1,774 sight lines through 585 clouds have a median |RRM| of 8.07 rad m⁻², against 6.05 rad m⁻² for the controls, so E = +2.01 rad m⁻². The rotated cloud lists give +1.44 ± 0.59, so t = +0.98: *not seen*. The excess over the null mean is +0.58 ± 0.59 rad m⁻², with a 95% upper limit of +1.55. That limits the rotation the clouds add to σ_c < 6.8 rad m⁻² rms, or B∥ < 3.2 μG at the median column.

**Why the null is not zero.** Even rotated clouds give E ≈ +1.4 rad m⁻². An on-cloud source takes its foreground from off-cloud sources at least max(2r, r + 0.5°) away, while a control source has off-cloud neighbours close by, so the on-cloud foreground is less local and leaves more Galactic structure. The rotations keep that geometry, which is why the rule compares with them and not with zero.

![Figure 1](draft_figure.svg)

*Figure 1. The excess of median |RRM| on clouds over the controls, above the rotated-cloud null, with ±1σ from the rotations. Red, open: the synthetic test with 6 and 3 rad m⁻² per cloud. Blue: the deciding stack and the subsets reported with it. The Leading Arm's upper error runs past the frame.*

*Table 1. The stack and its reported subsets. E and the null in rad m⁻². "Signed" is the t of the signed difference of median RRM, on minus control.*

| clouds | sight lines | clouds hit | E | null | t | signed t |
|---|---|---|---|---|---|---|
| all (decides) | 1,774 | 585 | +2.01 | +1.44 ± 0.59 | +0.98 | +0.88 |
| Magellanic Stream | 517 | 184 | +1.53 | +0.88 ± 0.57 | +1.15 | −1.28 |
| Leading Arm | 451 | 103 | +3.60 | +2.01 ± 2.55 | +0.62 | +0.98 |
| peak column above median | 946 | 296 | +1.83 | +1.62 ± 0.72 | +0.29 | +1.41 |
| peak column at or below median | 828 | 289 | +2.40 | +1.38 ± 0.64 | +1.60 | −0.53 |
| radius 0.5° or more | 926 | 66 | +3.58 | +1.80 ± 1.13 | +1.57 | +1.46 |
| edges (r to 2r) | 8,319 | — | +1.20 | +0.65 ± 0.32 | +1.72 | +1.18 |

None of these reaches 2σ. They share sources and are not independent; all lean slightly positive, by 1–1.7σ, about what one shared fluctuation would do. The denser clouds show no more rotation than the faint ones, and the edges, where a draped field would sit, show none either. The Leading Arm's null is four times wider than the rest because its clouds lie closer to the Galactic plane and to the Antlia remnant.

## 5. Discussion

**Single-cloud fields are not typical.** If every cloud carried 6 μG along the sight line at the median column, E would exceed the null by +4.4 rad m⁻², 6.5 null standard deviations above what is seen. A typical 3 μG would give +1.35, 1.3σ above it, so 3 μG is not excluded. The fields found in single clouds belong to those clouds, or to the foreground in front of them [4]; they are not a property of the population.

**What the bound means physically.** A field matters to a cloud when its pressure is comparable to the gas pressure. At the clouds' median column and a depth of a few hundred parsecs, gas at 10⁴ K has the pressure of a field of about 0.5–0.8 μG. The bound of about 3 μG lies above that. The stack therefore rules out fields of several microgauss as the rule, but neither confirms nor excludes fields strong enough to shape the clouds.

**The conversion is illustrative.** It assumes one column for all clouds and an ionized column equal to the neutral one. The Magellanic gas is mostly ionized [1], which would lower the field for a given rotation; ionized gas extending beyond the H I would also reach the control sources and reduce E. The bound on the rotation, 6.8 rad m⁻² rms, does not depend on these assumptions.

**The null was wider than planned.** The real null scatter, 0.59 rad m⁻², is three times the synthetic sky's 0.20. The SPICE-RACS foreground has more structure on scales of a few degrees than the synthetic one did, so the bound is about 3 μG rather than the 1.5 μG the power study predicted. Future stacks of this kind should draw their synthetic foregrounds from the measured structure function.

**What would decide it.** The full POSSUM survey expects 30–50 sources per square degree [12], against about four in the sample used here. That would place about ten times more sight lines on these clouds. If the scatter between rotated skies falls as the square root of their number, the bound would come down to about 1.5 μG, close to the range where fields would matter for the clouds' survival.

## 6. Conclusions

1. A stack of 1,774 SPICE-RACS sight lines through 585 HIPASS high-velocity clouds shows no Faraday rotation beyond what the rotated cloud lists give (t = +0.98), in a test fixed in advance.
2. The clouds add less than 6.8 rad m⁻² rms of rotation at 95%, a line-of-sight field below about 3 μG at the median column. A typical 6 μG is excluded at 6.5σ.
3. Fields of several microgauss found in single clouds are not a general property of the halo's clouds. Fields near equipartition with the clouds' gas, 0.5–1 μG, remain open.

## Declaration of AI use

This work was done with an AI system, Claude, made by Anthropic; the author calls it Kristy AI Birkeland, in honour of Kristian Birkeland. The author chose the questions and directed the work. The AI system searched and summarised the literature, wrote and ran the analysis code, made the figures and drafted the text. It also wrote the test's decision rule, which was fixed in a dated commit before the data were combined. The AI system is not an author, because it cannot take responsibility for the work. This is a working version: the author has not finished reviewing the text or checking its references, and takes full responsibility for its content, including any errors. Anthropic took no part in the work and has not reviewed it. So that every number can be checked independently, the code and the derived results are public (see Data and code availability).

## Data and code availability

The HIPASS high-velocity cloud catalogue and SPICE-RACS DR2 are public and were read from VizieR; the analysis code, the checksums of the data held in memory and the derived results are at https://github.com/ProAITech/cosmology-public (the folder for Entry 191 under `entries/`). The dated pre-registration record (fixed before any rotation measure was placed against a cloud) is kept in a private working repository of the author and is available from the author on request.

## References

1. Fox, A. J. et al. (2014). The COS/UVES absorption survey of the Magellanic Stream. III. Ionization, total mass, and inflow rate onto the Milky Way. *Astrophys. J.* 787, 147. arXiv:1404.5514.
2. Jung, S. L., Grønnow, A. & McClure-Griffiths, N. M. (2023). Magnetic field draping around clumpy high-velocity clouds in galactic halo. *Mon. Not. R. Astron. Soc.* 521, 4161. arXiv:2210.09722.
3. McClure-Griffiths, N. M. et al. (2010). Measurement of a magnetic field in a Leading Arm high-velocity cloud. *Astrophys. J.* 725, 275. arXiv:1009.5849.
4. Jung, S. L., McClure-Griffiths, N. M. & Hill, A. S. (2021). Distant probes of RM structure: where is the Faraday rotation towards the Magellanic Leading Arm? *Mon. Not. R. Astron. Soc.* 508, 3921. arXiv:2109.14037.
5. Hill, A. S. et al. (2013). Magnetized gas in the Smith high velocity cloud. *Astrophys. J.* 777, 55. arXiv:1309.2553.
6. Betti, S. K. et al. (2019). Constraining the magnetic field of the Smith high-velocity cloud using Faraday rotation. *Astrophys. J.* 871, 215. arXiv:1812.06133.
7. Kaczmarek, J. F., Purcell, C. R., Gaensler, B. M., McClure-Griffiths, N. M. & Stevens, J. (2017). Detection of a coherent magnetic field in the Magellanic Bridge through Faraday rotation. *Mon. Not. R. Astron. Soc.* 467, 1776. arXiv:1701.05962.
8. Jung, S. L. et al. (2023). Sampling the Faraday rotation sky of TNG50: imprint of the magnetized circumgalactic medium around Milky Way-like galaxies. *Mon. Not. R. Astron. Soc.* 526, 836. arXiv:2307.05808.
9. Putman, M. E. et al. (2002). HIPASS high-velocity clouds: properties of the compact and extended populations. *Astron. J.* 123, 873. arXiv:astro-ph/0110416.
10. Nidever, D. L., Majewski, S. R. & Burton, W. B. (2008). The origin of the Magellanic Stream and its Leading Arm. *Astrophys. J.* 679, 432. arXiv:0706.1578.
11. Thomson, A. J. M. et al. (2026). The Rapid ASKAP Continuum Survey VII: SPICE-RACS second data release. *Publ. Astron. Soc. Aust.* 43, e089. arXiv:2605.16917.
12. Gaensler, B. M. et al. (2025). The Polarisation Sky Survey of the Universe's Magnetism (POSSUM): science goals and survey description. *Publ. Astron. Soc. Aust.* 42, e091. arXiv:2505.08272.
