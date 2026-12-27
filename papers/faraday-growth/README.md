# The scatter of quasar rotation measures grows with redshift: pre-registered tests with SPICE-RACS and POSSUM

Tony Tong, Pro AI Technology\
First drafted 20 November 2026, updated 26 December 2026

Comments and corrections are welcome as [issues](https://github.com/ProAITech/cosmology-public/issues).

© 2026 Pro AI Technology, LLC. Text and figures: [CC BY-NC-ND 4.0](https://creativecommons.org/licenses/by-nc-nd/4.0/). Share them with credit, unchanged and not for commercial use.

## Abstract

Whether the Faraday rotation of distant radio sources grows with redshift has been disputed for decades, because rotation-measure (RM) catalogues were noisy and Galactic foregrounds large. We test it with SPICE-RACS DR2, whose broadband RMs have errors near 1–2 rad m⁻², in three steps, each with its statistic and decision thresholds fixed in a dated record before the catalogues were combined. (1) For 4,867 Milliquas quasars the scatter of the foreground-subtracted RM rises with redshift at 3.8σ, and all five pre-specified checks pass. (2) For 3,842 DESI DR1 quasars, half of them new, the rise is weaker (1.7σ), and removing the 973 sight lines with detected Mg II absorbers lowers the slope by only 0.62 ± 1.06 rad m⁻² per unit log₁₀(1+z); the pre-set rule returns no decision on the absorbers' share. (3) For 3,749 Quaia quasars on sources used by neither earlier step, the rise is 1.9σ, just short of the level we had set for support. The three independent samples agree with one another (χ² = 2.0 for 2 degrees of freedom) and give a mean net slope of 3.85 ± 0.96; a single fit to all 10,449 sight lines gives 3.5σ. With catalogue noise removed, the variance grows by 19 ± 6 rad² m⁻⁴ between z ≈ 0.7 and z ≈ 2.4, or 4.3 rad m⁻² in quadrature. On 839 sources polarized at both 144 MHz and 0.9 GHz, neither band shows growth and their difference is flat with redshift (t = +0.05), as expected if the growth sits on sight lines that lose their polarization at 144 MHz. Four further tests fixed in advance locate the growth. It is common to SPICE-RACS and the independent POSSUM pilot measurements of the same sources: the difference of the two RMs does not grow (t = −1.5). It does not sit where Galactic ionized gas is bright (t = +0.2), and it is shared evenly by flat-spectrum and steep-spectrum sources and by sources depolarized and not depolarized within the band. In 255 sources a hundred times fainter, from MIGHTEE-POL, it is not seen (t = +0.2), although their errors leave the union's slope allowed at 1.5σ. Behind 15,875 radio galaxies with host redshifts, the rule we set in advance returns replication at exactly its threshold (t = 2.00, half the quasars' slope), but the excess lies wholly in the highest-redshift eighth, whose redshifts are almost all photometric, and hosts with spectroscopic redshifts show none. A final pre-registered test uses 5,836 quasar sight lines from 540 pipeline catalogues of the POSSUM survey that none of the earlier steps used. The growth appears there at 5.3σ, where the rule asked for 2, with a variance slope of 94 ± 18 rad² m⁻⁴ per unit log₁₀(1+z) against the union's 63 ± 21. After the result, we find it about three times steeper in the less polarized half of the sources at equal flux. We conclude that the growth is confirmed on independent sight lines from the same telescope, that tangled magnetized gas in or around the quasars or in intervening galaxies is a more natural origin than a smooth intergalactic screen alone, and that detected Mg II absorbers carry a minority of it at best estimate (about a fifth) but are not excluded from carrying up to two thirds. Haloes cannot make it: the rotation measured around 10,000 galaxy clusters, scaled with mass and redshift and summed over the halo mass function, gives at most 3% of the growth, and at most about a quarter even without dilution and with galaxy-mass haloes included.

## 1. Introduction

Rotation along a line of sight to a quasar sums contributions from the source, intervening galaxies, the intergalactic medium and the Milky Way. If the extragalactic part comes from matter along the path, its scatter should grow with redshift; if it arises at the source, it should fall, because rotation imprinted at redshift z is diluted by (1+z)⁻² in the observed frame. Kronberg et al. [1] found the RM distribution of high-latitude quasars broadening with redshift. Hammond et al. [2], with 3,650 NVSS sources at |b| > 20°, found no significant evolution. Xu and Han [3] reported marginal evidence, in 2,642 quasars, for a scatter that rises to z ≈ 1 and then saturates. All relied on NVSS RMs [4], derived from two narrow bands with errors of order 10 rad m⁻². At 144 MHz, Carretti et al. [12, 13, 14] followed the rms of the extragalactic RM against redshift with the LoTSS DR2 rotation measures and attributed it to cosmic-web filaments. [12], with 1,016 spectroscopic redshifts at |b| ≥ 25°, found the observed rms flat (a slope of −0.15 ± 0.15 rad m⁻² per unit redshift) and, attributing the whole signal to filaments, inferred fields of 32 ± 3 nG. [13], drawing on the same 1,046 spectroscopic redshifts, also found the observed rms consistent with no evolution (0.22 ± 0.17 rad m⁻² per unit redshift) and fitted a filament field with no physical evolution. [14], keeping sight lines with small Galactic rotation, found the observed rms rising by 0.25 ± 0.08 rad m⁻² per unit redshift, 3σ from flat, and fields of 11–15 nG today. From a cross-match with NVSS, [12] argued that at 1.4 GHz the extragalactic RM arises mostly near the sources. Our band, near 0.9 GHz, lies between the two. Simulations of magnetised large-scale structure predict an intergalactic contribution whose rms rises with redshift and saturates at several rad m⁻² beyond z ≈ 1 [5].

SPICE-RACS DR2 [6] provides RMs from 799.5–1087.5 MHz over the sky south of Dec +49° with a median error near 2 rad m⁻². Malik et al. [7] combined it with DESI quasars and showed that sight lines with Mg II absorbers carry 4.13 ± 0.91 rad m⁻² more RM scatter, in quadrature, than those without; they deferred redshift evolution to later work. Here we test the redshift dependence directly.

## 2. Data

- **Rotation measures.** SPICE-RACS DR2 components with the signal-to-noise, leakage, channel and Stokes I fit flags all clear and a finite RM: 333,174 components, merged by source identifier with inverse-variance weights into 134,400 sources (median error 1.78 rad m⁻²).
- **Milliquas v8** [8]: type-I, core-dominated quasars (class Q) with z > 0; 860,100 objects.
- **DESI DR1** [9]: the quasar catalogue, 1,650,736 objects after keeping one row per target; and the Mg II absorber catalogue [10], 270,529 absorbers on 204,019 sight lines.
- **Quaia** [11]: 1,295,502 quasars with G < 20.5 over the whole sky, with redshifts estimated from Gaia low-resolution spectra.
- **POSSUM survey catalogues** [19, 20]: used only for the replication in Section 4.6 and described there.

## 3. Method and pre-registration

One statistic is used throughout.

1. **Sample.** Each quasar is matched to the nearest qualifying RM component within 10″; the component's source supplies the RM; each source keeps its closest quasar. Kept: Galactic |b| ≥ 20° and at least 10 other sources within 3°.
2. **Foreground.** ΔRM = RM minus the median RM of all other sources within 3°.
3. **Statistic.** Quasars are sorted by z into 8 bins of equal count. In each, σ = 1.4826 × the median absolute deviation of ΔRM, with a bootstrap error. The slope b of σ against the bin's mean log₁₀(1+z), by weighted least squares, is the statistic.
4. **Calibration.** Redshifts are shuffled 1,000 times within 12 cells (four bands of |b| by terciles of RM error) and the fit repeated. t = (b − mean)/sd of the shuffles; the net slope is b − mean.

Three rules were written into a dated record and committed before the corresponding catalogues were combined. Each lists what had already been read.

| step | question | sample | fixed (UTC, 21 November 2026) | decision thresholds |
|---|---|---|---|---|
| A | Does the scatter grow? | Milliquas class Q | 05:14, commit `c53b0e3` | t ≥ +3 growth, provided five checks each reach 1.5 |
| B | Do Mg II absorber sight lines carry the growth? | DESI DR1 quasars, with and without absorbers | 08:02, commit `a104830` | t_share ≤ −3: they carry growth; otherwise bounds (see 4.2) |
| C | Does the growth appear on unused sight lines? | Quaia, on sources with no Milliquas object and no DESI quasar | 08:28, commit `9a42e43` | t ≥ +3 confirmed; 2 ≤ t < 3 supported; else unresolved or excluded |

Step A copies a rule fixed a week earlier for NVSS RMs, whose outcome was flat (slope below 6.75 at 95%). Steps B and C were designed after step A's result was known, and step C after step B's.

## 4. Results

### 4.1 Step A: Milliquas quasars

4,867 quasars (median z = 1.40). The slope is b = +5.08 rad m⁻² per unit log₁₀(1+z); the shuffles give +0.45 ± 1.22, and none of 1,000 reaches the observed slope: **t = +3.81**. The five pre-specified checks give t = +3.12 and +2.35 (northern and southern Galactic hemispheres), +3.03 (lower-error half), +2.73 (all Milliquas classes) and +3.89 (shuffles that also split the sky into four longitude sectors). By the rule, growth is claimed.

### 4.2 Step B: DESI quasars, with and without Mg II absorbers

3,842 DESI quasars pass the same cuts; 2,009 of them are also in step A's sample. 973 (25%) have at least one absorber in the DESI catalogue; the share rises from 7% in the lowest redshift bin to 44% in the highest.

| | sight lines | b | shuffles | t |
|---|---|---|---|---|
| all | 3,842 | +3.41 | +0.84 ± 1.53 | +1.68 |
| no absorber | 2,869 | +2.90 | +0.36 ± 1.73 | +1.47 |
| random subsets of "all" at the no-absorber redshifts | 2,869 | +3.52 ± 1.06 | | |

The statistic fixed for the absorbers' share compares the no-absorber slope with random subsets of the whole sample drawn to the same redshift distribution: t_share = −0.58. Removing absorber sight lines lowers the slope by 0.62 ± 1.06, with a 95% upper limit of 2.36. The rule's outcome is *unresolved*: the lowering is not significant, but the growth without absorbers is not established either, because the growth in this sample is itself weak.

Absorber sight lines have σ = 9.42 ± 0.50 rad m⁻² against 8.84 ± 0.24 for no-absorber sight lines drawn to the same redshifts: an excess variance of 10.5 ± 10.3 rad² m⁻⁴, consistent with the 17 ± 8 implied by [7], which used cleaner Galactic sight lines.

After the result we split the DESI sample by whether step A already had the sight line. The 2,009 shared ones give t = +2.99; the 1,833 new ones give t = +0.24, a net slope of 0.62 ± 2.54. That split was not pre-specified.

### 4.3 Step C: Quaia quasars on unused sources

Of 10,046 sources with a Quaia quasar, 5,049 carry a Milliquas object or a DESI quasar and are removed; 1,248 lie at |b| < 20°. The remaining 3,749 (median z = 1.20) lie mostly south of the Sloan and DESI footprints.

The slope is b = +3.02 against −0.09 ± 1.67 for shuffles: **t = +1.87** (one-sided p = 0.031). The rule required 2 for "supported" and 3 for "confirmed", so the outcome is *unresolved*. Quaia's redshifts are estimates; on 3,659 sight lines shared with step A, 88.6% agree with the spectroscopic value within 0.2 (1+z). The dilution this causes was fixed in advance as β, the regression slope of spectroscopic on Quaia log(1+z), which is 0.835; replacing spectroscopic by Quaia redshifts on the shared sight lines lowers their net slope by a factor 0.78. Step A's net slope seen through Quaia redshifts would be 3.87; step C finds 3.11 ± 1.67.

Pre-listed variants are uneven: t = +3.09 in the northern Galactic hemisphere (1,113 sight lines) and +0.97 in the southern (2,636); +2.88 for the half with smaller redshift errors; +0.87 for G < 20; +2.41 with a 1° foreground.

### 4.4 All sight lines together

The three samples below share no sight line.

| sample | sight lines | net slope | t |
|---|---|---|---|
| Milliquas (step A) | 4,867 | 4.63 ± 1.21 | +3.81 |
| DESI only (post hoc split of step B) | 1,833 | 0.62 ± 2.54 | +0.24 |
| Quaia, corrected by 1/β (step C) | 3,749 | 3.72 ± 2.00 | +1.87 |
| the two follow-ups, weighted mean | 5,582 | 2.54 ± 1.57 | |
| all three, weighted mean | 10,449 | **3.85 ± 0.96** | |

The three slopes are mutually consistent (χ² = 2.0 for 2 degrees of freedom). The follow-ups alone give a slope 1.6σ above zero and 1.1σ below step A's, which is what a real effect of about 3–4 units would look like after a first detection that fluctuated upward.

A single fit to the union, each sight line with its own redshift, was listed in step C's rule as a reported-only item. It gives b = +3.57 against +0.16 ± 0.96: **t = +3.54**, with none of 1,000 shuffles reaching the observed slope (Figure 1).

| median z | 0.52 | 0.80 | 1.02 | 1.23 | 1.46 | 1.72 | 2.06 | 2.65 |
|---|---|---|---|---|---|---|---|---|
| σ (rad m⁻²) | 8.18 | 8.89 | 8.80 | 8.98 | 9.05 | 9.26 | 9.60 | 9.68 |
| bootstrap error | 0.32 | 0.35 | 0.35 | 0.31 | 0.33 | 0.33 | 0.36 | 0.33 |
| σ² − ⟨e²_RM⟩ (rad² m⁻⁴) | 64.1 | 75.8 | 74.0 | 77.0 | 78.1 | 82.1 | 88.0 | 89.5 |

Averaging the first two and last two bins, the noise-subtracted variance grows by **18.9 ± 6.2 rad² m⁻⁴** between z ≈ 0.7 and z ≈ 2.4: 4.3 rad m⁻² in quadrature on a base of about 8.4.

![Figure 1](figure1.svg)

*Figure 1. Left: scatter of the foreground-subtracted RM against redshift for all 10,449 sight lines (filled circles, with the weighted fit) and for the three independent samples (open symbols). Right: net slope of each independent sample, of their weighted means, and of the single fit to the union; thick bars are 1σ, thin bars 2σ.*

### 4.5 Where the growth arises: six further tests fixed in advance

Each test below had its statistic, null and decision fixed in a dated record before the data it adds were set beside a rotation measure (working-notebook sections 196, 200, 202, 206, 223 and 244; commits `00e6277`, `d120bec`, `a4aa7d7`, `490800c`, `57d4639`, `c7e8da5`).

| test | sight lines | statistic | result | decision |
|---|---|---|---|---|
| the sky or the catalogue? RM(SPICE-RACS) − RM(POSSUM pilot) [16] against z | 266 | variance slope of the difference | −27.7 against shuffles at +4.7 ± 21.4 (t = −1.52); artefact share −0.54, below 0.04 at 95% | on the sky |
| Galactic ionized gas: split at the median Hα [17] within z × error cells | 10,449 | difference of G between halves, as a share ε | ε = +0.06 (t = +0.23; 95% upper 0.499) | not where Hα is bright |
| depolarization within the band (sigma_add) | 10,449 | ε, as above | ε = +0.21 (95% −0.25 to +0.67; t = +0.76) | unresolved |
| flat-spectrum (α > −0.5, jet-core) sources | 10,449 (32% flat) | flat share φ of G | φ = 0.32 (one-sided 95% 0.11–0.53) against their even share 0.32 (t = −0.04); all in cores excluded at 5.3 sd | an even share |
| MIGHTEE-POL [18], ~20 µJy, COSMOS and XMM-LSS | 255 | G on the faint sources | +6.4 ± 30.9 (t = +0.21; share 0.10); the union's G excluded at 1.52σ against the 1.645 set | unresolved, narrowly; no growth seen |
| radio galaxies: SPICE-RACS sources with no catalogued quasar within 10″, hosts from LoTSS DR2 [21] or the Legacy Survey DR10 [22, 23] | 15,875 (13% spectroscopic; median z 0.75) | G behind the hosts, diluted by photometric errors (β = 0.99) | +32.6 ± 16.3 (t = +2.00; share 0.53, 95% upper 0.96) | replicated, at the threshold |

Four features of the table matter.

- **The two ASKAP surveys agree on the growth.** The difference of their RMs for the same sources does not grow, so the growth is not a property of the SPICE-RACS catalogue. A systematic common to ASKAP polarimetry in this band would cancel too. The catalogues differ by an offset of about +1.5 rad m⁻² and by 3.5 rad m⁻² of extra scatter, both flat with z.
- **The growth is not Galactic, and not made in jet cores.** At the sight lines, Hα is flat with redshift (0.91–0.96 R per octile, read before the rule was fixed). Splits by spectral index, deconvolved size and in-band depolarization show no preference.
- **MIGHTEE-POL does not show it.** No growth is seen in sources about a hundred times fainter. Four of eight reported variants exclude the union's slope: the COSMOS field alone at 1.75σ, a 25′ foreground at 2.21σ, Faraday-depth RMs from Q/U fits at 1.80σ, and the fainter half at 3.35σ with t = −1.93. A synthetic study fixed with the rule gave a replication probability of only 17–31% if the growth is real. So the result is not decisive. But it means the growth is smaller than the union suggests, or that it belongs to sources of SPICE-RACS's flux densities (mJy and above) rather than to every sight line.
- **Behind radio galaxies the result is fragile.** The sample uses no quasar: every SPICE-RACS source within 10″ of a quasar in any of the three catalogues was removed. Hosts were taken from the LoTSS DR2 optical identifications [21] or, failing those, from the nearest resolved Legacy Survey DR10 object within 3″ with a spectroscopic redshift or a photometric one with error ≤ 0.1(1+z) [22, 23]. Sight lines within 2 θ500 of a catalogued cluster were removed. The pre-set rule gives t = 2.002 against a threshold of 2. The variants reported with the rule do not agree: Legacy Survey hosts alone give t = +2.55; hosts identified by LoTSS give t = −1.86, which excludes a growth of the quasars' size behind them at 3.4σ; the 2,055 spectroscopic hosts give t = +0.04; hosts at z ≤ 1.0 give t = +0.23, which excludes the quasars' slope over that range at 2.0σ; photometric errors ≤ 0.05(1+z) give t = +0.69; a 1° foreground gives t = +1.85, while also excluding the quasars' size at 1.66σ; keeping the sight lines near clusters gives t = +2.04.

For the radio galaxies, binning after the result in eight equal-count redshift bins showed that the excess lies in the highest bin alone. That bin has a mean z of 1.23 and 97% photometric redshifts, and its variance is +9.9 ± 3.8 rad² m⁻⁴ above its shuffles (2.6σ). The other seven bins are flat. Without the highest bin, t = +0.54. Hosts with active-nucleus mid-infrared colours (W1 − W2 ≥ 0.8, Vega) make up 29% of that bin, against 2–10% below it. They scatter no more than the other hosts in the bin (V = 85 rad² m⁻⁴ for both), and removing them leaves the Legacy Survey slope at t = +1.99. So quasar-like hosts that escaped the catalogues do not explain the bin. Two readings remain. Either the growth begins only above z ≈ 1, which the quasar union's own split weakly allows (t = +0.3 below z = 1.3 and +1.5 above). Or failed photometric redshifts move sources with large scatter into the highest bin. DESI DR1 provides spectroscopic redshifts for only 5 of these hosts at z = 1.1–1.5, so the deciding sample waits for later DESI releases or 4MOST.

### 4.6 Replication on POSSUM survey sight lines

The rule was fixed on 8 December 2026 (commit `6895f11`), before any catalogue was downloaded. It uses the 540 polarization catalogues of ASKAP project AS203 taken in EMU fields at 943 MHz with quality GOOD (40) or UNCERTAIN (500), made by the ASKAP pipeline and held in the CSIRO ASKAP Science Data Archive, CASDA [19, 20]. Components have a detection flag, a polarized signal-to-noise ratio of at least 8, a fractional polarization of at least 1% and |RM| < 500 rad m⁻². Those within 15″ of a SPICE-RACS component with a usable RM were removed. Redshifts come from the same three catalogues. The foreground is the median of the other components within 1° in the same file. The statistic is the variance slope of Section 4.5, against 1,000 shuffles of redshift within cells of RM error, declination, Galactic latitude and redshift catalogue. A value of t ≥ 2 counts as replication.

One amendment was made on 26 December, after the components had been counted and before any RM was read (commit `956da4e`): an upper limit of 30% on the fractional polarization. Of the 6,215 matched quasars, 354 were fainter than 0.5 mJy per beam with a median polarization of 66%, which marks polarized Galactic emission seen through the source position.

On 5,836 sight lines the slope lies 94.0 ± 17.6 rad² m⁻⁴ above the shuffles, t = +5.33: replicated. Without the amendment it is t = +5.71. Each redshift catalogue shows the growth alone (t = +3.4, +3.6 and +2.7). On 3,136 quasars measured by both surveys the difference of the two RMs does not grow (t = −0.10), but it scatters 1.83 times more than the quoted errors allow; with POSSUM's errors enlarged by that factor, t = +5.45. Only 10 of the sight lines lie within 1′ of one in the union.

A second pre-registered test split the sources at the median Stokes I flux within cells of redshift and RM error. The brighter half carries the growth (t = −5.6 for fainter minus brighter).

Three checks followed the result.

- **Leakage.** The catalogue rounds the fractional polarization to 0.01, so sources down to 0.5% had entered. Those truly at 1% or more give 60 ± 14 (t = +4.3).
- **Flux or polarization.** At equal error, brighter sources are less polarized. At equal fractional polarization the two flux halves grow alike (106 ± 27 and 92 ± 24). At equal flux the less polarized half grows by 185 ± 37 and the more polarized half by 66 ± 17.
- **Position.** Neighbouring sources about 7′ away, given the quasars' redshifts, show 19 ± 13.

The union and the new sample agree within 1.2σ. Their weighted mean is 81 ± 13, or 6.0σ.

![Figure 2](figure2.svg)

*Figure 2. Left: scatter of the foreground-subtracted RM, with catalogue noise removed, against redshift in eight equal groups, for the 5,836 POSSUM survey sight lines (filled) and the union of Section 4.4 (open). Right: the variance slope above shuffled redshifts, with 1σ bars. Open: earlier tests, and neighbouring sources given the quasars' redshifts. Filled: the POSSUM survey sample; the lower three filled points were chosen after the result, and the two halves are split at equal flux. The radio-galaxy point is the last test of Section 4.5, which met its threshold only just, on one bin of mostly photometric redshifts.*

## 5. Checks on the union

These were made after the results were seen (300 shuffles each unless stated).

| check | sight lines | t |
|---|---|---|
| shuffles within sample × latitude × error cells (36; 1,000 shuffles) | 10,449 | +3.58 |
| shuffles that also split four longitude sectors (48 cells) | 10,449 | +3.98 |
| northern / southern Galactic hemisphere | 4,895 / 5,554 | +2.64 / +2.83 |
| smaller / larger RM-error half | 5,225 / 5,224 | +3.04 / +2.37 |
| \|b\| ≥ 40° / \|b\| < 40° | 6,102 / 4,347 | +4.39 / +1.45 |
| shuffles within error × declination (4 bands) × latitude (3 bands) cells | 10,449 | +3.97 |
| the same, also within sample | 10,449 | +3.77 |
| stand-ins: the nearest non-quasar source (median 0.26° away) given each quasar's z | 10,448 | −1.94 (slope −28.7 ± 14.8) |

Mixing three samples with different skies and redshift ranges does not make the trend: shuffling redshifts only within each sample leaves t unchanged. The growth is present in both hemispheres and both halves by RM error, and is stronger at high Galactic latitude, where foreground residuals are smallest. In step A's sample it also survived splits by source structure, flux density and polarized fraction, a 1° foreground (t = +4.62) and a restriction to Faraday-simple sources (+3.84). Split at the celestial equator after the fact (ASKAP sees the north at low elevation, and a later test found extra rotation near northern galaxies in the less-well-measured sources), step A's slope is 6.7 ± 1.6 for the 3,361 quasars at Dec ≥ 0 and 3.5 ± 2.8 for the 1,506 at Dec < 0, consistent at 1.0σ; in the north it is carried by the better-measured half (7.3 ± 2.3 against 4.0 ± 2.6), the opposite of what that effect would give.

The stand-ins carry the sky at the quasars' positions but none of their sources. That they lean the other way shows the samples' different footprints work against the growth, not for it. Median z rises from 1.28 south of Dec −30° to 1.40 north of +20°, while V falls from 92 to 63 rad² m⁻⁴. (`entries/174-quaia-replication/audit_sky.py`, after the results.)

## 6. Discussion

**How strong is the evidence?** The decisions by the pre-set rules are: growth claimed (A), unresolved (B), unresolved (C), and replicated on the POSSUM survey (Section 4.6). The combined numbers, 3.5σ for the union and 4.0σ for the weighted mean of independent slopes, were not decision statistics, although the union fit was listed in advance. Shuffles that hold each sight line's declination and latitude band fixed give 3.8–4.0σ (Section 5).

Two other tests do not show the growth. The first preceded these tests: NVSS RMs at 1.4 GHz were flat, with a limit above the slope found here. The second followed them: MIGHTEE-POL's 255 faint sources (Section 4.5) are flat too, with errors that allow the union's slope at 1.5σ. The POSSUM survey sample (Section 4.6) then replicated the growth on quasars used by no earlier step. We therefore describe it as confirmed on independent sight lines, with one reservation: both surveys use ASKAP near 0.9 GHz, so a test with another telescope is still needed. A further test, behind radio galaxies (Section 4.5), meets its pre-set threshold exactly. But the excess rests on one bin of photometric redshifts and is absent behind spectroscopic and LoTSS-identified hosts, so we do not count it as confirmation. The comparison with POSSUM's pilot catalogue (Section 4.5) shows that it is on the sky. MIGHTEE-POL and the radio galaxies leave open whether it is common to all sight lines or begins only above z ≈ 1.

**Intervening galaxies.** Three estimates of the share carried by detected Mg II absorbers agree. (i) Directly, removing absorber sight lines lowers the slope by 0.62 ± 1.06, which is 18% of the union's net slope, with a 95% upper limit of 69% (13% and 51% of step A's larger slope). (ii) The absorber share of sight lines rises by 0.37 across the redshift range; at the excess variance measured here, 10.5 ± 10.3 rad² m⁻⁴ per absorber sight line, that adds 3.9 ± 3.8 rad² m⁻⁴, a fifth of the 18.9 measured. (iii) With the better-determined excess of [7], 17 ± 8, it adds 6.3 ± 2.8, a third. Detected absorbers thus carry a minority at best estimate, but the data do not exclude their carrying most of it, and absorbers below DESI's detection limit sit in the control sample.

**Small screens of any kind (a fourth pre-registered test).** The difference between the RMs of two components of the same source, at least 30″ apart, cancels the Galactic foreground and anything coherent across the source, and keeps twice the variance of screens smaller than the separation (a few hundred kpc at intermediate redshift). For 650 such sources with redshifts, the variance of the difference has a slope of +17 ± 18 against log₁₀(1+z), where unrelated small screens carrying all of the single-sight-line growth would give 123: a share of 0.14, below 0.74 at 95% after the largest possible allowance for rotation at the source. By the pre-set rule this is unresolved (the hypothesis that small screens carry all of the growth is disfavoured at 1.55σ, short of the 95% line). It agrees with the absorber split: two independent methods put the share of small intervening screens near a sixth, and neither excludes two thirds. The rule was fixed at 11:29 UTC on 21 November 2026 (commit `d154028`); code and results are Entry 177.

**Haloes (a budget from measured cluster rotation).** We measured, in a separate study, what one crossing of a cluster or group does to a sight line [Entries 176–180 of the record]. Inside R500 the scatter of the same statistic rises by about 120 rad² m⁻⁴, in proportion to M500^0.86, both on all sources and on quasars behind the cluster, and nothing is added beyond R500. In a large sample, a share f of sight lines crossing a halo raises V by ψ f, with ψ = 65–88 rad² m⁻⁴, measured by mixing real sight lines. On the real quasar positions, 0.3–1.0% of sight lines cross a catalogued cluster (eRASS1, MCXC, PSZ2) inside R500 in every redshift bin. That adds 0.2–0.8 rad² m⁻⁴ with no trend, 0.3% of the growth.

For all haloes, from the Tinker et al. mass function for M500c, a crossing at redshift z weighs (M/2.3 × 10¹⁴ M☉)^0.86 [(1.12)/(1+z)]⁴. The dilution term is consistent with the absence of an excess around the farther half of the eRASS1 clusters. With it, haloes down to 10¹² M☉ produce 3% of the growth. Without the dilution they produce 1% (M > 10¹⁴ M☉), 13% (> 10¹³) and 19–26% (> 10¹² M☉, an extrapolation of the cluster mass relation by two orders of magnitude). Haloes add a nearly constant 3–5 rad² m⁻⁴ to every sight line. They are a floor, not the trend.

**Intergalactic medium.** A field of 1 nG ordered along the line of sight at the mean baryon density gives about 0.2 rad m⁻² per gigaparsec, far below what is seen; a volume-filling field would have to be tens of nanogauss. Fields of that order in filaments are what turbulent-dynamo models assume, and they predict an rms of several rad m⁻² that rises with redshift and saturates beyond z ≈ 1 [5]. The amplitude found here is of that order. The data do not show a saturation: σ rises in every bin from z = 1.0 to 2.65, though with errors that allow one.

**Source evolution.** Rotation at the source is diluted by (1+z)⁻² and so opposes the trend, unless rest-frame rotation grows with redshift faster than (1+z)². A flux-limited sample selects more luminous sources at higher redshift, and we cannot exclude that their environments rotate more. Nor can this sample separate the two. Shuffling redshifts among sources of similar radio luminosity takes up 70–75% of a genuine redshift growth as well, because luminosity and redshift are correlated at about 0.85. On simulated skies with the observed growth, a growth made by redshift and one made by luminosity leave statistics about one standard deviation apart [Entry 183 of the record]. A source term would need about 57 rad m⁻² of scatter in the rest frame at z = 2.65 to supply the observed 4.3 rad m⁻². A deeper survey, which widens the range of luminosity at each redshift, could test this.

**Weakly polarized sources.** The steeper growth of weakly polarized sources bears on the origin. A Faraday screen that is smooth across the source adds the same variance whatever the source's polarization. A screen with structure smaller than the source both depolarizes it and scatters its RM, and such gas is expected in the quasars' surroundings and in intervening galaxies. The split was chosen after the result and needs a test of its own. The more polarized half still grows at the union's rate, so a smooth contribution is not excluded.

**Selection.** At 799.5–1087.5 MHz a source whose rotation varies by more than about 7 rad m⁻² across the beam depolarizes and leaves the sample. This removes the sight lines with the most intervening structure, so the measured growth is if anything a lower bound.

**Relation to the LOFAR measurements.** Carretti et al. [12, 13, 14] measured the same quantity at 144 MHz, on sources that stay polarized at metre wavelengths. In their latest analysis [14], 653 sources with spectroscopic redshifts and Galactic rotation below 14 rad m⁻² (median z 0.47) give an rms of 1.54 ± 0.05 rad m⁻² that rises by 0.25 ± 0.08 rad m⁻² per unit redshift, 3σ from flat; [13], on the earlier, unfiltered sample, measured a similar slope with larger errors (0.22 ± 0.17, consistent with flat), and [12] had found −0.15 ± 0.15 from the same LoTSS sources. The two bands therefore agree on the sign of the trend but not on its size. Carried from z ≈ 0.7 to 2.4, the 144 MHz slope adds about 1.5 ± 0.5 rad² m⁻⁴ of variance, a twelfth of what is found here. That need not be a conflict: the sources that survive depolarization at 144 MHz are those whose sight lines add very little rotation, and the strength of that selection changes with frequency. Their reading of the 1.4 GHz signal as arising near the sources bears on ours, because our band is closer to 1.4 GHz than to 144 MHz, and this sample cannot tell a source term that grows with luminosity from a path term (above). The growth found here, 18.9 ± 6.2 rad² m⁻⁴, is 4.3 rad m⁻² in quadrature, several times the 0.71 ± 0.07 rad m⁻² per filament that [12] infer in the rest frame.

**Sources polarized in both bands (a fifth pre-registered test).** Sources detected in both surveys test the selection reading directly. We matched the LoTSS DR2 rotation-measure grid [15] to SPICE-RACS DR2 within 15″ (median separation 5.3″; none match when LoTSS is moved 5′ north) and froze, before the match, a test of whether D = RM(0.9 GHz) − RM(144 MHz), the rotation that 144 MHz misses, grows with redshift. Of 1,086 matched components, 839 at |b| ≥ 20° have redshifts (484 spectroscopic; median z 0.61). Differencing cancels the Galactic foreground. The scatter of D does not change with redshift (t = +0.05 against shuffled redshifts): the rotation that 144 MHz misses carries +0.01 ± 0.03 of the 0.9 GHz growth, below 0.07 at 95%. Every pre-specified check is flat (spectroscopic redshifts, both size halves, both hemispheres; |t| ≤ 0.86). The two bands differ by about 1.0 rad m⁻² rms beyond their errors, flat with redshift. The same 839 components' own 0.9 GHz rotation measures show no growth either (share −0.35 ± 0.49). This is what the selection reading predicts. The sources that stay polarized at 144 MHz are the quiet sight lines; the bands agree on them to about 1 rad m⁻², and neither band shows growth on them. The growth, then, sits on sight lines that 144 MHz loses. Testing that directly needs those sight lines at 144 MHz: LoTSS DR2 covers 1,961 of our 10,449, which could reach about 1.5σ even if all of the growth were there, so the test waits for a LoTSS DR3 rotation-measure grid.

**What would settle it.** The growth now needs a telescope other than ASKAP. The split by polarization needs a rule fixed in advance and sight lines not used here. The rule of step C, unchanged, can be applied to quasars from later DESI releases and from southern spectroscopic surveys as they appear; we register that test here. An absorber split with three times the present sample would bound the absorbers' share to about ±15% of the growth.

## Declaration of AI use

This work was done with an AI system, Claude, made by Anthropic; the author calls it Kristy AI Birkeland, in honour of Kristian Birkeland. The author chose the questions and directed the work. The AI system searched and summarised the literature, wrote and ran the analysis code, made the figures and drafted the text. It also wrote each test's decision rule, which was fixed in a dated commit before the data were combined. The AI system is not an author, because it cannot take responsibility for the work. This is a working version: the author has not finished reviewing the text or checking its references, and takes full responsibility for its content, including any errors. Anthropic took no part in the work and has not reviewed it. So that every number can be checked independently, the code and the derived results are public (see Data and code availability).

## Data and code availability

SPICE-RACS DR2, Milliquas v8, the DESI DR1 quasar and Mg II absorber catalogues and Quaia are public. The POSSUM survey catalogues are public in the CSIRO ASKAP Science Data Archive (project AS203, licence CC BY 4.0). The analysis code and the derived results are at https://github.com/ProAITech/cosmology-public (the folders for Entries 171, 173, 174, 177, 181, 183, 188, 196, 200, 202, 206, 223, 234 and 244 under `entries/`); its `DATA.md` lists the source, size and checksum of every input. The dated pre-registration records (each fixed before its data were combined) are kept in a private working repository of the author and are available from the author on request.

## References

1. Kronberg, P. P. et al. (2008). A global probe of cosmic magnetic fields to high redshifts. *Astrophys. J.* 676, 70. arXiv:0712.0435.
2. Hammond, A. M., Robishaw, T. & Gaensler, B. M. (2012). A new catalog of Faraday rotation measures and redshifts for extragalactic radio sources. arXiv:1209.1438.
3. Xu, J. & Han, J. L. (2014). Redshift evolution of extragalactic rotation measures. *Mon. Not. R. Astron. Soc.* 442, 3329. arXiv:1405.5087.
4. Taylor, A. R., Stil, J. M. & Sunstrum, C. (2009). A rotation measure image of the sky. *Astrophys. J.* 702, 1230.
5. Akahori, T. & Ryu, D. (2011). Faraday rotation measure due to the intergalactic magnetic field. II. The cosmological contribution. *Astrophys. J.* 738, 134. arXiv:1107.0142.
6. Thomson, A. J. M. et al. (2026). The Rapid ASKAP Continuum Survey VII: SPICE-RACS second data release. *Publ. Astron. Soc. Aust.* 43, e089. arXiv:2605.16917.
7. Malik, S. et al. (2026). Magnetised CGM gas at z ∼ 1 revealed by SPICE-RACS. *Astron. Astrophys.* 710, L32. arXiv:2605.16924.
8. Flesch, E. W. (2023). The Million Quasars (Milliquas) catalogue, v8. *Open J. Astrophys.* 6, 49. arXiv:2308.01505.
9. DESI Collaboration (2025). Data Release 1 of the Dark Energy Spectroscopic Instrument. arXiv:2503.14745.
10. Napolitano, L. et al. (2023). Detecting and characterizing Mg II absorption in DESI survey validation quasar spectra. *Astron. J.* 166, 99. arXiv:2305.20016.
11. Storey-Fisher, K. et al. (2024). Quaia, the Gaia-unWISE quasar catalog: an all-sky spectroscopic quasar sample. *Astrophys. J.* 964, 69. arXiv:2306.17749.
12. Carretti, E. et al. (2022). Magnetic field strength in cosmic web filaments. *Mon. Not. R. Astron. Soc.* 512, 945. arXiv:2202.04607.
13. Carretti, E. et al. (2023). Magnetic field evolution in cosmic filaments with LOFAR data. *Mon. Not. R. Astron. Soc.* 518, 2273. arXiv:2210.06220.
14. Carretti, E. et al. (2025). On the nature of LOFAR RMs and new constraints on magnetic fields in cosmic filaments and on magnetogenesis scenarios. *Astron. Astrophys.* 693, A208. doi:10.1051/0004-6361/202451333. arXiv:2411.13499.
15. O'Sullivan, S. P. et al. (2023). The Faraday rotation measure grid of the LOFAR Two-metre Sky Survey: data release 2. *Mon. Not. R. Astron. Soc.* 519, 5723. arXiv:2301.07697.
16. Anderson, C. S. et al. (2024). Probing the magnetized gas distribution in galaxy groups and the cosmic web with POSSUM Faraday rotation measures. *Mon. Not. R. Astron. Soc.* 533, 4068. arXiv:2407.20325.
17. Finkbeiner, D. P. (2003). A full-sky Hα template for microwave foreground prediction. *Astrophys. J. Suppl.* 146, 407.
18. Taylor, A. R. et al. (2024). MIGHTEE polarization early science fields: the deep polarized sky. *Mon. Not. R. Astron. Soc.* 528, 2511. arXiv:2312.13230; data DOI 10.48479/tedr-jf87.
19. Gaensler, B. M. et al. (2025). The Polarisation Sky Survey of the Universe's Magnetism (POSSUM): science goals and survey description. *Publ. Astron. Soc. Aust.* 42, e091. doi:10.1017/pasa.2025.10031. arXiv:2505.08272.
20. Gaensler, B. et al. (2022). ASKAP data products for project AS203 (POSSUM): catalogues. v1. CSIRO data collection. hdl:102.100.100/479786.
21. Hardcastle, M. J. et al. (2023). The LOFAR Two-Metre Sky Survey (LoTSS): VI. Optical identifications for the second data release. *Astron. Astrophys.* 678, A151. doi:10.1051/0004-6361/202347333. arXiv:2309.00102.
22. Dey, A. et al. (2019). Overview of the DESI Legacy Imaging Surveys. *Astron. J.* 157, 168. doi:10.3847/1538-3881/ab089d. arXiv:1804.08657.
23. Zhou, R. et al. (2021). The clustering of DESI-like luminous red galaxies using photometric redshifts. *Mon. Not. R. Astron. Soc.* 501, 3309. doi:10.1093/mnras/staa3764. arXiv:2001.06018.
