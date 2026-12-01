# Entry 188: do 144 MHz and 0.9 GHz see the same rotation?

For radio components measured both in the LoTSS DR2 rotation-measure grid (144 MHz) and in SPICE-RACS DR2 (0.9 GHz), the difference D = RM(0.9 GHz) − RM(144 MHz) cancels the Milky Way and every screen that is smooth across the emission. What is left is rotation that 144 MHz misses. The test asks whether D's scatter grows with redshift, that is, whether the 0.9 GHz growth of Entries 171–174 lives in Faraday structure that depolarizes at 2 m wavelength.

The rule was frozen in the Workbench (section 188, "the rule, frozen first") on 30 November 2026, before any LoTSS component was matched to SPICE-RACS or binned by redshift. The code and its synthetic test were committed with it.

## Status

Run on 30 November 2026, after the user's go-ahead for the download. **Not here**, by the frozen rule. In 839 components polarized at both 144 MHz and 0.9 GHz, the scatter of D does not change with redshift (t = +0.05). The rotation that 144 MHz misses carries +0.01 ± 0.03 of the 0.9 GHz growth, under 0.07 at 95%; the rule needed less than 0.5. Every decisive check is flat: spectroscopic redshifts, both size halves and both hemispheres, |t| ≤ 0.86. Workbench section 188 has the result and Fig. 223.

## Data

- `data/lotss-dr2-rm/rmcat.tsv`: LoTSS DR2 RM grid, O'Sullivan et al. 2023, MNRAS 519, 5723. VizieR J/MNRAS/519/5723/rmcat, from `https://vizier.cfa.harvard.edu/viz-bin/asu-tsv?-source=J/MNRAS/519/5723/rmcat&-out.max=unlimited&-out=ID,RAJ2000,DEJ2000,RM,e_RM,errRM,GLON,GLAT,zbest,f_zbest,LDR2,MajDR2,LGZ,SpeakTot,PIlin,FracP,Leak,Blazar`. Fetched on 30 November 2026: 541,193 bytes (the size measured when the rule was frozen), 2,461 rows, sha256 fadda6dedea1c5105ffb792d7b7ccc36e5c5bb1b6e4857656c2ccf992fe51210.
- `data/spice-racs-dr2/spice-racs.dr2.fits.gz`: SPICE-RACS DR2 (Thomson et al. 2026), 4,968,301,262 bytes, sha256 a1a2f3c1d12a8a8b3aa8526d74b8e0115054f610e2e4186108f0f068005d0053. It is read through Entry 176's component cache, made by `entries/176-cluster-faraday-profile/coherence2.py extract`.

## Run

From the repository root:

```
.venv/bin/python -I entries/188-two-band-faraday/two_band.py synthetic   # about 3 minutes; reads no LoTSS data
.venv/bin/python -I entries/188-two-band-faraday/two_band.py run         # the test; writes results.json
.venv/bin/python -I entries/188-two-band-faraday/posthoc.py             # post hoc noise level and tail; writes posthoc.json
.venv/bin/python entries/188-two-band-faraday/figure.py                  # figure.svg from results.json
```

## Synthetic test (`synthetic.json`)

Matched samples carry real SPICE-RACS component errors from Dec +15° to +49° (no RM is used), LoTSS errors of 0.05–0.3 rad/m², and log-normal redshifts with median 0.6. Intrinsic D is drawn from a Student t with 4 degrees of freedom. Growth is added as variance rising by g·log₁₀(1+z), and each case has three skies.

| components | intrinsic scatter of D (rad²/m⁴) | growth | t | share's 95% limit |
|---|---|---|---|---|
| 600 | 8 | none | −1.1 to −0.5 | 0.08–0.11 |
| 600 | 8 | all of the union's | +2.4 to +6.1 | — |
| 600 | 30 | none | −1.0 to +0.0 | 0.20–0.57 |
| 600 | 30 | all | +1.1 to +2.6 | — |
| 300 | 8 | all | +1.3 to +3.7 | — |

## Result (`results.json`)

- **Match.** 1,086 LoTSS components match within 15″ (median separation 5.3″); 1,065 lie at |b| ≥ 20°. Sample Z has 839 with a redshift (484 spectroscopic), median z 0.61. With LoTSS moved 5′ north, nothing matches.
- **Decision.** Slope b = −0.49 against a shuffled null of −0.52 ± 0.66, so t = +0.05. Variance-slope excess +0.9 ± 2.1 rad²/m⁴; share +0.01 ± 0.03, with a 95% limit of 0.07.
- **Checks.** Spectroscopic +0.62; compact half +0.09; extended half −0.86; north +0.66; south +0.02.
- **Reported.** Median D is +0.71 rad/m², the offset between the surveys. Without blazars, t = −0.83; at z ≥ 0.7 (348 components), t = +0.31 and the 95% limit is 0.12; per LoTSS source, t = −0.15. The same components' own 0.9 GHz RM gives t = −0.76 and a share of −0.35 ± 0.49; their 144 MHz RM gives t = −1.63.
- **Post hoc (`posthoc.json`).** Pure noise with these errors would give a scatter of 1.06 rad/m², against 1.66 observed. So the bands differ by about 1.0 rad/m² rms beyond their errors (95% limit 1.17), flat with redshift. The 7% of components beyond 5 e_D make up 16% of the highest-redshift bin; t = +1.82 against shuffles. That is a hint, not a result.
- **The power study was cautious.** The real null (±0.66) is half the synthetic one, because D cancels the Galactic foreground.
- **What next (`power_next.py`).** Does the growth sit on the sight lines that 144 MHz loses? LoTSS DR2's footprint holds 1,961 of the 10,449 growth sight lines; only positions were read for this count. Even the whole growth would reach t ≈ 1.5 there, and 0.4 in the 158 that LoTSS detects. The question waits for a LoTSS DR3 RM grid (none released yet) or for POSSUM.
