# Entry 234: the Faraday growth on POSSUM's survey sight lines

**Status: run on 26 December 2026. Replicated.** Workbench section 234 (`possumgrowth`). The rule was fixed on 8 December 2026 before any POSSUM survey catalogue was downloaded or read. Amendment 1 (26 December, commit 956da4e) added an upper limit of 30% on fractional polarisation, before any rotation measure was read.

**The result.** On 5,836 quasar sight lines no earlier test used, the variance slope is Δ = +94.0 ± 17.6 rad²/m⁴ per unit log₁₀(1+z) above shuffled redshifts, t = +5.33 (the rule asked for 2). Without the amendment t = +5.71 on 6,190.

- **Flux split:** carried by brighter sources (t = −5.57). After the result, the driver is weak polarisation: at equal flux the less polarised half grows by +185 ± 37 and the more polarised half by +66 ± 17.
- **Leakage:** sources truly at 1% polarisation or more keep +60 ± 14 (t = +4.29).
- **Sky:** neighbours about 7′ away, given the quasars' redshifts, show +19 ± 13.
- **With the union of Entries 171–174:** +80.8 ± 13.4 (6.0σ, post hoc). Same telescope and band, so another telescope should check it.

**The question.** Across the 10,449 SPICE-RACS DR2 sight lines of Entries 171–174, the rotation-measure scatter of quasars grows with redshift. Entry 188's variance slope, in Entry 196's configuration, is G = 62.8 ± 20.6 rad²/m⁴ per unit log₁₀(1+z). Two earlier checks:

- MIGHTEE-POL (Entry 223, 255 faint sources) did not see the growth, and narrowly failed to exclude it.
- POSSUM's public pilot holds too few new quasar sight lines (Entry 202, `code/possum_growth_power.py`).

CASDA now lists 715 POSSUM (project AS203) pipeline polarisation catalogues. 540 of them are EMU fields at 943 MHz, the band SPICE-RACS used, with quality GOOD (40) or UNCERTAIN (500). They cover about 11,000 square degrees, 7,200 of them at |b| ≥ 20°. Inside lie 670,130 distinct quasars with redshifts, fewer than 1% of them on a SPICE-RACS source (`footprint.json`, from file names and quasar positions only). This is the independent replication the Faraday-growth result needs.

## Rule and power (Workbench section 234)

**The rule.**
- **Components:** detection flag set, polarised S/N ≥ 8, fractional polarisation ≥ 1%, |RM| < 500 rad/m², a positive error. Duplicates are kept from the nearest tile centre.
- **New sight lines:** no SPICE-RACS DR2 component within 15″, and |b| ≥ 20°.
- **Redshifts:** the union's three catalogues, matched within 10″.
- **Foreground:** the median of the other components within 1° in the same file, at least 10 of them.
- **Statistic and null:** Entry 196's variance slope s_V, against 1,000 shuffles of z within error quintile × declination band × |b| band × redshift catalogue.

**The decision.** It needs at least 1,000 sight lines.
- t ≥ 2: replicated.
- Otherwise, (G − Δ)/√(sd² + 20.6²) ≥ 1.645: a growth of the union's size is excluded.
- Otherwise unresolved.

**Secondary test.** The flux split (fainter against brighter half within z × error cells) decides only if the primary test replicates.

**Synthetic power** (`synthetic.json`). The skies are built from the union's own rows, with each residual drawn from an independent row of the same error quintile, so the growth is removed; errors are inflated ×1 or ×1.5.

| new sight lines | union-size growth: replicated | no growth: union size excluded | no growth: false replication |
|---|---|---|---|
| 1,000 | 20–30% | 20–25% | 3% |
| 2,000 | 30–45% | 30–47% | 3–5% |
| 5,000 | 62–65% | 60–68% | 3–5% |
| 10,000 | 96% | 83–88% | 0% |
| 20,000 | 100% | 88–92% | 4–8% |

Mock catalogues run through the whole chain: 5 of 5 replicate with the growth; with none, 4 of 5 exclude it.

## Files

- `footprint.py`: the CASDA listing (`casda_as203.csv`, public TAP, 8 December 2026) and the footprint and quasar counts. It uses positions only and reads no catalogue (`footprint.json`).
- `fetch_casda.py`: fetches the listed files from CASDA request pages and checks each MD5 (`manifest.json`).
- `possum_growth.py`, with seven modes:
  - `synthetic`: power on skies built from the union's residuals, and the chain on mock catalogues (`synthetic.json`).
  - `header`: column names and units of one downloaded file, with no values.
  - `sample`: counts and matches, with no rotation measure read (`sample.json`).
  - `prepare`: reads the rule's columns of all files into `work/` (git-ignored), the rotation measures in a file of their own. `check_reader` compares the fast reader with astropy's.
  - `run`: the frozen test with amendment 1 (`results.json`).
  - `limits`: the primary test as first frozen, and with a 70% limit (`results_limits.json`).
- After the result: `posthoc_fraction.py` (bands of polarised fraction, `posthoc_fraction.json`), `extra_columns.py` (more columns into `work/`), `posthoc_sources.py sources | sky | union` (`posthoc_sources.json`, `posthoc_sky.json`, `posthoc_union.json`), `figure.py` (`figure.svg`, Fig. 280).

## Data

- POSSUM pipeline polarisation catalogues: the 540 EMU-field files in `casda_as203.csv` with quality GOOD or UNCERTAIN, as VOTables (`selavy-image.i.EMU_<tile>.SB<n>.cont.taylor.0.restored.conv.polarisation.xml`) under `data/possum-casda-as203/` (git-ignored). They were downloaded from CASDA (https://data.csiro.au/domain/casdaObservation) on 26 December 2026 with the user's account, licence CC BY 4.0: 540 files, 11.63 GB, 11,903,262 rows. Name, size, MD5 (CASDA's own) and SHA-256 of each file are in `manifest.json`. To fetch them again, request the files at CASDA (at most 100 per request) and pass the request pages to `fetch_casda.py`.
- Redshifts:
  - Milliquas v8, type Q (`data/milliquas-v8/milliquas.zip`)
  - DESI DR1 QSO (`data/desi-dr1-qso/QSO_cat_iron_cumulative_v0.fits`)
  - Quaia G < 20.5 (`data/quaia/quaia_G20.5.fits`)

  All three come through Entry 174's loaders; sources and checksums are in `entries/174-quaia-replication/README.md`.
- SPICE-RACS DR2 comes through Entry 171's cache (`entries/171-spice-faraday-redshift/README.md`).

Run from the repository root: `.venv/bin/python -I entries/234-possum-survey-growth/possum_growth.py synthetic | header | prepare | sample | run | limits`, then `extra_columns.py`, `posthoc_fraction.py`, `posthoc_sources.py` and `figure.py`.
