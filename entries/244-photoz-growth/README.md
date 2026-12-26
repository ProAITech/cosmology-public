# Entry 244: the Faraday growth behind radio galaxies

Does the rotation-measure scatter of SPICE-RACS DR2 sources grow with redshift behind radio galaxies, on sight lines the quasar
union of Entries 171-174 never used? Rule in Workbench section 244 (id `rghosts`), frozen before any rotation measure was set
beside a host redshift.

## Data

| path | source | bytes | sha256 |
|---|---|---|---|
| `data/lotss-dr2-vac/combined-release-v1.2-LM_opt_mass.fits` | https://lofar-surveys.org/public/DR2/catalogues/combined-release-v1.2-LM_opt_mass.fits (Hardcastle et al. 2023, v1.2 with DESI DR1 redshifts; downloaded 8 December 2026) | 3,934,056,960 | 70573335a486832f47c4f6fbd48975df8cd36341e65057335752ebaf28bfcad7 |

Legacy Survey DR10 hosts come from NOIRLab Astro Data Lab's anonymous TAP service (https://datalab.noirlab.edu/tap/sync), tables
`ls_dr10.tractor` and `ls_dr10.photo_z` (Zhou et al. photometric redshifts), queried by `lsmatch.py` within 3" of each SPICE-RACS
source position (Dec < +35, |b| >= 20 deg, no union-catalogue quasar within 10"); the rows are kept in `work/lsmatch.jsonl`
(git-ignored; rebuilt by rerunning `lsmatch.py`). SPICE-RACS DR2, Milliquas v8, DESI DR1 QSO, Quaia and Entry 180's clusters come
through the loaders of Entries 171, 174, 176 and 180 (their READMEs give sources and checksums).

## Files

- `photoz_growth.py`: modes `sample`/`power` (LoTSS hosts only), `sample2`/`power2` (the combined sample), `run` (the frozen test).
- `lsmatch.py`: the Legacy Survey DR10 cross-match (positions only).

Run from the repository root with `.venv/bin/python -I`.

- `posthoc.py` (after the result): V per redshift bin against its shuffles; Legacy Survey hosts by declination, type and
  photometric error; the slope without the top bin; writes `posthoc.json`. `figure.py` writes `figure.svg` (Fig. 271).

## Result (8 December 2026; rule frozen at commit c7e8da5, Workbench v344)

By the frozen rule: replicated, at the threshold. 15,875 sight lines, slope +32.6 +- 16.3 rad^2/m^4 per unit log10(1+z) above
1,000 shuffles, t = 2.002, half the union's G. Variants: Legacy Survey hosts t = 2.55; LoTSS hosts t = -1.86 (the union's size
excluded behind them); spectroscopic hosts t = 0.04; 1-deg foreground 1.85; z <= 1.0 0.23; photo-z error <= 0.05(1+z) 0.69.
Post hoc: the excess is the top redshift bin (z mean 1.23, 97% photometric; +9.9 +- 3.8, 2.6 sigma); without it t = 0.54.
Not a robust replication: the growth may begin above z ~ 1, or the top photometric bin holds quasar-like sources.
Post hoc (`posthoc_wise.py`, WISE fluxes of the Legacy Survey hosts from Data Lab, cached in `work/wise.json`): AGN-like hosts
(W1 - W2 >= 0.8 Vega) are 29% of the top bin against 2-10% below, but within the top bin both kinds scatter alike (V = 85 each)
and without them the Legacy Survey slope keeps t = 1.99, so quasar contamination does not explain the bin.
