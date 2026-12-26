# Entry 250: do clusters depolarize background sources at 144 MHz?

LoTSS DR2 value-added catalogue sources (peak flux >= 3 mJy/beam, with a redshift) that lie behind Wen & Han (2024) optical
clusters with M500 >= 1e14 Msun; the share of them in the LoTSS DR2 RM grid (polarized at 144 MHz) in x < 1, 1-2 and 2-4 R500,
against shuffles of the polarized flag within region x declination x peak flux x redshift cells. Rule in Workbench section 250
(id `lofardepol`), frozen at commit 4bae07d (Workbench v361) before any RM-grid position was set beside a cluster.

## Data (no new download)

- `data/lotss-dr2-vac/combined-release-v1.2-LM_opt_mass.fits`: LoTSS DR2 value-added catalogue v1.2 (Hardcastle et al. 2023),
  https://lofar-surveys.org/public/DR2/catalogues/, 3,934,056,960 bytes, sha256 70573335a486832f47c4f6fbd48975df8cd36341e65057335752ebaf28bfcad7.
- `data/lotss-dr2-rm/rmcat.tsv`: LoTSS DR2 RM grid (O'Sullivan et al. 2023), VizieR J/MNRAS/519/5723 (CfA mirror), 541,193 bytes,
  sha256 fadda6dedea1c5105ffb792d7b7ccc36e5c5bb1b6e4857656c2ccf992fe51210.
- `data/wen-han-2024/table2_dec_lt50.tsv` and `table2_dec_ge50.tsv`: Wen & Han (2024) clusters (sizes and checksums in
  `entries/204-cluster-field-evolution/README.md` and CLAUDE.md).
- Entry 180's X-ray and SZ clusters through its loaders (reported only).

## Files

- `power.py` (before the rule: global polarized share by peak flux; positions against clusters; `power.json`).
- `lofar_depol.py synthetic` (made-up flags; `synthetic.json`) and `run` (`results.json`, `run.log`).
- `figure.py`: Fig. 276 (`figure.svg`).
- `posthoc.py` (after the result; `posthoc.json`, `posthoc.log`): expectations from field sources beyond 4 R500 (the frozen
  shuffle pool contains the depleted sources and is zero-sum); size and cluster-mass splits.

## Result (9 December 2026)

By the rule: inside R500, depolarized (15 polarized background sources against 33.7 +- 5.6, t = -3.36, deficit 0.56); 1-2 R500
unresolved (68 against 86.0 +- 8.6, t = -2.09); 2-4 R500 no deficit (246 against 212.2 +- 12.2, t = +2.76, the zero-sum bias).
Reported: rotation null t = -3.61, -3.43, +1.31; members inside R500 39 against 156; foreground 19 against 21.2; around Entry 180's
X-ray and SZ clusters no source of any kind is polarized inside R500 (13.9 expected). Post hoc, against field sources: background
keeps 0.37 (A), 0.66 (B), 0.97 (C); foreground 0.71, 1.06, 1.05; more massive clusters 0.20 against 0.53; compact and extended
alike (0.36, 0.36). The cluster plasma depolarizes 144 MHz out to about 2 R500 and not beyond.
