# Entry 251: do clusters depolarize, at 144 MHz, the LoTSS sources that have no redshift?

A replication of Entry 250 on sources it never used. LoTSS DR2 value-added catalogue sources with peak flux >= 3 mJy/beam, no
redshift at all, inside the Legacy Survey coverage (189,190; 470 in the LoTSS DR2 RM grid by name), minus 2,285 within 60" of a
member radio source of a test cluster. Clusters: Wen & Han (2024) with M500 >= 1e14 Msun at z <= 0.4 (91,342), where a source with
no optical redshift lies almost always behind. Expected polarized counts from field sources (beyond 4 R500 of every M500 >= 1e14
cluster) in region x declination x peak flux x size cells; error binomial plus field-share sampling. Rule in Workbench section 251
(id `lofarnoz`), frozen at commit f25441f (Workbench v363) before any polarized source of this sample was set beside a cluster.

## Data (no new download)

- `data/lotss-dr2-vac/combined-release-v1.2-LM_opt_mass.fits`: LoTSS DR2 value-added catalogue v1.2 (Hardcastle et al. 2023),
  https://lofar-surveys.org/public/DR2/catalogues/, 3,934,056,960 bytes, sha256 70573335a486832f47c4f6fbd48975df8cd36341e65057335752ebaf28bfcad7.
  Read once in row chunks into `work/vac_cache.npz` (git-ignored; about 0.6 GB).
- `data/lotss-dr2-rm/rmcat.tsv`: LoTSS DR2 RM grid (O'Sullivan et al. 2023), VizieR J/MNRAS/519/5723 (CfA mirror), 541,193 bytes,
  sha256 fadda6dedea1c5105ffb792d7b7ccc36e5c5bb1b6e4857656c2ccf992fe51210.
- `data/wen-han-2024/table2_dec_lt50.tsv` and `table2_dec_ge50.tsv`: Wen & Han (2024) clusters (sizes and checksums in
  `entries/204-cluster-field-evolution/README.md` and `entries/207-desi-grz/README.md`).

## Files

- Before the rule: `lofar_noz.py power` (`power.json`; positions, sizes, the sample's global polarized share per cell),
  `power_counts.py` (`power_counts.json`; source surplus near clusters with and without the member cut, positions only),
  `power_groups.py` (`power_groups.json`; a test on groups below 1e14 Msun, dropped as underpowered), `lofar_noz.py synthetic`
  (`synthetic.json`; made-up flags).
- `lofar_noz.py run`: `results.json`, `run.log`.
- `figure.py`: Fig. 277 (`figure.svg`).
- `posthoc.py` (after the result; `posthoc.json`, `posthoc.log`): the counterpart split with the flag corrected (the frozen code
  compared ID_NAME with "-", the catalogue writes "--"; `build_cache` now uses a finite ID_RA), the kept fraction against the
  nearest massive cluster at any redshift, and a rotation null restricted to sources beyond 2 R500 of every cluster.

Run from the repository root, e.g. `.venv/bin/python -I entries/251-lofar-noz/lofar_noz.py run` (about 25 minutes; the first run
builds the cache and needs several GB of memory).

## Result (9 December 2026)

By the rule: inside R500 replicated (10 polarized against 23.7 +- 5.1, t = -2.70, kept 0.42, below 0.78 at 95%); 1-2 R500
unresolved (39 against 47.8 +- 7.5, t = -1.16, kept 0.82, below 1.08 at 95%; Entry 250's 0.66 not excluded, u = 0.99).
Reported: 2-4 R500 0.86; A and B together 0.69 (t = -2.32); no member cut 0.37 inside R500 (t = -3.11); clusters at z <= 0.3
0.52, 0.85, 0.91; the more massive half of clusters 0.28 inside R500, the less massive 0.65 (1-2 R500: 0.60 and 1.02); rotation
null (200 turns) 0.88, 0.89, 0.90, none as low as A, 27% as low as B. Post hoc: the null's offset follows closeness to other
massive clusters at any redshift (0.57, 0.78, 0.89 against the nearest; turned lists restricted to sources beyond 2 R500 of every
cluster keep 0.89, 0.95, 0.95); with a counterpart 0.36 and 0.71, without 0.53 and 0.94. Reading: the loss inside R500 holds on a
second, disjoint sample; the loss at 1-2 R500 (Entry 250, post hoc) is not confirmed and stays a lead.
