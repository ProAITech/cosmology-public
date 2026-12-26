# Entry 249: the cluster signal behind POSSUM's sources

Entry 224's POSSUM pilot sight lines (Anderson et al. 2024; 16,674 sources with no SPICE-RACS DR2 row within 10") given redshifts
from quasars (Milliquas, DESI DR1, Quaia within 10") or Legacy Survey DR10 hosts (nearest non-point object within 3", z_spec or
photo-z good to 0.1(1+z)); those behind their cluster (z - 2 sigma_z > z_cl + 0.1) tested inside R500 with Entry 224's shuffle null.
Rule in Workbench section 249 (id `possumbehind`), frozen at commit 739aad5 (Workbench v358) before any POSSUM rotation measure was
set beside a redshift.

## Data

No new download. `data/possum-anderson2024/table.tsv` (see Entry 224's README); Legacy Survey DR10 rows from NOIRLab Astro Data Lab's
anonymous TAP (`hostmatch.py`, positions only; `work/lsmatch.jsonl`, git-ignored, rebuilt by rerunning it); quasar catalogues and
clusters through Entry 180's loaders.

## Files

- `hostmatch.py` (positions only), `possum_behind.py count` (positions and redshifts only; `count.json`) and `run` (`results.json`, `run.log`).
- `posthoc.py` (after the result; `posthoc.json`): the two radio-galaxy samples combined and compared with Entry 180's quasars.
- `figure.py`: Fig. 275 (`figure.svg`).

## Result (9 December 2026)

Unresolved by the rule: 47 background sight lines inside R500 give +66 +- 23 rad^2/m^4 (t = +2.90); none at 1-2 (t = +0.07) or 2-4
R500 (t = +0.85). Reported: rotation null t = +1.55; hosts alone t = +2.82; plain margin t = +4.01; sources at the cluster redshift
V = 515 against 52 (t = +21). Post hoc: with Entry 248's SPICE-RACS radio galaxies, 115 background radio galaxies give +59 +- 17
(3.5 sigma), 0.43 +- 0.15 of Entry 180's quasars (2.4 sigma below them).
