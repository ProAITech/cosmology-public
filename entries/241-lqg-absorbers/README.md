# Entry 241: the Huge-LQG's Mg II corroboration on DESI DR1

Rule frozen in Workbench section 241 (`lqgmgii`) before any absorber in either footprint was read.

Clowes et al. (2013, MNRAS 429, 2910, Section 3.1) offered Mg II absorbers (W ≥ 0.5 Å, z = 1.1742–1.4232) on background SDSS quasars as
"some independent corroboration" of the Huge-LQG, from a kernel-smoothed sky map. This entry counts DESI DR1 absorbers of that strength
and slice in the Huge-LQG's sky footprint (its padded hull from Entry 240) against the expectation from the same sight lines' absorbers
at 0.80–1.10, and against the footprint turned elsewhere on the sky.

## Data (git-ignored)

- `data/desi-dr1-mgii/MgII-Absorbers-DR1.fits`: DESI DR1 Mg II absorber VAC v1.0, https://data.desi.lbl.gov/doc/releases/dr1/vac/mgii-absorber/,
  65,750,400 bytes, sha256 38c2e6281ce983a2b34b5810fdf0e3021cebaad3848cfc1cca974f185901bddf (Entry 167).
- `data/desi-dr1-qso/QSO_cat_iron_cumulative_v0.fits`: DESI DR1 quasar catalogue (Entry 173), sight-line coverage only.
- `entries/240-quasar-groups/groups_all.json` and `lqg_desi.py`: the groups and their padded hulls.

## Run (from the repository root)

    .venv/bin/python -I entries/241-lqg-absorbers/lqg_mgii.py forecast   # forecast.json (hull and quasar positions only)
    .venv/bin/python -I entries/241-lqg-absorbers/lqg_mgii.py run        # results.json (the frozen test)
    python3 entries/241-lqg-absorbers/figure.py                          # figure.svg (Fig. 268)

## Result (8 December 2026; rule frozen at commit 9c05b57, Workbench v335)

By the frozen rule: not seen at the contrast of the main and branch sets. The Huge-LQG's footprint (103 deg², 4,749 DESI sight lines
beyond z = 1.47) holds 104 absorbers in the slice against 104.0 expected from 71 at 0.80–1.10 (R = 1.4652); against 300
turned footprints X = -0.008 ± 0.133 (t = -0.06), below 0.211 at 95%. Predicted: 0.141 (Clowes et al.'s whole hull,
+40%; not excluded) and 0.525 (main and branch sets, +112%; excluded at 4.0σ). CCLQG X = +0.025 ± 0.148; both together +0.022 ± 0.099.
The forecast's guessed absorber rate was 2–3 times too high (104 slice absorbers against 237–355).

After the run, `lqg_mgii.py` was changed only to write the placements' values into `results.json` (for the figure); the rerun reproduced
every frozen number exactly.
