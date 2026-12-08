# Entry 204: have cluster magnetic fields changed since redshift 1?

The SPICE-RACS rotation-measure excess at 0.5-1 R500 of Wen & Han (2024) optical clusters in four redshift bins (z 0.05-1.0),
each against 200 rotations of its cluster list, fitted with a model of self-similar gas at fixed mass and a field
B ~ (1+z)^beta_B. Rule frozen in Workbench section 204 before any rotation measure was set beside a Wen-Han cluster.

Data: `data/wen-han-2024/table2_dec_lt50.tsv` (Wen & Han 2024, ApJS 272, 39; VizieR J/ApJS/272/39/table2, columns RAJ2000,
DEJ2000, zCl, f_zCl, r500, lam500, M500, Gamma at DEJ2000 < 50; 74,792,021 bytes, sha256
01e198221845ec1c6303fc69da13e7da78fd34a9e5c1cf7a6533faa5da80e0d7; fetched 7 December 2026); SPICE-RACS as Entry 176.

Scripts (from the repository root, `.venv/bin/python -I`)
- `clusters.py`: the loader, and a positions-only count (`count.json`).
- `field_evolution.py synthetic`: end-to-end check on synthetic skies (`synthetic.json`); no real rotation measure is read.
- `field_evolution.py run`: the frozen test (`results.json`).
- `posthoc.py`: after the result, optical clusters eRASS1 detects against those it does not (`posthoc.json`).
- `figure.py`: Fig. 239 (`figure.svg`).

Result (7 December 2026): unresolved. beta_B = +0.15 (95% -4.0 to +2.0); R0 = 10.9 +- 3.2 rad2/m4, 0.15 of
eRASS1's per unit model weight. Massive clusters (reported): -1.39 to +1.47. Post hoc: clusters eRASS1 detects carry
0.57 +- 0.20 of eRASS1's rotation per unit weight, those it does not 0.27 +- 0.09.
