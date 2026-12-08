# Entry 212: is there a current along the Abell 3667 - Abell 3651 filament? The sign of rotation across its axis

Peratt's plasma universe puts currents of 1e17-1e19 A along cosmic filaments. A current along a filament winds the field around
it, so background rotation measures change sign across the filament's axis; a field stretched along the filament keeps one sign.
Stuardi et al. (2026) found a coherent residual rotation of +6.3 +- 1.3 rad/m^2 over this X-ray-detected filament (Dietl et al.
2024) with a dense POSSUM grid, without splitting by side. The rule (Workbench section 212) was frozen before any rotation
measure of the catalogue was read; the synthetic check used positions only.

Data
- `data/possum-a3667/positions_only.tsv`: Name, RAJ2000, DEJ2000 of VizieR J/A+A/714/A336/catalog (Stuardi et al. 2026, A&A 714,
  A336), via https://vizier.cfa.harvard.edu/viz-bin/asu-tsv (-source=J/A+A/714/A336/catalog, -out=Name,RAJ2000,DEJ2000,
  -out.max=unlimited), fetched 7 December 2026 before the rule: 36,996 bytes, sha256
  8a68f3740c6af960f4e2703dc12a7ff614fc4dcb0e9204a37820dc12722f8f41, 947 sources.
- `data/possum-a3667/catalog.tsv`: the full table (-out.all), fetched 7 December 2026 after the rule was frozen (commit 584c756):
  445,881 bytes, sha256 b35c41a430f409a5f8a8e516567b799b49374af1d98fe7dbe1431418192335f9, 947 sources.

Scripts (from the repository root, `.venv/bin/python -I`)
- `filament_current.py synthetic`: synthetic skies at the real positions (`synthetic.json`); no rotation measure read.
- `filament_current.py run`: the frozen test (`results.json`).
- `figure.py`: Fig. 245 (`figure.svg`).

Result (7 December 2026): unresolved, narrowly. A = -1.1 x 1e17 A against placements -0.2 +- 4.8 (t = -0.18); the 95% bound
1.03e18 A just misses the rule's 1e18 A. No sign change across the axis (medians +4.5 and +2.3 rad/m^2). The paper's coherent
excess against 227 placements: t = +1.3 with its foreground, +3.1 with ours.
