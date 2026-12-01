# Entry 192: the Magellanic Bridge's coherent field at 0.9 GHz, a replication

Frozen in Workbench section 192 (`#bridgefaraday`) on 30 November 2026, before any SPICE-RACS rotation measure near the Bridge
was examined. The claim: Kaczmarek et al. 2017 (MNRAS 467, 1776; arXiv:1701.05962), a coherent ~0.3 uG field pointing away from
us across the Bridge (median about -7 rad/m^2 in the 'Wing').

- `bridge.js`: the whole test (frame through the SMC and LMC, on strip |x| <= 2.5 deg, off bands 3.5-8 deg, local 5-deg median
  foreground from off sources, D = median residual on the strip, null from 200 rotations of the configuration in longitude,
  decision) and a synthetic check. Runs in a browser tab on vizier.cfa.harvard.edu; `node bridge.js synthetic` runs the check.
- `synthetic.json`: the synthetic check (four skies, with and without -7 rad/m^2 on the strip; no catalogue read).

Data: SPICE-RACS DR2, VizieR `J/other/PASA/43.89/srdr2`, read in browser memory from the CfA mirror, with the cuts of Entries
190 and 191. Nothing downloaded.

## Result (30 November 2026, after the rule reached GitHub in commit 61fc987 and was published as Workbench v216)

- `results.json`: the frozen run. Unresolved: 228 sources on the strip give D = -5.98 rad/m^2 against rotated strips at
  +2.79 +- 7.25 (t = -1.21); the excess, -8.8, matches the claimed -7, but the null is five to seven times the synthetic one.
  Every reported row is negative (the paper's plane method: t = -1.83); none reaches 2 sigma.
- `posthoc_null.js`, `posthoc_null.json` (after the result): the 200 strips' D. Robust width 5.6 rad/m^2; 11% of strips are as
  negative as the Bridge; the extremes cluster in longitude (Galactic structure at |b| 25-55 deg).
- `figure.py` writes `figure.svg` (Workbench Fig. 226).
