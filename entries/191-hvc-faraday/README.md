# Entry 191: do the Milky Way's high-velocity clouds carry magnetic fields?

A stacked Faraday test, frozen in Workbench section 191 (`#hvcfaraday`) on 30 November 2026 before any SPICE-RACS rotation
measure was placed against a cloud.

- `hvc.js`: the whole test (cloud and source selection, classes, foreground, statistic, null, decision) and the synthetic power
  study. Runs in a browser tab on vizier.cfa.harvard.edu, in a Web Worker; see its header.
- `synthetic.json`: the power study run before freezing, on the real cloud list and a synthetic sky (no rotation measure read).

## Data (read in browser memory from the VizieR mirror at CfA; nothing downloaded)

- Clouds: HIPASS high-velocity cloud catalogue, Putman et al. 2002, AJ 123, 873, VizieR `J/AJ/123/873/table1` (1,997 rows,
  Dec < +2 deg; 41 rows that name a galaxy are dropped). Columns used: `_Glon`, `_Glat`, `VLSR`, `MajAxis`, `MinAxis`, `NHI`,
  `GName`.
- Rotation measures: SPICE-RACS DR2, VizieR `J/other/PASA/43.89/srdr2`, as in Entry 190 (Flag5-Flag8 = 0; columns `RAJ2000`,
  `DEJ2000`, `RM`, `e_RM`, `SourceID`).

## Result (30 November 2026, after the rule reached GitHub in commit 4ad5dfd and was published as Workbench v214)

- `results.json`: the frozen run, with checksums of the inputs (1,159 clouds; 333,174 SPICE-RACS rows merged into 87,271
  sources). Not seen: 1,774 sight lines through 585 clouds give E = +2.01 rad/m^2 against a rotated-cloud null of
  +1.44 +- 0.59 (t = +0.98). The added rotation is below 6.8 rad/m^2 rms at 95%, about 3.2 uG along the sight line at the
  clouds' median column (illustrative). No subset reaches 2 sigma.
- `figure.py` writes `figure.svg` (Workbench Fig. 225) from `results.json` and `synthetic.json`.
- The real null scatter is three times the synthetic sky's, so the bound is about twice as loose as the power study predicted.
