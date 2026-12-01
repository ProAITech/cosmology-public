# Entry 190: magnetized gas around ordinary galaxies at 0.9 GHz (not seen)

Heesen et al. (2023, A&A 670, L23) reported an excess of |RRM| of 3.7 ± 0.9 rad/m² (± 1.3 with a running-median background) at impact parameters below 100 kpc. The excess appears only for galaxies inclined by 55° or more and sight lines within 45° of their minor axis: 29 LoTSS sight lines at 144 MHz around galaxies of the Palomar sample. This entry repeats their definitions on SPICE-RACS DR2 at 0.9 GHz, which is about ten times denser, over the southern sky, with the rule fixed first.

The rule was frozen in the Workbench (section 190, "the rule, frozen first") on 30 November 2026, before any galaxy was placed on the SPICE-RACS sky. The code and its synthetic test were committed with it.

## Status and result

Run on 30 November 2026 in a browser tab on the VizieR mirror, with all three catalogues held in memory (nothing downloaded). Before it ran, `cgm.js` was checked in the page against the committed file (SHA-256 c4cb6e02…, commit fd0f1f4).

**Decision: not seen.**

- **The decision sample.** 308 sight lines lie within 100 kpc on the minor axis of 249 inclined galaxies. They give E = −0.36 rad/m² against a rotated-sky null of −0.38 ± 0.44, so t = +0.05. The 95% upper limit on E is +0.37 rad/m².
- **Against the published value.** The published 3.7 rad/m² is excluded at 4.0σ with its bootstrap error and at 3.0σ with its conservative one.
- **The southern galaxies alone**, which Heesen et al. could not use: 204 sight lines, t = −0.88.

The data are in `results.json`: inputs, counts and fingerprints of the data held in the page. VizieR returned 333,174 usable rows, equal to the local copy.

## After the result (post hoc; nothing here changes the decision)

Each script was run in the page after its hash was checked, with the frozen run's 200 rotations. Results are in the matching `.json` files.

- **`posthoc.js`: the size of excess the data allow.** Adding a Gaussian rotation to the 308 sight lines allows at most 2.9 rad/m² rms at 95%. The published medians imply about 9.8 rad/m², which would give E = +4.2 here.
  - Inside 50 kpc, t = −0.7.
  - The sight lines come from 109 galaxies, 54 of them from NGC 55.
  - North of the equator alone, t = +3.1.
- **`posthoc_north.js`: is the northern excess minor-axis specific?** No. Its strength on each axis:

  | Northern sample | t |
  |---|---|
  | Minor axis | +3.1 |
  | Major axis | +1.6 |
  | All galaxies | +4.0 |
  | All galaxies, without the 67 galaxies within 6° of M87 | +3.3 |
  | All galaxies, south (for comparison) | −0.3 |
- **`posthoc_dist.js`: distance, inner disc and declination.** Distance does not explain it, and neither does the galaxies' own disc emission:
  - The north shows it nearer and farther than 8 Mpc (t = +2.3 and +2.4).
  - The south beyond 8 Mpc shows nothing (t = −0.9).
  - In the north it sits at 30–100 kpc (t = +3.8) rather than at 0–30 kpc (t = +1.8).
  - It is stronger at Dec +20° to +45° (t = +3.2) than at 0° to +20° (t = +1.8).
- **`posthoc_err.js`: RM errors.** The northern excess sits in the sight lines with merged RM error above 1.5 rad/m²: 2.0 ± 0.35 rad/m² (t = +5.9). Those at or below 1.5 give 0.7 ± 0.4 (t = +1.7). Near galaxies the northern sight lines are, if anything, better measured than the background (median error 1.58 against 1.79 rad/m²). The south shows nothing in either class.

**Reading.** The published minor-axis excess is not general. The northern excess is open and more likely a systematic of the northern SPICE-RACS sky. Independent data are needed: LoTSS DR3, POSSUM, VLASS, or a test near bright sources fixed in advance.

`figure.py` writes `figure.svg`, Fig. 224 of the Workbench.

## Data (read in browser memory from https://vizier.cfa.harvard.edu)

- RC3, de Vaucouleurs et al. 1991, VizieR VII/155/rc3: `_RAJ2000, _DEJ2000, GLON, GLAT, name, PGC, T, R25, PA, BT, VGSR`, with BT ≤ 12.5.
- Cosmicflows-4, Tully et al. 2023, VizieR J/ApJ/944/94/table2: `PGC, DM`.
- SPICE-RACS DR2, Thomson et al. 2026, VizieR J/other/PASA/43.89/srdr2: `RAJ2000, DEJ2000, RM, e_RM, SourceID`, with Flag5–Flag8 = 0 (the snr, leakage, channel and Stokes I fit flags), in eight declination bands. These are the same 9,294,225 rows as the local copy that Entries 171 and 176 use.

## Run

- In a browser console on a vizier.cfa.harvard.edu page, paste `cgm.js`, then run `const G = await __cgm.galaxies(); const S = await __cgm.sources(); const R = __cgm.run(G, S);`.
- In Node, run `node entries/190-cgm-faraday/cgm.js synthetic`. It takes about 2.5 minutes, reads no catalogue, and writes `synthetic.json`.

## Synthetic test (`synthetic.json`)

The test uses 500 random galaxies and sources at 3.7 per square degree, with a heavy-tailed RRM of MAD-width 8.4 rad/m². Each sky has 60 null rotations.

- **No signal:** 457–580 sight lines within 100 kpc on minor axes, E ≈ 0 with a null sd of 0.30–0.33 rad/m², read as *not seen* in 3 of 3 skies.
- **A 10 rad/m² rms circumgalactic component on those sight lines:** E = 2.9–3.5 at t = 10–13, read as *replicated* in 3 of 3 skies.

The neighbour search matches a brute-force search exactly (60,000 sources, nine galaxies including polar ones). A first cell-grid version missed 1.6% of pairs and was replaced before freezing.

## Earlier use of the galaxy list

Entry 19 placed RC3 disc galaxies with nearly this selection on the LoTSS and NVSS rotation measures, with a signed four-quadrant statistic, and found nothing. Entry 61 used RC3 position angles with the POSSUM pilot. Neither entry computed the unsigned minor-axis excess or used SPICE-RACS.
