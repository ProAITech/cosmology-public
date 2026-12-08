# Entry 215: do the bridges between galaxy clusters carry Faraday rotation?

SPICE-RACS DR2 sight lines between physical pairs of eRASS1 clusters (projected 3-15 Mpc, |dz| <= 0.005(1+z)), beyond 2 theta500
of every cluster, against the same geometry turned in Galactic longitude; projected pairs (|dz| >= 0.05) as a control. Rule
frozen in Workbench section 215 before any rotation measure was set beside a bridge.

Data (no new download)
- SPICE-RACS DR2: Entry 171's cache `entries/171-spice-faraday-redshift/work/spice_rm.npz` (source table, size and checksum in
  Entry 171's README), merged per source as in Entry 176.
- eRASS1 clusters: `data/erass1-clusters/erass1cl_primary_v3.2.fits` (Bulbul et al. 2024; URL, size and checksum in Entry 176's
  README).
- Also fetched (not used by the rule): `data/erass1-superclusters/erass1sc.fits.tgz`, the eRASS1 supercluster catalogue (Liu et
  al. 2024), https://erosita.mpe.mpg.de/dr1/AllSkySurveyData_dr1/Catalogues_dr1/LiuA_DR1/erass1sc.fits.tgz, 54,715 bytes, sha256
  bcfe1dc438dcb623386edb84265c8bb259fa8bbe31fd831238a04f6a13e7abf8. It has no member lists, so pairs are built here.

Scripts (from the repository root, `.venv/bin/python -I`)
- `power_positions.py`: sight-line counts, positions only (`power_positions.json`).
- `bridge_rm.py synthetic`: false-positive rate and power on synthetic skies (`synthetic.json`).
- `bridge_rm.py run`: the frozen test (`results.json`).
- `figure.py`: Fig. 248 (`figure.svg`).

Result (7 December 2026): not seen; the mean bridge carries under half the A3667-A3651 excess (narrowly). E = -7.2 +- 18.9
rad^2/m^4 (t = -0.38), E + 1.645 sd = 23.95 against 24. Variants all flat; 1 deg foreground E95 = 11.8. The real null was 3.4 times
the synthetic one.
