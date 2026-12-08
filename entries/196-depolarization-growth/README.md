# Entry 196: does the Faraday growth with redshift sit in depolarized sources?

Splits Entry 174's union of 10,449 quasar sight lines at the median SPICE-RACS `sigma_add` (within-band Faraday dispersion)
within cells of redshift and RM error, and compares the growth of RM variance with redshift in the two halves. Reported: the
same with the 1.4/0.9 GHz depolarization ratio on the 3,468 sight lines with an NVSS RM-catalogue counterpart. Rule frozen
in Workbench section 196 before any `sigma_add` or NVSS polarization was set beside a rotation measure.

Data
- Entry 174's inputs (SPICE-RACS DR2, Milliquas v8, DESI DR1 quasars, Quaia; see `entries/174-quaia-replication/quaia_growth.py`)
  and Entry 171's caches `entries/171-spice-faraday-redshift/work/spice_rm.npz` and `extra.npz` (row-aligned).
- NVSS RM catalogue (Taylor, Stil & Sunstrum 2009), VizieR J/ApJ/702/1230/catalog: `data/nvss-rm-taylor2009/catalog.tsv`,
  fetched 7 December 2026 from https://vizier.cfa.harvard.edu/viz-bin/asu-tsv?-source=J/ApJ/702/1230/catalog&-out.all&-out.max=unlimited ,
  3,832,460 bytes, 37,543 sources. File sha256 43251bd59012e34121a885439ce2dccc71d813c06c0c435aff91e9586d4fc084 (changes with
  the query date in the header); data rows only 3cd7f1e841373028e4ff57983fa57b351f588d24b3f2cf383cccdb523db9a2a4.

Scripts (from the repository root, `.venv/bin/python -I`)
- `sample.py count`: NVSS counterparts by position.
- `depol_growth.py synthetic`: power on synthetic RMs (`synthetic.json`).
- `depol_growth.py run`: the frozen test (`results.json`).
- `posthoc.py`: after the result; overlap, halves by flux and polarized S/N, and the fall of ln DP with redshift at fixed
  size, spectral index and flux (`posthoc.json`).
- `figure.py`: Fig. 232 (`figure.svg`).

Result (7 December 2026): unresolved by the frozen rule. eps = +0.21 (95% range -0.25 to +0.67; t = +0.76). Post hoc, the
fainter half of the sources (I < 0.17 Jy) carries the full growth with no lean to high sigma_add (eps below 0.45 at 95%); the
brighter half leans to it (t = +2.74). The fall of the 1.4/0.9 GHz ratio with redshift is mostly NVSS's beam on extended
sources (compact, high S/N: -0.23 +- 0.19 per unit log10(1+z)).
