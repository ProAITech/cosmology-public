# Entry 200: does the Faraday growth with redshift sit in flat-spectrum (core-dominated) quasars?

On Entry 196's union of 10,449 sight lines, the variance slope of the residual RM (Entry 188) in flat-spectrum sources
(SPICE-RACS spectral index > -0.5, 32%) minus that in steep ones, within redshift x RM-error cells, against 1,000 relabellings.
The flat share of the growth, phi = f + f(1-f)(Delta - null mean)/62.8, decides. Rule frozen in Workbench section 200 before any
spectral index was set beside a rotation measure of the union.

Data: as Entry 196 (`entries/196-depolarization-growth/sample.py`; Entry 171's caches `spice_rm.npz` and `extra.npz`), and
Entry 176's `components.npz` for the reported size split. No new download.

Scripts (from the repository root, `.venv/bin/python -I`)
- `cores_growth.py synthetic`: power on synthetic RMs (`synthetic.json`); no real rotation measure is read.
- `cores_growth.py run`: the frozen test (`results.json`).
- `figure.py`: Fig. 236 (`figure.svg`).

Result (7 December 2026): flat-spectrum sources carry phi = 0.32 of the growth (one-sided 95% bounds 0.11-0.53), their even
share (f = 0.32; t = -0.04). By the rule: less than three quarters. All in cores (phi = 1) lies 5.3 sd above. Reported: size
t = +0.24, flat and compact t = +0.44, alpha > -0.3 t = +1.66; samples disagree in sign. The growth follows neither the sources'
spectrum nor their size.
