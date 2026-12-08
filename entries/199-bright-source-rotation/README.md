# Entry 199: why do bright polarized sources show more Faraday rotation? Cores against lobes

Entry 193 (post hoc) found bright SPICE-RACS sources far from clusters scattering 65-125 rad^2/m^4 above the field. This entry
splits the 5,152 bright field sources by spectral index (flat > -0.5: cores) and by deconvolved size (compact: below the cell
median), within flux x RM-error cells, against 1,000 relabellings. Rule frozen in Workbench section 199 before any spectral index
or size was set beside a rotation measure.

Data: as Entry 193 (SPICE-RACS DR2 through Entry 171's caches `spice_rm.npz` and `extra.npz`, Entry 176's `components.npz`;
eRASS1, MCXC and PSZ2 as Entries 176 and 179). No new download.

Scripts (from the repository root, `.venv/bin/python -I`)
- `bright_rotation.py synthetic`: power on synthetic residuals (`synthetic.json`); rotation measures are set to zero and never read.
- `bright_rotation.py run`: the frozen test (`results.json`).
- `figure.py`: Fig. 235 (`figure.svg`).

Result (7 December 2026): size reads "the excess sits in compact sources" (100.5 against 52.8 rad^2/m^4, t = +4.42); spectrum is
unresolved (flat 102.8 against steep 68.3, t = +2.24). Reported: sources depolarized within the band carry 129 against 31
(t = +9.0); the less polarized half 98 against 55 (t = +3.8). The extra rotation is made close to the sources, below the beam.

## Dated note, 7 December 2026

`audit_sky.py` (a check on data already seen) asks whether the compact excess is partly where the compact sources lie. Deconvolved size follows the beam, so compact sources are 58% of the southern declination third and 38% of the northern third.

- Relabelled within flux × error × declination × |b| cells: the size excess is +38.2 ± 9.9 (t = +3.86).
- Faint sources at the same positions: +8.7 ± 4.8.

So about a fifth of the excess is sky. The frozen outcome stands. Results are in `audit_sky.json`.
