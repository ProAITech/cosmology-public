# Entry 195: currents along cosmic filaments on SPICE-RACS DR2

The sign-step test of Entries 13, 15 and 68 (does the rotation measure step across filament spines, as a current along them
would make it?) rerun on the second SPICE-RACS release, with about 33 times the crossings of Entry 68. Rule frozen in
Workbench section 195 before any rotation measure was set against a filament.

Data
- SPICE-RACS DR2 (Thomson et al. 2026): `data/spice-racs-dr2/spice-racs.dr2.fits.gz`, read through Entry 171's row cache
  `entries/171-spice-faraday-redshift/work/spice_rm.npz` (see `entries/171-spice-faraday-redshift/README.md` for source, size
  and checksum).
- Tempel et al. (2014) filament points, VizieR J/MNRAS/438/3465/table2: `data/tempel-filaments/table2.tsv`, fetched 7 December
  2026 from https://vizier.cfa.harvard.edu/viz-bin/asu-tsv?-source=J/MNRAS/438/3465/table2&-out.all&-out.max=unlimited ,
  29,767,836 bytes, 275,599 points. File sha256 91763f218f341f1cc4a8319ab710ff8e03198ab1c650d627da351e107139e111 (changes
  with the query date in the header); data rows only (lines not starting with `#`)
  1397899cbe95e3b431610503622e7e1b53382688f39cb1595db521ebffc5f079.

Scripts (run from the repository root with `.venv/bin/python -I`)
- `filaments_dr2.py validate`: the port against Entry 68's JavaScript on a fixed lattice (`validate.json`; exact match).
- `filaments_dr2.py geometry`: crossings and pairs from positions only (`geometry.json`).
- `filaments_dr2.py synthetic`: power on synthetic skies, no real RM (`synthetic.json`).
- `lin_check.py`: the response with and without the clip reapplied, which led to the amendment in section 195.
- `filaments_dr2.py run`: the frozen test (`results.json`).
