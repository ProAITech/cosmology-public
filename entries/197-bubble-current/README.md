# Entry 197: does one current thread the Galactic centre through the Fermi bubbles?

A Bennett pinch holding the Fermi bubbles' plasma needs about 2.6e17 A along the Galaxy's axis (Entry 123). Its field would
rotate background sources oddly in Galactic longitude and evenly in latitude. This entry splits SPICE-RACS DR2 rotation
measures in |l| < 60 deg, 15 <= |b| < 60 deg into that symmetry, fits a pinch template against smooth terms, and calibrates
the amplitude against the same statistic about 29 false centres at other longitudes. Rule frozen in Workbench section 197
before any rotation measure in the region was split by symmetry.

Data: SPICE-RACS DR2 (Thomson et al. 2026), `data/spice-racs-dr2/spice-racs.dr2.fits.gz`, CSIRO DAP csiro:64891,
4,968,301,262 bytes, sha256 a1a2f3c1d12a8a8b3aa8526d74b8e0115054f610e2e4186108f0f068005d0053, read through Entry 171's cache
`entries/171-spice-faraday-redshift/work/spice_rm.npz` (see `entries/174-quaia-replication/quaia_growth.py`).

Scripts (from the repository root, `.venv/bin/python -I`):
- `bubble_current.py template`: the pinch templates (`template.json`); reads no rotation measure.
- `bubble_current.py synthetic`: power on synthetic skies at the real positions (`synthetic.json`).
- `bubble_current.py run`: the frozen test (`results.json`).
- `figure.py`: Fig. 233 (`figure.svg`).

Result (7 December 2026): unresolved by the frozen rule. The current along the axis is -0.67 +- 1.38 x 1e17 A (t = -0.49;
error from 15 false centres), below 3.4e17 A at 95%: 1e18 A is excluded, the Bennett 2.6e17 A is not. Post hoc: a feature
with an axial current's symmetry at |l| = 3-9 deg, 15-33 deg latitude (-23 rad/m^2 after the smooth terms), in both
hemispheres, absent above 33 deg.
