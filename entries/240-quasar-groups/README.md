# Entry 240: are the large quasar groups real? Independent DESI quasars in the Huge-LQG and 88 other SDSS groups

Rule: Workbench section 240 (id `lqgdesi`), frozen before any DESI quasar was counted in a group volume.

Clowes et al. found groups of quasars hundreds of megaparsecs to a gigaparsec across in SDSS DR7 (U1.11 and the
Clowes–Campusano LQG in 2012; the Huge-LQG, 73 quasars at z = 1.27, in 2013) and argued they exceed the scale of homogeneity.
`chm.py` rebuilds the groups from DR7QSO with the published method and recovers all three exactly. `lqg_desi.py` counts DESI DR1
quasars, with the SDSS members removed, inside each group's volume, against the same volume turned to random places on DESI's sky.

## Data

- `data/sdss-dr7qso/dr7qso.tsv`: SDSS DR7 quasar catalogue (Schneider et al. 2010), VizieR VII/260/dr7qso via the CfA mirror,
  columns _RAJ2000, _DEJ2000, SDSS, z, imag, utf; 105,783 rows; 6,666,859 bytes; sha256
  fc2139496fdd23d9fe29e8f49760b7b9958977d9808c3d77e6262025c4ba6b99; fetched 8 December 2026.
- `data/desi-dr1-qso-lss/QSO_{NGC,SGC}_clustering.dat.fits` and `QSO_{NGC,SGC}_0_clustering.ran.fits`: DESI DR1 LSS v1.5,
  https://data.desi.lbl.gov/public/dr1/survey/catalogs/dr1/LSS/iron/LSScats/v1.5/, fetched 8 December 2026 by resumable parallel
  byte ranges; all four match the release's `dr1_survey_catalogs_dr1_LSS_iron_LSScats_v1.5.sha256sum`:
  - `QSO_NGC_clustering.dat.fits`: 83,298,240 bytes, sha256 9d01efdc6dc3c2a403369e5a8e0f7129a8ff08b5e503d9b0c6b91b7bc589f784
  - `QSO_SGC_clustering.dat.fits`: 45,178,560 bytes, sha256 875c67fe9ef5c03c1daf9fe5606f254b3ab6e91c4fb01ef304f6fa9a7a2c1bc4
  - `QSO_NGC_0_clustering.ran.fits`: 1,312,021,440 bytes, sha256 2e14a4d112deada4f41f2c1768048184d5c2b97d2874844e2cc12adbab8964ce
  - `QSO_SGC_0_clustering.ran.fits`: 735,863,040 bytes, sha256 2965a952b3a59902f0de84f91e95f4106c3f63a2b32e9f539450b3ed73d9d9c9

## Run (from the repository root)

    .venv/bin/python -I entries/240-quasar-groups/chm.py all            # groups_all.json (positions only)
    .venv/bin/python -I entries/240-quasar-groups/lqg_desi.py footprint  # footprint.json (randoms and totals only)
    .venv/bin/python -I entries/240-quasar-groups/lcdm_expect.py         # lcdm_expect.json (the standard model's expectation)
    .venv/bin/python -I entries/240-quasar-groups/lqg_desi.py synthetic  # synthetic.json (mock skies drawn from the randoms)
    .venv/bin/python -I entries/240-quasar-groups/lqg_desi.py run        # results.json (the frozen test)
    .venv/bin/python -I entries/240-quasar-groups/posthoc.py            # posthoc.json (bare hull, double padding; after the result)
    python3 entries/240-quasar-groups/figure.py                         # figure.svg (Fig. 267)

## Result (8 December 2026; rule frozen at commit 8921c37, Workbench v333)

By the frozen rule: as the standard model expects, the SDSS contrast is mostly sampling noise. 57 groups hold 9,775 independent
DESI quasars against 9,444 expected (Delta +3.5% against a null of −0.7 ± 1.4%, t = 3.03); against the SDSS contrast +1.80,
rho = 0.023 (95% 0.011–0.036), where the standard model expects 0.027 and a real structure about 1. The Huge-LQG (57% covered):
−3.2% against a null of −1.3 ± 6.0%, its SDSS contrast +1.09 excluded at about 18σ. CCLQG −3.5 ± 9.7%; U1.11 +10.8 ± 9.3%.
Post hoc: the bare hull gives rho 0.012, twice the padding 0.016.

After the run, `lqg_desi.py` was changed only to write each group's placement mean and spread into `results.json` (for the
figure); the rerun reproduced every frozen number exactly.
