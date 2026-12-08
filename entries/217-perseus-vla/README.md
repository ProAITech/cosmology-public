# Entry 217: the field reversal across Perseus on a dense VLA grid

Is the Faraday-rotation reversal across the Perseus molecular cloud (Entries 161, 162, 166) a sharp step on the cloud's spine, and
is it confined to the cloud's dust column? VLA L-band rotation measures behind western Perseus (Hajizadeh et al. 2026, ApJS 283,
54), about 14 per square degree. Rule frozen in Workbench section 217 (id `perseusvla`) before any rotation measure of the
catalogue was read; only positions and the SFD dust map were read before.

Data
- `data/perseus-vla/table2.tsv`: VizieR J/ApJS/283/54/table2 (all columns), fetched by `perseus_vla.py run`; size and sha256 are
  written to `results.json` (`data`).
- `data/sfd-ebv/lambda_sfd_ebv.fits`: Schlegel, Finkbeiner & Davis (1998) E(B-V) on HEALPix Nside 512 (Galactic), NASA LAMBDA,
  https://lambda.gsfc.nasa.gov/data/foregrounds/SFD/lambda_sfd_ebv.fits, 25,174,080 bytes, sha256
  a4a8b81dbc6da0c8a6e3562f04e07cf358cdae1862d2c68ae6eb44aa6bd71076 (downloaded 7 December 2026).
- SPICE-RACS DR2 (reported comparison only): Entry 171's cache, merged per source as in Entry 176.

Scripts (from the repository root, `.venv/bin/python -I`)
- `positions.py`: the SFD ridge along the L1448-IC 348 chord and the VLA sight lines' places (positions only; `positions.json`).
- `perseus_vla.py synthetic`: synthetic skies at the real positions (`synthetic.json`).
- `perseus_vla.py run`: the frozen test (`results.json`).
- `posthoc.py`: after the result (`posthoc.json`): symmetric on-cloud terms, the gradient, the current bound.
- `figure.py`: Fig. 249 (`figure.svg`).

Result (7 December 2026): no sharp step on the spine (not seen). a1 = -4.9 +- 5.9 rad/m^2 (inflation 1.86, t = -0.84), below 4.7 at
95%. Post hoc: the across-cloud pattern is the Galaxy's latitude gradient (+4.9 +- 1.2 per degree; cosec law +5.3); a current
concentrated along the spine is under 9.5e14 A at 0.03 cm^-3.

Table fetched at run: data/perseus-vla/table2.tsv, 20,992 bytes, sha256 440a02f0fb5275b49cd0458079713b708f4d2036f1b266b0e856074c30d9da5f.
