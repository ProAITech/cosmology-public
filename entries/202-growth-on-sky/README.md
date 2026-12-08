# Entry 202: is the Faraday growth on the sky? SPICE-RACS against POSSUM on the same sources

For the 266 union sight lines (Entry 196) that POSSUM's public pilot catalogue also measures, D = RM(SPICE-RACS) - RM(POSSUM)
cancels everything on the sky. If the growth of RM scatter with redshift were a SPICE-RACS catalogue artefact, D's scatter would
grow with z as the union's does (60.6 rad^2/m^4 per unit log10(1+z)); on the sky it stays flat. Rule frozen in Workbench section
202 before any POSSUM rotation measure was set beside a redshift.

Data: `data/possum-anderson2024/table.tsv` (Anderson et al. 2024, VizieR J/MNRAS/533/4068/table, 8,971,923 bytes, sha256
a96342767235a59a7966ecdc71fade54b2884c50514cea457fa6f0f07edb679b, fetched 7 December 2026); the union as Entry 196.

Scripts (from the repository root, `.venv/bin/python -I`)
- `growth_on_sky.py synthetic`: power with SPICE-RACS errors and POSSUM's published error and repeat scatter (`synthetic.json`).
- `growth_on_sky.py run`: the frozen test (`results.json`).
- `figure.py`: Fig. 238 (`figure.svg`).

Result (7 December 2026): the growth is on the sky. D's variance slope is -27.7 rad^2/m^4 per unit log10(1+z) against shuffles at
+4.7 +- 21.4 (t = -1.52); artefact share a = -0.54, one-sided 95% upper bound +0.04. Reported: the catalogues differ by about
3.5 rad/m^2 beyond their errors and by an offset of about +1.5 rad/m^2, both flat with redshift.
