# Entry 198: do disturbed galaxy clusters hold more Faraday rotation?

Splits Entry 176's eRASS1 clusters into disturbed and relaxed halves by the X-ray-to-brightest-galaxy offset (in theta500),
within cells of mass and redshift, and compares the SPICE-RACS rotation-measure variance within R500 of each half against
1,000 random splits. Rule frozen in Workbench section 198 before any rotation measure was set beside a cluster's offset.

Data
- `data/erass1-clusters/erass1cl_primary_v3.2.fits` and `data/spice-racs-dr2/spice-racs.dr2.fits.gz`, as Entry 176.
- `data/erass1-optical/eRASS1_clusters_optical.fits`: eRASS1 optical cluster properties (Kluge et al. 2024, A&A 688, A210),
  https://erosita.mpe.mpg.de/dr1/AllSkySurveyData_dr1/Catalogues_dr1/KlugeM_DR1/eRASS1_clusters_optical.fits.tgz ,
  fetched 7 December 2026: tgz 1,633,062 bytes, sha256 b09a94314a56ad4906970a1e3c5234c329df8a975cc04add58925c60c8962c18;
  FITS 5,178,240 bytes, sha256 a7cfa311d2b0283317e5aac152ca9b974e673af99364c6542ec77098f1aab4c5.

Scripts (from the repository root, `.venv/bin/python -I`)
- `cluster_state.py synthetic`: power on synthetic rotation at the real positions (`synthetic.json`).
- `cluster_state.py run`: the frozen test (`results.json`).
- `figure.py`: Fig. 234 (`figure.svg`).

Result (7 December 2026): no difference detected, but a 3:1 split is not excluded. Within R500, Delta = +29.4 rad^2/m^4 against
random splits at -1.1 +- 39.4 (t = +0.77). Each half carries the field on its own: disturbed 120 +- 16 (t = +7.5), relaxed
89 +- 15 (t = +5.8) over rotated clusters. Every reported variant leans to disturbed clusters; none reaches 2 sigma.
