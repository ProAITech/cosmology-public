# Entry 207: can DESI DR1 weigh cluster wells by gravitational redshift? (power study)

Entry 153's even-wing gravitational-redshift stack ported to DESI DR1 bright galaxies around Wen & Han (2024) clusters above
1e14 Msun. Not run on the data: the `run` mode has not been executed. Synthetic skies show that DR1 cannot separate a
dark-matter well (depth factor 1) from plasma and stars alone (0.157).

Data
- `data/desi-dr1-bgs/BGS_BRIGHT_NGC_clustering.dat.fits` (DESI DR1, Iron, LSS v1.5,
  https://data.desi.lbl.gov/public/dr1/survey/catalogs/dr1/LSS/iron/LSScats/v1.5/BGS_BRIGHT_NGC_clustering.dat.fits;
  340,464,960 bytes, sha256 04b86400761459a30592d52e86cb56cdd9457c1a6a3b8a310e31f517e9dfc5b1; fetched 7 December 2026).
- `data/desi-dr1-bgs/BGS_BRIGHT_SGC_clustering.dat.fits` (same directory; 122,624,640 bytes,
  sha256 1a411153ebb6f492f45d55ac7347fc702665994c8fd94ffe71f29a160c3fe053).
- `data/wen-han-2024/table2_dec_lt50.tsv` (see entries/204-cluster-field-evolution/README.md) and
  `data/wen-han-2024/table2_dec_ge50.tsv` (VizieR J/ApJS/272/39/table2, same columns, DEJ2000 >= 50; 5,991,532 bytes,
  sha256 1cfebbd1b0ea1f2424756a2fd7a9c3a064c4f6c0926d7723ef883410335a5d7f; 117,211 clusters).

Scripts (from the repository root, `.venv/bin/python -I`)
- `grz_desi.py count`: clusters, centrals and pair counts (`count.json`).
- `grz_desi.py synthetic`: mock velocities at the real pairs (`synthetic.json`).
- `grz_desi.py run`: not executed.

Result (7 December 2026): 5,824 clusters (median M500 1.3e14, z 0.24) with DESI centrals; 252,852 pairs within 4.5 Mpc and
4,000 km/s, about as many as Entry 150's SDSS stack. Dark matter predicts -10.0 km/s for these pairs (kinematic terms +3.7).
The even-wing depth factor has an error of 0.7-0.9 on synthetic skies, so f = 1 and 0.157 sit about 1 sigma apart. The mock's
neighbours carry no gravitational shift, which dilutes the recovered f; real infalling galaxies do feel the well, so the mock
is cruder than the sky, but the error alone rules DR1 out.
