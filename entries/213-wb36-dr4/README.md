# Entry 213: do the 36 wide binaries hide companions? Gaia DR4 on the sample that reads gamma = 1.6

Chae et al. (2026, arXiv:2601.21728) find gravity 1.60 times Newton's from 36 wide binaries with 3D velocities; Saad & Ting
find Newton on the same pairs. Entry 114 showed hidden companions in a third of the pairs would make the boost. This entry asks
Gaia DR4's non-single-star tables, resolved pairs and RUWE about the 36 (Entry 114's flag, unchanged). Rule frozen in Workbench
section 213 before any DR4 value of these stars was read.

Data (`data/chae2026-wb36/`, fetched 7 December 2026)
- `arxiv_2601.21728v4.html`: the paper's arXiv HTML (Table 2: identifiers and selection merits), 3,113,099 bytes, sha256
  25c29f2b2f8d14643fa815152aae8dff737edec7435f557884aba81510215861.
- From Zenodo doi:10.5281/zenodo.22803893 (https://zenodo.org/api/records/22803893/files/NAME/content), data tables only, no
  code run: `gaia_purewb_3D_valueadded_basic75_corrected.csv` (29,852 bytes, md5 5b133b6e70edade02bf9a1b73f87cdc9, sha256
  605f002a4d576d9856bbca549a09f97b58044919088394a85ff58e60e604299c), `gaia_purewb_3D_valueadded_basic75.csv` (29,853 bytes,
  sha256 f871a3f8e91b6b8d1b759b9e65f1a812586d876185b93883d3bd0eccaed9f477), `gaia_wb_RV_com2026.csv` (24,813 bytes, sha256
  9f939c4169229d342a9fe4a5d05d4e0da44574dc6419bf3ccdb53089d580889d), `..._gridsol_newton.csv` (4,656 bytes, sha256
  0df725774d971c1276962130f7a8f74a6c6961faf6f6e48de2e8cd4b897aee4e).
- Gaia DR3 and DR4 through the ESA archive TAP service (https://gea.esac.esa.int/tap-server/tap/sync); nothing downloaded.

Scripts (from the repository root, `.venv/bin/python -I`)
- `sample.py`: the 75 basic-cut pairs, the 36 clean ones, the two named systems (`wb36_sample.json`).
- `wb36_dr4.py dr3`: rehearsal on DR3's own tables (`rehearsal_dr3.json`).
- `wb36_dr4.py run`: the frozen test on DR4 (`results.json`).
- `figure.py`: Fig. 246 (`figure.svg`).
- `posthoc.py`: after the result: DR4 radial velocities and proper motions for the 36, the size of HD 189760's acceleration
  and the companions it allows (`posthoc.json`).

Result (7 December 2026): some contamination, unresolved for the boost. 8 of the 36 clean pairs flagged (five with DR4 orbit
or acceleration solutions); HD 189760 (in HD 189739's pair, one of the two systems that dominate the anomaly) has a DR4
acceleration solution; TYC 259-236-1/906-1 is not flagged. Rejected pairs: 11 of 39.
Post hoc: DR4 RVs agree with the authors' (median 0.7 sigma); any companion above about 10 Jupiter masses that makes HD 189760's
acceleration moves it more than the 0.13 km/s by which its pair exceeds escape; TYC 259-236-1's excess is 2.1 sigma on measured
velocities and 3.4 sigma after the authors' gravitational-redshift and convective-blueshift correction (+0.27 km/s).
