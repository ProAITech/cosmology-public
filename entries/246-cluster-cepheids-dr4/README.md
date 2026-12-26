# Entry 246: the Cepheid anchor from open clusters on Gaia DR4

Does Gaia DR4 move the open-cluster Cepheid anchor of H0 (Riess et al. 2022), and does DPAC's DR4 parallax recipe hold for bright
Cepheids against their own clusters? Rule in Workbench section 246 (id `clusterceph`), frozen before any DR4 value of these stars
was read.

## Data

| path | source | bytes | sha256 |
|---|---|---|---|
| `data/riess2022/arxiv_2208.01045_src.tgz` | https://arxiv.org/e-print/2208.01045 (Riess et al. 2022, ApJ 938, 36) | 734,834 | ac09697afbfbdb8407c25d84881d768de1d14ebfd9c6cbd4af6245e327b4723c |
| `data/riess2022/bigtable_cluster.tex`, `bigtable_cc2.tex` | copied from that tarball (Tables 1 and 2) | 2,402; 3,791 | (in the tarball) |
| `data/lindegren2021/arxiv_2012.01742_src.tgz` | https://arxiv.org/e-print/2012.01742 (Lindegren et al. 2021, A&A 649, A4; Tables 9-10 in `l21.py`) | 8,512,856 | f2bbe23a12b3757acf881e7c8ea03934301c2c01c8817980b22b0640fda0f415 |
| `data/hunt-reffert-2023/clusters.tsv` | VizieR J/A+A/673/A114/clusters, CfA mirror, columns Name, ID, AllNames, Type, N, RA_ICRS, DE_ICRS, r50, rt, Plx, e_Plx, dist50 | 2,719,521 | 796f955d610083fee3be2a3970f78d9b14c4814f774f4280a351ea13a65f5b15 |
| `data/hunt-reffert-2023/members_<cluster>.tsv` | VizieR J/A+A/673/A114/members, CfA mirror, `Name=<cluster>`, 16 host clusters and HSC_1875 (near X Pup) | see `members_sha256.txt` | see `members_sha256.txt` |

Cepheid positions: Groenewegen 2018 (`data/riess2021/groenewegen2018_table1_names.tsv`, Entry 243) and VSX (V340 Nor, V367 Sct).
Gaia: the archive's TAP service (gaiadr3.gaia_source for the Cepheids' DR3 rows; gaiadr4.dr3_neighbourhood and gaiadr4.gaia_source
for DR4).

## Files

- `fit.py`: the paper's eq. 4 and the reproduction from its tables (`rehearse` writes `rehearsal_table.json`).
- `l21.py`: Lindegren et al. 2021's DR3 zero point from the paper's tables (not DPAC's code).
- `clusters.py`: member parallaxes; `rehearse` compares ten choices of members and weights with Riess et al.'s Table 1.
- `cluster_cepheids_dr4.py`: `sample` (DR3 only: members, the Cepheids' DR3 rows, the DR3 fit; writes `sample.json`), `run` (the frozen test).

Run from the repository root with `.venv/bin/python -I`.
- `posthoc.py` (after the result): DR4's and DR3's error scale for the 15 Cepheids against their clusters; writes `posthoc.json`.
- `figure.py` writes `figure.svg` (Fig. 272). `work_dr4_rows.json` holds every DR4 row returned for the members and Cepheids.

## Result (8 December 2026; rule frozen at commit c3859f7, Workbench v350)

Primary: the DR4 cluster anchor keeps the tension. 16 clusters: M = -5.898 +- 0.026, zp = +0.2 +- 4.5 uas (chi2 20.8 for 14),
against -5.885 on DR3 with the same code and members; dM = -0.013, H0 = 72.46 from this anchor (paper's 72.9 scaled), n = 3.63
from Planck. Variants 72.43-72.66. Cluster parallaxes DR4 - DR3: -5.0 uas mean, 10.0 uas spread.
Second decision: DPAC's recipe holds for these bright Cepheids. 15 with a DR4 parallax and bias (X Vul has none); bias -46 to -66
uas; Cepheid - cluster D = -5.4 +- 3.2 uas (chi2 24.3 for 14); with errors x1.95, -4.5 +- 5.1. DR3 with Lindegren's recipe +2.0 +- 5.1.
Post hoc: DR4's errors for these Cepheids need a scale of 1.50 (1.08 without V340 Nor, -55 uas, 3.5 sigma); DR3's 1.79. Entry
243's post hoc reading (DR4 errors 1.75-2.15 times formal) is not seen here (dated note in section 243).
