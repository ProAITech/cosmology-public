# Entry 243: the Milky Way Cepheid anchor of the Hubble constant on Gaia DR4

Rule frozen in Workbench section 243 (id `cepheiddr4`) before any DR4 value of these Cepheids was read.

Riess et al. 2021 (ApJL 908, L6; arXiv:2012.08534) calibrated the Cepheid period-luminosity zero point with HST photometry of
75 Milky Way Cepheids and Gaia EDR3 parallaxes: M = -5.915 +- 0.022 mag, residual offset -14 +- 6 uas, H0 = 73.0 +- 1.4 km/s/Mpc
from this anchor alone. This entry reruns their two-parameter fit with Gaia DR4 parallaxes (DPAC's tentative bias subtracted).

## Data (git-ignored)

| path | source | bytes | sha256 |
|---|---|---|---|
| `data/riess2021/arxiv_2012.08534_src.tgz` | https://arxiv.org/e-print/2012.08534 (v2 source; Table 1 is `bigtable_redux3.tex`) | 320,718 | bc86e4e424dbda6c3fb17a0f5141090c9ed59be2ad0665fddddce07d9a2085e7 |
| `data/riess2021/groenewegen2018_table1_names.tsv` | VizieR J/A+A/619/A8/table1 (CfA mirror), columns Name, Period, _RA, _DE | 21,565 | c42edeb95cfe2af5d0066b3bb53dc0fcf9705c154603d0486defcca8bd0241ca |

CR Car, the one star not in Groenewegen's table, takes its position from VSX (VizieR B/vsx/vsx): 158.22530, -58.52103.
Gaia DR3 and DR4 values come from the ESA Gaia TAP service (https://gea.esac.esa.int/tap-server/tap/sync) by plain HTTP POST.

## Files

- `cepheid_dr4.py`: modes `sample` (positions -> DR3 source_id; `sample.json`), `rehearse` (the published fit from the paper's
  table; `rehearsal.json`), `synthetic` (the rule on mock DR4 parallaxes; `synthetic.json`, `synthetic.log`), `run` (the frozen
  test; `results.json`, `dr4_rows.json`).

Run from the repository root, for example `.venv/bin/python entries/243-cepheid-dr4/cepheid_dr4.py run`.

## Notes

- The paper's arXiv source table has 74 rows (the paper says 75); 65 of the published 66 best-fit Cepheids remain.
- The paper's "a priori uncertainty of 10 uas" for the recipe's offset enters as a Gaussian prior on zp; with it the fit
  reproduces the published zero point to 0.001 mag.
- `posthoc.py` (after the result): the dropped stars, DR3 on the same 61 stars, DR4 - EDR3 differences, the chi^2 excess
  (strip width against DR4 error inflation), variants; writes `posthoc.json`. `figure.py` writes `figure.svg` (Fig. 270).

## Result (8 December 2026; rule frozen at commit 14a7e56, Workbench v341)

By the frozen rule the DR4 anchor keeps the tension. DR4 gives no parallax for the four brightest stars (AP Pup, AP Sgr, R Mus,
RV Sco), so 61 of 65 remain: M = -5.9415 +- 0.0195, zp = -8.5 +- 3.8 uas (chi^2 93.4 for 61), H0 = 72.08 +- 0.65 (anchor)
+- 1.19 (rest), n = 3.24 from Planck. The same code on the same 61 stars with EDR3 gives M = -5.9115: DR4 is 0.030 mag brighter,
H0 1.4% lower. Variants with the offset fitted: 71.65-72.33; the offset fixed at zero: 73.3.
Post hoc: DPAC's bias here is -46 to -65 uas; DR4 and EDR3 differ by 31 uas rms per star (about 17 expected); a likelihood puts
the chi^2 excess on DR4's parallax errors (1.75-2.15 times formal), not on the strip; with errors x 1.95, H0 72.20, n 3.21.
