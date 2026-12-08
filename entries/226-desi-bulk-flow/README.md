# Entry 226: the bulk flow in DESI DR1's peculiar velocities

Workbench section 226 (id `desibulk`). The rule was frozen on 7 December 2026 (commit 7e558a7, Workbench v297) before any log-distance ratio was fitted. Positions, redshifts and errors were read before that. A programming slip printed four galaxies' rows, which the section records.

**Question.** Is the bulk flow of DESI DR1's 80,628 peculiar velocities (Fundamental Plane and Tully–Fisher, 0.01 < z < 0.1) unusual for the standard model (test A)? Is it consistent with Cosmicflows-4's 419 km/s toward (ℓ, b) = (298°, −8°) at 200 Mpc/h (test B)? The primary statistic is u∥, the flow of all galaxies along that direction.

**Result (frozen).** All galaxies give 386 km/s toward (289°, +15°), with u∥ = 350 km/s.
- Test A: z = +2.97 against 400 linear-theory skies. Unresolved, just below the line of 3.
- Test B: z = −0.57. Consistent with Cosmicflows-4.

**After the result.**
- DESI's own selection (Tully–Fisher at z ≤ 0.05 and the 4σ cut; 76,615 galaxies, reproduced exactly) gives 358 km/s, with z = +2.90 along the axis and p = 0.0004 in three components.
- The Fundamental Plane alone gives 354 km/s, p = 0.0003.
- A second set of 400 skies puts the frozen statistic at z = +3.24; all 800 give +3.10.
- The figure data's redshift column is heliocentric, but the log-distance ratios are in the CMB frame, corrected once (from a comparison with SDSS).
- Dust, a northern zero point and redshift shells do not remove the flow.

## Files

| file | what |
|---|---|
| `bulk_flow.py` | the frozen code: `sample`, `sims N [lcdm, cf4]`, `synthetic`, `run` |
| `sample.json`, `synthetic.json` | positions-only summary, and the rule applied to every simulated sky (made before the run) |
| `sims_lcdm.npz`, `sims_cf4.npz` | 400 standard-model and 100 Cosmicflows-4-flow skies (fitted flows only) |
| `results.json` | the frozen run |
| `posthoc.py`, `posthoc.json`, `sims_posthoc.npz` | after the result: subsamples, zero points, shells, DESI's selection with 400 new skies, extinction, κ from CMB-frame redshifts, the pooled null |
| `frame_check.py`, `frame_check.json` | after the result: the redshift frame, against DESI's heliocentric redshifts and SDSS's log-distance ratios |
| `figure.py`, `figure.svg` | Workbench Fig. 258 |
| `sims_check.npz` | 30 early check skies from the single-box field (superseded before the rule; kept for the record) |

Run from the repository root with `.venv/bin/python -I`, in this order:
1. `bulk_flow.py sample`
2. `bulk_flow.py sims 400 lcdm`
3. `bulk_flow.py sims 100 cf4`
4. `bulk_flow.py synthetic`
5. `bulk_flow.py run`
6. `posthoc.py`
7. `posthoc.py sims 400`
8. `posthoc.py selection`
9. `posthoc.py extinction`
10. `posthoc.py kappa`
11. `posthoc.py pool`
12. `frame_check.py`
13. `frame_check.py sdss`
14. `figure.py`

Each step of 400 skies takes about 30 minutes.

## Data (git-ignored, under `data/`)

| path | source | size (bytes) | sha256 |
|---|---|---|---|
| `data/desi-dr1-pv/Figure_data_points_and_codes.zip` (members `Figure9/data_all_combined.npy`, `data_all_FP.npy`, `data_all_TF.npy`) | Zenodo [10.5281/zenodo.17602818](https://doi.org/10.5281/zenodo.17602818), the figure data of Lai et al. 2025, *The DESI DR1 Peculiar Velocity Survey: growth rate measurements from the maximum likelihood fields method* (arXiv:2512.03229), CC BY 4.0 | 227,906,536 | 3fc1d85360f57745ccff184160f05eb9275158f1b7d8892ca490e54278674774 (md5 7c144462c9a6ea3dc9d04829d0536396) |
| `data/desi-dr1-zcat/zpix-sv3-bright.fits` | DESI DR1, https://data.desi.lbl.gov/public/dr1/spectro/redux/iron/zcatalog/v1/zpix-sv3-bright.fits | 737,565,120 | 85e292b857d6c307af3da3d2b36e70821f8bab515e8cc94f041914b1c3194ced |
| `data/sdss-pv-howlett2022/SDSS_PV_public.dat` | Zenodo [6824749](https://zenodo.org/records/6824749), Howlett et al. 2022, *The Sloan Digital Sky Survey peculiar velocity catalogue* | 20,231,640 | a48cfd9a9a3c27ff908f98972b2e26536e514b6635f9ed14c656dff3e5075485 |
| `data/sfd-ebv/lambda_sfd_ebv.fits` | NASA LAMBDA, SFD E(B−V) (Entry 217's file) | 25,174,080 | a4a8b81dbc6da0c8a6e3562f04e07cf358cdae1862d2c68ae6eb44aa6bd71076 |

The `.npy` arrays are 5 columns: the log-distance ratio η, RA (rad), Dec (rad), the heliocentric redshift (found after the result; the rule assumed CMB frame), and the error of η. They are stored transposed relative to the authors' plot script. In the combined file, the FP rows equal the FP file shifted by −0.00416 dex, DESI's match of the FP and TF zero points.

The DESI DR1 Fundamental Plane catalogue itself is not yet public (Zenodo 17784593 holds only a README).
