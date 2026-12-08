# Entry 228: the bulk flow of DESI DR1 and 6dFGSv together

Workbench section 228 (id `jointbulk`). The rule was frozen on 8 December 2026 (commit d57c1af, Workbench v301), before any 6dF log-distance ratio was read. DESI's values were already known from Entry 226.

**Question.** Does the flow DESI found in Entry 226 hold when DESI's selection (76,615 galaxies) is fitted together with 6dFGSv's southern sky? The zero points are tied on the 536 galaxies both surveys measured, and the tie's bootstrap error is carried into the null.

**Result.** By the frozen rule: 723 km/s toward (296°, −8°), with z = +6.9 along the Cosmicflows-4 direction, "a flow beyond the standard model". The outcome is **withdrawn after the result**:
- **The tie steps with declination.** DESI − 6dF for the same galaxies is +0.026 dex at Dec −9° to 0° (445 galaxies) and −0.002 below (91).
- **The step is in 6dF.** DESI is smooth across Dec −9.5° (offset +0.002 ± 0.003).
- **The parts disagree once tied:** joint minus DESI-alone is 403 km/s, 3.2σ.
- **Joined consistently,** u∥ is 401 km/s (tie from below the step, z = 1.9) or 292 km/s (separate zero points, z = 2.8, 3-component p = 0.005). That matches DESI alone.

## Files

| file | what |
|---|---|
| `joint_flow.py` | the frozen code (`sample`, `sims N`, `synthetic`, `run`), plus `sims_free N` after the result |
| `sample.json`, `synthetic.json` | positions-only summary and power (made before the run) |
| `sims_joint.npz` | 400 standard-model skies at the joint positions (fitted flows and tie responses) |
| `results.json` | the frozen run |
| `posthoc.py`, `posthoc.json`, `sims_free.npz` | after the result: consistency, DESI by redshift, the tie by region, DESI's own offset across Dec −9.5°, the tie variants, and separate zero points against 400 skies |
| `figure.py`, `figure.svg` | Workbench Fig. 259 |

Run from the repository root with `.venv/bin/python -I`, in this order:
1. `joint_flow.py sample`
2. `joint_flow.py sims 400`
3. `joint_flow.py synthetic`
4. `joint_flow.py run`
5. `joint_flow.py sims_free 400`
6. `posthoc.py`
7. `figure.py`

## Data (git-ignored)

- `data/6dfgsv-springob2014/table1.tsv`: VizieR J/MNRAS/445/2677/table1 through the CfA mirror (https://vizier.cfa.harvard.edu/viz-bin/asu-tsv?-source=J/MNRAS/445/2677/table1&-out.all&-out.max=unlimited). 998,082 bytes, sha256 98e9ff07d2e4b6d1f3bc6c3dd50e0f19eed91e1bf0e7a0fbc584ce1b8b09082e, fetched 8 December 2026. Springob et al. 2014, MNRAS 445, 2677.
- DESI: as Entry 226 (`data/desi-dr1-pv/`; see `entries/226-desi-bulk-flow/README.md`).
- SFD E(B−V): as Entry 217 (`data/sfd-ebv/lambda_sfd_ebv.fits`).
