# Entry 232: the Magellanic Bridge clump by clump on POSSUM's grid

Workbench section 232 (id `bridgepossum`). The rule was frozen on 8 December 2026 (commit b513253, Workbench v311), before any POSSUM rotation measure in or near the Bridge was set beside the gas column.

**Question.** Kaczmarek et al. (2017) reported a coherent field along the Magellanic Bridge, about −7 rad/m² pointing away. Two earlier tests on SPICE-RACS leaned toward it without deciding:
- Entry 192 (a strip): t = −1.21.
- Entry 208 (rotation against the H I column): t = −1.91.

Both were limited by the Galaxy's degree-scale rotation structure. POSSUM's pilot has 25 sources per square degree over the Bridge, enough to remove everything above 1° from both the rotation measures and the column. Does the rotation then still follow the Bridge's gas clump by clump?

**Test.**
- Both quantities are high-passed: each value minus the median of its POSSUM neighbours within 1°.
- The statistic is the Huber slope over Entry 192's box (870 sources).
- The null is the Bridge's own H I pattern misaligned with the sources: 500 shifts along the Bridge and flips across it.
- On 30 synthetic skies the null was calibrated (t spread 0.93).

**Result.** By the rule, it does not follow the Bridge's gas on sub-degree scales:
- **The statistic:** k = −6.6 against −4.9 ± 7.8, so t = −0.22.
- **The claim:** −25.4 rad/m² per 10²¹ cm⁻², excluded at 3.04 sd.
- **95% bound:** at most 57% of the claim, so B∥ < 0.18 µG at an ionized fraction of 0.3.
- **Control,** away from the Bridge and the Clouds: −3.9 ± 2.6.

After the result:
- **Other scales:** high-pass radii 0.5–3° and the unfiltered fit give no coupling either (t between −1.03 and −0.16), so Entry 208's lean does not recur on POSSUM.
- **Extra scatter:** the box shows extra small-scale rotation, strongest within 5° of the SMC (MAD 14.9 rad/m² against 6.9 in the control). That is why the real null is twice the synthetic one.

## Files

| file | what |
|---|---|
| `bridge_possum.py` | the frozen code: `sample` (positions and column only), `synthetic`, `calibrate`, `run` |
| `sample.json`, `synthetic.json`, `calibration.json` | before the run |
| `results.json` | the frozen run |
| `posthoc.py`, `posthoc.json` | after the result: other high-pass radii, unfiltered, halves, scatter, bound |
| `posthoc_scatter.py`, `posthoc_scatter.json` | after the result: the box's extra rotation scatter by column and by distance from the SMC |
| `figure.py`, `figure.svg` | Workbench Fig. 262 |

Run from the repository root with `.venv/bin/python -I`, in this order:
1. `bridge_possum.py sample`
2. `bridge_possum.py synthetic`
3. `bridge_possum.py calibrate`
4. `bridge_possum.py run`
5. `posthoc.py`
6. `posthoc_scatter.py`
7. `figure.py`

It imports Entry 208's `bridge_hi.py`, Entry 224's `possum_clusters.py` and Entry 176's `cluster_rm.py`.

## Data (git-ignored)

- `data/possum-anderson2024/table.tsv`: POSSUM pilot rotation measures (Anderson et al. 2024, MNRAS 533, 4068), VizieR J/MNRAS/533/4068/table. 8,971,923 bytes, sha256 a96342767235a59a7966ecdc71fade54b2884c50514cea457fa6f0f07edb679b. Fetched 7 December 2026.
- `data/hi4pi/NHI_HPX.fits`: HI4PI column density (HI4PI Collaboration 2016, A&A 594, A116), from https://lambda.gsfc.nasa.gov/data/foregrounds/HI4PI/NHI_HPX.fits. 603,993,600 bytes. Size and sha256 are in `entries/208-bridge-hi/README.md`.
