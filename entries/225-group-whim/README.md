# Entry 225: magnetized gas around nearby galaxy groups, out to seven splashback radii?

**Result:**
- **Within 2 splashback radii:** not seen at the claimed size, narrowly.
- **At 2–7 radii:** unresolved.

The rule is in Workbench section 225 (`groupwhim`). It was committed as `ad12494` and published as Workbench v292 before any rotation measure was set beside a group.

**The claim.** Anderson et al. (2024) used the POSSUM pilot around 55 nearby groups. They report the rotation-measure scatter raised by 6.9 ± 1.8 rad/m² in quadrature within 2 splashback radii, and by 4.2 ± 1.2 rad/m² at 2–7 radii (warm-hot gas on Mpc scales). Both are measured against sources beyond 7 radii.

**The test.** SPICE-RACS DR2, with Entry 176's sample and 3° foreground, around 1,046 Tully (2015) groups:
- **Group cuts:** at least 3 members, 10^12.5–10^14 M☉, V_CMB ≤ 7,500 km/s. The radius is θ_2t = R_2t/D.
- **Masks:** sight lines within 2 θ500 of Entry 180's clusters, and within 2 θ_2t of nests above 10^14 M☉.
- **Statistic:** D = V(class) − V(beyond 7), Entry 176's V.
- **Null:** 500 turns of the group list in Galactic longitude, recomputed on the fixed sky.

| | excess (rad²/m⁴) | t | 95% upper | claim | decision |
|---|---|---|---|---|---|
| A: x < 2 | +8.4 ± 10.6 | +0.80 | 25.8 | 47.6 (26–76) | not seen (below 26.0) |
| B: 2–7 | +11.2 ± 8.2 | +1.36 | 24.6 | 17.6 (9–29) | unresolved |

**Reported variants:**
- **Paper's foreground:** A +3.0 ± 8.4, B +4.1 ± 6.4.
- **M ≥ 10^13 groups:** A +8.1, B +8.5.
- **North:** +18, +18. **South:** −7, +2.

The plain contrast is negative (D_B = −9.5) because far sight lines lie at lower latitude. Turned groups give −20.7.

**Post hoc (`posthoc.py`):**
- **Latitude.** Median |b| is 48°, 44° and 37° for classes A, B and F. Within latitude bands no band shows an excess.
- **The paper's own data.** The POSSUM pilot with the paper's own 55 groups (rebuilt from the catalogue's nearest-group columns) and its foreground reproduces the published contrast: D_A = +41.7 and D_B = +20.4.
- **Field-to-field variation.** The far class sits in a few fields, and the fields' V ranges from 22 to 408. Resampling whole fields gives D_A = 40 ± 13 (3.1σ) and D_B = 19 ± 10 (1.9σ).
- **Another group list.** Tully's 1,046 groups on the same data give D_A = +19.3 and D_B = −11.0.

**Reading:**
- The Mpc-scale magnetized gas around groups is not established.
- The intragroup excess is about 3σ in the pilot when fields are resampled; at its claimed size it is excluded, narrowly, on SPICE-RACS.
- RM-grid near-versus-far contrasts need a null that moves the groups across the same sky.

## Files

- `group_whim.py`: modes `sample` (positions only), `synthetic` and `run`.
- `posthoc.py`: no argument; then `theirs`; then `fields`.
- `figure.py`: writes Workbench Fig. 257.
- `sample.json`, `synthetic.json`, `results.json`, `posthoc.json`.

## Data

- `data/tully2015-groups/table3.tsv`: Tully (2015), AJ 149, 171; VizieR J/AJ/149/171/table3 through the CfA mirror, fetched 7 December 2026. 3,213,599 bytes, sha256 `a23134de1e71396b0f1ba9186023c7f2f18aa65e65a7a85a526cbb0653186e0c`.
- SPICE-RACS DR2 (Entry 176's cache), the clusters of Entries 176 and 179, and the POSSUM pilot (Entry 224), as cited there.
