# Entry 224: cluster fields on POSSUM pilot sight lines SPICE-RACS never measured

**Result: replicated by the frozen rule** (Workbench section 224, `possumclusters`). The rule commit was `2bb1f81`, published as Workbench v290 before any POSSUM rotation measure was read.

**The test.** Entry 176's statistic is applied to the POSSUM pilot rotation measures (Anderson et al. 2024) around Entry 180's 10,151 clusters (eRASS1, MCXC, PSZ2):
- Sight lines: 16,673 POSSUM sources with no SPICE-RACS DR2 row within 10″.
- Foreground: the median of POSSUM neighbours within 1°.
- Null: shuffles within |b| band × error tercile. Entry 176's rotation null is reported only, because it widens on the patchy pilot footprint (`synthetic.json`).

| range | sight lines | V | shuffle null | t | rotation t |
|---|---|---|---|---|---|
| A: x < 1 | 329 (175 clusters) | 220.7 | 48.8 ± 7.7 | **+22.3** | +7.2 |
| B: 1–2 | 640 | 54.3 | 49.8 ± 5.6 | +0.80 | +0.29 |
| C: 2–4 | 2,215 | 41.6 | 49.4 ± 2.9 | −2.72 | −1.02 |

Decision:
- **A:** replicated.
- **B:** no excess.
- **C:** unresolved. After the result, the reading low is traced to the sky's layout, not the clusters (rotation null −1.0).

**Reported:**
- **0–0.5 R500:** t = +46.9.
- **0.5–1 R500:** t = +4.6.
- **0.5° foreground:** t = +24.2.
- **peakRMc:** t = +14.7.
- **All POSSUM sources:** t = +21.1.
- **Amplitude inside R500:** 2.5 times Entry 176's mass relation at these clusters' median M500 of 1.5 × 10¹⁴. The inner half carries the difference.

**Post hoc checks (`posthoc.py`):**
- **0.5–1 R500 against Entry 176.** With the shuffle pool limited to x ≥ 1, the excess at 0.5–1 R500 is 56 ± 11 rad²/m⁴. Entry 176's profile there, scaled to the same mass, is 51 ± 8 (ratio 1.11). So the ~2 µG field at 0.75 R500 is seen on independent sight lines.
- **Inside 0.5 R500.** V is 603 rad²/m⁴ on 166 sight lines through 97 clusters, with at most 5 per cluster. Leaving out one cluster gives 530–653. That is about five times Entry 176's lower bound there.

## Files

- `possum_clusters.py`: modes `sample` (positions and errors only), `synthetic`, `run`.
- `posthoc.py`, `figure.py` (Workbench Fig. 256).
- `sample.json`, `synthetic.json`, `results.json`, `posthoc.json`.

## Data

- `data/possum-anderson2024/table.tsv`: Anderson et al. 2024 (MNRAS 533, 4068), VizieR J/MNRAS/533/4068/table, fetched 7 December 2026. 8,971,923 bytes, sha256 `a96342767235a59a7966ecdc71fade54b2884c50514cea457fa6f0f07edb679b`.
- SPICE-RACS DR2 positions (Entry 176's cache) and the clusters of Entries 176 and 179, as cited there.
