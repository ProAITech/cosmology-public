# Entry 230: currents through galaxy clusters?

Workbench section 230 (id `clustercurrents`). The rule was frozen on 8 December 2026 (commit 66551b9, Workbench v306), before any rotation measure was set beside a pair.

**Question.** Do galaxy clusters carry currents (Peratt's 10¹⁷–10¹⁹ A), or fields ordered across the whole cluster, on top of the tangled field of Entries 176–180 and 224? Each pair is two sight lines inside R500 of the same cluster, at least 2′ apart. The statistic is Z = Σp/√Σp² of winsorised rotation-measure products p:
- for pairs on opposite sides of the centre (Δθ ≥ 120°), Z is negative for a current;
- for all pairs, Z is positive for an ordered field.

The null is 500 rotations of the cluster list in Galactic longitude.

**Result.** No order on cluster scales. The 108,842 sight lines give 215 pairs in 86 clusters, at a median 650 kpc apart:
- opposite pairs: t = +1.65, the wrong sign for a current;
- all pairs: t = +0.52;
- same-side pairs: t = +0.56.

The 95% bounds are a current below 4.6 × 10¹⁷ A through each cluster, and an ordered field below 0.06 μG.

**After the result.** The small positive lean sits in close (2–5′) POSSUM–POSSUM pairs and fades beyond 10′. It does not rest on any one cluster: leaving one out keeps t_opp at 1.24–1.92.

## Files

| file | what |
|---|---|
| `cluster_currents.py` | the frozen code: `sample` (positions only), `synthetic`, `run` |
| `sample.json`, `synthetic.json` | pair counts and templates; power and null coverage on synthetic skies (before the run) |
| `results.json` | the frozen run |
| `posthoc.py`, `posthoc.json` | after the result: by pair type, by separation, leave one cluster out |
| `figure.py`, `figure.svg`, `nulls.json` | Workbench Fig. 260 |

Run from the repository root with `.venv/bin/python -I`, in this order: `cluster_currents.py sample`, `cluster_currents.py synthetic`, `cluster_currents.py run`, `posthoc.py`, `figure.py`. The rotation cache goes in `work/`, which git ignores.

## Data (git-ignored)

The data are as in Entries 176, 179, 180 and 224; sizes and checksums are in their READMEs and code headers:
- `data/spice-racs-dr2/spice-racs.dr2.fits.gz`, read through Entry 171's cache;
- `data/possum-anderson2024/table.tsv`;
- `data/erass1-clusters/erass1cl_primary_v3.2.fits`;
- `data/mcxc/table.tsv`;
- `data/psz2/HFI_PCCS_SZ-union_R2.08.fits.gz`.
