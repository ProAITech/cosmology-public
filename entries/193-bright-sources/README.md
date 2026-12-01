# Entry 193: do bright radio sources disturb the rotation measures near them?

Entry 190 left an unexplained excess of rotation around bright northern galaxies in SPICE-RACS DR2. It is carried by the less-well-measured sources and is strongest at the declinations that ASKAP observes at its lowest elevation, which suggests an instrumental effect. If a bright source's sidelobes or residual leakage corrupt the rotation measures of faint sources near it, the cluster detection of Entries 176–180 is exposed too. Clusters hold bright radio galaxies, and the doubled scatter at 0.5–1 R500 lies 1.5–3′ from the centre of the median eRASS1 cluster.

This entry measures the scatter of faint sources 1.5–8′ from bright sources (0.3 Jy or more) on the field sky, at least 2 θ500 from every catalogued cluster. It compares that with the bright list turned in Galactic longitude. It then reruns Entry 176's cluster test without the sight lines near bright sources.

The rule was frozen in the Workbench (section 193, "the rule, frozen first") before any rotation measure was set beside a bright source. The code and its synthetic test were committed with it.

## Status

Run on 1 December 2026. **Not seen**, by the frozen rule. Field sight lines 1.5–8′ from a bright source give an excess RM variance of +10.3 ± 6.0 rad²/m⁴ (t = +1.71; 95% upper limit 20.2, the rule needed below 30). At low elevation (Dec ≥ +15°) the excess is +4.3 ± 7.5. Without the sight lines that are bright or lie within 8′ of a bright source, Entry 176's cluster excess is +90.1 ± 10.8 inside R500 (t = +8.33, 85% of it) and +68.8 ± 11.9 at 0.5–1 R500 (t = +5.81). Workbench section 193 has the result and Fig. 227.

## Data

Nothing new is downloaded.

- `data/spice-racs-dr2/spice-racs.dr2.fits.gz`: SPICE-RACS DR2 (Thomson et al. 2026), 4,968,301,262 bytes, sha256 a1a2f3c1d12a8a8b3aa8526d74b8e0115054f610e2e4186108f0f068005d0053. It is read through Entry 171's caches: `entries/171-spice-faraday-redshift/work/spice_rm.npz`, made by `spice_faraday_z.py extract`, and `work/extra.npz`, made by `explore.py extra`, which holds the same rows' `total_I_flux` and `polint`.
- The 10,151 clusters of Entry 180, read through the copied `cluster_rm.py` (Entry 176) and `other_half.py` (Entry 179):
  - eRASS1: `data/erass1-clusters/erass1cl_primary_v3.2.fits`
  - MCXC: `data/mcxc/table.tsv`
  - Planck PSZ2: `data/psz2/HFI_PCCS_SZ-union_R2.08.fits.gz`

## Run

From the repository root:

```
.venv/bin/python -I entries/193-bright-sources/bright.py synthetic   # about 4 minutes; reads no rotation measure
.venv/bin/python -I entries/193-bright-sources/bright.py run         # the test and the cluster consequence; writes results.json
.venv/bin/python -I entries/193-bright-sources/posthoc.py             # post hoc: which sight lines the cut removed; posthoc.json
.venv/bin/python -I entries/193-bright-sources/posthoc_flux.py        # post hoc: the cluster excess without the flux dependence; posthoc_flux.json
.venv/bin/python entries/193-bright-sources/figure.py                  # figure.svg from results.json
```

## Synthetic test (`synthetic.json`)

The synthetic skies use the real SPICE-RACS positions, errors, Stokes I and polarized fluxes. The rotation measures are replaced by a Student t field (4 degrees of freedom) with 1.4826 MAD = 8.2 rad/m², plus Gaussian noise at each source's own error. Each case has three skies and 200 rotations.

| added in 1.5–8′ (rad²/m⁴) | sight lines in P | t | null sd | outcome |
|---|---|---|---|---|
| none | 1,334 | −0.65 to +0.50 | 5.2–5.5 | not seen (95% upper 5–12) |
| 30 | 1,334 | +4.7 to +6.7 | 5.3–5.5 | seen |
| 80 | 1,334 | +16.0 to +16.4 | 5.4–5.6 | seen |

## Result (`results.json`)

- **Counts.** 134,400 merged sources. Entry 176's sample holds 92,169, of which 82,786 are field sight lines (at least 2 θ500 from all 10,151 clusters, fainter than 0.3 Jy). There are 10,884 bright sources, 1,839 of them at 1 Jy or more.
- **Decision.** P, 1.5–8′: 1,334 sight lines, V = 76.2 rad²/m⁴ against 65.9 ± 6.0 rotated, so t = +1.71. The excess is +10.3, with a 95% upper limit of 20.2. The real null (±6.0) is close to the synthetic one.
- **Reported.**
  - Profile: +22.1 ± 11.4 at 1.5–4′, +6.1 ± 6.9 at 4–8′, +5.9 ± 4.1 at 8–15′, +0.1 ± 2.8 at 15–30′.
  - Elevation: Dec ≥ +15°, +4.3 ± 7.5; further south, +17.0 ± 7.8.
  - RM error: above 1.5 rad/m², +17.4 ± 8.2; at or below, +3.1 ± 8.1.
  - Polarized intensity: fainter half +13.8 ± 9.0; brighter half +5.3 ± 7.8.
  - Nearest bright source: 1 Jy or more, +16.4 ± 13.7; 0.3–1 Jy, +8.5 ± 6.6.
- **Cluster consequence.** Entry 176 reproduces exactly (+105.5, t = +9.77 inside R500; +78.7, t = +6.59 at 0.5–1 R500). Without the 8,676 sight lines near bright sources: +90.1 (t = +8.33) and +68.8 (t = +5.81). There is still no excess beyond R500.
- **Post hoc (`posthoc.json`).**
  - Inside R500 the cut removed 78 bright sources and 10 faint neighbours. Inside 0.5 R500 the removed ones sit at a median 0.07 R500 (the central radio galaxies) and scatter 797 rad²/m⁴ above the field.
  - Far from clusters, bright sources themselves scatter above the field: +65 at 0.3–1 Jy, +125 at 1 Jy or more. Faint sources with the same errors scatter 9–12 below the field, so this is not noise.
  - Bright sources are 26% of the union quasars below z = 0.68 and 18–20% above, so this extra rotation works against the Faraday growth, not for it.
  - The cluster excess is not the rise of RM scatter with flux (`posthoc_flux.json`). Field scatter is flat below 0.1 Jy (V ≈ 62) and rises above it, to 195 above 1 Jy. Entry 176 run on sources fainter than 0.1 Jy only gives +70.5 ± 11.1 inside R500 (t = +6.3) and +66.6 ± 12.1 at 0.5–1 R500 (t = +5.5). Stratified in four flux bins it gives +85.2 ± 10.0 (t = +8.5) and +63.1 ± 11.2 (t = +5.6).
