# Entry 223: the Faraday growth in MIGHTEE-POL's faint sources

**Result: unresolved by the frozen rule, narrowly; no growth seen.** Workbench section 223 (`mighteegrowth`). The rule commit was `57d4639`, published as Workbench v288 before any Faraday depth was read.

**The question.** Across the 10,449 SPICE-RACS sight lines, RM scatter grows with redshift (Entries 171–174). Entry 188's variance slope for that growth is G = 62.8 ± 20.6 rad²/m⁴ per unit log₁₀(1+z). Does the growth appear in MIGHTEE-POL (Taylor et al. 2024)? That survey covers 324 polarized MeerKAT sources at 886–1380 MHz in COSMOS and XMM-LSS, down to about 20 µJy/beam. 255 of them carry redshifts.

**Method.**
- **Foreground:** the median Faraday depth of the other polarized sources within 15′ (at least 5).
- **Statistic:** Entry 188's variance slope over 4 equal-count redshift bins.
- **Null:** 1,000 shuffles of redshift within field × error-tercile cells.

**Frozen test.** s_V = 14.0 against a null of 7.6 ± 30.9, so Δ = +6.4 ± 30.9 (t = +0.21). That is a share of 0.10 of the union's slope, with a 95% upper bound of 57.
- Replicated? No: t < 2.
- Excluded? Narrowly no: (G − Δ)/√(sd² + 20.6²) = 1.52, against the 1.645 needed.

**Reported variants.**

| variant | n | Δ ± sd | t | exclusion |
|---|---|---|---|---|
| spectroscopic z only | 161 | −12.5 ± 62.4 | −0.20 | 1.15 |
| COSMOS | 90 | −47.5 ± 59.6 | −0.80 | 1.75 |
| XMM-LSS | 165 | +22.4 ± 39.5 | +0.57 | 0.91 |
| 25′ foreground | 255 | −15.0 ± 28.5 | −0.53 | 2.21 |
| RM_QU | 255 | −4.0 ± 30.9 | −0.13 | 1.80 |
| 8 bins | 255 | +20.1 ± 31.6 | +0.64 | 1.13 |
| fainter half | 127 | −55.2 ± 28.5 | −1.93 | 3.35 |
| brighter half | 128 | +24.6 ± 70.7 | +0.35 | 0.52 |

Four of the eight variants exclude a growth of the union's size; none replicates it.

**Post hoc checks (`posthoc.py`).**
- Excess variance per bin: 12.1, 19.7, 4.5 and 20.4 rad²/m⁴, each ± 6–12.
- Top bin minus bottom: 8.3 ± 15.5, where the union's growth predicts 23.5 ± 7.7.
- An intervening screen sets a floor on the top bin of 31 ± 10; the bin holds 20 ± 12.
- Neither decides.

**Synthetic power (`synthetic.json`).**
- With no growth, the rule excludes the union's slope in 46–81% of skies.
- With the growth, it replicates in 17–31%.

**Reading.** On a second telescope, with sources a hundred times fainter, the growth does not appear. Either it is smaller than the union says, or it belongs to SPICE-RACS's mJy sources and their surroundings rather than to every sight line, as an intervening plasma would.

## Files

- `mightee_growth.py`: modes `sample` (no Faraday depth read), `synthetic` and `run`.
- `posthoc.py`, `figure.py` (Workbench Fig. 255).
- Results: `sample.json`, `synthetic.json`, `results.json`, `posthoc.json`.

## Data

All files come from https://gateway.idia.ac.za/data/2023/mightee-pol/MIGHTEEPOL_DRESci/publication_data/ (MIGHTEE-POL early science release, DOI 10.48479/tedr-jf87; Taylor et al. 2024, MNRAS 528, 2511). They were downloaded on 7 December 2026 to `data/mightee-pol/` (git-ignored).

| file | bytes | sha256 |
|---|---|---|
| `COSMOS_poldetections.fits` | 37,440 | `763cebec74533ad5ed25f6a552084869c25299dfa3a1f3d553926cdeae84339f` |
| `XMMLSS_poldetections.fits` | 63,360 | `8f2d8c4c91fc91f682f6a00db7f0e64bd6f98893671ebfc4cb1733494d50dcea` |
| `COSMOS_allsources.fits` | 705,600 | `e741670c6319ae33c91483260b54480941c58c93c7d365efe44e5f38c56a0c0a` (not used) |
| `XMMLSS_allsources.fits` | 1,716,480 | `43ce5d141d7110389f943abd2c6c31cc5d78c01aa88e11f84c6758628c9bc7ce` (not used) |
