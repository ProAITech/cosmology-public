# Entry 227: the Faraday growth and the foreground cosmic web (a power note)

No rule frozen, no Workbench section, no rotation measure read. Log note under the Faraday-growth item (Workbench section 227, the log).

**Question.** Suppose the growth of RM scatter with quasar redshift (Entries 171–174; Entry 188's slope G = 62.8 ± 20.6 rad²/m⁴ per unit log₁₀(1+z)) is made in intergalactic gas. Then sight lines through more foreground structure should scatter more. Can DESI's photometric LRGs (Zhou et al. 2023; z = 0.4–1.0 in four tomographic bins, with systematics-weighted overdensity maps) tell?

**Answer.** Not with the sight lines we have.
- **Coverage:** the LRG footprint holds 7,384 of the union's 10,449 sight lines, 5,301 of them behind the slab (z > 1). Only 142 lie in front (z < 0.35), too few to serve as a control.
- **Expected signal:** if all of the growth were intergalactic, the slab carries G log₁₀(2.0/1.4) = 9.7 rad²/m⁴ of the variance of sources behind it. Split at the median LRG overdensity in 5–20′ apertures, the denser half would scatter more by 1.1–2.5 rad²/m⁴ for a linear response, or 3.2–7.6 if the variance rose as the cube of the density.
- **Noise and power:** the error of that difference is about 4.7 rad²/m⁴, so t ≈ 0.2–1.6. Real nulls in this inquiry have run 1.5–7 times wider than such estimates.
- **What it would take:** about ten times the sight lines, from POSSUM's full survey.

This agrees with Amaral et al. (2021), whose cross-correlation of 1,742 RMs with foreground galaxies found no signal (3σ limit about 30 nG on the filaments' mean parallel field).

**Model** (in `power.py`): the slab's share scales as (1 + δ_m)^p along each sight line, with δ_LRG = 2 δ_m. The aperture overdensity is the signal plus Poisson noise. The noise is estimated from each map's empty-pixel fraction.

## Files

| file | what |
|---|---|
| `power.py` | the estimate (reads the union's positions, redshifts and RM errors, and the LRG maps) |
| `power.json` | its numbers, with the size and sha256 of every data file |

Run from the repository root: `.venv/bin/python -I entries/227-growth-cosmic-web/power.py` (about a minute).

## Data (git-ignored)

`data/desi-lrg-xcorr2023/` holds 21 files, 159,582,928 bytes in all; each file's size and sha256 are in `power.json`. Source: https://data.desi.lbl.gov/public/papers/c3/lrg_xcorr_2023/v1/, with `maps/main_lrg/` and `maps/extended_lrg/` (`lrg_s0{1-4}_{del,msk}.hpx2048.fits.gz`), `maps/README.txt` and `redshift_dist/`. Zhou et al. 2023, *DESI luminous red galaxy samples for cross-correlations*. Fetched 8 December 2026; three map files and one table were re-fetched after the server returned gateway-timeout pages.

The union comes from Entry 174 through `entries/196-depolarization-growth/sample.py` (see its header for the files it reads).
