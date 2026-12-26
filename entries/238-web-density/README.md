# Entry 238: can projected galaxy density test Entry 237's void-interior lean? (power note)

No rule frozen and no rotation measure read. Entry 237 reported that SPICE-RACS sight lines through the interiors of DESI voids
scatter less than those around them (−6.3 ± 2.7 rad²/m⁴, t = −2.3). This note asks, from positions only, whether the density of the
nearby cosmic web (DESI DR1 BGS, 0.05 ≤ z < 0.24) could decide it, and how large a deficit a void's emptiness could make at all.

## Result (8 December 2026)

- `power.json`: 18,620 sight lines have 1° apertures at least 80% inside the BGS footprint. In projection over the void catalogue's
  depth, void interiors are only 1.3% less dense than the reference ring (δ = −0.005 against +0.009). If Entry 237's lean were real
  and made by the voids, the densest third would scatter more than the sparsest third by about 2 rad²/m⁴ against a null spread of
  3.2–3.6: expected t ≈ 0.5. Not frozen.
- `budget.py`, `budget.json`: the mean chord through a void interior (26 Mpc/h) is 3.9% of the slab to z = 0.24. Even if the whole
  intergalactic Faraday growth (about 25 rad²/m⁴) sat inside z < 0.24, with variance per length ∝ (1 + δ)² and 1 + δ = 0.2–0.3,
  a void would remove at most 0.9 rad²/m⁴: a seventh of the reported deficit, which then sits 2.0σ beyond what a void can do.
  So the lean is not the voids' emptiness; chance or the Galaxy (Hα accounts for about a third) remain.

## Data

- `data/desi-dr1-bgs/BGS_BRIGHT_NGC_clustering.dat.fits` and `BGS_BRIGHT_SGC_clustering.dat.fits`: see `entries/207-desi-grz/README.md`.
- `data/desi-dr1-bgs/BGS_BRIGHT_NGC_0_clustering.ran.fits` (1,656,118,080 bytes, sha256
  7b2cb1f342f248bb4009faa0b1b411d6eecc1f17d297ce2bf2bee28d7fa5862c) and `BGS_BRIGHT_SGC_0_clustering.ran.fits` (679,127,040 bytes,
  sha256 a37e2e5bb824f006a5d9f5d5771b8318252f429294a2ebe7e1ffcfbfd3e2a277): DESI DR1 LSS v1.5 random catalogues,
  https://data.desi.lbl.gov/public/dr1/survey/catalogs/dr1/LSS/iron/LSScats/v1.5/ (checksums match the release's
  `dr1_survey_catalogs_dr1_LSS_iron_LSScats_v1.5.sha256sum`). Fetched 8 December 2026 by parallel byte ranges.
- Sight lines and voids: Entry 237 (`entries/237-void-walls/README.md`).

## Run (from the repository root)

    .venv/bin/python -I entries/238-web-density/web_density.py maps    # HEALPix maps in work/ (git-ignored), maps.json
    .venv/bin/python -I entries/238-web-density/web_density.py power   # power.json (positions only)
    .venv/bin/python -I entries/238-web-density/budget.py              # budget.json
