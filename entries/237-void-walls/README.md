# Entry 237: Faraday rotation at the walls of cosmic voids

Rule: Workbench section 237 (id `voidwalls`), frozen 8 December 2026 before any rotation measure was set beside a void.

Do the walls of cosmic voids hold magnetized plasma strong enough to be dynamically important, as Alfvén's cellular picture of
space would have it? Sight lines that graze a void's projected edge (the limb) run along its wall; the test compares the noise-removed
rotation-measure variance of SPICE-RACS DR2 sight lines at the limb with that just outside, against the void list turned in
Galactic longitude.

## Data

- `data/desivast/DESIVAST_BGS_VOLLIM_VoidFinder_NGC.fits` (3,864,960 bytes, sha256 c69f2f7b2b1fed4554527475dd96584169b1ead5bbcd0c152164200e6a2f34c8)
  and `data/desivast/DESIVAST_BGS_VOLLIM_VoidFinder_SGC.fits` (578,880 bytes, sha256 47c43b9b446f4bcb47cbc023115ac5297f9afb0045aea96d853649a80d7219c1):
  DESIVAST v1.0, the DESI DR1 void catalogue (Rincon et al. 2024, arXiv:2411.00148),
  https://data.desi.lbl.gov/public/dr1/vac/dr1/desivast/v1.0/ (checksums match the release's `dr1_vac_dr1_desivast_v1.0.sha256sum`).
  Fetched 8 December 2026. Table MAXIMALS: RA, DEC, R (comoving distance, Mpc/h), R_EFF (Mpc/h), EDGE.
- SPICE-RACS DR2 sight lines: Entry 176's sample and cache (`entries/176-cluster-faraday-profile/README.md`).
- Clusters for the mask: Entry 180's 10,151 (eRASS1, MCXC, PSZ2; `entries/180-cluster-faraday-background/README.md`).

## Run (from the repository root)

    .venv/bin/python -I entries/237-void-walls/void_walls.py power   # synthetic skies, no rotation measure read -> power.json
    .venv/bin/python -I entries/237-void-walls/void_walls.py run     # the frozen test -> results.json
