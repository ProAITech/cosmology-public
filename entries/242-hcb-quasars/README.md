# Entry 242: is the Hercules–Corona Borealis Great Wall a matter overdensity?

Rule frozen in Workbench section 242 (`hcbdesi`) before any DESI quasar was counted in these circles.

Gamma-ray bursts at 1.6 < z ≤ 2.1 are reported to crowd into part of the northern sky (Horváth et al. 2014, 2015, 2020, 2026). This
entry counts DESI DR1 quasars at the same redshifts in circles of the bursts' radii (22.3° and 34.4°), centred everywhere DESI can
reach in the northern Galactic sky, against the randoms and against quasars at 0.8–1.5 on the same sky.

## Data (git-ignored)

- `data/desi-dr1-qso-lss/`: DESI DR1 LSS v1.5 QSO clustering catalogues and first random files, NGC and SGC (sizes and sha256 in
  `entries/240-quasar-groups/README.md`; all match the release's checksums).

## Run (from the repository root)

    .venv/bin/python -I entries/242-hcb-quasars/hcb_desi.py coverage    # coverage.json (randoms only)
    .venv/bin/python -I entries/242-hcb-quasars/hcb_desi.py synthetic   # synthetic.json (mock data from the randoms)
    .venv/bin/python -I entries/242-hcb-quasars/hcb_desi.py run         # results.json (the frozen test)
    python3 entries/242-hcb-quasars/posthoc.py                          # posthoc.json (circles nearest the constellations; after the result)
    python3 entries/242-hcb-quasars/figure.py                           # figure.svg (Fig. 269)

## Result (8 December 2026; rule frozen at commit 8ec7268, Workbench v338)

By the frozen rule: excluded as a matter overdensity. In 205 circles of 22.3° the excess of quasars at 1.6–2.1 over 0.8–1.5 runs from
-0.0099 to +0.0173 (sd 0.0054; the largest at RA 149°, Dec +19°); in 76 circles of 34.4°, from
-0.0037 to +0.0056. The rule's line was +0.10; a matter overdensity behind the burst cluster predicts tens of
percent or more. Post hoc: the circles nearest Corona Borealis and Hercules give −0.4% and +0.2%.
