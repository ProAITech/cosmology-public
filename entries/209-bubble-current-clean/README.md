# Entry 209: a current through the Fermi bubbles, with the rotation of nearby ionized gas removed

Entry 197's axial-current test rerun after removing, in each 15-deg block-quadrant, the rotation that small-scale Halpha
variation predicts (robust fit RM = a + b dl + c db + k sqrt(I)). Rule frozen in Workbench section 209 before the cleaned
statistic was computed about any centre. A reanalysis of data Entries 197 and 205 had read.

Data: Entry 197's (SPICE-RACS DR2) and the Finkbeiner (2003) Halpha map of Entry 205.

Scripts (from the repository root, `.venv/bin/python -I`)
- `bubble_clean.py synthetic`: synthetic RMs with Halpha-tied nearby gas (`synthetic.json`).
- `bubble_clean.py run`: the frozen test (`results.json`).
- `figure.py`: Fig. 243 (`figure.svg`).

Result (7 December 2026): unresolved. Cleaned A = +0.34 against false centres +0.51 +- 2.24 (15), I = -0.2 +- 2.2 x 1e17 A;
the null widened from 1.38 (uncleaned, which reproduces Entry 197) to 2.24. The structure limiting the test is not
small-scale Halpha-traced gas.
