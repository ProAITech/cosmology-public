# Entry 210: a current through the Fermi bubbles, measured beyond the pulsars

D = (median RM of SPICE-RACS sources within 1.5 deg) - (pulsar RM) keeps only the rotation beyond each pulsar. Entry 197's pinch
template, integrated from the pulsar's distance outward, is fitted to D with twelve smooth terms of every symmetry. Rule frozen
in Workbench section 210 before any pulsar rotation measure was read.

Data: `data/atnf-psrcat/psrcat_pkg.tar.gz` (ATNF Pulsar Catalogue v2.9.0, Manchester et al. 2005,
https://www.atnf.csiro.au/research/pulsar/psrcat/downloads/psrcat_pkg.tar.gz; 1,249,005 bytes, sha256
55daa29f71f344c8de4064969b5812d6cb3a9b851efae0bef004ac9d5f6740c0; fetched 7 December 2026), unpacked to
`data/atnf-psrcat/psrcat_tar/psrcat.db` (10,548,603 bytes, sha256 bac32471fef3e60cfd734f1db85503a9bd0a565018cb98edff54475f87eb642f).
SPICE-RACS DR2 as Entry 197.

Scripts (from the repository root, `.venv/bin/python -I`)
- `pulsars.py`: counts, positions and distances only (`pulsars.json`).
- `bubble_pulsars.py synthetic`: synthetic D at the real points (`synthetic.json`); no RM read.
- `bubble_pulsars.py run`: the frozen test (`results.json`).
- `figure.py`: Fig. 244 (`figure.svg`).

Result (7 December 2026): unresolved. A = +0.55 +- 1.79 x 1e17 A (t = +0.31) on 149 points; residual scatter 21 rad/m^2.
Nearer than 4 kpc: +1.4 +- 1.7; without globular clusters +0.2 +- 1.8.
