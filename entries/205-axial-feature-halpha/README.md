# Entry 205: is the rotation feature at the Fermi bubbles' base in nearby ionized gas?

Entry 197's post hoc feature (|l| = 3-9 deg, |b| = 15-33 deg; rotation at l ~ +6 about 55 rad/m^2 below l ~ -6, north and
south) split by Halpha brightness within each latitude row: if the bright half carries it, the rotation is in nearby ionized
gas; if the faint half carries it too, it is not in gas Halpha shows. Rule frozen in Workbench section 205 before any Halpha
value was set beside a rotation measure.

Data: `data/halpha-finkbeiner2003/lambda_halpha_fwhm06_0512.fits` (Finkbeiner 2003, ApJS 146, 407; NASA LAMBDA,
https://lambda.gsfc.nasa.gov/data/foregrounds/halpha/lambda_halpha_fwhm06_0512.fits; 12,594,240 bytes, sha256
0768cb79f20adb0080004e10a8b3671f53a79a8f1d1cf0a2f0faec654c742099; fetched 7 December 2026). SPICE-RACS DR2 as Entry 197.

Scripts (from the repository root, `.venv/bin/python -I`)
- `halpha_feature.py synthetic`: synthetic Halpha and shuffled window RMs (`synthetic.json`); no map value is read.
- `halpha_feature.py run`: the frozen test (`results.json`).
- `posthoc.py`: after the result, the split within each quadrant x row and a robust fit RM = a + k sqrt(I) (`posthoc.json`).
- `figure.py`: Fig. 240 (`figure.svg`).

Result (7 December 2026): not tested by the frozen rule (2 of 29 false centres usable; the northern window is far brighter
in Halpha, so the pooled split became north against south). Post hoc: the northern feature lies wholly on Halpha-bright
sight lines (zeta Oph, rho = -0.84); in the south rotation follows sqrt(Halpha) with slopes +20.0 and -22.5 at l = -6 and +6,
and the contrast extrapolated to no Halpha is +1.6 +- 2.3. The feature is rotation in nearby ionized gas.
