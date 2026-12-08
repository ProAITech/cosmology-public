# Entry 208: does the Magellanic Bridge's rotation follow its gas?

Entry 192's frame (the great circle through the SMC and LMC), with the HI4PI column as a template fixed in the frame's own
coordinates. Robust fit RM = a + b s + c x + k T(s, x) over the box's SPICE-RACS sources; null from 200 rotations of the
whole configuration in Galactic longitude, reading the same template. Rule frozen in Workbench section 208 before any rotation
measure was set beside the H I column.

Data: `data/hi4pi/NHI_HPX.fits` (HI4PI Collaboration 2016, A&A 594, A116; NASA LAMBDA,
https://lambda.gsfc.nasa.gov/data/foregrounds/HI4PI/NHI_HPX.fits; 603,993,600 bytes, sha256
628e6ec67ba6aa9a5f900e5f80c083c3474367241c28843aef33399fe374daf0; fetched 7 December 2026; HEALPix Nside 1024, RING,
Galactic, explicit HPXINDEX). SPICE-RACS DR2 as Entry 197.

Scripts (from the repository root, `.venv/bin/python -I`)
- `bridge_hi.py tracer`: the template alone and the claimed coefficient (`tracer.json`); no RM read.
- `bridge_hi.py synthetic`: synthetic RMs at the real positions (`synthetic.json`).
- `bridge_hi.py run`: the frozen test (`results.json`).
- `figure.py`: Fig. 242 (`figure.svg`).

Result (7 December 2026): unresolved. k = -17.8 rad/m^2 per 1e21 cm^-2 against rotated patches at +1.7 +- 10.2 (t = -1.91;
5 of 200 as negative); excess -19.5 against the claimed -25.4. Spearman t = -1.83; SMC half t = -1.83, LMC half -0.81.
