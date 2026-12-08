# Entry 206: is the Faraday growth with redshift Galactic?

Entry 196's split test with Galactic Halpha (Finkbeiner 2003) as the variable: within 8 z bins x 3 RM-error terciles, the
union's sight lines above the cell's median Halpha against those below; the difference of their variance slopes against
1,000 random splits. Rule frozen in Workbench section 206 before any rotation measure was set beside Galactic Halpha.

Data: `data/halpha-finkbeiner2003/lambda_halpha_fwhm06_0512.fits` (see entries/205-axial-feature-halpha/README.md) and the
union of Entry 174 (entries/196-depolarization-growth/sample.py and the files it cites).

Scripts (from the repository root, `.venv/bin/python -I`)
- `tracer.py`: Halpha at the sight lines against redshift and latitude, no RM read (`tracer.json`).
- `growth_galactic.py synthetic`: synthetic RMs at the real positions (`synthetic.json`).
- `growth_galactic.py run`: the frozen test (`results.json`).
- `figure.py`: Fig. 241 (`figure.svg`).

Result (7 December 2026): not concentrated where Galactic ionized gas is bright. s_V 66.0 (bright) against 57.6 (faint),
t = +0.23, eps = +0.06 (95% up to 0.499, narrowly under 0.5). Reported: foreground roughness t = -1.45 (leans to smooth
foregrounds), low latitude t = -0.22; samples alone -0.06, -1.53, +1.76.
