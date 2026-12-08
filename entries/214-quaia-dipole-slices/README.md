# Entry 214: the count dipole in redshift slices (Quaia)

Is the excess count dipole a faster Sun (one factor on every slice's motion dipole) or a fixed added dipole (one amount on
every slice)? Entry 55's slice formula for the motion dipole, Quaia G < 20.5 in eight equal redshift slices, a Poisson fit
with Quaia's selection function. Rule frozen in Workbench section 214 before any dipole of the Quaia counts was computed.

Data (`data/quaia/`, Zenodo doi:10.5281/zenodo.10403370, https://zenodo.org/api/records/10403370/files/NAME/content)
- `quaia_G20.5.fits`: 171,020,160 bytes, sha256 9e357a760f2ff2db9417a6791fb71dc421ee30324301f22db898038c9e648584 (fetched
  21 November 2026, Entry 174).
- `quaia_G20.0.fits`: 99,786,240 bytes, md5 72531bc67bde1b08a69d5aeae03fb26e, sha256
  efeda9ae727bf2cd75569f52460a0492827c8a3fcd8ce29dc692b559fca2acb0 (fetched 7 December 2026).
- `selection_function_NSIDE64_G20.5.fits`: 400,320 bytes, sha256 5c3851c70cebcaf765f283d9e9904b01dcfe7bc818570ddc749d88fbb5add0a9.
- `selection_function_NSIDE64_G20.0.fits`: 400,320 bytes, sha256 f66684999b0fdab1cdc3f8fc3ac8ef16956cb037785dbac2dc395dae3ffedd7d.
- `selection_function_template_maps.zip`: 879,199 bytes, sha256 7e5987925120b40d59ce1b89a49866d471be8d1f025b5b9636ea1c47d867dc5e,
  unzipped to `templates/selection_function_template_maps/` (NumPy maps, read with allow_pickle=False).
The maps are HEALPix NSIDE 64, RING, equatorial.

Scripts (from the repository root, `.venv/bin/python -I`)
- `dipole_slices.py synthetic`: mock skies, recovery and error coverage (`synthetic.json`).
- `power.py`: how often the rule picks the true reading, by sample and pixel noise (`power.json`).
- `dipole_slices.py run`: the frozen test (`results.json`).
- `posthoc.py`: after the result: goodness of fit, the slices' perpendicular scatter, scaled errors, directions (`posthoc.json`).
- `figure.py`: Fig. 247 (`figure.svg`).

Result (7 December 2026): whole sample 1.01 +- 0.19% along the CMB direction, 2.2 times our motion. By the rule an added
dipole beats a faster Sun (Delta = +8.3) and motion alone is rejected (p = 2e-6). Post hoc: the slices' perpendicular
components scatter 1.86 times their errors; scaled, Delta = +2.4 (unresolved) and motion alone p = 0.15. The full dipole points
to l = 332, b = +30, 54 deg from the CMB, and grows toward the Galactic plane: a selection signature.
