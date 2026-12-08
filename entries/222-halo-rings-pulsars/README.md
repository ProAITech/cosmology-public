# Entry 222: where the Milky Way's halo current flows, from pulsars 0.3–2.5 kpc from the disc

**Result: none of the three readings fits, by the frozen rule** (Workbench section 222, `ringprofile`; rule commit `83420c0`, published as Workbench v286 before any pulsar rotation measure was fitted).

The question: Xu & Han (2024) fit the halo's field rings as rising linearly from zero at the disc. By Ampère's law, that puts the rings' radial current through the lowest 3 kpc. If instead the rings are full at the disc, the current runs as a sheet in or near the disc. A third reading is that the sky's latitude-odd rotation is made by local gas within 0.3 kpc.

A pulsar shows only the rotation made below it. So for pulsars in bands of height we fit RM = f_e E + f_o O, where E and O are the even and odd parts of the Galactic Faraday sky at the pulsar and at its mirror across the plane. The fitted odd share f_o is then compared with each reading's prediction.

Odd share f_o in each band:

| height (kpc) | pulsars | f_o | linear rise | full at the disc | local |
|---|---|---|---|---|---|
| 0.3–0.7 | 134 | 0.80 ± 0.06 | 0.11 | 0.40 | 1 |
| 0.7–1.2 | 114 | 0.85 ± 0.04 | 0.26 | 0.60 | 1 |
| 1.2–2.5 | 93 | 0.94 ± 0.05 | 0.53 | 0.81 | 1 |

χ² is 376 for the linear rise, 81 for full at the disc and 25 for local gas, against a 99.9% bound of 16.3, so none fits.

Reported only:
- **North and south.** Both hemispheres show the high odd share (north 0.74, 0.72, 0.93; south 0.84, 0.91, 0.96).
- **|b| ≥ 15°.** 0.67, 0.81, 0.96.
- **Even share.** f_e is 0.73–0.96, against electron-column fractions of 0.26–0.63.

Post hoc (`posthoc.py`):
- **Electron profile.** YMW16's sech² electron profile changes nothing.
- **Local share plus rings.** This fits both profiles: 0.80 ± 0.04 local with the linear rise, 0.64 ± 0.07 with full at the disc.
- **Rotation beyond the pulsars.** It matches Xu & Han's rings: amplitude 0.94 ± 0.14. This reproduces their fit, which was made the same way, rather than testing it.
- **Size of the rings.** At these positions the rings' whole odd rotation is about a third of the sky's (rms 12 against 45 rad/m², correlation 0.84).
- **By distance.** The nearest pulsars (within 0.5 kpc) already show 0.86 ± 0.11, but the trend with distance is not monotonic.

Reading: most of the antisymmetric Faraday sky at |b| ≥ 10° is made within half a kiloparsec of the disc, not by the halo rings. The rings' height profile, and so where their radial current runs, is not decided.

## Dated note, 8 December 2026: not a current sheet

`sheet_check.py` (a check on data already seen; results in `sheet_check.json`) asks whether the near-disc odd rotation could be a field reversing across the midplane, which by Ampère's law would carry a radial current sheet. A sheet uniform over the local few hundred parsecs adds the same pattern in every direction, A sgn(b) cot|b| cos(l − l_B).

- **Sky.** Fitted to the odd Faraday sky at |b| = 15–50°, the pattern points along the rotation (l_B = 91°) and takes half the odd variance, with A = 14.6 rad/m². A uniform sheet gives the same A in every direction, and the sky does not. In 30° blocks of longitude A is 14–25 rad/m² at l = 0–150° and 270–330°, but only 3–8 at l = 210–270°.
- **Pulsars.** The fit is RM = f_e E + f_o O + a T, with T the uniform pattern. A sheet below the pulsars would give a = A_sheet (1 − f_o). Within 1 kpc at |b| ≥ 15°, the 73 pulsars give f_o = 0.51 ± 0.11 and a = −1.6 ± 1.6 rad/m². So A_sheet < 2.0 rad/m² at 95%, 14% of the pattern. All twelve variants (within 0.5, 0.7 or 1 kpc; |b| ≥ 10° or 15°; the Gum Nebula at l = 240–290°, |b| < 25° masked or not) stay below 6 rad/m², or the fit prefers the opposite sign.
- **Current.** ∫n_e B dz < 2.5 µG pc cm⁻³. For a field filling the lowest 0.5 kpc that is under 0.2 µG at 0.025 cm⁻³, or under 0.4 µG for Gaensler et al.'s thick disc (0.014 cm⁻³, 1.83 kpc). A radial current sheet therefore carries less than 0.5–1.0 × 10¹⁷ A across the solar circle, or less than 1.6 × 10¹⁷ A if confined to 0.3 kpc.

Reading: the near-disc odd rotation comes from nearby structures. In the north, Wolleben et al. (2010, ApJ 724, L48) traced it to a shell about 100 pc away; in the south the Gum Nebula dominates. It is not a disc leg of a galactic circuit above about 10¹⁷ A.

Run: `.venv/bin/python -I entries/222-halo-rings-pulsars/sheet_check.py`, which takes about a minute.

## Files

- `rings.py`: modes `sample` (positions, the sky at the pulsars and their mirrors, predictions; no pulsar RM fitted), `synthetic`, `run`.
- `posthoc.py`: the rule's reported-only variants and the post hoc checks.
- `sheet_check.py`: the dated check of 8 December (sky pattern and pulsar fit for a midplane current sheet); `sheet_check.json`.
- `figure.py`: writes `figure.svg` (Workbench Fig. 254).
- `sample.json`, `synthetic.json`, `results.json`, `posthoc.json`.

## Data

- `data/atnf-psrcat/psrcat_tar/psrcat.db`: ATNF Pulsar Catalogue v2.9.0 (Manchester et al. 2005), read by `entries/210-bubble-pulsars/pulsars.py`.
- `data/faraday-sky-2020/faraday2020v2.fits`: Hutschenreuter et al. 2022 (A&A 657, A43), https://wwwmpa.mpa-garching.mpg.de/ift/data/faraday2020/faraday2020v2.fits. 25,174,080 bytes; sha256 `2540555659ddaf2fd9e44143c4ee5778dd04c922350b69f3fb3b759241aa97a0`. ODC-By licence (`data/faraday-sky-2020/faraday_license.txt`). HEALPix Nside 512, RING, Galactic, rad/m².

Run from the repository root: `.venv/bin/python -I entries/222-halo-rings-pulsars/rings.py run`, then `posthoc.py`, then `python3 entries/222-halo-rings-pulsars/figure.py`.
