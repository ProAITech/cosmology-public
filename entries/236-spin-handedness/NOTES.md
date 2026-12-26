# Entry 236 (in preparation): spin handedness on the DESI Legacy Survey, with a mirror-symmetric classifier

Approved by the user on 8 December 2026: the scale (about 10^6 Legacy Survey images) and the classifier (the inquiry's own,
mirror-symmetric; SpArcFiRe, third-party code, not used). Nothing about any galaxy's spin has been read; no rule is frozen yet.

## The claim to test (read from the paper, 8 December 2026)

- Shamir, L. (2022), "Analysis of spin directions of galaxies in the DESI Legacy Survey", arXiv:2208.13866 (text read through
  ar5iv): about 1.3 x 10^6 spirals; cosine fit over all integer (alpha, delta); the most likely axis peaks at
  (alpha = 63 deg, delta = -39 deg) with "statistical power of 8.8 sigma"; 1 sigma axis range RA -2 to 118 deg, Dec 6 to -90 deg.
  In the hemisphere centred at (alpha = 232, delta = -6): 297,099 clockwise and 304,020 counterclockwise.
- The issue #2 note (30 November) quoted D ~ 0.0045 from Shamir 2021; the 2022 numbers imply a larger amplitude
  (8.8 sigma with N = 1.3e6 and sigma_D = sqrt(3/N) gives D ~ 0.013). The rule must state which amplitude it tests.

## Classifier (spin_classifier.py)

- Log-spiral power asymmetry, antisymmetrised by construction: score(flip(I)) = -score(I) exactly (self-test: max error 0.0 on
  200 noisy images). Synthetic spirals of known sense: 92% and 98% on the right side; about 5 ms per 127-pixel image.
- To do before freezing: fix which sign is S and which Z on the sky (cutout orientation: north up, east left); a pilot on real
  cutouts for the call rate; agreement with Galaxy Zoo 1 votes on a pilot (not used in the test).

## Sample (to fix in the rule)

- Galaxy Zoo DESI deep-learning catalogue, friendly version (Walmsley et al. 2023; Zenodo 8360385,
  `data/gz-desi/gz_desi_deep_learning_catalog_friendly.parquet`, 658,807,517 bytes): select featured, face-on, spiral-armed
  galaxies by vote fractions (morphology only; it holds nothing on spin direction).
- Cutouts from the Legacy Survey viewer (ls-dr10), classified on the fly and not stored, at a polite request rate.

## Power (to recompute in the rule)

- Estimator D = sum s_i cos(theta_i) / sum cos^2(theta_i), s = +1/-1, theta from the axis; sd ~ sqrt(3/N).
- To exclude D = 0.013 at 3 sigma if there is no dipole: N ~ 1.6e5 calls; D = 0.0045 needs N ~ 1.3e6.

## Throughput (measured 8 December 2026)

- Legacy Survey viewer cutouts (cutout.fits or cutout.jpg, 127 px): 2.7-5.9 s each; HTTP 429 (rate limit) as soon as a few run
  at once. So the run must keep one or two requests in flight, back off on 429, and checkpoint. At about 1 per second sustained,
  10^6 images take about 12 days; 3 x 10^5 (enough for about 1.6 x 10^5 confident calls, which test the 2022 claim's D ~ 0.013
  at 3 sigma) take about 4 days. The rule should fix the sample size by this budget, before any spin is read.
- Shamir's DESI Legacy Survey annotations are "available upon reasonable request" (not public); his SDSS set (assym_72k,
  72,934 galaxies, columns ID, RA, Dec, cw/ccw) is public and is used only to fix the sign convention (calibrate_shamir.py).
- The Galaxy Zoo DESI parquet needs pyarrow (not installed; not installed on purpose); the same catalogue's CSV is used instead.

## Calibration against Shamir's SDSS labels (calibrate_shamir.py, calibration.json; 8 December 2026)

- 366 of 400 galaxies returned cutouts (846 s, rate-limited). Shamir's column cw/ccw holds +1 and -1. Our score is positive for
  57% of his -1 galaxies (median +0.029) and negative for 67% of his +1 (median -0.063): our positive sign = his label -1.
- Agreement (positive = label -1) by threshold tau: 0.0: 62% (all called); 0.1: 73% (52% called); 0.2: 82% (31%); 0.3: 86% (19%).
- Consequence: misclassification dilutes a dipole by (2a - 1). At tau = 0.2 (a ~ 0.82, 31% called) excluding D = 0.013 at 3 sigma
  needs ~3.9e5 calls, ~1.3e6 images: too many at the viewer's rate. The classifier must improve before a rule is frozen:
  clear face-on spirals only (Galaxy Zoo DESI: spiral-arms yes and edge-on no fractions high), cutouts sized to the galaxy,
  several bands. Which of Shamir's labels is "clockwise" is not stated in the file (+1 is presumably cw, the column's first word).

## Power note: Euclid DR1-Foundation as a space-based cross-check (8 December 2026, positions only, no images)

- Euclid DR1-Foundation (released 12 November 2026; about 2,000 deg^2; full DR1 in 2027) would hold at most about 55,000 of
  this sample's clear spirals (27.6 per deg^2 over the sample's ~14,000 deg^2). With the Legacy Survey's quality (70% called,
  89% agreement) the error on the true amplitude is 0.0097; with VIS's sharper images at, say, 80% called and 95% agreement,
  0.0078. D = 0.013 would stand at only 1.3-1.7 sigma; the larger amplitude implied by Shamir's hemisphere counts (about 0.03)
  at 3.1-3.8 sigma. So DR1-Foundation can check the camera and the global hand (no atmosphere, a different telescope), not
  decide the dipole; the full DR1 (wider area) would do better. Not frozen; revisit after Entry 236's result.

## Power note: Euclid Q1 deep fields (8 December 2026, late; positions and Galaxy Zoo vote fractions only, no image read)

- Galaxy Zoo Euclid Q1 morphology catalogue (Walmsley et al. 2025, arXiv:2503.15310; Zenodo 15106473, CC-BY-4.0):
  `data/gz-euclid-q1/morphology_catalogue.csv` (601,412,768 bytes, md5 652e4546c63085c37539a9e9664f64e2 as on Zenodo,
  sha256 1692900f25fa0233e35628c66a0a3b09aa35abf3b71651c2ea2d3e436e589f4a) and the same in parquet (97,299,702 bytes, md5
  79e7880d…, sha256 b325012a…; not readable here without pyarrow). 380,111 galaxies; the JPG cutouts shown to volunteers are a
  separate 3.65 GB tar (not downloaded).
- Geometry: the three Q1 fields lie almost on Shamir's axis and its opposite. Mean cos(angle to (63, -39)): EDF-S +0.986,
  EDF-F +0.970, EDF-N -0.858. EDF-F also contains GOODS-S, where Shamir's JADES count (2025) is.
- Clear spirals (spiral-arms yes >= 0.8, edge-on no >= 0.8, featured >= 0.5): 50,301 (EDF-N 17,542, EDF-S 23,610, EDF-F 9,149);
  37,628 without Zoobot's training-cut warning. With about 70% called, the dipole's error is about 0.0058 in called units,
  about 0.007 on the true amplitude: D = 0.013 at about 1.8 sigma, an amplitude of 0.03 at about 4 sigma.
- Only 750 of them are also in this entry's Legacy sample, so a calibration of k on Euclid's JPGs would rest on bright galaxies
  and overstate k for the fainter majority.
- The cutouts' parity (north up, east left, or mirrored) must be fixed from positions before any score is read.
- As in the DR1 note above: this can check a large or redshift-growing amplitude and the camera, not decide D = 0.013.
  Not frozen; revisit after Entry 236's result.

## Write-up prepared before the result (8 December 2026, late)

- `figure.py` (the entry's figure: the dipole on the true scale against 0 and D = 0.013, with the two cameras' hemispheres;
  the neighbours' chirality correlation by separation; the two-camera check if `overlap.json` exists) was written and tested on a
  made-up results file kept outside the repository. No score has been read; `spin_run.py status` reports counts only.
