# Entry 236: galaxy spin handedness on the DESI Legacy Survey, with a mirror-symmetric classifier

Rule: Workbench section 236 (id `spinhand`), frozen 8 December 2026 (commit 548d141, v323), amendments 1 and 2 the same day, all
before any test galaxy's score was read. Run 8-10 December 2026; results read 25 December.

**Result.** By the rule, Shamir's (2022) dipole D = 0.013 toward (63, -39) is excluded at 3.1 sigma: D/k = +0.0008 +- 0.0039 from
249,338 called spirals (386,638 scored, 109 failed). Neighbours 47"-5' apart do not share their hand (below 0.021 at 95%).

**Caution (post hoc).** The exclusion needs a dilution k >= 0.746 (the rule used 0.78). Weighted to the sample's own score
distribution k = 0.717 (2.9 sigma); calibration galaxies shrunk 1.5 and 2 times give 0.64 and 0.52 (2.5 and 2.0 sigma). A realistic
reading is 2.4-2.9 sigma. Amendment 2's k from the agreement of two cameras (0.999) is void as a dilution: the classifier's errors
are shared by both images, not independent.

**Euclid check of k (amendments 3 and 4, 25 December 2026): stopped at its gate, k not measured.** The plan was to read each
galaxy's winding sense blind on Euclid's sharper images. The reader first had to read 60% of 120 Galaxy Zoo 1 galaxies as clear with
at most 5% wrong. First attempt: 65 clear (54%), 1 wrong. Second and last, larger tiles, other galaxies: 68 clear (57%), none wrong,
and 28 of 30 leaning readings right. The clear share fell short both times, so the sample's Euclid images were not read.

| File | What it does |
|---|---|
| `spin_classifier.py` | the classifier; score(mirror image) = -score(image) exactly |
| `calibrate_shamir.py`, `calib_gz1.py`, `tune_gz1.py` | sign convention and tuning, before the rule |
| `spin_run.py` | `fetch`, `status`, `analyse` (the frozen statistic, run once) -> `results.json` |
| `overlap_check.py` | amendment 2, same galaxies on two cameras -> `overlap.json` |
| `finish.py` | ran the steps in order when the fetch ended |
| `posthoc.py` | checks after the result -> `posthoc.json` |
| `figure.py` | Fig. 278 -> `figure.svg` |
| `euclid_k.py`, `sheets.py` | the Euclid check: orientation, contact sheets, the gate (`analyse` was never run) |
| `euclid_read_val.txt`, `euclid_read_val2.txt` | the blind readings, committed before each key was opened |
| `euclid_validation.json`, `euclid_validation2.json`, `euclid_parity.json` | the two gates; the cutouts' orientation |
| `NOTES.md` | notes and power estimates from before the rule and during the run |

Data: `data/gz-desi/clear_spirals_0p8.tsv` (Galaxy Zoo DESI, Walmsley et al. 2023, VizieR J/MNRAS/526/4768/catalog, CfA mirror,
20,537,609 bytes, sha256 d41a7514..., query in its header); Galaxy Zoo 1 votes (Lintott et al. 2011, VizieR
J/MNRAS/410/166/galaxies, read at run time); Legacy Survey viewer cutouts (layers ls-dr9, ls-dr9-north, ls-dr9-south, not stored).
Per-galaxy scores are in the git-ignored `work/`. Euclid check: `data/gz-euclid-q1/cutouts_jpg_gz_arcsinh_vis_only.tar` (Walmsley et
al. 2025, Zenodo 15106473, CC BY 4.0, 3,653,918,720 bytes, sha256
42cc77cb4f3e9c80a4b6ca6d70168c2d9a20bbf4d2ceedf0a814f926443d4d26) and `morphology_catalogue.csv` beside it (601,412,768 bytes).
