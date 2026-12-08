# Entry 218: do the published field reversals across Orion A, California and Perseus follow the Galaxy's gradient?

Tahani et al. (2018, A&A 614, A100; MC-BLOS) subtract one averaged off-cloud reference RM per cloud. A Galactic gradient across a
cloud then leaves opposite-signed cloud RMs on its two sides. This entry measures the gradient around each cloud from SPICE-RACS
DR2 off the cloud and fits the published RMmc with the gradient and a step across the cloud. Rule frozen in Workbench section 218
(id `mcblosgrad`) before any published RM or field value was read; positions only before.

Data
- `data/tahani2018/table1.tsv` ... `table7.tsv`: VizieR J/A+A/614/A100 (all columns), fetched by `mcblos_gradient.py run`; sizes and
  sha256 in `results.json`.
- SPICE-RACS DR2: Entry 171's cache, merged per source as in Entry 176.
- `data/sfd-ebv/lambda_sfd_ebv.fits` (Entry 217's README).

Scripts (from the repository root, `.venv/bin/python -I`)
- `positions.py`: on-cloud point and off-cloud SPICE-RACS counts (positions only; `positions.json`).
- `mcblos_gradient.py synthetic`: decision rates on synthetic values at the real positions (`synthetic.json`).
- `mcblos_gradient.py run`: the frozen test (`results.json`).
- `figure.py`: Fig. 250 (`figure.svg`).

Result (7 December 2026): Orion A unresolved (step +14.1 +- 5.9 without the gradient, +6.7 +- 9.0 with it; 52% removed); California
unresolved (-19.6 +- 4.3 to -10.8 +- 5.4; 45% removed); Perseus follows the gradient, weakly (its published step is itself +14.5 +- 11.1).
Formal errors throughout.
