# Entry 248: the cluster signal behind radio galaxies

Entry 180's test (are SPICE-RACS sources *behind* a cluster rotated more inside R500?) rerun on sources that are not quasars,
using the host redshifts of Entry 244 (LoTSS DR2 value-added catalogue v1.2, else the nearest non-point Legacy Survey DR10
object within 3" with a spectroscopic redshift or a photometric one good to 0.1(1+z)). Rule in Workbench section 248 (id
`hostsbehind`), frozen at commit 478afa0 (published as Workbench v355) before any rotation measure was set beside a host redshift
near a cluster.

## Data

No new download. SPICE-RACS DR2 and the cluster catalogues come through the loaders of Entries 176, 179 and 180 (their READMEs
give sources and checksums); the hosts through Entry 244 (`data/lotss-dr2-vac/combined-release-v1.2-LM_opt_mass.fits` and
`entries/244-photoz-growth/work/lsmatch.jsonl`, see that README); source sizes from Entry 176's `work/components.npz`.

## Files

- `hosts_behind.py run`: the frozen test (Entry 180's `analyse` and `decide_180`), writes `results.json`; log `run.log`.
- `posthoc.py` (after the result): members inside R500 against a pooled null, the size split, the quasar-host difference;
  writes `posthoc.json`; log `posthoc.log`.
- `figure.py`: Fig. 274 (`figure.svg`).

Run from the repository root with `.venv/bin/python -I`.

## Result (9 December 2026)

Unresolved by the rule inside R500: 68 background hosts, excess +51 +- 24 rad^2/m^4, t = +2.10; none at 1-2 R500 (t = +0.66);
2-4 R500 unresolved (t = +2.23). Reported: plain 0.1 margin t = +2.46 (72); with Entry 180's quasars, 142 background sight lines
give +93 +- 18.5, t = +5.03, nothing beyond R500. Post hoc: hosts at the cluster redshift (45) scatter 358 above a pooled null
(t = +10.6); quasars minus radio galaxies 86 +- 37 (2.3 sigma); compact +68 +- 43 against extended +22 +- 29.
